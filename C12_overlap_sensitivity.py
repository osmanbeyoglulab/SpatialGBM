#!/usr/bin/env python
"""
Pair-level gene-set overlap + overlap-exclusion sensitivity.

CRITICAL (before overlap):
  - Normalize gene IDs (strip, drop empties/duplicates; HGNC symbols as used in STAN/drug2cell)
  - Use sample-specific genes retained for activity / drug scoring:
      results/ravi_tfa/{sample}.h5ad  -> varm['gene_tf']
      results/ravi_pwa/{sample}.h5ad  -> varm['gene_pw']
      results/ravi_d2c/{sample}.h5ad  -> var['genes']  (genes used in the score)
  - Restrict genome-wide stats to pairs retained by the original criterion:
      |Spearman rho| >= 0.5 in at least 5 samples
"""
from __future__ import annotations

import os

os.environ.setdefault("NUMBA_CACHE_DIR", "/tmp/numba_cache")

import warnings
from collections import defaultdict
from glob import glob
from pathlib import Path

import drug2cell as d2c
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
from scipy.stats import rankdata, spearmanr

import stan

warnings.filterwarnings("ignore")

# -----------------------------------------------------------------------------
# Config
# -----------------------------------------------------------------------------
CASE_DRUGS = [
    "CHEMBL3707357|BROLUCIZUMAB",
    "CHEMBL1742982|AFLIBERCEPT",
    "CHEMBL1201583|BEVACIZUMAB",
    "CHEMBL1201825|RANIBIZUMAB",
]
CASE_TFS = ["HIF1A"]
CASE_PATHWAYS = ["HALLMARK_HYPOXIA"]
RHO_THRESHOLD = 0.5
MIN_SAMPLES = 5
SOURCE_DIR = "resources/"
OUT_DF = Path("dataframes/gene_overlap")
OUT_FIG = Path("plots_revision/gene_overlap")


def ensure_dirs() -> None:
    OUT_DF.mkdir(parents=True, exist_ok=True)
    OUT_FIG.mkdir(parents=True, exist_ok=True)


# -----------------------------------------------------------------------------
# Gene ID QC (must run before overlap)
# -----------------------------------------------------------------------------
def normalize_gene_id(g) -> str | None:
    """Strip whitespace; drop empties / nan; keep HGNC symbol capitalization."""
    if g is None or (isinstance(g, float) and np.isnan(g)):
        return None
    s = str(g).strip()
    if not s or s.lower() in {"nan", "none", "na"}:
        return None
    return s


def normalize_gene_set(genes) -> set[str]:
    """Normalize IDs and drop duplicates (set)."""
    out = set()
    for g in genes:
        gg = normalize_gene_id(g)
        if gg is not None:
            out.add(gg)
    return out


def parse_gene_list(val) -> set[str]:
    if val is None or (isinstance(val, float) and np.isnan(val)):
        return set()
    if isinstance(val, str):
        return normalize_gene_set(val.split(","))
    return normalize_gene_set(list(val))


def qc_report_gene_sets(
    tf_by_sample: dict, pw_by_sample: dict, drug_by_sample: dict
) -> str:
    """Sanity checks on identifiers / sample availability before overlap."""
    lines = ["=== Gene ID / availability QC (before overlap) ==="]
    # Collect all symbols
    all_genes = set()
    for s in tf_by_sample:
        for genes in tf_by_sample[s].values():
            all_genes |= genes
        for genes in pw_by_sample[s].values():
            all_genes |= genes
        for genes in drug_by_sample[s].values():
            all_genes |= genes
    lower_map = defaultdict(set)
    for g in all_genes:
        lower_map[g.lower()].add(g)
    collisions = {k: v for k, v in lower_map.items() if len(v) > 1}
    lines.append(f"unique gene symbols across all sample sets: {len(all_genes)}")
    lines.append(f"case-collision groups (same letters, different case): {len(collisions)}")
    if collisions:
        lines.append(f"  examples: {list(collisions.items())[:5]}")

    # VEGFA / PGF availability for case study
    for gene in ["VEGFA", "PGF"]:
        in_tf = sum(
            1
            for s in tf_by_sample
            if gene in tf_by_sample[s].get("HIF1A", set())
        )
        in_pw = sum(
            1
            for s in pw_by_sample
            if gene in pw_by_sample[s].get("HALLMARK_HYPOXIA", set())
        )
        in_drug = sum(
            1
            for s in drug_by_sample
            for genes in drug_by_sample[s].values()
            if gene in genes
        )
        lines.append(
            f"{gene}: in HIF1A sets {in_tf}/{len(tf_by_sample)} samples; "
            f"in HYPOXIA sets {in_pw}/{len(pw_by_sample)}; "
            f"in any drug 'genes' {in_drug} sample-drug entries"
        )

    # Per-sample HIF1A size range
    hif_sizes = [
        len(tf_by_sample[s].get("HIF1A", set())) for s in tf_by_sample
    ]
    lines.append(
        f"HIF1A sample-specific target sizes: min={min(hif_sizes)}, "
        f"median={int(np.median(hif_sizes))}, max={max(hif_sizes)} "
        f"(database-wide hTFtarget was ~597 — must NOT use that here)"
    )
    return "\n".join(lines)


# -----------------------------------------------------------------------------
# Sample-specific gene sets
# -----------------------------------------------------------------------------
def get_sample_list() -> list[str]:
    return sorted(Path(x).stem for x in glob("data/Ravi_processed/gbm_qc/*.h5ad"))


def load_sample_specific_gene_sets(sample: str):
    """
    Genes actually retained for STAN TF/pathway activity and drug2cell scoring.
    """
    tfa_ad = sc.read_h5ad(f"results/ravi_tfa/{sample}.h5ad")
    pwa_ad = sc.read_h5ad(f"results/ravi_pwa/{sample}.h5ad")
    d2c_ad = sc.read_h5ad(f"results/ravi_d2c/{sample}.h5ad")

    gene_tf = tfa_ad.varm["gene_tf"]
    gene_pw = pwa_ad.varm["gene_pw"]

    tf_targets = {
        tf: normalize_gene_set(gene_tf.index[gene_tf[tf] > 0])
        for tf in gene_tf.columns
    }
    pw_targets = {
        pw: normalize_gene_set(gene_pw.index[gene_pw[pw] > 0])
        for pw in gene_pw.columns
    }

    # var['genes'] = genes used in the score for this sample (not all_genes)
    col = "genes" if "genes" in d2c_ad.var.columns else "all_genes"
    drug_targets = {
        drug: parse_gene_list(val) for drug, val in d2c_ad.var[col].items()
    }
    return tf_targets, pw_targets, drug_targets


def load_all_sample_gene_sets(sample_list: list[str]):
    tf_by_sample, pw_by_sample, drug_by_sample = {}, {}, {}
    for sample in sample_list:
        print(f"  load gene sets: {sample}", flush=True)
        tf_t, pw_t, d_t = load_sample_specific_gene_sets(sample)
        tf_by_sample[sample] = tf_t
        pw_by_sample[sample] = pw_t
        drug_by_sample[sample] = d_t
    return tf_by_sample, pw_by_sample, drug_by_sample


# -----------------------------------------------------------------------------
# Overlap
# -----------------------------------------------------------------------------
def overlap_metrics(reg_genes: set[str], drug_genes: set[str]) -> dict:
    shared = reg_genes & drug_genes
    union = reg_genes | drug_genes
    n_shared = len(shared)
    n_reg = len(reg_genes)
    n_drug = len(drug_genes)
    remaining = drug_genes - reg_genes
    return {
        "n_regulator_genes": n_reg,
        "n_drug_genes": n_drug,
        "n_shared": n_shared,
        "n_remaining_drug_genes": len(remaining),
        "shared_genes": ",".join(sorted(shared)) if shared else "",
        "remaining_drug_genes": ",".join(sorted(remaining)) if remaining else "",
        "jaccard": (n_shared / len(union)) if union else 0.0,
        "pct_drug_in_regulator": (100.0 * n_shared / n_drug) if n_drug else np.nan,
        "pct_regulator_in_drug": (100.0 * n_shared / n_reg) if n_reg else np.nan,
        # drug ⊆ regulator  (drug-target set fully inside TF/pathway)
        "drug_subset_of_regulator": int(
            n_drug > 0 and len(remaining) == 0 and n_shared > 0
        ),
        # regulator ⊆ drug  (TF/pathway fully inside drug-target set)
        "regulator_subset_of_drug": int(
            n_reg > 0 and n_shared == n_reg
        ),
        # keep old name as alias of drug ⊆ regulator for backward compatibility
        "fully_nested_drug": int(
            n_drug > 0 and len(remaining) == 0 and n_shared > 0
        ),
    }


def compute_pair_sample_overlap(
    sample_list: list[str],
    tf_by_sample: dict,
    pw_by_sample: dict,
    drug_by_sample: dict,
    pairs: list[tuple[str, str, str]] | None = None,
) -> pd.DataFrame:
    """
    pairs: list of (regulator_type, regulator, drug). If None, all sample-available pairs.
    Returns one row per (sample, pair).
    """
    rows = []
    for sample in sample_list:
        tf_t = tf_by_sample[sample]
        pw_t = pw_by_sample[sample]
        d_t = drug_by_sample[sample]
        if pairs is None:
            iter_pairs = (
                [("TF", tf, drug) for tf in tf_t for drug in d_t]
                + [("pathway", pw, drug) for pw in pw_t for drug in d_t]
            )
        else:
            iter_pairs = pairs

        for reg_type, reg, drug in iter_pairs:
            if drug not in d_t:
                continue
            if reg_type == "TF":
                if reg not in tf_t:
                    continue
                reg_genes = tf_t[reg]
            else:
                if reg not in pw_t:
                    continue
                reg_genes = pw_t[reg]
            m = overlap_metrics(reg_genes, d_t[drug])
            rows.append(
                {
                    "sample": sample,
                    "regulator_type": reg_type,
                    "regulator": reg,
                    "drug": drug,
                    **m,
                }
            )
    return pd.DataFrame(rows)


# -----------------------------------------------------------------------------
# Retained pairs: |rho| >= 0.5 in >= 5 samples (original criterion)
# -----------------------------------------------------------------------------
def spearman_safe(a: np.ndarray, b: np.ndarray) -> float:
    if np.nanstd(a) == 0 or np.nanstd(b) == 0:
        return np.nan
    r, _ = spearmanr(a, b)
    return float(r)


def _zscore_columns(A: np.ndarray) -> np.ndarray:
    mu = np.nanmean(A, axis=0)
    sd = np.nanstd(A, axis=0)
    sd = np.where(sd == 0, np.nan, sd)
    return (A - mu) / sd


def find_retained_pairs(sample_list: list[str]) -> pd.DataFrame:
    """
    Retained = |Spearman| >= RHO_THRESHOLD in at least MIN_SAMPLES samples.
    Uses STAN activities + original drug2cell scores.
    """
    # Accumulate count of samples meeting threshold and list of corrs
    meet_counts: dict[tuple, int] = defaultdict(int)
    n_eval: dict[tuple, int] = defaultdict(int)

    for sample in sample_list:
        print(f"  retained-pair scan: {sample}", flush=True)
        tfa = stan.get_activity(
            sc.read_h5ad(f"results/ravi_tfa/{sample}.h5ad"), key="tfa_stan"
        ).to_df()
        pwa = stan.get_activity(
            sc.read_h5ad(f"results/ravi_pwa/{sample}.h5ad"), key="pwa_stan"
        ).to_df()
        d2c_df = sc.read_h5ad(f"results/ravi_d2c/{sample}.h5ad").to_df()
        spots = tfa.index.intersection(pwa.index).intersection(d2c_df.index)
        tfa, pwa, d2c_df = tfa.loc[spots], pwa.loc[spots], d2c_df.loc[spots]

        d_rank = np.column_stack(
            [rankdata(d2c_df[c].to_numpy()) for c in d2c_df.columns]
        )
        d_z = _zscore_columns(d_rank)
        drug_names = list(d2c_df.columns)

        for reg_type, act_df in [("TF", tfa), ("pathway", pwa)]:
            for reg in act_df.columns:
                ar = rankdata(act_df[reg].to_numpy())
                sd = ar.std()
                if sd == 0:
                    continue
                az = (ar - ar.mean()) / sd
                rhos = (az[:, None] * d_z).mean(axis=0)
                for j, rho in enumerate(rhos):
                    if not np.isfinite(rho):
                        continue
                    key = (reg_type, reg, drug_names[j])
                    n_eval[key] += 1
                    if abs(rho) >= RHO_THRESHOLD:
                        meet_counts[key] += 1

    rows = []
    for key, n_meet in meet_counts.items():
        if n_meet >= MIN_SAMPLES:
            reg_type, reg, drug = key
            rows.append(
                {
                    "regulator_type": reg_type,
                    "regulator": reg,
                    "drug": drug,
                    "n_samples_eval": n_eval[key],
                    "n_samples_abs_rho_ge_0.5": n_meet,
                }
            )
    return pd.DataFrame(rows)


def summarize_overlap_for_retained(
    overlap_ps: pd.DataFrame, retained: pd.DataFrame
) -> tuple[pd.DataFrame, str]:
    """
    For retained pairs, aggregate overlap across evaluable samples and report
    the required summary statistics separately for TF–drug and pathway–drug.
    """
    if retained is None or len(retained) == 0:
        return pd.DataFrame(), "No retained pairs."

    keys = set(
        zip(retained["regulator_type"], retained["regulator"], retained["drug"])
    )
    sub = overlap_ps[
        overlap_ps.apply(
            lambda r: (r["regulator_type"], r["regulator"], r["drug"]) in keys,
            axis=1,
        )
    ].copy()

    # Pair-level summary: median metrics across samples; shared genes = union of sample shared genes
    # Support both old (fully_nested_drug) and new column names in overlap_ps
    if "drug_subset_of_regulator" not in sub.columns:
        sub["drug_subset_of_regulator"] = sub["fully_nested_drug"]
    if "regulator_subset_of_drug" not in sub.columns:
        sub["regulator_subset_of_drug"] = (
            (sub["n_regulator_genes"] > 0)
            & (sub["n_shared"] == sub["n_regulator_genes"])
        ).astype(int)

    pair_rows = []
    for (rt, reg, drug), g in sub.groupby(
        ["regulator_type", "regulator", "drug"]
    ):
        shared_union = set()
        for s in g["shared_genes"].dropna():
            if s:
                shared_union |= set(s.split(","))
        pair_rows.append(
            {
                "regulator_type": rt,
                "regulator": reg,
                "drug": drug,
                "n_samples_overlap_eval": len(g),
                "median_n_shared": float(g["n_shared"].median()),
                "max_n_shared": int(g["n_shared"].max()),
                "fraction_samples_with_overlap": float((g["n_shared"] > 0).mean()),
                "fraction_samples_drug_subset_of_regulator": float(
                    (g["drug_subset_of_regulator"] == 1).mean()
                ),
                "fraction_samples_regulator_subset_of_drug": float(
                    (g["regulator_subset_of_drug"] == 1).mean()
                ),
                "median_jaccard": float(g["jaccard"].median()),
                "median_pct_drug_in_regulator": float(
                    g["pct_drug_in_regulator"].median()
                ),
                "median_pct_regulator_in_drug": float(
                    g["pct_regulator_in_drug"].median()
                ),
                "shared_genes_union": ",".join(sorted(shared_union)),
                "any_overlap": int(g["n_shared"].max() > 0),
                "always_drug_subset_of_regulator": int(
                    (g["drug_subset_of_regulator"] == 1).all()
                )
                if len(g)
                else 0,
                "always_regulator_subset_of_drug": int(
                    (g["regulator_subset_of_drug"] == 1).all()
                )
                if len(g)
                else 0,
                "ever_drug_subset_of_regulator": int(
                    (g["drug_subset_of_regulator"] == 1).any()
                ),
                "ever_regulator_subset_of_drug": int(
                    (g["regulator_subset_of_drug"] == 1).any()
                ),
            }
        )
    pair_df = pd.DataFrame(pair_rows)

    lines = ["=== Retained-pair overlap summary (sample-specific gene sets) ==="]
    lines.append(
        "Nesting: drug⊆regulator = drug-target set fully inside TF/pathway; "
        "regulator⊆drug = TF/pathway fully inside drug-target set."
    )
    for rtype in ["TF", "pathway"]:
        p = pair_df.query("regulator_type == @rtype")
        if len(p) == 0:
            lines.append(f"{rtype}: 0 retained pairs")
            continue
        n = len(p)
        n_none = int((p["any_overlap"] == 0).sum())
        n_some = int((p["any_overlap"] == 1).sum())
        n_d_all = int((p["always_drug_subset_of_regulator"] == 1).sum())
        n_d_any = int((p["ever_drug_subset_of_regulator"] == 1).sum())
        n_r_all = int((p["always_regulator_subset_of_drug"] == 1).sum())
        n_r_any = int((p["ever_regulator_subset_of_drug"] == 1).sum())
        lines.append(f"\n{rtype}–drug retained pairs:")
        lines.append(f"  total retained pairs: {n}")
        lines.append(
            f"  no overlap (in all eval samples): {n_none} ({100*n_none/n:.1f}%)"
        )
        lines.append(
            f"  >=1 shared gene (in >=1 sample): {n_some} ({100*n_some/n:.1f}%)"
        )
        lines.append(
            f"  drug ⊆ regulator in ALL samples: {n_d_all} ({100*n_d_all/n:.1f}%)"
        )
        lines.append(
            f"  drug ⊆ regulator in ≥1 sample: {n_d_any} ({100*n_d_any/n:.1f}%)"
        )
        lines.append(
            f"  regulator ⊆ drug in ALL samples: {n_r_all} ({100*n_r_all/n:.1f}%)"
        )
        lines.append(
            f"  regulator ⊆ drug in ≥1 sample: {n_r_any} ({100*n_r_any/n:.1f}%)"
        )
        pos = p.query("any_overlap == 1")
        if len(pos):
            lines.append(
                f"  among overlapping pairs — median Jaccard: "
                f"{pos['median_jaccard'].median():.5f}; "
                f"median % drug targets shared: "
                f"{pos['median_pct_drug_in_regulator'].median():.1f}%; "
                f"median % regulator genes shared: "
                f"{pos['median_pct_regulator_in_drug'].median():.3f}%"
            )
            from collections import Counter

            c = Counter()
            for s in pos["shared_genes_union"]:
                if s:
                    c.update(s.split(","))
            top = ", ".join(f"{g}({n_})" for g, n_ in c.most_common(15))
            lines.append(f"  most frequent overlapping genes: {top}")
    return pair_df, "\n".join(lines)


# -----------------------------------------------------------------------------
# Case study + sensitivity with d2c.score (S04-style)
# -----------------------------------------------------------------------------
def prepare_adata_like_s04(sample: str):
    adata = sc.read_h5ad(f"data/Ravi_processed/gbm_qc/{sample}.h5ad")
    sc.pp.normalize_total(adata)
    sc.pp.log1p(adata)
    return adata


def score_remaining_targets(adata, targets: dict[str, list[str]]) -> pd.DataFrame:
    if not targets:
        return pd.DataFrame(index=adata.obs_names)
    d2c.score(adata, targets=targets, use_raw=True)
    return adata.uns["drug2cell"].to_df()


def get_fig4_drugs(sample_list: list[str]) -> list[str]:
    """Fig.4 displayed drugs = filter_rows on HIF1A–drug correlations (top15, |rho|>=0.5 in >=5)."""
    path = Path("dataframes/correlation_ravi/tf_with_drug/HIF1A.csv")
    if not path.exists():
        return CASE_DRUGS
    df = pd.read_csv(path, index_col=0)
    # keep only requested samples if present
    cols = [c for c in sample_list if c in df.columns]
    df = df[cols]
    # replicate filter_rows(use_abs=False for drugs in M04)
    means = df.mean(axis=1).sort_values(ascending=False)
    top = means.head(15).index
    keep = [d for d in top if (df.loc[d].abs() >= RHO_THRESHOLD).sum() >= MIN_SAMPLES]
    # always include the four anti-VEGF named in the response
    for d in CASE_DRUGS:
        if d in df.index and d not in keep:
            keep.append(d)
    return keep


def run_case_study(
    sample_list: list[str],
    tf_by_sample: dict,
    pw_by_sample: dict,
    drug_by_sample: dict,
    case_drugs: list[str],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Sample-specific overlap + S04-style exclusion sensitivity for case-study pairs."""
    case_regs = [("TF", tf) for tf in CASE_TFS] + [
        ("pathway", pw) for pw in CASE_PATHWAYS
    ]
    pairs = [
        (rt, reg, drug) for rt, reg in case_regs for drug in case_drugs
    ]
    ov = compute_pair_sample_overlap(
        sample_list, tf_by_sample, pw_by_sample, drug_by_sample, pairs=pairs
    )

    sens_rows = []
    for sample in sample_list:
        print(f"  case-study sensitivity: {sample}", flush=True)
        adata = prepare_adata_like_s04(sample)
        tfa = stan.get_activity(
            sc.read_h5ad(f"results/ravi_tfa/{sample}.h5ad"), key="tfa_stan"
        ).to_df()
        pwa = stan.get_activity(
            sc.read_h5ad(f"results/ravi_pwa/{sample}.h5ad"), key="pwa_stan"
        ).to_df()
        d2c_orig = sc.read_h5ad(f"results/ravi_d2c/{sample}.h5ad").to_df()
        spots = (
            adata.obs_names.intersection(tfa.index)
            .intersection(pwa.index)
            .intersection(d2c_orig.index)
        )
        adata = adata[spots].copy()
        tfa, pwa, d2c_orig = tfa.loc[spots], pwa.loc[spots], d2c_orig.loc[spots]

        targets = {}
        meta = []
        for rt, reg, drug in pairs:
            row = ov.query(
                "sample == @sample and regulator_type == @rt and "
                "regulator == @reg and drug == @drug"
            )
            if len(row) == 0:
                continue
            remaining = parse_gene_list(row.iloc[0]["remaining_drug_genes"])
            shared = parse_gene_list(row.iloc[0]["shared_genes"])
            key = f"{drug}__excl__{reg}"
            meta.append((rt, reg, drug, shared, remaining, key))
            genes = [g for g in sorted(remaining) if g in adata.var_names]
            if genes:
                targets[key] = genes

        excl_df = score_remaining_targets(adata, targets)

        for rt, reg, drug, shared, remaining, key in meta:
            if rt == "TF":
                if reg not in tfa.columns or drug not in d2c_orig.columns:
                    continue
                act = tfa[reg].values
            else:
                if reg not in pwa.columns or drug not in d2c_orig.columns:
                    continue
                act = pwa[reg].values
            r_orig = spearman_safe(act, d2c_orig[drug].values)
            r_excl = (
                spearman_safe(act, excl_df[key].values)
                if key in excl_df.columns
                else np.nan
            )
            sens_rows.append(
                {
                    "sample": sample,
                    "regulator_type": rt,
                    "regulator": reg,
                    "drug": drug,
                    "n_shared": len(shared),
                    "shared_genes": ",".join(sorted(shared)),
                    "n_remaining_drug_genes": len(remaining),
                    "remaining_drug_genes": ",".join(sorted(remaining)),
                    "corr_original": r_orig,
                    "corr_overlap_excluded": r_excl,
                    "same_sign": (
                        np.nan
                        if np.isnan(r_orig) or np.isnan(r_excl)
                        else int(np.sign(r_orig) == np.sign(r_excl))
                    ),
                    "abs_orig_ge_0.5": int(abs(r_orig) >= RHO_THRESHOLD)
                    if np.isfinite(r_orig)
                    else 0,
                    "abs_excl_ge_0.5": int(abs(r_excl) >= RHO_THRESHOLD)
                    if np.isfinite(r_excl)
                    else 0,
                }
            )
    return ov, pd.DataFrame(sens_rows)


def run_retained_sensitivity(
    sample_list: list[str],
    overlap_ps: pd.DataFrame,
    retained: pd.DataFrame,
    batch_size: int = 2000,
) -> pd.DataFrame:
    """Overlap-exclusion sensitivity for retained pairs with remaining genes >= 1."""
    # Build remaining sets from overlap_ps (sample-specific); use genes that remain
    # in at least one sample — for scoring we recompute remaining from that sample's row.
    eligible_keys = set(
        zip(retained["regulator_type"], retained["regulator"], retained["drug"])
    )
    # Only pairs that have remaining genes in >= MIN_SAMPLES samples
    rem_ok = (
        overlap_ps.query("n_remaining_drug_genes >= 1")
        .groupby(["regulator_type", "regulator", "drug"])
        .size()
    )
    rem_ok = rem_ok[rem_ok >= MIN_SAMPLES].index.tolist()
    pairs = [k for k in rem_ok if k in eligible_keys]
    print(f"  retained pairs with exclusion possible: {len(pairs)}", flush=True)

    # map pair -> per-sample remaining from overlap_ps
    rem_lookup = {}
    for r in overlap_ps.itertuples(index=False):
        key = (r.regulator_type, r.regulator, r.drug, r.sample)
        rem_lookup[key] = parse_gene_list(r.remaining_drug_genes)

    n_pairs = len(pairs)
    orig_mat = np.full((n_pairs, len(sample_list)), np.nan)
    excl_mat = np.full((n_pairs, len(sample_list)), np.nan)

    for s_i, sample in enumerate(sample_list):
        print(f"  retained sensitivity: {sample}", flush=True)
        adata = prepare_adata_like_s04(sample)
        tfa = stan.get_activity(
            sc.read_h5ad(f"results/ravi_tfa/{sample}.h5ad"), key="tfa_stan"
        ).to_df()
        pwa = stan.get_activity(
            sc.read_h5ad(f"results/ravi_pwa/{sample}.h5ad"), key="pwa_stan"
        ).to_df()
        d2c_orig = sc.read_h5ad(f"results/ravi_d2c/{sample}.h5ad").to_df()
        spots = (
            adata.obs_names.intersection(tfa.index)
            .intersection(pwa.index)
            .intersection(d2c_orig.index)
        )
        adata = adata[spots].copy()
        tfa, pwa, d2c_orig = tfa.loc[spots], pwa.loc[spots], d2c_orig.loc[spots]

        # unique remaining sets this sample
        set_to_id = {}
        pair_sid = []
        for rt, reg, drug in pairs:
            rem = rem_lookup.get((rt, reg, drug, sample), set())
            genes = tuple(sorted(g for g in rem if g in adata.var_names))
            if not genes:
                pair_sid.append(None)
                continue
            if genes not in set_to_id:
                set_to_id[genes] = f"remset_{len(set_to_id)}"
            pair_sid.append(set_to_id[genes])

        excl_scores = pd.DataFrame(index=adata.obs_names)
        items = list(set_to_id.items())
        for start in range(0, len(items), batch_size):
            batch = items[start : start + batch_size]
            targets = {sid: list(genes) for genes, sid in batch}
            scored = score_remaining_targets(adata, targets)
            excl_scores = excl_scores.join(scored, how="left")

        d_rank = {d: rankdata(d2c_orig[d].to_numpy()) for d in d2c_orig.columns}
        e_rank = {
            c: rankdata(excl_scores[c].to_numpy()) for c in excl_scores.columns
        }

        # group by regulator
        by_reg = defaultdict(list)
        for j, (rt, reg, drug) in enumerate(pairs):
            by_reg[(rt, reg)].append(j)

        for (rt, reg), idxs in by_reg.items():
            if rt == "TF":
                if reg not in tfa.columns:
                    continue
                act = tfa[reg].to_numpy()
            else:
                if reg not in pwa.columns:
                    continue
                act = pwa[reg].to_numpy()
            ar = rankdata(act)
            if ar.std() == 0:
                continue
            az = (ar - ar.mean()) / ar.std()

            use_o, use_e = [], []
            for j in idxs:
                rt, reg, drug = pairs[j]
                if drug in d_rank:
                    use_o.append(j)
                if pair_sid[j] is not None and pair_sid[j] in e_rank:
                    use_e.append(j)
            if use_o:
                mat = np.column_stack([d_rank[pairs[j][2]] for j in use_o])
                for j, rho in zip(use_o, (az[:, None] * _zscore_columns(mat)).mean(0)):
                    if np.isfinite(rho):
                        orig_mat[j, s_i] = float(rho)
            if use_e:
                mat = np.column_stack([e_rank[pair_sid[j]] for j in use_e])
                for j, rho in zip(use_e, (az[:, None] * _zscore_columns(mat)).mean(0)):
                    if np.isfinite(rho):
                        excl_mat[j, s_i] = float(rho)

    rows = []
    for j, (rt, reg, drug) in enumerate(pairs):
        o, e = orig_mat[j], excl_mat[j]
        mask = np.isfinite(o) & np.isfinite(e)
        if mask.sum() < MIN_SAMPLES:
            continue
        o, e = o[mask], e[mask]
        stab = (
            float(np.corrcoef(o, e)[0, 1])
            if mask.sum() >= 2 and np.std(o) > 0 and np.std(e) > 0
            else np.nan
        )
        rows.append(
            {
                "regulator_type": rt,
                "regulator": reg,
                "drug": drug,
                "n_samples": int(mask.sum()),
                "median_corr_original": float(np.median(o)),
                "median_corr_overlap_excluded": float(np.median(e)),
                "pct_same_sign": 100.0 * float(np.mean(np.sign(o) == np.sign(e))),
                "corr_orig_vs_excluded": stab,
                "n_abs_ge_0.5_original": int((np.abs(o) >= RHO_THRESHOLD).sum()),
                "n_abs_ge_0.5_excluded": int((np.abs(e) >= RHO_THRESHOLD).sum()),
                "median_abs_diff": float(np.median(np.abs(o - e))),
            }
        )
    return pd.DataFrame(rows)


# -----------------------------------------------------------------------------
# Main
# -----------------------------------------------------------------------------
def main(skip_global_sensitivity: bool = False) -> None:
    ensure_dirs()
    sample_list = get_sample_list()
    print(f"Samples: {len(sample_list)}", flush=True)

    print("\n[1] Loading sample-specific gene sets...", flush=True)
    tf_by_sample, pw_by_sample, drug_by_sample = load_all_sample_gene_sets(
        sample_list
    )
    qc = qc_report_gene_sets(tf_by_sample, pw_by_sample, drug_by_sample)
    print(qc, flush=True)
    (OUT_DF / "gene_qc_before_overlap.txt").write_text(qc)

    print("\n[2] Finding retained pairs (|rho|>=0.5 in >=5 samples)...", flush=True)
    retained = find_retained_pairs(sample_list)
    retained.to_csv(OUT_DF / "retained_pairs.csv", index=False)
    print(
        f"  retained TF–drug: {(retained.regulator_type=='TF').sum()}; "
        f"pathway–drug: {(retained.regulator_type=='pathway').sum()}",
        flush=True,
    )

    print("\n[3] Computing sample-specific overlap for retained pairs...", flush=True)
    pairs = list(
        zip(retained["regulator_type"], retained["regulator"], retained["drug"])
    )
    # Also include case-study pairs even if not retained by threshold
    case_drugs = get_fig4_drugs(sample_list)
    print(f"  Fig.4 / case drugs (n={len(case_drugs)}): {case_drugs}", flush=True)
    for tf in CASE_TFS:
        for drug in case_drugs:
            pairs.append(("TF", tf, drug))
    for pw in CASE_PATHWAYS:
        for drug in case_drugs:
            pairs.append(("pathway", pw, drug))
    pairs = list(dict.fromkeys(pairs))

    overlap_ps = compute_pair_sample_overlap(
        sample_list, tf_by_sample, pw_by_sample, drug_by_sample, pairs=pairs
    )
    overlap_ps.to_csv(OUT_DF / "pairwise_overlap_by_sample.csv", index=False)

    retained_pair_ov, retained_txt = summarize_overlap_for_retained(
        overlap_ps, retained
    )
    retained_pair_ov.to_csv(OUT_DF / "retained_pair_overlap_summary.csv", index=False)
    print(retained_txt, flush=True)

    # Case-study table (median across samples)
    case_ov = (
        overlap_ps[
            overlap_ps["regulator"].isin(CASE_TFS + CASE_PATHWAYS)
            & overlap_ps["drug"].isin(case_drugs)
        ]
        .groupby(["regulator_type", "regulator", "drug"], as_index=False)
        .agg(
            n_samples=("sample", "size"),
            median_n_shared=("n_shared", "median"),
            median_jaccard=("jaccard", "median"),
            median_pct_drug_in_regulator=("pct_drug_in_regulator", "median"),
            median_pct_regulator_in_drug=("pct_regulator_in_drug", "median"),
            shared_genes_union=(
                "shared_genes",
                lambda s: ",".join(
                    sorted({g for x in s.dropna() if x for g in x.split(",")})
                ),
            ),
            n_samples_with_overlap=("n_shared", lambda s: int((s > 0).sum())),
            n_samples_fully_nested=("fully_nested_drug", "sum"),
        )
    )
    case_ov.to_csv(OUT_DF / "case_study_overlap.csv", index=False)
    print("\n=== Case-study overlap (sample-specific) ===", flush=True)
    print(case_ov.to_string(index=False), flush=True)

    print("\n[4] Case-study sensitivity (d2c.score with remaining genes)...", flush=True)
    case_ov_ps, case_sens = run_case_study(
        sample_list, tf_by_sample, pw_by_sample, drug_by_sample, case_drugs
    )
    case_ov_ps.to_csv(OUT_DF / "case_study_overlap_by_sample.csv", index=False)
    case_sens.to_csv(OUT_DF / "case_study_sensitivity_per_sample.csv", index=False)
    print(
        case_sens.groupby(["regulator", "drug"])
        .agg(
            n=("sample", "size"),
            median_orig=("corr_original", "median"),
            median_excl=("corr_overlap_excluded", "median"),
            pct_same_sign=("same_sign", lambda s: 100 * np.nanmean(s)),
            n_excl=("corr_overlap_excluded", lambda s: int(s.notna().sum())),
            n_abs05_orig=("abs_orig_ge_0.5", "sum"),
            n_abs05_excl=("abs_excl_ge_0.5", "sum"),
        )
        .to_string(),
        flush=True,
    )

    global_sens = pd.DataFrame()
    if not skip_global_sensitivity:
        print("\n[5] Retained-pair sensitivity...", flush=True)
        global_sens = run_retained_sensitivity(
            sample_list, overlap_ps, retained
        )
        global_sens.to_csv(OUT_DF / "global_sensitivity_summary.csv", index=False)
        if len(global_sens):
            print(
                f"  n pairs={len(global_sens)}; "
                f"median pct_same_sign={global_sens['pct_same_sign'].median():.1f}%; "
                f"median corr(orig,excl)={global_sens['corr_orig_vs_excluded'].median():.3f}",
                flush=True,
            )

    summary = "\n\n".join(
        [
            qc,
            retained_txt,
            "=== Case-study overlap ===\n" + case_ov.to_string(index=False),
        ]
    )
    (OUT_DF / "summary.txt").write_text(summary)
    print("\nDone. Outputs in", OUT_DF, flush=True)


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument(
        "--skip-global",
        action="store_true",
        help="Skip retained-pair sensitivity (overlap + case study only)",
    )
    args = p.parse_args()
    main(skip_global_sensitivity=args.skip_global)
