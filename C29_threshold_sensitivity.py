#!/usr/bin/env python
"""
C29 — Threshold sensitivity for Item 9 (no STAN rerun, no main-figure changes).

Uses saved association statistics. Counts eligible associations *before*
top-N display limits. Varies magnitude and section-recurrence one at a time.

Outputs (plots_revision/dataframes/threshold_sensitivity/):
  TableA_section_sensitivity.csv
  TableB_highlighted_persistence.csv
  TableC_section_patient_support.csv
  SupplementaryTableSX_threshold_sensitivity.txt  (paste-ready compact)
  TableA_compact.csv, TableB_compact.csv, TableC_compact.csv
  baseline_audit.txt
  findings.txt
"""
from __future__ import annotations

import math
import re
from pathlib import Path

import numpy as np
import pandas as pd

from setup import hallmarks

ROOT = Path(".")
OUT = Path("plots_revision/dataframes/threshold_sensitivity")
OUT.mkdir(parents=True, exist_ok=True)

# Discovery sample → patient (same map as C21)
SAMPLE_PATIENT = {
    "UKF243": "UKF243", "UKF248": "UKF248", "UKF251": "UKF251", "UKF255": "UKF255",
    "UKF259": "UKF259", "UKF260": "UKF260", "UKF266": "UKF266", "UKF269": "UKF269",
    "UKF275": "UKF275", "UKF296": "UKF296", "UKF304": "UKF304", "UKF313": "UKF313",
    "UKF334": "UKF334", "MGH258": "MGH258",
    "ZH881inf": "ZH881", "ZH881T1": "ZH881", "ZH8811Abulk": "ZH881",
    "ZH8811Bbulk": "ZH881", "ZH8812bulk": "ZH881",
    "ZH916bulk": "ZH916", "ZH916inf": "ZH916", "ZH916T1": "ZH916",
    "ZH1007inf": "ZH1007", "ZH1007nec": "ZH1007",
    "ZH1019inf": "ZH1019", "ZH1019T1": "ZH1019",
}

HALLMARK_SHORT = dict(hallmarks)
HALLMARK_LONG = {v: k for k, v in hallmarks.items()}


def sample_to_patient(sample: str) -> str:
    if sample in SAMPLE_PATIENT:
        return SAMPLE_PATIENT[sample]
    if sample.startswith("Ren"):
        return sample
    m = re.match(r"(SNU\d+)", str(sample))
    if m:
        return m.group(1)
    return str(sample)


def five_settings(mag_lo, mag0, mag_hi, rec_lo, rec0, rec_hi):
    return [
        ("Baseline", mag0, rec0),
        ("Lower magnitude", mag_lo, rec0),
        ("Higher magnitude", mag_hi, rec0),
        ("Lower recurrence", mag0, rec_lo),
        ("Higher recurrence", mag0, rec_hi),
    ]


def table_a_rows(analysis, panels, cohort, n_eval_note, settings, sets, mag_name, rec_name):
    base = sets["Baseline"]
    n0 = len(base)
    rows = []
    for name, mag, rec in settings:
        got = sets[name]
        n = len(got)
        shared = len(got & base)
        pct = "N/A" if n0 == 0 else round(100.0 * shared / n0, 1)
        rows.append({
            "analysis": analysis,
            "panels": panels,
            "cohort": cohort,
            "evaluable_sections": n_eval_note,
            "setting": name,
            "magnitude_cutoff": mag,
            "magnitude_statistic": mag_name,
            "min_sections": rec,
            "recurrence_rule": rec_name,
            "retained_N": n,
            "shared_with_baseline_n": shared,
            "baseline_retained_pct": pct,
        })
    return rows


# ---------------------------------------------------------------------------
# Metaprogram-associated features (Fig. 3B–D / S06)
# ---------------------------------------------------------------------------

def load_mp(path, feature_col, remap_pw=False):
    df = pd.read_csv(path, index_col=0)
    if remap_pw:
        df[feature_col] = df[feature_col].map(lambda x: HALLMARK_SHORT.get(x, x))
    keep = ["sample", feature_col, "subtype", "diff", "p_adj", "neg_log_p_adj"]
    return df[keep].copy()


def mp_eligible_pairs(df, feature_col, mag, rec, positive_only=False):
    """Eligible (feature, MP) pairs before top-N.

    Implemented S06 operators, minus the top-N display step:
      - BH P < 0.001 is a ranking gate (pair must be significant in ≥1 section)
      - recurrence is the number of evaluable sections with the magnitude
        criterion in one consistent direction (P is not required on those rows)
      - drugs: Δ > mag, not |Δ|
    """
    out = {}
    for (feat, mp), sub in df.groupby([feature_col, "subtype"], sort=False):
        n_sig = int((sub["neg_log_p_adj"] > 3).sum())
        if n_sig < 1:
            continue
        if positive_only:
            n_sup = int((sub["diff"] > mag).sum())
            direction = "+"
        else:
            n_pos = int((sub["diff"] > mag).sum())
            n_neg = int((sub["diff"] < -mag).sum())
            if n_pos >= n_neg:
                n_sup, direction = n_pos, "+"
            else:
                n_sup, direction = n_neg, "-"
        if n_sup >= rec:
            out[(feat, mp)] = {
                "n_eval": int(len(sub)),
                "n_support": n_sup,
                "n_sig": n_sig,
                "direction": direction,
            }
    return out


def mp_section_patient_support(df, feature_col, feat, mp, mag, positive_only, direction):
    sub = df[(df[feature_col] == feat) & (df["subtype"] == mp)].copy()
    if sub.empty:
        return None
    sub["patient"] = sub["sample"].map(sample_to_patient)
    if direction == "+":
        sec_ok = sub["diff"] > mag
        pat_ok = lambda med: med > mag
    else:
        sec_ok = sub["diff"] < -mag
        pat_ok = lambda med: med < -mag
    n_sec_eval = len(sub)
    n_sec_sup = int(sec_ok.sum())
    pat = sub.groupby("patient")["diff"].median()
    n_pat_eval = int(pat.notna().sum())
    n_pat_sup = int(pat.map(pat_ok).sum()) if n_pat_eval else 0
    return n_sec_sup, n_sec_eval, n_pat_sup, n_pat_eval


# ---------------------------------------------------------------------------
# Bivariate Moran (Fig. 2D–F)
# ---------------------------------------------------------------------------

def load_moran(disc_path, vali_paths):
    disc = pd.read_csv(disc_path, index_col=0)
    vali_parts = [pd.read_csv(p, index_col=0) for p in vali_paths]
    vali = pd.concat(vali_parts, axis=1)
    common = disc.index.intersection(vali.index)
    return disc.loc[common], vali.loc[common]


def moran_eligible(mat, mag, rec):
    """I > mag in >= rec columns. NA does not pass (same as 0 after M03 NA→0)."""
    n_pass = (mat > mag).sum(axis=1, skipna=True)
    return set(n_pass.index[n_pass >= rec])


def moran_scatter_all_pairs(disc, vali):
    """Fig. 2 / S4-style cross-cohort scatter: medians of all common pairs, no I cutoff."""
    d = disc.mask(disc.isna(), 0)
    v = vali.mask(vali.isna(), 0)
    med_d = d.median(axis=1)
    med_v = v.median(axis=1)
    keep = (med_d != 0) & (med_v != 0)
    return int(keep.sum()), int(len(disc))


def moran_section_patient_support(mat, pair, mag):
    pair = resolve_index([pair], mat.index)
    if pair is None:
        return None
    row = mat.loc[pair]
    eval_s = row.dropna()
    n_sec_eval = int(len(eval_s))
    n_sec_sup = int((eval_s > mag).sum())
    tmp = pd.DataFrame({"sample": eval_s.index, "stat": eval_s.values})
    tmp["patient"] = tmp["sample"].map(sample_to_patient)
    pat = tmp.groupby("patient")["stat"].median()
    n_pat_eval = int(len(pat))
    n_pat_sup = int((pat > mag).sum())
    return n_sec_sup, n_sec_eval, n_pat_sup, n_pat_eval


# ---------------------------------------------------------------------------
# Focal-TF correlations (Fig. 4A,D; 5A,D; S5A,D)
# ---------------------------------------------------------------------------

CORR_CATEGORIES = [
    ("tf", "TF"),
    ("pathway", "pathway"),
    ("drug", "drug2cell"),
    ("gene", "target gene"),
    ("ligand", "ligand"),
    ("receptor", "receptor"),
]


def load_corr(cohort_dir: Path, focal: str, category: str) -> pd.DataFrame:
    path = cohort_dir / f"tf_with_{category}" / f"{focal}.csv"
    if not path.exists():
        return pd.DataFrame()
    df = pd.read_csv(path, index_col=0)
    if category == "drug":
        # M04 plots use ChEMBL ID only; keep a matching alias.
        df = df.copy()
        df["_full"] = df.index.astype(str)
        df.index = df["_full"].str.split("|").str[0]
        df = df.drop(columns=["_full"])
        df = df[~df.index.duplicated(keep="first")]
    return df


def corr_eligible(df, mag, rec, use_abs=True):
    if df.empty:
        return set()
    vals = df.abs() if use_abs else df
    n_pass = (vals >= mag).sum(axis=1, skipna=True)
    return set(n_pass.index[n_pass >= rec].astype(str))


def corr_section_patient_support(df, partner, mag, use_abs, direction):
    if partner not in df.index:
        # try CHEMBL full name
        hits = [i for i in df.index.astype(str) if str(partner) in str(i)]
        if not hits:
            return None
        partner = hits[0]
    row = df.loc[partner]
    if isinstance(row, pd.DataFrame):
        row = row.iloc[0]
    eval_s = row.dropna()
    n_sec_eval = int(len(eval_s))
    if use_abs:
        n_sec_sup = int((eval_s.abs() >= mag).sum())
        pat_rule = lambda med: abs(med) >= mag
    elif direction == "+":
        n_sec_sup = int((eval_s >= mag).sum())
        pat_rule = lambda med: med >= mag
    else:
        n_sec_sup = int((eval_s <= -mag).sum())
        pat_rule = lambda med: med <= -mag
    tmp = pd.DataFrame({"sample": eval_s.index, "stat": eval_s.values})
    tmp["patient"] = tmp["sample"].map(sample_to_patient)
    pat = tmp.groupby("patient")["stat"].median()
    n_pat_eval = int(len(pat))
    n_pat_sup = int(sum(pat_rule(x) for x in pat))
    return n_sec_sup, n_sec_eval, n_pat_sup, n_pat_eval


def meets_patient_frac(n_sup, n_eval, fracs=(0.20, 0.40, 0.60)):
    if n_eval <= 0:
        return ["N/A"] * len(fracs)
    out = []
    for f in fracs:
        need = math.ceil(f * n_eval)
        out.append("Yes" if n_sup >= need else "No")
    return out


def yn(flag: bool) -> str:
    return "Yes" if flag else "No"


def resolve_index(candidates, index) -> str | None:
    """Match a pair/feature name against a matrix index, trying aliases."""
    idx = pd.Index(index.astype(str))
    for c in candidates:
        if c is None:
            continue
        if c in idx:
            return c
    # TF–TF Moran is stored as alphabetically ordered TF1_TF2
    for c in list(candidates):
        if c and "_" in c and "HALLMARK" not in c:
            a, b = c.split("_", 1)
            alt = f"{b}_{a}"
            if alt in idx:
                return alt
    return None


# ---------------------------------------------------------------------------
# Highlighted Results examples
# ---------------------------------------------------------------------------

HIGHLIGHTS_MP = [
    # (analysis, association, feature, mp, positive_only, expected_dir)
    ("MP–TF", "HIF1A in MES.Hyp", "HIF1A", "MES.Hyp", False, "+"),
    ("MP–TF", "EPAS1 in MES.Hyp", "EPAS1", "MES.Hyp", False, "+"),
    ("MP–TF", "STAT3 in Mac", "STAT3", "Mac", False, "+"),
    ("MP–TF", "SOX2 in AC", "SOX2", "AC", False, "-"),
    ("MP–TF", "HIF1A in Oligo", "HIF1A", "Oligo", False, "-"),
    ("MP–pathway", "Hypoxia in MES.Hyp", "Hypoxia", "MES.Hyp", False, "+"),
    ("MP–pathway", "mTORC1 Signaling in MES.Hyp", "mTORC1 Signaling", "MES.Hyp", False, "+"),
    ("MP–pathway", "IL6/JAK/STAT3 Signaling in MES", "IL6/JAK/STAT3 Signaling", "MES", False, "+"),
    ("MP–drug2cell", "Bevacizumab in MES.Hyp", "CHEMBL1201583|BEVACIZUMAB", "MES.Hyp", True, "+"),
    ("MP–drug2cell", "Aflibercept in MES.Hyp", "CHEMBL1742982|AFLIBERCEPT", "MES.Hyp", True, "+"),
    ("MP–drug2cell", "Pegcetacoplan in Mac", "CHEMBL4298211|PEGCETACOPLAN", "Mac", True, "+"),
]

HIGHLIGHTS_MORAN = [
    ("TF–TF Moran", "HIF1A–SOX2", "HIF1A_SOX2"),
    ("TF–TF Moran", "EPAS1–SOX2", "EPAS1_SOX2"),
    ("TF–TF Moran", "HIF1A–PAX6", "HIF1A_PAX6"),
    ("TF–TF Moran", "EPAS1–HIF1A", "EPAS1_HIF1A"),
    ("TF–TF Moran", "HIF1A–SMAD3", "HIF1A_SMAD3"),
    ("TF–pathway Moran", "HIF1A–Hypoxia", "HIF1A_HALLMARK_HYPOXIA"),
    ("TF–pathway Moran", "HIF1A–mTORC1", "HIF1A_HALLMARK_MTORC1_SIGNALING"),
    ("TF–pathway Moran", "EPAS1–Hypoxia", "EPAS1_HALLMARK_HYPOXIA"),
]

HIGHLIGHTS_CORR = [
    # focal, category, partner, label, use_abs, direction
    ("HIF1A", "ligand", "VEGFA", "HIF1A–VEGFA (ligand)", True, "+"),
    ("HIF1A", "pathway", "HALLMARK_HYPOXIA", "HIF1A–Hypoxia (pathway)", True, "+"),
    ("HIF1A", "drug", "CHEMBL1742982", "HIF1A–aflibercept", False, "+"),
    ("HIF1A", "drug", "CHEMBL1201583", "HIF1A–bevacizumab", False, "+"),
    ("HIF1A", "tf", "EPAS1", "HIF1A–EPAS1 (TF)", True, "+"),
    # Fig. 5A SOX2 heatmap (ligands, pathways, TFs, drugs)
    ("SOX2", "tf", "PAX6", "SOX2–PAX6 (TF)", True, "+"),
    ("SOX2", "tf", "HIF1A", "SOX2–HIF1A (TF)", True, "-"),
    ("SOX2", "ligand", "VEGFA", "SOX2–VEGFA (ligand)", True, "+"),
    ("SOX2", "pathway", "HALLMARK_MTORC1_SIGNALING", "SOX2–mTORC1 (pathway)", True, "+"),
    ("SOX2", "drug", "CHEMBL1201583", "SOX2–bevacizumab", False, "+"),
    # Fig. S5A STAT3 heatmap
    ("STAT3", "pathway", "HALLMARK_IL6_JAK_STAT3_SIGNALING", "STAT3–IL6/JAK/STAT3", True, "+"),
    ("STAT3", "ligand", "OSM", "STAT3–OSM (ligand)", True, "+"),
    ("STAT3", "ligand", "VEGFA", "STAT3–VEGFA (ligand)", True, "+"),
    ("STAT3", "tf", "HIF1A", "STAT3–HIF1A (TF)", True, "-"),
]

CORR_PANELS = {
    "HIF1A": "Fig. 4A,D",
    "SOX2": "Fig. 5A,D",
    "STAT3": "Fig. S5A,D",
}
CORR_B_PANEL = {
    "HIF1A": "Fig. 4A",
    "SOX2": "Fig. 5A",
    "STAT3": "Fig. S5A",
}

# Compact Table A: discovery only, one 5-row block per (analysis, display name, panels).
COMPACT_A_BLOCKS = [
    ("TF–TF Moran", "TF–TF bivariate Moran’s I", "Fig. 2D–F", "I (I > cutoff)"),
    ("TF–pathway Moran", "TF–pathway bivariate Moran’s I", "Fig. 2D–F", "I (I > cutoff)"),
    ("MP–TF", "MP–TF", "Fig. 3B", "|Δ| with consistent sign; BH P < 0.001 as ranking gate"),
    ("MP–pathway", "MP–pathway", "Fig. 3C", "|Δ| with consistent sign; BH P < 0.001 as ranking gate"),
    ("MP–drug2cell", "MP–drug2cell", "Fig. 3D", "Δ > cutoff (positive only); BH P < 0.001 as ranking gate"),
    ("focal-TF correlation (HIF1A–TF)", "HIF1A–TF correlation", "Fig. 4A,D", "|ρ|"),
    ("focal-TF correlation (HIF1A–pathway)", "HIF1A–pathway correlation", "Fig. 4A,D", "|ρ|"),
    ("focal-TF correlation (HIF1A–drug2cell)", "HIF1A–drug2cell correlation", "Fig. 4A,D", "ρ (positive only)"),
    ("focal-TF correlation (SOX2–TF)", "SOX2–TF correlation", "Fig. 5A,D", "|ρ|"),
    ("focal-TF correlation (SOX2–pathway)", "SOX2–pathway correlation", "Fig. 5A,D", "|ρ|"),
    ("focal-TF correlation (SOX2–drug2cell)", "SOX2–drug2cell correlation", "Fig. 5A,D", "ρ (positive only)"),
    ("focal-TF correlation (STAT3–TF)", "STAT3–TF correlation", "Fig. S5A,D", "|ρ|"),
    ("focal-TF correlation (STAT3–pathway)", "STAT3–pathway correlation", "Fig. S5A,D", "|ρ|"),
    ("focal-TF correlation (STAT3–drug2cell)", "STAT3–drug2cell correlation", "Fig. S5A,D", "ρ (positive only)"),
]

# Compact B/C: discovery only, Results-highlighted plus Fig. 5 / S5A heatmap examples.
COMPACT_B_ROWS = [
    ("HIF1A–SOX2 (I > 0.4)", "Fig. 2D–F / discovery"),
    ("HIF1A–Hypoxia (I > 0.4)", "Fig. 2D–F / discovery"),
    ("HIF1A in MES.Hyp (+)", "Fig. 3B / discovery"),
    ("Hypoxia in MES.Hyp (+)", "Fig. 3C / discovery"),
    ("Bevacizumab in MES.Hyp (+)", "Fig. 3D / discovery"),
    ("STAT3 in Mac (+)", "Fig. 3B / discovery"),
    ("HIF1A–VEGFA (ligand) (+)", "Fig. 4A / discovery"),
    ("SOX2–PAX6 (TF) (+)", "Fig. 5A / discovery"),
    ("SOX2–HIF1A (TF) (-)", "Fig. 5A / discovery"),
    ("SOX2–VEGFA (ligand) (+)", "Fig. 5A / discovery"),
    ("SOX2–mTORC1 (pathway) (+)", "Fig. 5A / discovery"),
    ("SOX2–bevacizumab (+)", "Fig. 5A / discovery"),
    ("STAT3–IL6/JAK/STAT3 (+)", "Fig. S5A / discovery"),
    ("STAT3–OSM (ligand) (+)", "Fig. S5A / discovery"),
    ("STAT3–VEGFA (ligand) (+)", "Fig. S5A / discovery"),
    ("STAT3–HIF1A (TF) (-)", "Fig. S5A / discovery"),
]

# Table C association_and_cohort uses "/ discovery" not the panel prefix.
COMPACT_C_LABELS = [
    "HIF1A–SOX2 / discovery",
    "HIF1A–Hypoxia / discovery",
    "HIF1A in MES.Hyp / discovery",
    "Hypoxia in MES.Hyp / discovery",
    "Bevacizumab in MES.Hyp / discovery",
    "STAT3 in Mac / discovery",
    "HIF1A–VEGFA (ligand) / discovery",
    "SOX2–PAX6 (TF) / discovery",
    "SOX2–HIF1A (TF) / discovery",
    "SOX2–VEGFA (ligand) / discovery",
    "SOX2–mTORC1 (pathway) / discovery",
    "SOX2–bevacizumab / discovery",
    "STAT3–IL6/JAK/STAT3 / discovery",
    "STAT3–OSM (ligand) / discovery",
    "STAT3–VEGFA (ligand) / discovery",
    "STAT3–HIF1A (TF) / discovery",
]


def _fmt_pct(x) -> str:
    if x in ("N/A", None) or (isinstance(x, float) and pd.isna(x)):
        return "N/A"
    x = float(x)
    if x == int(x):
        return str(int(x))
    return f"{x:.1f}"


def write_compact_tables(adf: pd.DataFrame, bdf: pd.DataFrame, cdf: pd.DataFrame) -> None:
    """Word-template compact tables (discovery only)."""
    compact_a_rows = []
    txt = []
    txt.append("Supplementary Table S[X]. Threshold sensitivity of magnitude and recurrence filters.")
    txt.append("")
    txt.append("A. Section-level sensitivity")
    txt.append("Counts are eligible associations before top-N display limits. One criterion was varied at a time. Baseline retained (%) = 100 × n / N0.")
    txt.append("")

    for analysis, display, panels, mag_stat in COMPACT_A_BLOCKS:
        sub = adf[(adf["analysis"] == analysis) & (adf["cohort"].str.contains("discovery", na=False))]
        if sub.empty:
            continue
        cohort = sub["cohort"].iloc[0]
        n_eval = sub["evaluable_sections"].iloc[0]
        if "26" in str(cohort) or "26" in str(n_eval):
            eval_txt = "26"
            cohort_txt = "discovery (Ravi, 26 sections)" if "Moran" in analysis or analysis.startswith("MP") else "discovery (26 sections)"
        else:
            eval_txt = str(n_eval)
            cohort_txt = str(cohort)
        if analysis.startswith("MP"):
            eval_txt = "pair-specific (MP absent ≠ 0)"
            cohort_txt = "discovery (Ravi, 26 sections)"
        txt.append(f"Analysis/category: {display}    Panels: {panels}    Cohort: {cohort_txt}    Evaluable sections: {eval_txt}")
        txt.append(f"Magnitude statistic: {mag_stat}")
        txt.append("")
        txt.append("Setting\tMagnitude cutoff\tMinimum sections\tRetained N\tShared with baseline n\tBaseline retained %")
        for _, r in sub.iterrows():
            pct = _fmt_pct(r["baseline_retained_pct"])
            mag = r["magnitude_cutoff"]
            mag_s = str(int(mag)) if float(mag) == int(float(mag)) else str(mag)
            txt.append(
                f"{r['setting']}\t{mag_s}\t{int(r['min_sections'])}\t"
                f"{int(r['retained_N'])}\t{int(r['shared_with_baseline_n'])}\t{pct}"
            )
            compact_a_rows.append({
                "Analysis/category": display,
                "Panels": panels,
                "Cohort": cohort_txt,
                "Evaluable sections": eval_txt,
                "Magnitude statistic": mag_stat,
                "Setting": r["setting"],
                "Magnitude cutoff": r["magnitude_cutoff"],
                "Minimum sections": int(r["min_sections"]),
                "Retained N": int(r["retained_N"]),
                "Shared with baseline n": int(r["shared_with_baseline_n"]),
                "Baseline retained %": pct,
            })
        txt.append("")

    txt.append("For MP analyses, Δ is the within-section activity/score difference. Drugs use Δ > cutoff, not |Δ|. BH-adjusted P < 0.001 was held fixed as a ranking gate.")
    txt.append("Focal-TF drug2cell correlations use ρ ≥ cutoff (positive only), matching M04 use_abs=F. SOX2 and STAT3 blocks correspond to Fig. 5A and Fig. S5A.")
    txt.append("")

    txt.append("B. Persistence of highlighted associations")
    txt.append("Retention is eligibility before top-N display limits. Yes/No is reported separately for lower and higher settings.")
    txt.append("")
    txt.append("Panel and cohort\tAssociation and direction\tBaseline retained\tLower / higher magnitude\tLower / higher recurrence\tRetained settings out of 5")

    compact_b_rows = []
    by_assoc = {}
    for _, r in bdf.iterrows():
        if "validation" in str(r["panel_and_cohort"]).lower():
            continue
        by_assoc[r["association_and_direction"]] = r
    for assoc, panel in COMPACT_B_ROWS:
        r = by_assoc.get(assoc)
        if r is None:
            continue
        txt.append(
            f"{panel}\t{assoc}\t{r['baseline_retained']}\t"
            f"{r['lower_higher_magnitude']}\t{r['lower_higher_recurrence']}\t"
            f"{r['retained_settings_out_of_5']}"
        )
        compact_b_rows.append({
            "Panel and cohort": panel,
            "Association and direction": assoc,
            "Baseline retained": r["baseline_retained"],
            "Lower / higher magnitude": r["lower_higher_magnitude"],
            "Lower / higher recurrence": r["lower_higher_recurrence"],
            "Retained settings out of 5": r["retained_settings_out_of_5"],
        })
    txt.append("")

    txt.append(
        "Exceptions or threshold-sensitive examples: STAT3 in Mac is displayed in Fig. 3B "
        "by the per-MP top-N rule but is not eligible at |Δ| > 0.3 in 15 direction-consistent "
        "sections (13/26); it is retained only at the lower magnitude or lower recurrence setting. "
        "HIF1A–SOX2 and HIF1A–Hypoxia Moran pairs meet I > 0.4 in ≥18 discovery sections but are "
        "lost at I > 0.5 and at ≥21 sections. SOX2–bevacizumab meets ρ ≥ 0.5 in ≥5 sections but is "
        "lost at ρ ≥ 0.6 and at ≥7 sections (5/26 sections; 1/18 patients). STAT3–OSM and "
        "STAT3–VEGFA do not meet |ρ| ≥ 0.5 in ≥5 discovery sections (2/25 and 2/26). "
        "STAT3–drug2cell has N0 = 0 at the positive-only drug filter (ρ ≥ 0.5 in ≥5 sections); "
        "the Fig. S5A drug columns are therefore not eligibility-stable under that operator. "
        "HIF1A in MES.Hyp, Hypoxia in MES.Hyp, bevacizumab in MES.Hyp, HIF1A–VEGFA, SOX2–PAX6, "
        "SOX2–HIF1A, SOX2–VEGFA, SOX2–mTORC1, STAT3–IL6/JAK/STAT3, and STAT3–HIF1A were retained "
        "in all five discovery settings."
    )
    txt.append("")

    txt.append("C. Section and patient support for highlighted associations")
    txt.append("Baseline magnitude and stated direction. Patient support is the median of evaluable section-specific statistics, not a patient-level P value. Required supporting counts are ceil(0.20N), ceil(0.40N), and ceil(0.60N).")
    txt.append("")
    txt.append("Association and cohort\tSections supporting / evaluable\tPatients supporting / evaluable\tPatient support %\tMeets patient recurrence 20% / 40% / 60%")

    compact_c_rows = []
    cdf_by = {r["association_and_cohort"]: r for _, r in cdf.iterrows()}
    for label in COMPACT_C_LABELS:
        r = cdf_by.get(label)
        if r is None:
            continue
        pct = r["patient_support_pct"]
        pct_s = _fmt_pct(pct) if pct not in ("N/A", None) else "N/A"
        txt.append(
            f"{label}\t{r['sections_supporting_evaluable']}\t"
            f"{r['patients_supporting_evaluable']}\t{pct_s}\t{r['meets_20_40_60']}"
        )
        compact_c_rows.append({
            "Association and cohort": label,
            "Sections supporting / evaluable": r["sections_supporting_evaluable"],
            "Patients supporting / evaluable": r["patients_supporting_evaluable"],
            "Patient support %": pct_s,
            "Meets patient recurrence 20% / 40% / 60%": r["meets_20_40_60"],
        })
    txt.append("")
    txt.append("Patient support (%) = 100 × supporting / evaluable patients. These checks describe patient recurrence and do not replace the separate patient-level signed-rank analysis.")

    pd.DataFrame(compact_a_rows).to_csv(OUT / "TableA_compact.csv", index=False)
    pd.DataFrame(compact_b_rows).to_csv(OUT / "TableB_compact.csv", index=False)
    pd.DataFrame(compact_c_rows).to_csv(OUT / "TableC_compact.csv", index=False)
    (OUT / "SupplementaryTableSX_threshold_sensitivity.txt").write_text("\n".join(txt) + "\n")


def main():
    audit = []
    findings = []
    table_a = []
    table_b = []
    table_c = []

    # ----- 1. Baseline audit -----
    audit.append("BASELINE AUDIT (implemented operators vs planned table)")
    audit.append("")
    audit.append("Fig. 2D–F Moran: M03 filter_dataframe_by_threshold uses I > 0.4 (strict) in >= 18 columns.")
    audit.append("  NA is replaced with 0 before filtering in M03, so missing values do not count as passing.")
    audit.append("  Heatmap universe = pairs present in both discovery and validation. Scatter uses all common pairs.")
    audit.append("  Validation heatmaps display the discovery-selected pair list; they do not re-apply >=18 on 19 validation sections.")
    audit.append("Fig. 3B–D MP: S06 uses |Δ| > 0.3, recurrence >= 15, neg_log_p_adj > 3 (BH P < 0.001), then top 5 / bottom 5.")
    audit.append("  Drugs: nbottom=0 so only positive displayed; S06 still applies abs(Δ) > 0.3 after top-N.")
    audit.append("  Sensitivity follows the spec: drugs use Δ > cutoff (not |Δ|); counts are before top-N.")
    audit.append("Fig. 4/5/S5 correlations: aux_correlation.R filter_rows uses |ρ| >= 0.5 in >= 5 sections, then top 15 (pathways top 6).")
    audit.append("  Drugs: use_abs=F so ρ >= 0.5 (positive only). Validation heatmaps reuse ncount=5, not a scaled 20% rule.")
    audit.append("Portal '20%': not implemented in S06/M03/M04. Discovery correlation cutoff is >=5/26 ≈ 19%, which is not ceil(0.20×26)=6.")
    audit.append("Drug table 'patients out of 26': Fig. 3D / Table 3 denominators are tissue sections (n=26), not unique patients (n=18).")
    audit.append("No STAN rerun. Main figures unchanged.")
    audit.append("")

    # ======================================================================
    # MP
    # ======================================================================
    df_tf = load_mp("dataframes/across_metaprogram/tf_score.csv", "TF")
    df_pw = load_mp("dataframes/across_metaprogram/pw_score.csv", "PW", remap_pw=True)
    df_dc = load_mp("dataframes/across_metaprogram/d2c_score.csv", "DC")
    n_disc_sec = df_tf["sample"].nunique()
    audit.append(f"Discovery sections in MP tables: {n_disc_sec}")

    mp_jobs = [
        ("MP–TF", "Fig. 3B", df_tf, "TF", False),
        ("MP–pathway", "Fig. 3C", df_pw, "PW", False),
        ("MP–drug2cell", "Fig. 3D", df_dc, "DC", True),
    ]
    mp_settings = five_settings(0.2, 0.3, 0.4, 10, 15, 20)
    mp_sets = {}
    for analysis, panels, df, col, pos_only in mp_jobs:
        sets = {}
        details = {}
        for name, mag, rec in mp_settings:
            det = mp_eligible_pairs(df, col, mag, rec, positive_only=pos_only)
            sets[name] = set(det)
            details[name] = det
        mp_sets[analysis] = (sets, details, df, col, pos_only)
        table_a.extend(table_a_rows(
            analysis, panels, "discovery (Ravi, 26 sections)",
            "pair-specific; MP absent in a section is not a zero effect",
            mp_settings, sets,
            "within-section Δ (drugs: Δ > cutoff; TF/pathway: |Δ| with consistent sign)",
            "n sections with magnitude/direction; pair must have ≥1 section with BH P<0.001",
        ))
        fig3 = pd.read_csv(
            {"TF": "dataframes/mp_specific_tfs.csv",
             "PW": "dataframes/mp_specific_pws.csv",
             "DC": "dataframes/mp_specific_dcs.csv"}[col],
            index_col=0,
        )
        if col == "PW":
            fig3["PW"] = fig3["PW"].map(lambda x: HALLMARK_SHORT.get(x, x))
        displayed = set(zip(fig3[col], fig3["subtype"]))
        missing = displayed - sets["Baseline"]
        audit.append(
            f"{analysis}: displayed Fig. 3 pairs={len(displayed)}; "
            f"eligible before top-N at baseline={len(sets['Baseline'])}; "
            f"displayed missing from eligible={len(missing)}"
        )
        if missing:
            audit.append(f"  missing examples: {list(missing)[:8]}")
        lo_mag, hi_mag = sets["Lower magnitude"], sets["Higher magnitude"]
        lo_rec, hi_rec = sets["Lower recurrence"], sets["Higher recurrence"]
        base = sets["Baseline"]
        if not base <= lo_mag:
            audit.append(f"  WARNING: lower magnitude did not contain baseline ({len(base - lo_mag)} extra baseline pairs)")
        if not hi_mag <= base:
            audit.append(f"  WARNING: higher magnitude not a subset of baseline")
        if not base <= lo_rec:
            audit.append(f"  WARNING: lower recurrence did not contain baseline")
        if not hi_rec <= base:
            audit.append(f"  WARNING: higher recurrence not a subset of baseline")

    for analysis, label, feat, mp, pos_only, direction in HIGHLIGHTS_MP:
        sets, details, df, col, _ = mp_sets[analysis]
        mag0, rec0 = 0.3, 15
        base_info = details["Baseline"].get((feat, mp))
        if base_info is not None:
            direction = base_info["direction"]
        flags = []
        for name, mag, rec in mp_settings:
            flags.append((name, (feat, mp) in sets[name]))
        n_yes = sum(v for _, v in flags)
        table_b.append({
            "panel_and_cohort": "Fig. 3 / discovery",
            "analysis": analysis,
            "association_and_direction": f"{label} ({direction})",
            "baseline_retained": yn(flags[0][1]),
            "lower_higher_magnitude": f"{yn(flags[1][1])} / {yn(flags[2][1])}",
            "lower_higher_recurrence": f"{yn(flags[3][1])} / {yn(flags[4][1])}",
            "retained_settings_out_of_5": f"{n_yes} / 5",
        })
        sp = mp_section_patient_support(df, col, feat, mp, mag0, pos_only, direction)
        if sp is None:
            table_c.append({
                "association_and_cohort": f"{label} / discovery",
                "sections_supporting_evaluable": "N/A",
                "patients_supporting_evaluable": "N/A",
                "patient_support_pct": "N/A",
                "meets_20_40_60": "N/A / N/A / N/A",
                "note": "pair not present in section table",
            })
        else:
            ns, ne, nps, npe = sp
            pct = "N/A" if npe == 0 else round(100.0 * nps / npe, 1)
            m20, m40, m60 = meets_patient_frac(nps, npe)
            table_c.append({
                "association_and_cohort": f"{label} / discovery",
                "sections_supporting_evaluable": f"{ns} / {ne}",
                "patients_supporting_evaluable": f"{nps} / {npe}",
                "patient_support_pct": pct,
                "meets_20_40_60": f"{m20} / {m40} / {m60}",
                "note": "patient support = median section Δ meets baseline magnitude/direction; not a patient P value",
            })

    # ======================================================================
    # Moran
    # ======================================================================
    tf_tf_d, tf_tf_v = load_moran(
        "dataframes/morani_ravi/bivariate_tfa_tfa_per_sample.csv",
        ["dataframes/morani_ren/bivariate_tfa_tfa_per_sample.csv",
         "dataframes/morani_sonpatki/bivariate_tfa_tfa_per_sample.csv"],
    )
    tf_pw_d, tf_pw_v = load_moran(
        "dataframes/morani_ravi/bivariate_tfa_pwa_per_sample.csv",
        ["dataframes/morani_ren/bivariate_tfa_pwa_per_sample.csv",
         "dataframes/morani_sonpatki/bivariate_tfa_pwa_per_sample.csv"],
    )
    n_scatter, n_common = moran_scatter_all_pairs(tf_tf_d, tf_tf_v)
    n_scatter_pw, n_common_pw = moran_scatter_all_pairs(tf_pw_d, tf_pw_v)
    audit.append(
        f"Fig. 2 / S4 TF–TF scatter: {n_scatter} common pairs with nonzero medians "
        f"(universe {n_common}); heatmap uses I>0.4 in >=18, not this full set."
    )
    audit.append(
        f"Fig. 2 / S4 TF–pathway scatter: {n_scatter_pw} nonzero-median pairs "
        f"(universe {n_common_pw})."
    )
    findings.append(
        "Fig. S4-style cross-cohort Moran scatters use all common pairs with nonzero "
        "median I (no I or recurrence cutoff). Threshold sensitivity is not applied "
        "to those scatters. Heatmaps (Fig. 2D–F) are threshold-selected and are swept below."
    )

    moran_settings = five_settings(0.3, 0.4, 0.5, 15, 18, 21)
    moran_jobs = [
        ("TF–TF Moran", "Fig. 2D–F", tf_tf_d, tf_tf_v),
        ("TF–pathway Moran", "Fig. 2D–F", tf_pw_d, tf_pw_v),
    ]
    moran_sets = {}
    for analysis, panels, disc, vali in moran_jobs:
        # Selection (Table A) is discovery-only: M03 filters the Ravi matrix, then
        # shows the same pair list on validation. Validation Table B/C are transfer checks.
        sets_d = {name: moran_eligible(disc, mag, rec) for name, mag, rec in moran_settings}
        # Validation is not independently selected at >=18/19. Table B uses the same
        # I operator with recurrence scaled 15/18/21 → 11/14/16 (ceil × 19/26).
        vali_settings = five_settings(0.3, 0.4, 0.5, 11, 14, 16)
        sets_v = {name: moran_eligible(vali, mag, rec) for name, mag, rec in vali_settings}
        moran_sets[(analysis, "discovery")] = (sets_d, disc)
        moran_sets[(analysis, "validation")] = (sets_v, vali)
        moran_sets[(analysis, "validation_settings")] = vali_settings
        table_a.extend(table_a_rows(
            analysis, panels, "discovery (Ravi, 26 sections)",
            "26 discovery sections; NA does not count as I > cutoff; universe = pairs also present in validation",
            moran_settings, sets_d,
            "bivariate Moran I (I > cutoff)",
            "n sections with I > cutoff",
        ))

    for analysis, label, pair in HIGHLIGHTS_MORAN:
        for cohort_key, cohort_label in [
            ("discovery", "Fig. 2 / discovery"),
            ("validation", "Fig. 2 / validation"),
        ]:
            sets, mat = moran_sets[(analysis, cohort_key)]
            settings_use = (
                moran_sets[(analysis, "validation_settings")]
                if cohort_key == "validation" else moran_settings
            )
            resolved = resolve_index([pair], mat.index)
            flags = [
                (name, (resolved in sets[name]) if resolved is not None else False)
                for name, _, _ in settings_use
            ]
            n_yes = sum(v for _, v in flags)
            table_b.append({
                "panel_and_cohort": cohort_label,
                "analysis": analysis,
                "association_and_direction": f"{label} (I > 0.4)",
                "baseline_retained": yn(flags[0][1]),
                "lower_higher_magnitude": f"{yn(flags[1][1])} / {yn(flags[2][1])}",
                "lower_higher_recurrence": f"{yn(flags[3][1])} / {yn(flags[4][1])}",
                "retained_settings_out_of_5": f"{n_yes} / 5",
                "note": (
                    "validation recurrence scaled 11/14/16; discovery heatmaps select pairs"
                    if cohort_key == "validation" else ""
                ),
            })
            sp = moran_section_patient_support(mat, pair, 0.4)
            if sp is None:
                table_c.append({
                    "association_and_cohort": f"{label} / {cohort_key}",
                    "sections_supporting_evaluable": "N/A",
                    "patients_supporting_evaluable": "N/A",
                    "patient_support_pct": "N/A",
                    "meets_20_40_60": "N/A / N/A / N/A",
                    "note": "pair absent in this cohort matrix",
                })
            else:
                ns, ne, nps, npe = sp
                pct = "N/A" if npe == 0 else round(100.0 * nps / npe, 1)
                m20, m40, m60 = meets_patient_frac(nps, npe)
                table_c.append({
                    "association_and_cohort": f"{label} / {cohort_key}",
                    "sections_supporting_evaluable": f"{ns} / {ne}",
                    "patients_supporting_evaluable": f"{nps} / {npe}",
                    "patient_support_pct": pct,
                    "meets_20_40_60": f"{m20} / {m40} / {m60}",
                    "note": "patient support = median section I > 0.4; not a patient P value",
                })

    # ======================================================================
    # Correlations
    # ======================================================================
    corr_settings = five_settings(0.4, 0.5, 0.6, 3, 5, 7)
    corr_dirs = {
        "discovery": Path("dataframes/correlation_ravi"),
        "validation": Path("dataframes/correlation_ren"),
    }
    focals = ["HIF1A", "SOX2", "STAT3"]
    corr_cache = {}
    for cohort, cdir in corr_dirs.items():
        n_sec = None
        for focal in focals:
            for cat, cat_label in CORR_CATEGORIES:
                df = load_corr(cdir, focal, cat)
                if df.empty:
                    continue
                if n_sec is None:
                    n_sec = df.shape[1]
                use_abs = cat != "drug"
                sets = {
                    name: corr_eligible(df, mag, rec, use_abs=use_abs)
                    for name, mag, rec in corr_settings
                }
                corr_cache[(cohort, focal, cat)] = (sets, df, use_abs)
                mag_stat = "|ρ|" if use_abs else "ρ (positive only)"
                table_a.extend(table_a_rows(
                    f"focal-TF correlation ({focal}–{cat_label})",
                    CORR_PANELS[focal],
                    f"{cohort} ({n_sec} sections)",
                    f"{n_sec} sections in saved matrix; NA does not pass |ρ| cutoff",
                    corr_settings, sets, mag_stat,
                    "n sections with |ρ| (or ρ for drugs) meeting cutoff",
                ))

    for focal, cat, partner, label, use_abs, direction in HIGHLIGHTS_CORR:
        for cohort, cohort_label in [
            ("discovery", f"{CORR_B_PANEL[focal]} / discovery"),
            ("validation", f"{CORR_B_PANEL[focal]} / validation"),
        ]:
            key = (cohort, focal, cat)
            if key not in corr_cache:
                continue
            sets, df, ua = corr_cache[key]
            flags = [(name, partner in sets[name]) for name, _, _ in corr_settings]
            n_yes = sum(v for _, v in flags)
            table_b.append({
                "panel_and_cohort": cohort_label,
                "analysis": f"{focal}–{cat}",
                "association_and_direction": f"{label} ({direction})",
                "baseline_retained": yn(flags[0][1]),
                "lower_higher_magnitude": f"{yn(flags[1][1])} / {yn(flags[2][1])}",
                "lower_higher_recurrence": f"{yn(flags[3][1])} / {yn(flags[4][1])}",
                "retained_settings_out_of_5": f"{n_yes} / 5",
            })
            mag0 = 0.5
            sp = corr_section_patient_support(df, partner, mag0, ua, direction)
            if sp is None:
                table_c.append({
                    "association_and_cohort": f"{label} / {cohort}",
                    "sections_supporting_evaluable": "N/A",
                    "patients_supporting_evaluable": "N/A",
                    "patient_support_pct": "N/A",
                    "meets_20_40_60": "N/A / N/A / N/A",
                    "note": "pair absent in this cohort matrix",
                })
            else:
                ns, ne, nps, npe = sp
                pct = "N/A" if npe == 0 else round(100.0 * nps / npe, 1)
                m20, m40, m60 = meets_patient_frac(nps, npe)
                table_c.append({
                    "association_and_cohort": f"{label} / {cohort}",
                    "sections_supporting_evaluable": f"{ns} / {ne}",
                    "patients_supporting_evaluable": f"{nps} / {npe}",
                    "patient_support_pct": pct,
                    "meets_20_40_60": f"{m20} / {m40} / {m60}",
                    "note": "patient support = median section ρ meets baseline |ρ|/ρ cutoff; not a patient P value",
                })

    # ======================================================================
    # Exceptions from Table B (not retained in all 5)
    # ======================================================================
    bdf = pd.DataFrame(table_b)
    sensitive = bdf[bdf["retained_settings_out_of_5"] != "5 / 5"]
    findings.append("")
    findings.append("EXCEPTIONS (highlighted associations not retained in all 5 settings)")
    if sensitive.empty:
        findings.append("None of the highlighted associations dropped at the tested one-at-a-time settings.")
    else:
        for _, r in sensitive.iterrows():
            findings.append(
                f"- {r['panel_and_cohort']}: {r['association_and_direction']} "
                f"baseline={r['baseline_retained']}; mag {r['lower_higher_magnitude']}; "
                f"rec {r['lower_higher_recurrence']} ({r['retained_settings_out_of_5']})"
            )

    # MP count summary
    findings.append("")
    findings.append("TABLE A SNAPSHOT (baseline vs one-at-a-time alternatives; before top-N)")
    adf = pd.DataFrame(table_a)
    for analysis in adf["analysis"].unique():
        sub = adf[(adf["analysis"] == analysis) & (adf["cohort"].str.contains("discovery"))]
        if sub.empty:
            sub = adf[adf["analysis"] == analysis]
        line = "; ".join(
            f"{r.setting} N={r.retained_N} (keep {r.baseline_retained_pct}% of baseline)"
            for r in sub.itertuples()
        )
        findings.append(f"- {analysis}: {line}")

    # write
    adf = pd.DataFrame(table_a)
    bdf = pd.DataFrame(table_b)
    cdf = pd.DataFrame(table_c)
    adf.to_csv(OUT / "TableA_section_sensitivity.csv", index=False)
    bdf.to_csv(OUT / "TableB_highlighted_persistence.csv", index=False)
    cdf.to_csv(OUT / "TableC_section_patient_support.csv", index=False)
    (OUT / "baseline_audit.txt").write_text("\n".join(audit) + "\n")
    (OUT / "findings.txt").write_text("\n".join(findings) + "\n")
    write_compact_tables(adf, bdf, cdf)
    print("\n".join(audit))
    print("\n".join(findings))
    print(f"\nWrote {OUT}/TableA_section_sensitivity.csv ({len(table_a)} rows)")
    print(f"Wrote {OUT}/TableB_highlighted_persistence.csv ({len(table_b)} rows)")
    print(f"Wrote {OUT}/TableC_section_patient_support.csv ({len(table_c)} rows)")
    print("Paste-ready short tables: SupplementaryTableSX_threshold_sensitivity.txt")
    print("Compact CSVs: TableA_compact.csv, TableB_compact.csv, TableC_compact.csv")


if __name__ == "__main__":
    main()
