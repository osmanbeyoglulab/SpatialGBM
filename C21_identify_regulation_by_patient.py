#!/usr/bin/env python
"""
C21 — Patient-level second-stage analysis of Fig. 3 metaprogram-specific associations.

Original Fig. 3B (S06 + M05) tests spots *within each tissue section*.
This script does not re-select features. It takes the associations already shown
in Fig. 3 and asks whether their section-level effect sizes replicate across
independent patients.

Steps
-----
1. Restrict to original Fig. 3 (feature, metaprogram) pairs.
2. For patients with multiple sections, take the median section-level effect
   so each patient contributes one value.
3. Two-sided Wilcoxon signed-rank test of patient-level effects against zero.
4. Benjamini–Hochberg correction within each feature class (TF / pathway / drug).
5. Report n patients, median effect, IQR, directional concordance, adjusted P.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
from statsmodels.stats.multitest import multipletests

from setup import hallmarks

OUT_DF = Path("plots_revision/dataframes")
OUT_DF.mkdir(parents=True, exist_ok=True)

SAMPLE_PATIENT = pd.DataFrame(
    {
        "sample": [
            "UKF243", "UKF248", "UKF251", "UKF255", "UKF259", "UKF260", "UKF266",
            "UKF269", "UKF275", "UKF296", "UKF304", "UKF313", "UKF334", "MGH258",
            "ZH881inf", "ZH881T1", "ZH8811Abulk", "ZH8811Bbulk", "ZH8812bulk",
            "ZH916bulk", "ZH916inf", "ZH916T1",
            "ZH1007inf", "ZH1007nec", "ZH1019inf", "ZH1019T1",
        ],
        "patient": [
            "UKF243", "UKF248", "UKF251", "UKF255", "UKF259", "UKF260", "UKF266",
            "UKF269", "UKF275", "UKF296", "UKF304", "UKF313", "UKF334", "MGH258",
            "ZH881", "ZH881", "ZH881", "ZH881", "ZH881",
            "ZH916", "ZH916", "ZH916",
            "ZH1007", "ZH1007", "ZH1019", "ZH1019",
        ],
    }
)

MIN_PATIENTS_WILCOXON = 3


def load_fig3_pairs(path: str, feature_col: str) -> pd.DataFrame:
    """Unique (feature, metaprogram) pairs displayed in original Fig. 3."""
    df = pd.read_csv(path, index_col=0)
    pairs = df[[feature_col, "subtype"]].drop_duplicates().reset_index(drop=True)
    return pairs


def load_section_effects(path: str, feature_col: str, remap_pw: bool = False) -> pd.DataFrame:
    df = pd.read_csv(path, index_col=0)
    if remap_pw:
        df[feature_col] = df[feature_col].map(lambda x: hallmarks.get(x, x))
    keep = ["sample", feature_col, "subtype", "diff", "p_adj", "neg_log_p_adj"]
    return df[keep].copy()


def section_to_patient(
    section_df: pd.DataFrame,
    pairs: pd.DataFrame,
    feature_col: str,
) -> pd.DataFrame:
    """Median of section-specific effect sizes within each patient."""
    sub = section_df.merge(pairs, on=[feature_col, "subtype"], how="inner")
    sub = sub.merge(SAMPLE_PATIENT, on="sample", how="left")
    if sub["patient"].isna().any():
        missing = sub.loc[sub["patient"].isna(), "sample"].unique()
        raise ValueError(f"Unmapped samples: {missing}")

    pat = (
        sub.groupby(["patient", "subtype", feature_col], as_index=False)
        .agg(
            diff=("diff", "median"),
            n_sections=("sample", "nunique"),
            n_sections_pos=("diff", lambda s: int((s > 0).sum())),
            n_sections_neg=("diff", lambda s: int((s < 0).sum())),
        )
    )
    return pat


def signed_rank_p(values: np.ndarray) -> float:
    x = np.asarray(values, dtype=float)
    x = x[np.isfinite(x)]
    if len(x) < MIN_PATIENTS_WILCOXON:
        return np.nan
    if np.allclose(x, 0):
        return 1.0
    try:
        return float(wilcoxon(x, alternative="two-sided", zero_method="wilcox").pvalue)
    except ValueError:
        return np.nan


def association_summary(pat_df: pd.DataFrame, feature_col: str, feature_class: str) -> pd.DataFrame:
    rows = []
    for (subtype, feat), g in pat_df.groupby(["subtype", feature_col]):
        eff = g["diff"].to_numpy(dtype=float)
        n = int(g["patient"].nunique())
        med = float(np.median(eff))
        q1, q3 = np.percentile(eff, [25, 75])
        n_concord = int(np.sum(np.sign(eff) == np.sign(med))) if med != 0 else int(np.sum(eff == 0))
        rows.append(
            {
                "feature_class": feature_class,
                "subtype": subtype,
                "feature": feat,
                "n_patients": n,
                "median_effect": med,
                "q1": float(q1),
                "q3": float(q3),
                "iqr": float(q3 - q1),
                "n_concordant": n_concord,
                "prop_concordant": n_concord / n if n else np.nan,
                "p_signedrank": signed_rank_p(eff),
            }
        )
    tab = pd.DataFrame(rows)
    if tab.empty:
        return tab
    mask = tab["p_signedrank"].notna()
    tab["p_adj_BH"] = np.nan
    if mask.any():
        tab.loc[mask, "p_adj_BH"] = multipletests(
            tab.loc[mask, "p_signedrank"].to_numpy(), method="fdr_bh"
        )[1]
    tab["neg_log10_p_adj"] = -np.log10(tab["p_adj_BH"].clip(lower=np.nextafter(0, 1)))
    tab["significant_BH_0.05"] = tab["p_adj_BH"] < 0.05
    return tab.sort_values(["subtype", "median_effect"], ascending=[True, False]).reset_index(drop=True)


def attach_patient_plot_stats(pat_df: pd.DataFrame, summary: pd.DataFrame, feature_col: str) -> pd.DataFrame:
    """Patient × pair table used by C21_mp_specific_features.R."""
    stats = summary.rename(columns={"feature": feature_col})[
        [
            "subtype",
            feature_col,
            "n_patients",
            "median_effect",
            "iqr",
            "n_concordant",
            "prop_concordant",
            "p_adj_BH",
            "neg_log10_p_adj",
            "significant_BH_0.05",
        ]
    ]
    out = pat_df.merge(stats, on=["subtype", feature_col], how="left")
    return out


def run_one(feature_class: str, fig3_path: str, section_path: str, feature_col: str, remap_pw: bool = False):
    pairs = load_fig3_pairs(fig3_path, feature_col)
    section = load_section_effects(section_path, feature_col, remap_pw=remap_pw)
    pat = section_to_patient(section, pairs, feature_col)
    summary = association_summary(pat, feature_col, feature_class)
    plot_df = attach_patient_plot_stats(pat, summary, feature_col)

    summary.to_csv(OUT_DF / f"patient_level_{feature_class}_summary.csv", index=False)
    plot_df.to_csv(OUT_DF / f"patient_level_{feature_class}_by_patient.csv", index=False)
    # Fig. 3-style name expected by the R script
    plot_df.to_csv(OUT_DF / f"mp_specific_{feature_class}.csv", index=False)

    n_sig = int(summary["significant_BH_0.05"].fillna(False).sum())
    print(
        f"{feature_class}: {len(pairs)} Fig. 3 pairs, "
        f"{plot_df['patient'].nunique()} patients, "
        f"{n_sig}/{len(summary)} significant after BH (P_adj < 0.05)"
    )
    return summary, plot_df


def main() -> None:
    tf_sum, _ = run_one(
        "tfs",
        "dataframes/mp_specific_tfs.csv",
        "dataframes/across_metaprogram/tf_score.csv",
        "TF",
    )
    pw_sum, _ = run_one(
        "pws",
        "dataframes/mp_specific_pws.csv",
        "dataframes/across_metaprogram/pw_score.csv",
        "PW",
        remap_pw=True,
    )
    dc_sum, _ = run_one(
        "dcs",
        "dataframes/mp_specific_dcs.csv",
        "dataframes/across_metaprogram/d2c_score.csv",
        "DC",
    )

    table = pd.concat([tf_sum, pw_sum, dc_sum], ignore_index=True)
    table.to_csv(OUT_DF / "SupplementaryTable_patient_level_Fig3.csv", index=False)
    print(f"Wrote {OUT_DF / 'SupplementaryTable_patient_level_Fig3.csv'} ({len(table)} rows)")


if __name__ == "__main__":
    main()
