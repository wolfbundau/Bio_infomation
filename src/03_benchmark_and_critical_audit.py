"""
Step 3: Quantitative benchmarking, ClinGen SVI 2025 calibration audit,
oncogene GoF trap analysis, positional/saturation profiling, and
publication-grade 300-DPI figures (6 figures).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
import seaborn as sns
from sklearn.metrics import (
    auc,
    average_precision_score,
    precision_recall_curve,
    roc_auc_score,
    roc_curve,
)

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
OUT_DIR = ROOT / "outputs"
OUT_DIR.mkdir(parents=True, exist_ok=True)

# Clean academic styling
sns.set_theme(style="whitegrid", context="notebook", font_scale=1.05)
plt.rcParams.update({
    "figure.dpi": 150,
    "savefig.dpi": 300,
    "axes.titleweight": "bold",
    "axes.titlesize": 12.5,
    "axes.labelsize": 11,
    "legend.frameon": True,
    "legend.facecolor": "white",
    "legend.edgecolor": "#D0D7DE",
    "font.family": "DejaVu Sans",
})

PALETTE = {
    "AM": "#C0392B",
    "REVEL": "#2980B9",
    "CADD": "#8E44AD",
    "PolyPhen2": "#D35400",
    "SIFT": "#16A085",
    "Benign": "#2E86AB",
    "Ambiguous": "#95A5A6",
    "Pathogenic": "#C0392B",
    "VUS": "#E67E22",
}

ONCOGENE_HOTSPOTS = {
    "KRAS": {12, 13, 61, 117, 146},
    "IDH1": {132},
    "EGFR": {719, 768, 790, 858, 861},
}

AA_ORDER = list("ACDEFGHIKLMNPQRSTVWY")


def safe_lr_plus(tp: int, fp: int, fn: int, tn: int) -> float | None:
    p = tp + fn
    n = fp + tn
    if p == 0 or n == 0 or fp == 0:
        return None
    sens = tp / p
    fpr = fp / n
    return round(sens / fpr, 3) if fpr > 0 else None


def compute_binary_metrics(
    df: pd.DataFrame,
    score_col: str,
    name: str,
    threshold_pos: float,
    threshold_neg: float | None = None,
    higher_is_pathogenic: bool = True,
) -> dict:
    sub = df.dropna(subset=[score_col]).copy()
    y = (sub["clinvar_group"] == "Pathogenic/LP").astype(int).values
    raw_s = sub[score_col].astype(float).values
    s = raw_s if higher_is_pathogenic else (1.0 - raw_s)

    auroc = roc_auc_score(y, s)
    auprc = average_precision_score(y, s)

    if threshold_neg is None:
        pred_pos = (raw_s >= threshold_pos) if higher_is_pathogenic else (raw_s <= threshold_pos)
        pred_neg = ~pred_pos
        covered_mask = np.ones(len(sub), dtype=bool)
    else:
        if higher_is_pathogenic:
            pred_pos = raw_s >= threshold_pos
            pred_neg = raw_s <= threshold_neg
        else:
            pred_pos = raw_s <= threshold_pos
            pred_neg = raw_s >= threshold_neg
        covered_mask = pred_pos | pred_neg

    # Metrics computed on confidently called variants (plus total coverage)
    tp = int(np.sum((y == 1) & pred_pos))
    fp = int(np.sum((y == 0) & pred_pos))
    tn = int(np.sum((y == 0) & pred_neg))
    fn = int(np.sum((y == 1) & pred_neg))

    sens = tp / (tp + fn) if (tp + fn) > 0 else np.nan
    spec = tn / (tn + fp) if (tn + fp) > 0 else np.nan
    ppv = tp / (tp + fp) if (tp + fp) > 0 else np.nan
    npv = tn / (tn + fn) if (tn + fn) > 0 else np.nan
    cov = float(np.mean(covered_mask))
    lr_plus = safe_lr_plus(tp, fp, fn, tn)

    return {
        "Tool": name,
        "n_evaluated": int(len(sub)),
        "n_P_LP": int(np.sum(y == 1)),
        "n_B_LB": int(np.sum(y == 0)),
        "auROC": round(float(auroc), 4),
        "auPRC": round(float(auprc), 4),
        "Threshold_Pos": threshold_pos,
        "Threshold_Neg": threshold_neg if threshold_neg is not None else "same",
        "Coverage_pct": round(cov * 100, 2),
        "TP": tp, "FP": fp, "TN": tn, "FN": fn,
        "Sensitivity_pct": round(sens * 100, 2) if np.isfinite(sens) else None,
        "Specificity_pct": round(spec * 100, 2) if np.isfinite(spec) else None,
        "PPV_pct": round(ppv * 100, 2) if np.isfinite(ppv) else None,
        "NPV_pct": round(np.nan_to_num(npv) * 100, 2) if np.isfinite(npv) else None,
        "LR_plus_on_called": lr_plus,
    }


def make_fig1_proteome(proto: dict) -> None:
    edges = np.array(proto["histogram_100bins"]["bin_edges"])
    counts = np.array(proto["histogram_100bins"]["counts"]) / 1e6  # millions
    centers = (edges[:-1] + edges[1:]) / 2.0
    total_m = proto["total_snvs"] / 1e6

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(11.5, 8.2), gridspec_kw={"height_ratios": [2.2, 1.15]})

    # Color bars by DeepMind default class
    bar_colors = []
    for c in centers:
        if c < 0.34:
            bar_colors.append(PALETTE["Benign"])
        elif c <= 0.564:
            bar_colors.append(PALETTE["Ambiguous"])
        else:
            bar_colors.append(PALETTE["Pathogenic"])

    ax1.bar(centers, counts, width=0.0095, color=bar_colors, edgecolor="none", alpha=0.92)
    ax1.set_xlim(0, 1)
    ax1.set_ylabel("Số biến thể SNV (triệu)")
    ax1.set_title(f"Phân bố 2 đỉnh toàn Proteome người ({total_m:.2f} triệu SNV missense, Zenodo 10813168)")

    # Vertical threshold lines: DeepMind vs ClinGen SVI 2025
    ax1.axvline(0.34, color="#1F4E79", linestyle="--", lw=1.6, label="DeepMind LB (<0.34)")
    ax1.axvline(0.564, color="#7B241C", linestyle="--", lw=1.6, label="DeepMind LP (>0.564)")
    ax1.axvline(0.169, color="#0B5345", linestyle=":", lw=1.8, label="ClinGen BP4 Supp (≤0.169)")
    ax1.axvline(0.792, color="#9A7D0A", linestyle=":", lw=1.8, label="ClinGen PP3 Supp (≥0.792)")
    ax1.axvline(0.990, color="#641E16", linestyle="-.", lw=1.8, label="ClinGen PP3 Strong (≥0.990)")

    dm_f = proto["deepmind_thresholds"]["fractions"]
    cg_f = proto["clingen_svi_2025_thresholds"]["fractions"]
    ax1.set_ylim(0, counts.max() * 1.18)
    ax1.text(
        0.50, counts.max() * 0.72,
        f"DeepMind Ambiguous\n[0.34 – 0.564]\n{dm_f['ambiguous']*100:.1f}% SNVs",
        ha="center", va="center", fontsize=9.5, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#95A5A6", alpha=0.92),
    )
    ax1.text(
        0.50, counts.max() * 0.42,
        f"← ClinGen Indeterminate [0.170 – 0.791]: {cg_f['Indeterminate_0']*100:.1f}% SNVs →",
        ha="center", va="center", fontsize=9.5, color="#7D6608", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#FEF9E7", edgecolor="#D4AC0D", alpha=0.95),
    )
    ax1.legend(loc="upper center", bbox_to_anchor=(0.5, 0.99), ncol=3, fontsize=8.8)

    # Bottom panel: 100% stacked comparison bar
    dm_vals = [dm_f["likely_benign"] * 100, dm_f["ambiguous"] * 100, dm_f["likely_pathogenic"] * 100]
    cg_bp4 = proto["clingen_svi_2025_thresholds"]["bp4_any_fraction"] * 100
    cg_ind = cg_f["Indeterminate_0"] * 100
    cg_pp3 = proto["clingen_svi_2025_thresholds"]["pp3_any_fraction"] * 100

    y_pos = [1, 0]
    labels = ["DeepMind Default\n(0.34 / 0.564)", "ClinGen SVI 2025\n(0.169 / 0.792)"]
    b_vals = [dm_vals[0], cg_bp4]
    a_vals = [dm_vals[1], cg_ind]
    p_vals = [dm_vals[2], cg_pp3]

    ax2.barh(y_pos, b_vals, height=0.52, color=PALETTE["Benign"], label="Benign / BP4 (any)")
    ax2.barh(y_pos, a_vals, left=b_vals, height=0.52, color=PALETTE["Ambiguous"], label="Ambiguous / Indeterminate")
    ax2.barh(y_pos, p_vals, left=[b + a for b, a in zip(b_vals, a_vals)], height=0.52, color=PALETTE["Pathogenic"], label="Pathogenic / PP3 (any)")

    for i, (bv, av, pv) in enumerate(zip(b_vals, a_vals, p_vals)):
        yp = y_pos[i]
        ax2.text(bv / 2, yp, f"{bv:.1f}%", ha="center", va="center", color="white", fontweight="bold", fontsize=10.5)
        ax2.text(bv + av / 2, yp, f"{av:.1f}%", ha="center", va="center", color="white", fontweight="bold", fontsize=10.5)
        ax2.text(bv + av + pv / 2, yp, f"{pv:.1f}%", ha="center", va="center", color="white", fontweight="bold", fontsize=10.5)

    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(labels, fontweight="bold")
    ax2.set_xlim(0, 100)
    ax2.set_xlabel("Tỷ lệ phần trăm trên toàn bộ ~71,7 triệu SNV missense (%)")
    ax2.set_title("Độ phủ phân loại tự tin sụt giảm mạnh khi áp chuẩn lâm sàng ClinGen SVI 2025")
    ax2.legend(loc="lower center", bbox_to_anchor=(0.5, -0.58), ncol=3, fontsize=9.5)

    plt.tight_layout()
    plt.savefig(OUT_DIR / "fig1_proteome_distribution_thresholds.png", bbox_inches="tight")
    plt.close()


def make_fig2_roc_prc(df_bin: pd.DataFrame) -> pd.DataFrame:
    tools_cfg = [
        ("AlphaMissense (Zenodo)", "am_score", True, PALETTE["AM"], "-"),
        ("REVEL", "revel_score", True, PALETTE["REVEL"], "-"),
        ("CADD (PHRED)", "cadd_phred", True, PALETTE["CADD"], "--"),
        ("PolyPhen-2 (HDIV)", "polyphen2_hdiv_score", True, PALETTE["PolyPhen2"], "-."),
        ("SIFT (1 − score)", "sift_score", False, PALETTE["SIFT"], ":"),
    ]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 5.6))

    for label, col, hi_pos, color, ls in tools_cfg:
        sub = df_bin.dropna(subset=[col])
        y = (sub["clinvar_group"] == "Pathogenic/LP").astype(int).values
        s = sub[col].astype(float).values
        if not hi_pos:
            s = 1.0 - s
        fpr, tpr, _ = roc_curve(y, s)
        roc_a = auc(fpr, tpr)
        prec, rec, _ = precision_recall_curve(y, s)
        ap = average_precision_score(y, s)

        ax1.plot(fpr, tpr, color=color, linestyle=ls, lw=2.3, label=f"{label} (auROC={roc_a:.3f}, n={len(sub):,})")
        ax2.plot(rec, prec, color=color, linestyle=ls, lw=2.3, label=f"{label} (auPRC={ap:.3f})")

    ax1.plot([0, 1], [0, 1], color="#AAAAAA", lw=1.2, linestyle="--")
    ax1.set_xlim(-0.01, 1.01)
    ax1.set_ylim(-0.01, 1.02)
    ax1.set_xlabel("False Positive Rate (1 − Specificity)")
    ax1.set_ylabel("True Positive Rate (Sensitivity)")
    ax1.set_title("Đường cong ROC trên ClinVar hg38 (10 gene)")
    ax1.legend(loc="lower right", fontsize=8.8)

    prev = (df_bin["clinvar_group"] == "Pathogenic/LP").mean()
    ax2.axhline(prev, color="#AAAAAA", lw=1.2, linestyle="--", label=f"Baseline prevalence={prev:.2f}")
    ax2.set_xlim(-0.01, 1.01)
    ax2.set_ylim(0.0, 1.03)
    ax2.set_xlabel("Recall (Sensitivity)")
    ax2.set_ylabel("Precision (PPV)")
    ax2.set_title("Đường cong Precision–Recall trên ClinVar hg38")
    ax2.legend(loc="lower left", fontsize=8.8)

    plt.suptitle(
        f"Benchmark đa công cụ trên dữ liệu thực ClinVar hg38 (P/LP vs B/LB, n={len(df_bin):,} SNVs)",
        fontsize=13.5, fontweight="bold", y=1.02,
    )
    plt.tight_layout()
    plt.savefig(OUT_DIR / "fig2_clinvar_roc_prc_benchmark.png", bbox_inches="tight")
    plt.close()

    # Metrics CSV
    rows = [
        compute_binary_metrics(df_bin, "am_score", "AlphaMissense (DeepMind 0.34/0.564)", 0.564, 0.34, True),
        compute_binary_metrics(df_bin, "am_score", "AlphaMissense (ClinGen SVI 0.169/0.792)", 0.792, 0.169, True),
        compute_binary_metrics(df_bin, "am_score", "AlphaMissense (ClinGen PP3 Strong ≥0.990)", 0.990, 0.070, True),
        compute_binary_metrics(df_bin, "revel_score", "REVEL (0.50 cutoff)", 0.50, None, True),
        compute_binary_metrics(df_bin, "revel_score", "REVEL (ClinGen 0.290/0.644)", 0.644, 0.290, True),
        compute_binary_metrics(df_bin, "cadd_phred", "CADD PHRED (20.0 cutoff)", 20.0, None, True),
        compute_binary_metrics(df_bin, "polyphen2_hdiv_score", "PolyPhen-2 HDIV (0.902 cutoff)", 0.902, None, True),
        compute_binary_metrics(df_bin, "sift_score", "SIFT (0.05 cutoff)", 0.05, None, False),
    ]
    mdf = pd.DataFrame(rows)
    mdf.to_csv(OUT_DIR / "clinvar_benchmark_metrics.csv", index=False, encoding="utf-8-sig")
    return mdf


def make_fig3_calibration_vus(df_cv: pd.DataFrame) -> pd.DataFrame:
    df_valid = df_cv.dropna(subset=["am_score"]).copy()
    groups = ["Benign/LB", "VUS", "Pathogenic/LP"]
    df_sub = df_valid[df_valid["clinvar_group"].isin(groups)].copy()

    def dm_tier(s: float) -> str:
        if s < 0.34:
            return "Likely benign"
        if s <= 0.564:
            return "Ambiguous"
        return "Likely pathogenic"

    def cg_tier(s: float) -> str:
        if s <= 0.070:
            return "BP4 (-3)"
        if s <= 0.099:
            return "BP4 Mod (-2)"
        if s <= 0.169:
            return "BP4 Supp (-1)"
        if s < 0.792:
            return "Indeterminate (0)"
        if s <= 0.905:
            return "PP3 Supp (+1)"
        if s <= 0.971:
            return "PP3 Mod (+2)"
        if s < 0.990:
            return "PP3 (+3)"
        return "PP3 Strong (+4)"

    df_sub["dm_tier"] = df_sub["am_score"].apply(dm_tier)
    df_sub["cg_tier"] = df_sub["am_score"].apply(cg_tier)

    # Empirical LR+ by ClinGen tier on binary P/LP vs B/LB
    df_bin = df_sub[df_sub["clinvar_group"].isin(["Pathogenic/LP", "Benign/LB"])]
    total_p = int((df_bin["clinvar_group"] == "Pathogenic/LP").sum())
    total_b = int((df_bin["clinvar_group"] == "Benign/LB").sum())
    cg_order = [
        "BP4 (-3)", "BP4 Mod (-2)", "BP4 Supp (-1)", "Indeterminate (0)",
        "PP3 Supp (+1)", "PP3 Mod (+2)", "PP3 (+3)", "PP3 Strong (+4)",
    ]
    cal_rows = []
    for tier in cg_order:
        t_p = int(((df_bin["cg_tier"] == tier) & (df_bin["clinvar_group"] == "Pathogenic/LP")).sum())
        t_b = int(((df_bin["cg_tier"] == tier) & (df_bin["clinvar_group"] == "Benign/LB")).sum())
        t_v = int(((df_sub["cg_tier"] == tier) & (df_sub["clinvar_group"] == "VUS")).sum())
        p_rate = t_p / total_p if total_p else 0
        b_rate = t_b / total_b if total_b else 0
        emp_lr = round(p_rate / b_rate, 3) if b_rate > 0 else np.inf
        cal_rows.append({
            "ClinGen_Tier": tier,
            "ClinVar_P_LP": t_p,
            "ClinVar_B_LB": t_b,
            "ClinVar_VUS": t_v,
            "P_LP_pct": round(p_rate * 100, 2),
            "B_LB_pct": round(b_rate * 100, 2),
            "VUS_pct": round(t_v / max((df_sub["clinvar_group"] == "VUS").sum(), 1) * 100, 2),
            "Empirical_LR_plus": emp_lr,
        })
    cal_df = pd.DataFrame(cal_rows)
    cal_df.to_csv(OUT_DIR / "clingen_vs_deepmind_calibration.csv", index=False, encoding="utf-8-sig")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.6))

    # Left: KDE / histogram overlay by ClinVar group
    for grp, col in [("Benign/LB", PALETTE["Benign"]), ("VUS", PALETTE["VUS"]), ("Pathogenic/LP", PALETTE["Pathogenic"])]:
        vals = df_sub[df_sub["clinvar_group"] == grp]["am_score"].values
        ax1.hist(vals, bins=40, range=(0, 1), density=True, alpha=0.45, color=col, edgecolor="none", label=f"{grp} (n={len(vals):,})")

    ax1.axvline(0.34, color="#1F4E79", ls="--", lw=1.4, label="DM 0.34 / 0.564")
    ax1.axvline(0.564, color="#7B241C", ls="--", lw=1.4)
    ax1.axvline(0.169, color="#0B5345", ls=":", lw=1.6, label="ClinGen 0.169 / 0.792")
    ax1.axvline(0.792, color="#9A7D0A", ls=":", lw=1.6)
    ax1.set_xlabel("Điểm AlphaMissense (am_pathogenicity)")
    ax1.set_ylabel("Mật độ phân bố (Density)")
    ax1.set_title("Phân bố điểm AlphaMissense trên ClinVar hg38")
    ax1.legend(loc="upper center", fontsize=8.4)

    # Right: Stacked bar comparing DeepMind vs ClinGen SVI on VUS reclassification
    vus_df = df_sub[df_sub["clinvar_group"] == "VUS"]
    n_vus = len(vus_df)
    dm_vus = [
        (vus_df["dm_tier"] == "Likely benign").mean() * 100,
        (vus_df["dm_tier"] == "Ambiguous").mean() * 100,
        (vus_df["dm_tier"] == "Likely pathogenic").mean() * 100,
    ]
    cg_vus = [
        vus_df["cg_tier"].isin(["BP4 (-3)", "BP4 Mod (-2)", "BP4 Supp (-1)"]).mean() * 100,
        (vus_df["cg_tier"] == "Indeterminate (0)").mean() * 100,
        vus_df["cg_tier"].isin(["PP3 Supp (+1)", "PP3 Mod (+2)", "PP3 (+3)", "PP3 Strong (+4)"]).mean() * 100,
    ]
    x = np.array([0, 1])
    lbls = [f"DeepMind Default\n(0.34 / 0.564)", f"ClinGen SVI 2025\n(0.169 / 0.792)"]
    b_v = [dm_vus[0], cg_vus[0]]
    a_v = [dm_vus[1], cg_vus[1]]
    p_v = [dm_vus[2], cg_vus[2]]

    ax2.bar(x, b_v, width=0.52, color=PALETTE["Benign"], label="Ủng hộ Lành tính (LB / BP4)")
    ax2.bar(x, a_v, bottom=b_v, width=0.52, color=PALETTE["Ambiguous"], label="Chưa rõ (Ambiguous / Indeterminate)")
    ax2.bar(x, p_v, bottom=[b + a for b, a in zip(b_v, a_v)], width=0.52, color=PALETTE["Pathogenic"], label="Ủng hộ Gây bệnh (LP / PP3)")

    for i, (bv, av, pv) in enumerate(zip(b_v, a_v, p_v)):
        ax2.text(i, bv / 2, f"{bv:.1f}%", ha="center", va="center", color="white", fontweight="bold", fontsize=11)
        ax2.text(i, bv + av / 2, f"{av:.1f}%", ha="center", va="center", color="white", fontweight="bold", fontsize=11)
        ax2.text(i, bv + av + pv / 2, f"{pv:.1f}%", ha="center", va="center", color="white", fontweight="bold", fontsize=11)

    ax2.set_xticks(x)
    ax2.set_xticklabels(lbls, fontweight="bold")
    ax2.set_ylim(0, 108)
    ax2.set_ylabel("Tỷ lệ biến thể VUS (%)")
    ax2.set_title(f"Phân loại {n_vus:,} biến thể ClinVar VUS: DeepMind vs ClinGen SVI")
    ax2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=2, fontsize=8.8)

    plt.tight_layout()
    plt.savefig(OUT_DIR / "fig3_clingen_calibration_vus.png", bbox_inches="tight")
    plt.close()
    return cal_df


def make_fig4_gof_and_gene_bias(df_am: pd.DataFrame, df_bin: pd.DataFrame) -> pd.DataFrame:
    # Summarize saturation mutagenesis across all 10 genes
    sat_rows = []
    for gene, gdf in df_am.groupby("gene_symbol"):
        n_total = len(gdf)
        n_pos = int(gdf["aa_pos"].nunique())
        pct_dm_lp = (gdf["am_pathogenicity"] > 0.564).mean() * 100
        pct_dm_lb = (gdf["am_pathogenicity"] < 0.34).mean() * 100
        pct_cg_pp3 = (gdf["am_pathogenicity"] >= 0.792).mean() * 100
        pct_cg_pp3_strong = (gdf["am_pathogenicity"] >= 0.990).mean() * 100
        hs_set = ONCOGENE_HOTSPOTS.get(gene, set())
        pct_hotspot_snv = (gdf["aa_pos"].isin(hs_set)).mean() * 100 if hs_set else np.nan
        fold_dm = round(pct_dm_lp / pct_hotspot_snv, 1) if hs_set and pct_hotspot_snv > 0 else np.nan
        sat_rows.append({
            "gene_symbol": gene,
            "n_snvs": n_total,
            "n_codons": n_pos,
            "mean_am_score": round(float(gdf["am_pathogenicity"].mean()), 4),
            "DM_LP_pct": round(float(pct_dm_lp), 2),
            "DM_LB_pct": round(float(pct_dm_lb), 2),
            "ClinGen_PP3_any_pct": round(float(pct_cg_pp3), 2),
            "ClinGen_PP3_strong_pct": round(float(pct_cg_pp3_strong), 2),
            "Classic_hotspot_SNV_pct": round(float(pct_hotspot_snv), 2) if np.isfinite(pct_hotspot_snv) else None,
            "DM_LP_vs_hotspot_fold": fold_dm if np.isfinite(fold_dm) else None,
        })
    sat_df = pd.DataFrame(sat_rows).sort_values("DM_LP_pct", ascending=False).reset_index(drop=True)
    sat_df.to_csv(OUT_DIR / "gene_saturation_summary.csv", index=False, encoding="utf-8-sig")

    # Per-gene auROC on ClinVar P/LP vs B/LB (>=5 each)
    gene_aucs = []
    for gene, gdf in df_bin.groupby("gene_symbol"):
        n_p = int((gdf["clinvar_group"] == "Pathogenic/LP").sum())
        n_b = int((gdf["clinvar_group"] == "Benign/LB").sum())
        if n_p >= 5 and n_b >= 5:
            y = (gdf["clinvar_group"] == "Pathogenic/LP").astype(int).values
            s = gdf["am_score"].astype(float).values
            gene_aucs.append({"gene": gene, "n_P": n_p, "n_B": n_b, "auROC": roc_auc_score(y, s)})
    gauc_df = pd.DataFrame(gene_aucs).sort_values("auROC", ascending=True)

    fig, axes = plt.subplots(1, 3, figsize=(16.0, 5.4), gridspec_kw={"width_ratios": [1.1, 1.0, 1.05]})

    # Panel A: Oncogene GoF Trap (KRAS, IDH1, EGFR)
    onco = sat_df[sat_df["gene_symbol"].isin(["KRAS", "IDH1", "EGFR"])].set_index("gene_symbol").loc[["KRAS", "IDH1", "EGFR"]]
    x = np.arange(len(onco))
    w = 0.27
    b1 = axes[0].bar(x - w, onco["DM_LP_pct"], width=w, color=PALETTE["Pathogenic"], label="AM Likely Path. (>0.564)")
    b2 = axes[0].bar(x, onco["ClinGen_PP3_any_pct"], width=w, color=PALETTE["VUS"], label="ClinGen PP3 (≥0.792)")
    b3 = axes[0].bar(x + w, onco["Classic_hotspot_SNV_pct"], width=w, color="#2C3E50", label="Tỷ lệ hotspot GoF kinh điển*")

    for bars in (b1, b2, b3):
        for bar in bars:
            h = bar.get_height()
            axes[0].text(bar.get_x() + bar.get_width() / 2, h + 1.2, f"{h:.1f}%", ha="center", va="bottom", fontsize=8.5, fontweight="bold")

    axes[0].set_xticks(x)
    axes[0].set_xticklabels(
        [f"{g}\n(×{onco.loc[g, 'DM_LP_vs_hotspot_fold']:.0f})" for g in onco.index],
        fontweight="bold",
    )
    axes[0].set_ylim(0, max(onco["DM_LP_pct"].max() * 1.24, 95))
    axes[0].set_ylabel("Tỷ lệ SNV missense toàn gene (%)")
    axes[0].set_title("A. Bẫy Oncogene GoF (báo cao tràn lan)")
    axes[0].legend(loc="upper right", fontsize=8.2)
    axes[0].text(0.02, -0.22, "*KRAS: codons 12/13/61/117/146; IDH1: 132; EGFR: 719/768/790/858/861",
                 transform=axes[0].transAxes, fontsize=7.5, color="#555555")

    # Panel B: Per-gene auROC on ClinVar
    if len(gauc_df) > 0:
        bar_cols = ["#E67E22" if g == "POLE" else ("#C0392B" if g in {"KRAS", "IDH1", "EGFR"} else "#2980B9") for g in gauc_df["gene"]]
        axes[1].barh(gauc_df["gene"], gauc_df["auROC"], color=bar_cols, height=0.62)
        for i, row in enumerate(gauc_df.itertuples()):
            axes[1].text(min(row.auROC + 0.006, 0.995), i, f"{row.auROC:.3f} (P={row.n_P}, B={row.n_B})",
                         va="center", fontsize=8.2, fontweight="bold")
        axes[1].set_xlim(0.5, 1.19)
        axes[1].axvline(0.90, color="#555555", ls="--", lw=1.0)
        axes[1].set_xlabel("auROC trên ClinVar hg38")
        axes[1].set_title("B. Độ chính xác phụ thuộc từng gene")
    else:
        axes[1].text(0.5, 0.5, "Không đủ gene >=5 P & >=5 B", ha="center", va="center")

    # Panel C: Prevalence vs NPV theoretical & empirical curve (explains Kurtovic-Kozaric 2024 NPV=53%!)
    # Using Sensitivity=92% and Specificity computed from our ClinVar AM (DeepMind 0.34/0.564) or 95%
    sub_am = df_bin.dropna(subset=["am_score"])
    y_all = (sub_am["clinvar_group"] == "Pathogenic/LP").astype(int).values
    s_all = sub_am["am_score"].astype(float).values
    # DeepMind called sensitivity & specificity
    tp = np.sum((y_all == 1) & (s_all > 0.564))
    fn = np.sum((y_all == 1) & (s_all < 0.34))
    tn = np.sum((y_all == 0) & (s_all < 0.34))
    fp = np.sum((y_all == 0) & (s_all > 0.564))
    sens_emp = tp / max(tp + fn, 1)
    spec_emp = tn / max(tn + fp, 1)

    prev_grid = np.linspace(0.01, 0.98, 200)
    def calc_npv(sens, spec, prev):
        return (spec * (1 - prev)) / (spec * (1 - prev) + (1 - sens) * prev)
    def calc_ppv(sens, spec, prev):
        return (sens * prev) / (sens * prev + (1 - spec) * (1 - prev))

    axes[2].plot(prev_grid * 100, calc_npv(sens_emp, spec_emp, prev_grid) * 100,
                 color=PALETTE["Benign"], lw=2.4, label=f"NPV (Sens={sens_emp*100:.1f}%, Spec={spec_emp*100:.1f}%)")
    axes[2].plot(prev_grid * 100, calc_ppv(sens_emp, spec_emp, prev_grid) * 100,
                 color=PALETTE["Pathogenic"], lw=2.4, label="PPV (tập thực tế ClinVar 10 gene)")
    # Also highlight KRAS-equivalent or Kurtovic-Kozaric 2024 benchmark point
    axes[2].axhline(53, color="#7F8C8D", ls=":", lw=1.2)
    axes[2].scatter([92], [53], color="#E67E22", s=70, zorder=5, label="Kurtovic-Kozaric 2024 (NPV=53%)")
    axes[2].annotate("Prevalence bệnh rất cao\n→ NPV tụt dốc dù Sens=92%",
                     xy=(92, 53), xytext=(41, 27),
                     arrowprops=dict(arrowstyle="->", color="#E67E22", lw=1.4),
                     fontsize=8.2, color="#7E5109", fontweight="bold",
                     bbox=dict(boxstyle="round,pad=0.25", facecolor="#FEF9E7", edgecolor="#E67E22"))
    axes[2].set_xlim(0, 100)
    axes[2].set_ylim(0, 103)
    axes[2].set_xlabel("Tỷ lệ biến thể gây bệnh (Prevalence, %)")
    axes[2].set_ylabel("Giá trị tiên đoán (%)")
    axes[2].set_title("C. Giải thích NPV=53% qua Prevalence")
    axes[2].legend(loc="lower left", fontsize=8.1)

    plt.tight_layout()
    plt.savefig(OUT_DIR / "fig4_oncogene_gof_trap_and_gene_bias.png", bbox_inches="tight")
    plt.close()
    return sat_df


def make_fig5_heatmaps_kras_gck(df_am: pd.DataFrame) -> None:
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(13.5, 9.2), gridspec_kw={"height_ratios": [1.35, 1.0]})

    # Top: KRAS codons 1-70 saturation heatmap (covers P-loop G12/G13 + Switch I + Switch II Q61)
    kras = df_am[(df_am["gene_symbol"] == "KRAS") & (df_am["aa_pos"] >= 1) & (df_am["aa_pos"] <= 70)]
    mat = kras.pivot_table(index="aa_alt", columns="aa_pos", values="am_pathogenicity", aggfunc="mean")
    mat = mat.reindex(index=AA_ORDER, columns=list(range(1, 71)))

    cmap = plt.cm.RdBu_r.copy()
    cmap.set_bad(color="#F2F3F4")
    im = ax1.imshow(mat.values, aspect="auto", cmap=cmap, vmin=0, vmax=1, interpolation="nearest")
    ax1.grid(False)
    ax1.set_yticks(range(len(AA_ORDER)))
    ax1.set_yticklabels(AA_ORDER, fontsize=8.5, fontweight="bold")
    xticks = list(range(0, 70, 5))
    ax1.set_xticks(xticks)
    ax1.set_xticklabels([str(i + 1) for i in xticks], fontsize=9)
    ax1.set_xlabel("Vị trí amino acid trên KRAS (codon 1 – 70)")
    ax1.set_ylabel("Amino acid đột biến")
    ax1.set_title("A. Bản đồ nhiệt đột biến bão hòa AlphaMissense trên KRAS (1–70 aa) — ô trắng/xám: cần ≥2 nucleotide", pad=22)

    # Highlight G12, G13, Q61 columns cleanly without colliding
    for pos, lbl, dx, ha in [(12, "G12", -0.6, "right"), (13, "G13", 0.6, "left"), (61, "Q61", 0.0, "center")]:
        ax1.axvline(pos - 1 - 0.5, color="#111111", lw=1.3)
        ax1.axvline(pos - 1 + 0.5, color="#111111", lw=1.3)
        ax1.text(pos - 1 + dx, -0.75, lbl, ha=ha, va="bottom", fontsize=9.2, fontweight="bold", color="#C0392B")

    cbar = plt.colorbar(im, ax=ax1, fraction=0.02, pad=0.015)
    cbar.set_label("am_pathogenicity")

    # Bottom: GCK full positional profile highlighting D205 (catalytic core LoF) vs T65I (allosteric GoF)
    gck = df_am[df_am["gene_symbol"] == "GCK"].copy()
    gck_pos = gck.groupby("aa_pos")["am_pathogenicity"].agg(["mean", "min", "max"]).reset_index()

    ax2.fill_between(gck_pos["aa_pos"], gck_pos["min"], gck_pos["max"], color="#AED6F1", alpha=0.45, label="Khoảng min–max SNV tại codon")
    ax2.plot(gck_pos["aa_pos"], gck_pos["mean"], color="#1B4F72", lw=1.6, label="Điểm trung bình theo codon")
    ax2.axhline(0.564, color="#C0392B", ls="--", lw=1.2, label="DeepMind LP (0.564)")
    ax2.axhline(0.34, color="#2E86AB", ls="--", lw=1.2, label="DeepMind LB (0.34)")

    # Plot D205 and T65I exact SNVs
    d205 = gck[gck["aa_pos"] == 205]
    if not d205.empty:
        d_row = d205.sort_values("am_pathogenicity", ascending=False).iloc[0]
        ax2.scatter([205], [d_row["am_pathogenicity"]], color="#C0392B", s=110, zorder=6, edgecolor="black")
        ax2.annotate(f"D205 ({d_row['protein_variant']})\nAM={d_row['am_pathogenicity']:.4f}\nLõi xúc tác (LoF)",
                     xy=(205, d_row["am_pathogenicity"]), xytext=(238, 0.72),
                     arrowprops=dict(arrowstyle="->", color="#C0392B", lw=1.4),
                     fontsize=8.8, fontweight="bold", color="#922B21",
                     bbox=dict(boxstyle="round,pad=0.3", facecolor="#FDEDEC", edgecolor="#C0392B"))

    t65i = gck[gck["protein_variant"] == "T65I"]
    if not t65i.empty:
        t_row = t65i.iloc[0]
        ax2.scatter([65], [t_row["am_pathogenicity"]], color="#E67E22", s=120, marker="D", zorder=6, edgecolor="black")
        ax2.annotate(f"T65I (GoF dị lập thể)\nAM={t_row['am_pathogenicity']:.3f}\n(tăng hoạt tính GCK)",
                     xy=(65, t_row["am_pathogenicity"]), xytext=(88, 0.08 if t_row["am_pathogenicity"] > 0.3 else 0.75),
                     arrowprops=dict(arrowstyle="->", color="#D35400", lw=1.4),
                     fontsize=8.8, fontweight="bold", color="#A04000",
                     bbox=dict(boxstyle="round,pad=0.3", facecolor="#FEF5E7", edgecolor="#E67E22"))

    ax2.set_xlim(1, gck_pos["aa_pos"].max() + 5)
    ax2.set_ylim(-0.02, 1.05)
    ax2.set_xlabel("Vị trí amino acid trên GCK (Glucokinase)")
    ax2.set_ylabel("am_pathogenicity")
    ax2.set_title("B. Hồ sơ AlphaMissense trên GCK: đối chiếu lõi xúc tác D205 (LoF) và vị trí dị lập thể T65I (GoF)")
    ax2.legend(loc="lower right", ncol=2, fontsize=8.4)

    plt.tight_layout()
    plt.savefig(OUT_DIR / "fig5_saturation_heatmaps_kras_gck.png", bbox_inches="tight")
    plt.close()


def make_fig6_ddr_profiles(df_am: pd.DataFrame) -> None:
    fig, axes = plt.subplots(3, 1, figsize=(13.2, 9.6))

    configs = [
        (
            "BRCA1",
            [(1, 109, "RING", "#FADBD8"), (1642, 1855, "BRCT repeats", "#D4E6F1")],
            [("C61G", "#C0392B", (150, 0.90)), ("D96E", "#27AE60", (200, 0.68))],
            "upper center",
            "A. BRCA1 — Vùng cấu trúc chức năng RING & BRCT nổi bật rõ rệt",
        ),
        (
            "POLE",
            [(268, 471, "Exonuclease (ED)\nproofreading", "#FDEBD0"), (520, 1185, "DNA Polymerase", "#D6EAF8")],
            [
                ("E277Q", "#D35400", (35, 0.90)),
                ("P286R", "#C0392B", (55, 0.68)),
                ("V411L", "#8E44AD", (1260, 0.88)),
                ("S461P", "#16A085", (1260, 0.68)),
            ],
            "upper right",
            "B. POLE — Điểm cao lan rộng cả vùng Polymerase dù ung thư chủ yếu do mất chọn lọc sửa sai (ED)",
        ),
        (
            "ATM",
            [(1966, 2566, "FAT domain", "#E8DAEF"), (2712, 2962, "PI3K/PIKK Kinase", "#FADBD8")],
            [("E158K", "#27AE60", (260, 0.83))],
            "upper center",
            "C. ATM — Vùng FAT/Kinase bảo tồn rất cao; vị trí E158K (ca kiểm soát u >5 năm sau xạ trị)",
        ),
    ]

    for ax, (gene, domains, markers, leg_loc, title) in zip(axes, configs):
        gdf = df_am[df_am["gene_symbol"] == gene]
        prof = gdf.groupby("aa_pos")["am_pathogenicity"].mean().reset_index().sort_values("aa_pos")
        win = 21 if gene != "ATM" else 31
        prof["smooth"] = prof["am_pathogenicity"].rolling(window=win, center=True, min_periods=1).mean()

        for s, e, lbl, bg in domains:
            ax.axvspan(s, e, color=bg, alpha=0.65, zorder=0)
            ax.text((s + e) / 2, 1.02, lbl, ha="center", va="bottom", fontsize=8.4, fontweight="bold", color="#2C3E50")

        ax.plot(prof["aa_pos"], prof["am_pathogenicity"], color="#85929E", alpha=0.38, lw=0.7, label="TB theo codon")
        ax.plot(prof["aa_pos"], prof["smooth"], color="#1F618D", lw=2.0, label=f"Trung bình trượt ({win} aa)")
        ax.axhline(0.564, color="#C0392B", ls="--", lw=1.0, alpha=0.8)
        ax.axhline(0.792, color="#9A7D0A", ls=":", lw=1.1, alpha=0.9)

        for mvar, col, (tx, ty) in markers:
            mr = gdf[gdf["protein_variant"] == mvar]
            if not mr.empty:
                r0 = mr.iloc[0]
                ax.scatter([r0["aa_pos"]], [r0["am_pathogenicity"]], color=col, s=85, zorder=6, edgecolor="black")
                ax.annotate(
                    f"{mvar} ({r0['am_pathogenicity']:.3f})",
                    xy=(r0["aa_pos"], r0["am_pathogenicity"]),
                    xytext=(tx, ty),
                    arrowprops=dict(arrowstyle="->", color=col, lw=1.15, alpha=0.9),
                    fontsize=8.2, fontweight="bold", color=col,
                    bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor=col, alpha=0.94),
                )

        ax.set_xlim(1, prof["aa_pos"].max() + 20)
        ax.set_ylim(-0.02, 1.22)
        ax.set_ylabel("am_pathogenicity")
        ax.set_title(title, pad=10)
        ax.legend(loc=leg_loc, fontsize=8.1, ncol=2)

    axes[-1].set_xlabel("Vị trí amino acid")
    plt.tight_layout()
    plt.savefig(OUT_DIR / "fig6_ddr_positional_profiles.png", bbox_inches="tight")
    plt.close()


def main() -> None:
    print("=== STEP 3: BENCHMARK, CALIBRATION AUDIT & 6 FIGURES ===")
    proto = json.loads((OUT_DIR / "proteome_wide_summary.json").read_text(encoding="utf-8"))
    df_am = pd.read_parquet(DATA_DIR / "target_genes_am_hg38.parquet")
    df_cv = pd.read_parquet(DATA_DIR / "clinvar_10genes_hg38.parquet")

    df_bin = df_cv[df_cv["clinvar_group"].isin(["Pathogenic/LP", "Benign/LB"])].copy()
    print(f"Loaded target AM: {len(df_am):,} SNVs | ClinVar total: {len(df_cv):,} | Binary P/LP vs B/LB: {len(df_bin):,}")
    print(df_bin["clinvar_group"].value_counts().to_string())

    make_fig1_proteome(proto)
    print("[OK] fig1_proteome_distribution_thresholds.png")

    mdf = make_fig2_roc_prc(df_bin)
    print("[OK] fig2_clinvar_roc_prc_benchmark.png + clinvar_benchmark_metrics.csv")
    print(mdf[["Tool", "n_evaluated", "auROC", "auPRC", "Coverage_pct", "Sensitivity_pct", "Specificity_pct", "PPV_pct", "NPV_pct"]].to_string(index=False))

    cal_df = make_fig3_calibration_vus(df_cv)
    print("[OK] fig3_clingen_calibration_vus.png + clingen_vs_deepmind_calibration.csv")
    print(cal_df.to_string(index=False))

    sat_df = make_fig4_gof_and_gene_bias(df_am, df_bin)
    print("[OK] fig4_oncogene_gof_trap_and_gene_bias.png + gene_saturation_summary.csv")
    print(sat_df.to_string(index=False))

    make_fig5_heatmaps_kras_gck(df_am)
    print("[OK] fig5_saturation_heatmaps_kras_gck.png")

    make_fig6_ddr_profiles(df_am)
    print("[OK] fig6_ddr_positional_profiles.png")

    print("=== STEP 3 COMPLETE ===")


if __name__ == "__main__":
    main()
