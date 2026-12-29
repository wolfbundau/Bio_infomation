"""
Step 2: Build a real hg38 clinical VCF panel (from extracted Zenodo + ClinVar data),
annotate it through two independent channels:
  1) Local Zenodo AlphaMissense_hg38 lookup
  2) Live Ensembl VEP REST API (AlphaMissense=1, CADD=1, REVEL=1)
Verify exact concordance between Local Zenodo and Ensembl VEP,
and run an automated ACMG/AMP + ClinGen SVI 2025 clinical interpreter.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
OUT_DIR = ROOT / "outputs"
DATA_DIR.mkdir(parents=True, exist_ok=True)
OUT_DIR.mkdir(parents=True, exist_ok=True)

TARGET_PARQUET_PATH = DATA_DIR / "target_genes_am_hg38.parquet"
CLINVAR_PARQUET_PATH = DATA_DIR / "clinvar_10genes_hg38.parquet"
VCF_IN_PATH = DATA_DIR / "sample_clinical_panel.vcf"
VCF_OUT_PATH = OUT_DIR / "sample_clinical_panel.annotated.vcf"
CSV_OUT_PATH = OUT_DIR / "clinical_interpretation_table.csv"
CONCORDANCE_JSON_PATH = OUT_DIR / "local_vs_vep_concordance.json"

ONCOGENES_GOF = {"KRAS", "IDH1", "EGFR"}
CAUTION_GENES = {"POLE"}

# Classic oncogene hotspot codons for GoF annotation flagging
GOF_HOTSPOTS: dict[str, set[int]] = {
    "KRAS": {12, 13, 61, 117, 146},
    "IDH1": {132},
    "EGFR": {719, 768, 790, 858, 861},
}


def classify_clingen_svi_2025(score: float | None) -> tuple[str, int]:
    """ClinGen SVI 2025 (Bergquist et al., 2025, Table 1) calibrated AlphaMissense thresholds."""
    if score is None or not np.isfinite(score):
        return "Missing", 0
    if score <= 0.070:
        return "BP4 (-3)", -3
    if score <= 0.099:
        return "BP4 Moderate (-2)", -2
    if score <= 0.169:
        return "BP4 Supporting (-1)", -1
    if score < 0.792:
        return "Indeterminate (0)", 0
    if score <= 0.905:
        return "PP3 Supporting (+1)", 1
    if score <= 0.971:
        return "PP3 Moderate (+2)", 2
    if score < 0.990:
        return "PP3 (+3)", 3
    return "PP3 Strong (+4)", 4


def classify_deepmind_default(score: float | None) -> str:
    if score is None or not np.isfinite(score):
        return "missing"
    if score < 0.34:
        return "likely_benign"
    if score <= 0.564:
        return "ambiguous"
    return "likely_pathogenic"


def pick_variant(
    df_am: pd.DataFrame,
    df_cv: pd.DataFrame,
    gene: str,
    protein_variant: str | None = None,
    aa_pos: int | None = None,
    prefer_cv_group: str | None = None,
    exclude_positions: set[int] | None = None,
    min_am: float | None = None,
    max_am: float | None = None,
    note: str = "",
) -> dict[str, Any] | None:
    sub = df_am[df_am["gene_symbol"] == gene].copy()
    if sub.empty:
        return None

    # Merge ClinVar info so we can filter/enrich
    cv_sub = df_cv[df_cv["gene_symbol"] == gene][
        ["chrom", "pos", "ref", "alt", "clinvar_group", "clinvar_variant_id", "gnomad_af_max"]
    ].drop_duplicates(subset=["chrom", "pos", "ref", "alt"])
    sub = sub.merge(cv_sub, on=["chrom", "pos", "ref", "alt"], how="left")

    if protein_variant is not None:
        m = sub[sub["protein_variant"] == protein_variant]
        if m.empty:
            return None
        row = m.sort_values("am_pathogenicity", ascending=False).iloc[0]
        return {**row.to_dict(), "panel_note": note, "selection_rule": f"exact:{protein_variant}"}

    if aa_pos is not None:
        m = sub[sub["aa_pos"] == aa_pos]
        if m.empty:
            return None
        if min_am is not None:
            m2 = m[m["am_pathogenicity"] >= min_am]
            if not m2.empty:
                m = m2
        row = m.sort_values("am_pathogenicity", ascending=False).iloc[0]
        return {
            **row.to_dict(),
            "panel_note": note,
            "selection_rule": f"pos:{aa_pos}->{row['protein_variant']}",
        }

    # Filter by rules
    if exclude_positions:
        sub = sub[~sub["aa_pos"].isin(exclude_positions)]
    if prefer_cv_group:
        sub = sub[sub["clinvar_group"] == prefer_cv_group]
    if min_am is not None:
        sub = sub[sub["am_pathogenicity"] >= min_am]
    if max_am is not None:
        sub = sub[sub["am_pathogenicity"] <= max_am]

    if sub.empty:
        return None

    if prefer_cv_group == "Benign/LB":
        # Prefer variants with gnomAD AF observed (common benign)
        sub = sub.sort_values(
            by=["gnomad_af_max", "am_pathogenicity"],
            ascending=[False, True],
            na_position="last",
        )
    elif prefer_cv_group == "Pathogenic/LP":
        sub = sub.sort_values(by=["am_pathogenicity"], ascending=False)
    elif prefer_cv_group == "VUS":
        # Pick an informative VUS in the middle/high zone
        sub = sub.sort_values(by=["am_pathogenicity"], ascending=False)
    else:
        sub = sub.sort_values(by=["am_pathogenicity"], ascending=False)

    row = sub.iloc[0]
    return {**row.to_dict(), "panel_note": note, "selection_rule": f"rule:{prefer_cv_group or 'high_am'}"}


def build_clinical_vcf_panel(df_am: pd.DataFrame, df_cv: pd.DataFrame) -> pd.DataFrame:
    specs: list[dict[str, Any]] = [
        # GCK: Catalytic LoF (D205) vs Allosteric GoF (T65I)
        dict(gene="GCK", aa_pos=205, min_am=0.90, note="GCK catalytic core LoF (report Sec 1.2)"),
        dict(gene="GCK", protein_variant="T65I", note="GCK allosteric GoF activating mutant (report Sec 1.2 & 7.1)"),
        # BRCA1: Yazaki 2025 D96E + classic C61G + Benign + VUS
        dict(gene="BRCA1", protein_variant="D96E", note="BRCA1 PARP-responder case (Yazaki 2025, report Sec 5)"),
        dict(gene="BRCA1", protein_variant="C61G", note="BRCA1 RING domain classic pathogenic"),
        dict(gene="BRCA1", prefer_cv_group="Benign/LB", max_am=0.20, note="BRCA1 ClinVar Benign/LB control"),
        dict(gene="BRCA1", prefer_cv_group="VUS", min_am=0.792, note="BRCA1 ClinVar VUS with PP3 score"),
        # ATM: Yazaki 2025 E158K + Pathogenic + Benign
        dict(gene="ATM", protein_variant="E158K", note="ATM RT-control >5yr case (Yazaki 2025, report Sec 5)"),
        dict(gene="ATM", prefer_cv_group="Pathogenic/LP", min_am=0.80, note="ATM ClinVar Pathogenic/LP control"),
        dict(gene="ATM", prefer_cv_group="Benign/LB", max_am=0.20, note="ATM ClinVar Benign/LB control"),
        # POLE: Exonuclease proofreading hotspots + non-hotspot high AM
        dict(gene="POLE", protein_variant="P286R", note="POLE exonuclease hotspot (hypermutator)"),
        dict(gene="POLE", protein_variant="V411L", note="POLE exonuclease hotspot (hypermutator)"),
        dict(gene="POLE", protein_variant="E277Q", note="POLE hypermutator hit in Yazaki 2025 (report Sec 5)"),
        dict(gene="POLE", protein_variant="S461P", note="POLE hypermutator hit in Yazaki 2025 (report Sec 5)"),
        dict(gene="POLE", exclude_positions=set(range(268, 472)), min_am=0.95, prefer_cv_group="Benign/LB",
             note="POLE outside exonuclease domain (illustrates gene-level caveat)"),
        # KRAS: GoF hotspots + non-hotspot high AM trap
        dict(gene="KRAS", protein_variant="G12D", note="KRAS GoF hotspot (codon 12)"),
        dict(gene="KRAS", protein_variant="G12V", note="KRAS GoF hotspot (codon 12)"),
        dict(gene="KRAS", protein_variant="Q61H", note="KRAS GoF hotspot (codon 61)"),
        dict(gene="KRAS", exclude_positions={12, 13, 61, 117, 146}, min_am=0.95,
             note="KRAS non-hotspot with very high AM (GoF false-flag trap)"),
        dict(gene="KRAS", exclude_positions={12, 13, 61, 117, 146}, prefer_cv_group="VUS", min_am=0.70,
             note="KRAS non-hotspot VUS with elevated AM (GoF caution)"),
        # IDH1: GoF hotspot + non-hotspot high AM trap
        dict(gene="IDH1", protein_variant="R132H", note="IDH1 GoF neomorphic hotspot"),
        dict(gene="IDH1", exclude_positions={132}, prefer_cv_group="Benign/LB", max_am=0.35,
             note="IDH1 ClinVar Benign/LB control"),
        dict(gene="IDH1", exclude_positions={132}, min_am=0.98,
             note="IDH1 non-hotspot with extreme AM (GoF trap)"),
        # EGFR: GoF kinase hotspot
        dict(gene="EGFR", protein_variant="L858R", note="EGFR activating kinase hotspot (NSCLC)"),
        # TP53: classic hotspots + classic benign polymorphism P72R
        dict(gene="TP53", protein_variant="R175H", note="TP53 structural hotspot pathogenic"),
        dict(gene="TP53", protein_variant="R248Q", note="TP53 DNA-contact hotspot pathogenic"),
        dict(gene="TP53", protein_variant="P72R", note="TP53 common benign polymorphism"),
        # BRCA2 & PALB2
        dict(gene="BRCA2", prefer_cv_group="Pathogenic/LP", min_am=0.80, note="BRCA2 ClinVar Pathogenic/LP"),
        dict(gene="BRCA2", prefer_cv_group="Benign/LB", max_am=0.15, note="BRCA2 ClinVar Benign/LB"),
        dict(gene="PALB2", prefer_cv_group="Pathogenic/LP", min_am=0.80, note="PALB2 ClinVar Pathogenic/LP"),
        dict(gene="PALB2", prefer_cv_group="VUS", min_am=0.70, note="PALB2 ClinVar VUS"),
    ]

    picked: list[dict[str, Any]] = []
    seen: set[tuple[str, int, str, str]] = set()
    for s in specs:
        rec = pick_variant(df_am, df_cv, **s)
        if rec is None:
            # Relax POLE non-hotspot benign rule if exact combination missing
            if s["gene"] == "POLE" and s.get("prefer_cv_group") == "Benign/LB":
                rec = pick_variant(
                    df_am, df_cv, gene="POLE",
                    exclude_positions=set(range(268, 472)),
                    min_am=0.95,
                    note="POLE outside exonuclease domain (illustrates gene-level caveat)",
                )
            elif s["gene"] == "KRAS" and s.get("prefer_cv_group") == "VUS":
                rec = pick_variant(
                    df_am, df_cv, gene="KRAS",
                    exclude_positions={12, 13, 61, 117, 146},
                    min_am=0.80, max_am=0.95,
                    note="KRAS non-hotspot with high AM (GoF caution)",
                )
        if rec is None:
            print(f"  [MISS] Could not locate SNV for spec: {s}")
            continue
        key = (rec["chrom"], int(rec["pos"]), rec["ref"], rec["alt"])
        if key in seen:
            continue
        seen.add(key)
        picked.append(rec)

    panel_df = pd.DataFrame(picked).reset_index(drop=True)
    panel_df["variant_id"] = [f"{r.gene_symbol}_{r.protein_variant}" for r in panel_df.itertuples()]

    # Write clean valid VCFv4.2
    vcf_lines = [
        "##fileformat=VCFv4.2",
        "##reference=GRCh38/hg38",
        "##source=AlphaMissense_Clinical_Panel_Lab (Zenodo_10813168)",
        '##INFO=<ID=GENE,Number=1,Type=String,Description="HGNC gene symbol">',
        '##INFO=<ID=PVAR,Number=1,Type=String,Description="Canonical protein substitution">',
        '##INFO=<ID=NOTE,Number=1,Type=String,Description="Clinical rationale for inclusion">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    ]
    for r in panel_df.itertuples():
        safe_note = str(r.panel_note).replace(";", ",").replace(" ", "_")
        info = f"GENE={r.gene_symbol};PVAR={r.protein_variant};NOTE={safe_note}"
        vcf_lines.append(f"{r.chrom}\t{int(r.pos)}\t{r.variant_id}\t{r.ref}\t{r.alt}\t.\tPASS\t{info}")

    VCF_IN_PATH.write_text("\n".join(vcf_lines) + "\n", encoding="utf-8")
    print(f"[OK] Wrote {VCF_IN_PATH.name} with {len(panel_df)} real hg38 missense SNVs")
    return panel_df


def query_ensembl_vep_batch(panel_df: pd.DataFrame) -> dict[tuple[str, int, str, str], dict[str, Any]]:
    """Query live Ensembl VEP REST API with AlphaMissense=1&CADD=1&REVEL=1&canonical=1."""
    print(f"[VEP] Querying live Ensembl VEP REST API for {len(panel_df)} hg38 variants ...")
    url = "https://rest.ensembl.org/vep/human/region?AlphaMissense=1&CADD=1&REVEL=1&canonical=1"
    headers = {"Content-Type": "application/json", "Accept": "application/json"}

    # Build VEP region strings (without 'chr' prefix)
    variants_payload = [
        f"{str(r.chrom).lstrip('chr')} {int(r.pos)} . {r.ref} {r.alt} . . ."
        for r in panel_df.itertuples()
    ]
    input_to_key = {
        variants_payload[i]: (
            str(panel_df.iloc[i]["chrom"]),
            int(panel_df.iloc[i]["pos"]),
            str(panel_df.iloc[i]["ref"]),
            str(panel_df.iloc[i]["alt"]),
        )
        for i in range(len(panel_df))
    }

    vep_results: dict[tuple[str, int, str, str], dict[str, Any]] = {}
    batch_size = 20
    for start in range(0, len(variants_payload), batch_size):
        chunk = variants_payload[start:start + batch_size]
        data = None
        for attempt in range(4):
            try:
                resp = requests.post(url, headers=headers, json={"variants": chunk}, timeout=60)
                if resp.status_code in (429, 502, 503, 504):
                    time.sleep(2 ** attempt)
                    continue
                resp.raise_for_status()
                data = resp.json()
                break
            except Exception as exc:
                if attempt == 3:
                    raise RuntimeError(f"Ensembl VEP batch failed: {exc}") from exc
                time.sleep(2 ** attempt)

        for item in data or []:
            inp = item.get("input", "")
            key = input_to_key.get(inp)
            if key is None:
                # Fallback match by coords
                chrom = f"chr{str(item.get('seq_region_name', '')).lstrip('chr')}"
                pos = int(item.get("start", -1))
                allele_str = item.get("allele_string", "")
                parts = allele_str.split("/")
                if len(parts) == 2:
                    key = (chrom, pos, parts[0], parts[1])
            if key is None:
                continue

            gene_target = panel_df.loc[
                (panel_df["chrom"] == key[0]) & (panel_df["pos"] == key[1]), "gene_symbol"
            ].iloc[0]

            tcs = item.get("transcript_consequences", [])
            chosen = None
            # Prefer canonical transcript matching target gene symbol
            for tc in tcs:
                if tc.get("gene_symbol") == gene_target and tc.get("canonical") == 1:
                    chosen = tc
                    break
            if chosen is None:
                for tc in tcs:
                    if tc.get("gene_symbol") == gene_target and tc.get("alphamissense"):
                        chosen = tc
                        break
            if chosen is None and tcs:
                chosen = tcs[0]

            if chosen:
                am_obj = chosen.get("alphamissense") or {}
                vep_results[key] = {
                    "vep_gene": chosen.get("gene_symbol"),
                    "vep_transcript": chosen.get("transcript_id"),
                    "vep_consequence": ",".join(chosen.get("consequence_terms", [])),
                    "vep_amino_acids": chosen.get("amino_acids"),
                    "vep_protein_pos": chosen.get("protein_start"),
                    "vep_am_score": am_obj.get("am_pathogenicity"),
                    "vep_am_class": am_obj.get("am_class"),
                    "vep_revel": chosen.get("revel"),
                    "vep_cadd_phred": chosen.get("cadd_phred"),
                    "vep_sift_score": chosen.get("sift_score"),
                    "vep_polyphen_score": chosen.get("polyphen_score"),
                }

    print(f"[OK] Ensembl VEP returned annotations for {len(vep_results)} / {len(panel_df)} variants")
    return vep_results


def interpret_acmg_variant(row: dict[str, Any]) -> dict[str, Any]:
    """Combine ClinGen SVI 2025 AlphaMissense points + population frequency + gene-specific caveats."""
    score = row.get("am_pathogenicity")
    cg_label, cg_pts = classify_clingen_svi_2025(score)
    dm_class = classify_deepmind_default(score)
    af = row.get("gnomad_af_max")
    gene = row.get("gene_symbol", "")
    aa_pos = int(row.get("aa_pos", -1))

    pop_criteria = []
    pop_pts = 0
    if af is not None and np.isfinite(af):
        if af > 0.05:
            pop_criteria.append("BA1(Stand-alone)")
            pop_pts -= 8
        elif af > 0.01:
            pop_criteria.append("BS1(-4)")
            pop_pts -= 4
        elif af < 1e-4:
            pop_criteria.append("PM2_Supp(+1)")
            pop_pts += 1
    else:
        pop_criteria.append("PM2_Supp_absent(+1)")
        pop_pts += 1

    flags = []
    if gene in ONCOGENES_GOF:
        if aa_pos in GOF_HOTSPOTS.get(gene, set()):
            flags.append("ONCOGENE_GOF_HOTSPOT")
        else:
            if score is not None and score > 0.564:
                flags.append("CAUTION_GOF_TRAP_NON_HOTSPOT")
            else:
                flags.append("ONCOGENE_GOF_CONTEXT")
    if gene in CAUTION_GENES:
        if 268 <= aa_pos <= 471:
            flags.append("POLE_EXONUCLEASE_DOMAIN")
        else:
            flags.append("CAUTION_POLE_OUTSIDE_ED_OR_HIGH_RMSD")

    if gene == "GCK" and row.get("protein_variant") == "T65I":
        flags.append("KNOWN_ALLOSTERIC_GOF_MISS_RISK")

    # Simplified illustrative ACMG Bayesian point sum (NOT a diagnostic call!)
    total_pts = cg_pts + pop_pts
    if "BA1(Stand-alone)" in pop_criteria:
        prelim = "Benign (BA1 stand-alone)"
    elif total_pts >= 10:
        prelim = "Pathogenic (illustrative)"
    elif total_pts >= 6:
        prelim = "Likely pathogenic (illustrative)"
    elif total_pts <= -7:
        prelim = "Benign (illustrative)"
    elif total_pts <= -1:
        prelim = "Likely benign (illustrative)"
    else:
        prelim = "VUS (needs functional/segregation evidence)"

    return {
        "dm_class_recomputed": dm_class,
        "clingen_svi_2025_tier": cg_label,
        "clingen_bayes_pts": cg_pts,
        "pop_criteria": ";".join(pop_criteria),
        "pop_bayes_pts": pop_pts,
        "combined_insilico_pop_pts": total_pts,
        "prelim_acmg_note": prelim,
        "clinical_caveat_flags": ";".join(flags) if flags else "NONE",
    }


def main() -> None:
    print("=== STEP 2: VCF ANNOTATION (LOCAL + LIVE ENSEMBL VEP) & ACMG/CLINGEN INTERPRETATION ===")
    df_am = pd.read_parquet(TARGET_PARQUET_PATH)
    df_cv = pd.read_parquet(CLINVAR_PARQUET_PATH)

    panel_df = build_clinical_vcf_panel(df_am, df_cv)
    vep_map = query_ensembl_vep_batch(panel_df)

    # Enrich with VEP + ClinVar + interpretation
    rows_out: list[dict[str, Any]] = []
    for r in panel_df.to_dict(orient="records"):
        key = (str(r["chrom"]), int(r["pos"]), str(r["ref"]), str(r["alt"]))
        vep_info = vep_map.get(key, {})
        merged = {**r, **vep_info}
        interp = interpret_acmg_variant(merged)
        merged.update(interp)
        if merged.get("vep_am_score") is not None and merged.get("am_pathogenicity") is not None:
            merged["local_minus_vep_am"] = round(float(merged["am_pathogenicity"]) - float(merged["vep_am_score"]), 6)
        else:
            merged["local_minus_vep_am"] = None
        rows_out.append(merged)

    out_df = pd.DataFrame(rows_out)
    out_df.to_csv(CSV_OUT_PATH, index=False, encoding="utf-8-sig")
    print(f"[OK] Saved {CSV_OUT_PATH.name} ({len(out_df)} variants)")

    # Concordance audit: Local Zenodo vs Ensembl VEP AlphaMissense.pm
    both = out_df.dropna(subset=["am_pathogenicity", "vep_am_score"])
    if len(both) >= 2:
        diffs = np.abs(both["am_pathogenicity"].astype(float) - both["vep_am_score"].astype(float))
        pearson_r = float(np.corrcoef(both["am_pathogenicity"].astype(float), both["vep_am_score"].astype(float))[0, 1])
        concordance = {
            "n_panel_variants": int(len(out_df)),
            "n_vep_matched": int(len(both)),
            "max_abs_diff": round(float(diffs.max()), 6),
            "mean_abs_diff": round(float(diffs.mean()), 6),
            "pearson_r": round(pearson_r, 8),
            "exact_match_within_1e3": int((diffs <= 1e-3).sum()),
        }
    else:
        concordance = {
            "n_panel_variants": int(len(out_df)),
            "n_vep_matched": int(len(both)),
        }
    CONCORDANCE_JSON_PATH.write_text(json.dumps(concordance, indent=2), encoding="utf-8")
    print("[CONCORDANCE] Local Zenodo vs. Ensembl VEP API:", json.dumps(concordance))

    # Write annotated VCF
    vcf_lines = [
        "##fileformat=VCFv4.2",
        "##reference=GRCh38/hg38",
        "##source=AlphaMissense_Clinical_Panel_Lab (Zenodo_10813168 + Ensembl_VEP_REST)",
        '##INFO=<ID=GENE,Number=1,Type=String,Description="HGNC gene symbol">',
        '##INFO=<ID=PVAR,Number=1,Type=String,Description="Canonical protein substitution">',
        '##INFO=<ID=AM_LOCAL,Number=1,Type=Float,Description="AlphaMissense score from Zenodo 10813168">',
        '##INFO=<ID=AM_VEP,Number=1,Type=Float,Description="AlphaMissense score from Ensembl VEP REST API">',
        '##INFO=<ID=AM_DM_CLASS,Number=1,Type=String,Description="DeepMind default threshold class">',
        '##INFO=<ID=CLINGEN_SVI,Number=1,Type=String,Description="ClinGen SVI 2025 calibrated tier (Bergquist 2025)">',
        '##INFO=<ID=CLINGEN_PTS,Number=1,Type=Integer,Description="ClinGen SVI 2025 Bayesian evidence points">',
        '##INFO=<ID=REVEL,Number=1,Type=Float,Description="REVEL score from Ensembl VEP">',
        '##INFO=<ID=CADD_PHRED,Number=1,Type=Float,Description="CADD PHRED score from Ensembl VEP">',
        '##INFO=<ID=GNOMAD_AF,Number=1,Type=Float,Description="Max gnomAD exome/genome allele frequency">',
        '##INFO=<ID=CLINVAR,Number=1,Type=String,Description="ClinVar grouped significance from MyVariant.info">',
        '##INFO=<ID=ACMG_PRELIM,Number=1,Type=String,Description="Illustrative ACMG note (in silico + pop AF only)">',
        '##INFO=<ID=CAVEAT,Number=1,Type=String,Description="Gene-specific clinical caveat flags">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    ]
    for r in out_df.to_dict(orient="records"):
        def fmt_f(x: Any) -> str:
            return f"{float(x):.4f}" if x is not None and np.isfinite(x) else "."
        def fmt_af(x: Any) -> str:
            return f"{float(x):.3e}" if x is not None and np.isfinite(x) else "."
        def fmt_s(x: Any) -> str:
            s = str(x) if x is not None and str(x) not in ("", "nan", "None") else "."
            return s.replace(" ", "_").replace(";", ",")

        info_parts = [
            f"GENE={fmt_s(r.get('gene_symbol'))}",
            f"PVAR={fmt_s(r.get('protein_variant'))}",
            f"AM_LOCAL={fmt_f(r.get('am_pathogenicity'))}",
            f"AM_VEP={fmt_f(r.get('vep_am_score'))}",
            f"AM_DM_CLASS={fmt_s(r.get('dm_class_recomputed'))}",
            f"CLINGEN_SVI={fmt_s(r.get('clingen_svi_2025_tier'))}",
            f"CLINGEN_PTS={int(r.get('clingen_bayes_pts', 0))}",
            f"REVEL={fmt_f(r.get('vep_revel'))}",
            f"CADD_PHRED={fmt_f(r.get('vep_cadd_phred'))}",
            f"GNOMAD_AF={fmt_af(r.get('gnomad_af_max'))}",
            f"CLINVAR={fmt_s(r.get('clinvar_group'))}",
            f"ACMG_PRELIM={fmt_s(r.get('prelim_acmg_note'))}",
            f"CAVEAT={fmt_s(r.get('clinical_caveat_flags'))}",
        ]
        vcf_lines.append(
            f"{r['chrom']}\t{int(r['pos'])}\t{r['variant_id']}\t{r['ref']}\t{r['alt']}\t.\tPASS\t{';'.join(info_parts)}"
        )

    VCF_OUT_PATH.write_text("\n".join(vcf_lines) + "\n", encoding="utf-8")
    print(f"[OK] Wrote {VCF_OUT_PATH.name}")
    print("\n--- SAMPLE OUTPUT PREVIEW ---")
    cols_show = ["variant_id", "am_pathogenicity", "vep_am_score", "dm_class_recomputed", "clingen_svi_2025_tier", "clinvar_group", "clinical_caveat_flags"]
    print(out_df[cols_show].head(12).to_string(index=False))
    print("=== STEP 2 COMPLETE ===")


if __name__ == "__main__":
    main()
