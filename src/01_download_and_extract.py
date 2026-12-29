"""
Step 1: Download official AlphaMissense datasets (Zenodo 10813168),
compute exact proteome-wide statistics & histograms (streaming, low RAM),
extract full saturation mutagenesis maps for 10 clinical target genes,
and fetch real ClinVar + dbNSFP + gnomAD hg38 variants via MyVariant.info.
"""

from __future__ import annotations

import gzip
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests

# Ensure UTF-8 output on Windows consoles
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
OUT_DIR = ROOT / "outputs"
DATA_DIR.mkdir(parents=True, exist_ok=True)
OUT_DIR.mkdir(parents=True, exist_ok=True)

TARGET_GENES = [
    "BRCA1", "BRCA2", "PALB2", "ATM", "POLE",
    "TP53", "GCK", "KRAS", "IDH1", "EGFR",
]

ZENODO_GENE_URL = "https://zenodo.org/api/records/10813168/files/AlphaMissense_gene_hg38.tsv.gz/content"
ZENODO_HG38_URL = "https://storage.googleapis.com/dm_alphamissense/AlphaMissense_hg38.tsv.gz"
ZENODO_HG38_FALLBACK_URL = "https://zenodo.org/api/records/10813168/files/AlphaMissense_hg38.tsv.gz/content"
EXPECTED_HG38_MD5 = "9fd167735f16a1b87da6eb3e4c25fcb5"
GENE_GZ_PATH = DATA_DIR / "AlphaMissense_gene_hg38.tsv.gz"
HG38_GZ_PATH = DATA_DIR / "AlphaMissense_hg38.tsv.gz"
UNIPROT_MAP_PATH = DATA_DIR / "gene_uniprot_map.json"
TARGET_PARQUET_PATH = DATA_DIR / "target_genes_am_hg38.parquet"
CLINVAR_PARQUET_PATH = DATA_DIR / "clinvar_10genes_hg38.parquet"
PROTEOME_JSON_PATH = OUT_DIR / "proteome_wide_summary.json"

AA_RE = re.compile(r"^([A-Z])(\d+)([A-Z])$")


import hashlib


def verify_md5(path: Path, expected_md5: str) -> None:
    print(f"[CHECK] Verifying MD5 for {path.name} ...")
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    actual = h.hexdigest()
    if actual != expected_md5:
        raise RuntimeError(f"MD5 mismatch for {path.name}: got {actual}, expected {expected_md5}")
    print(f"[OK] {path.name} MD5 verified: {actual}")


def download_file_curl(url: str, dest: Path, min_bytes: int) -> None:
    if dest.exists() and dest.stat().st_size >= min_bytes:
        print(f"[SKIP] {dest.name} already downloaded ({dest.stat().st_size / 1e6:.2f} MB)")
        return
    print(f"[DOWNLOAD] {dest.name} from {url} ...")
    cmd = [
        "curl.exe", "-L", "-C", "-", "--retry", "5", "--retry-delay", "5",
        "-sS", "-o", str(dest), url,
    ]
    res = subprocess.run(cmd, check=False)
    if res.returncode != 0 or not dest.exists() or dest.stat().st_size < min_bytes:
        size = dest.stat().st_size if dest.exists() else 0
        raise RuntimeError(
            f"Failed downloading {dest.name}: rc={res.returncode}, size={size} bytes (expected >= {min_bytes})"
        )
    print(f"[OK] Downloaded {dest.name}: {dest.stat().st_size / 1e6:.2f} MB")


def verify_gzip_quick(path: Path) -> None:
    print(f"[CHECK] Verifying gzip integrity for {path.name} ...")
    with gzip.open(path, "rb") as f:
        # Read first chunk to verify valid header
        chunk = f.read(65536)
        if not chunk:
            raise RuntimeError(f"{path.name} appears empty!")
    print(f"[OK] {path.name} gzip header OK ({path.stat().st_size / 1e6:.2f} MB)")


# Canonical reviewed human UniProt accessions (prevents gene synonym collisions like MAP4K2/GCK)
PINNED_UNIPROT_IDS: dict[str, str] = {
    "BRCA1": "P38398",
    "BRCA2": "P51587",
    "PALB2": "Q86YC2",
    "ATM": "Q13315",
    "POLE": "Q07864",
    "TP53": "P04637",
    "GCK": "P35557",
    "KRAS": "P01116",
    "IDH1": "O75874",
    "EGFR": "P00533",
}


def fetch_uniprot_map(genes: list[str]) -> dict[str, dict[str, Any]]:
    if UNIPROT_MAP_PATH.exists():
        existing = json.loads(UNIPROT_MAP_PATH.read_text(encoding="utf-8"))
        if all(
            g in existing and existing[g].get("uniprot_id") == PINNED_UNIPROT_IDS.get(g, existing[g].get("uniprot_id"))
            for g in genes
        ):
            print(f"[SKIP] Loaded cached {UNIPROT_MAP_PATH.name}")
            return existing

    mapping: dict[str, dict[str, Any]] = {}
    session = requests.Session()
    for gene in genes:
        acc = PINNED_UNIPROT_IDS.get(gene)
        if acc:
            r = session.get(f"https://rest.uniprot.org/uniprotkb/{acc}.json", timeout=30)
            r.raise_for_status()
            entry = r.json()
        else:
            url = "https://rest.uniprot.org/uniprotkb/search"
            params = {
                "query": f"gene_exact:{gene} AND organism_id:9606 AND reviewed:true",
                "format": "json",
                "size": 1,
                "fields": "accession,id,protein_name,length,gene_names",
            }
            r = session.get(url, params=params, timeout=30)
            r.raise_for_status()
            results = r.json().get("results", [])
            if not results:
                raise RuntimeError(f"No reviewed human UniProt entry found for {gene}")
            entry = results[0]
            acc = entry["primaryAccession"]
        length = entry.get("sequence", {}).get("length")
        pname = (
            entry.get("proteinDescription", {})
            .get("recommendedName", {})
            .get("fullName", {})
            .get("value", "")
        )
        mapping[gene] = {
            "uniprot_id": acc,
            "entry_name": entry.get("uniProtkbId", ""),
            "protein_name": pname,
            "length_aa": length,
        }
        print(f"  {gene:6s} -> {acc:8s} ({length} aa) | {pname}")
    UNIPROT_MAP_PATH.write_text(json.dumps(mapping, indent=2, ensure_ascii=False), encoding="utf-8")
    return mapping


def stream_scan_alphamissense_hg38(uniprot_map: dict[str, dict[str, Any]]) -> None:
    """Single-pass streaming scan of AlphaMissense_hg38.tsv.gz."""
    acc_to_gene = {v["uniprot_id"]: g for g, v in uniprot_map.items()}
    print(f"[SCAN] Streaming {HG38_GZ_PATH.name} for proteome-wide stats + {len(acc_to_gene)} target genes ...")

    t0 = time.time()
    hist_bins = 100
    hist_counts = np.zeros(hist_bins, dtype=np.int64)

    dm_counts = {"likely_benign": 0, "ambiguous": 0, "likely_pathogenic": 0}
    dm_class_col_counts = {"likely_benign": 0, "ambiguous": 0, "likely_pathogenic": 0, "other": 0}
    cg_counts = {
        "BP4_strong_m3": 0,      # <= 0.070
        "BP4_moderate_m2": 0,    # 0.070 < s <= 0.099
        "BP4_supporting_m1": 0,  # 0.099 < s <= 0.169
        "Indeterminate_0": 0,    # 0.169 < s < 0.792
        "PP3_supporting_p1": 0,  # 0.792 <= s <= 0.905
        "PP3_moderate_p2": 0,    # 0.905 < s <= 0.971
        "PP3_p3": 0,             # 0.971 < s < 0.990
        "PP3_strong_p4": 0,      # >= 0.990
    }

    total_rows = 0
    unique_transcripts: set[str] = set()
    unique_uniprots: set[str] = set()
    extracted_rows: list[tuple] = []

    with gzip.open(HG38_GZ_PATH, "rt", encoding="utf-8") as fh:
        header_line = None
        for line in fh:
            if line.startswith("#CHROM"):
                header_line = line.strip()
                break
        if not header_line:
            raise RuntimeError("Could not find #CHROM header line in AlphaMissense_hg38.tsv.gz")
        print(f"  Header: {header_line}")

        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 10:
                continue
            chrom, pos_s, ref, alt, genome, uniprot_id, transcript_id, pvar, score_s, am_class = parts[:10]
            score = float(score_s)
            total_rows += 1
            unique_transcripts.add(transcript_id)
            unique_uniprots.add(uniprot_id)

            # Histogram [0.00, 0.01, ..., 1.00]
            b = int(score * 100.0)
            if b >= hist_bins:
                b = hist_bins - 1
            elif b < 0:
                b = 0
            hist_counts[b] += 1

            # DeepMind thresholds (<0.34, 0.34-0.564, >0.564)
            if score < 0.34:
                dm_counts["likely_benign"] += 1
            elif score <= 0.564:
                dm_counts["ambiguous"] += 1
            else:
                dm_counts["likely_pathogenic"] += 1

            if am_class in dm_class_col_counts:
                dm_class_col_counts[am_class] += 1
            else:
                dm_class_col_counts["other"] += 1

            # ClinGen SVI 2025 (Bergquist et al., Table 1)
            if score <= 0.070:
                cg_counts["BP4_strong_m3"] += 1
            elif score <= 0.099:
                cg_counts["BP4_moderate_m2"] += 1
            elif score <= 0.169:
                cg_counts["BP4_supporting_m1"] += 1
            elif score < 0.792:
                cg_counts["Indeterminate_0"] += 1
            elif score <= 0.905:
                cg_counts["PP3_supporting_p1"] += 1
            elif score <= 0.971:
                cg_counts["PP3_moderate_p2"] += 1
            elif score < 0.990:
                cg_counts["PP3_p3"] += 1
            else:
                cg_counts["PP3_strong_p4"] += 1

            gene = acc_to_gene.get(uniprot_id)
            if gene is not None:
                m = AA_RE.match(pvar)
                if m:
                    aa_ref, aa_pos_s, aa_alt = m.group(1), m.group(2), m.group(3)
                    aa_pos = int(aa_pos_s)
                else:
                    aa_ref, aa_pos, aa_alt = "", -1, ""
                extracted_rows.append((
                    gene, chrom, int(pos_s), ref, alt, genome,
                    uniprot_id, transcript_id, pvar, aa_ref, aa_pos, aa_alt,
                    score, am_class,
                ))

            if total_rows % 10_000_000 == 0:
                elapsed = time.time() - t0
                print(f"  ... scanned {total_rows / 1e6:.1f}M rows ({elapsed:.1f}s), extracted {len(extracted_rows):,} target rows")

    elapsed = time.time() - t0
    print(f"[OK] Finished scanning {total_rows:,} SNV rows in {elapsed:.1f}s ({len(unique_uniprots):,} UniProt IDs, {len(unique_transcripts):,} transcripts)")

    # Save target genes parquet
    cols = [
        "gene_symbol", "chrom", "pos", "ref", "alt", "genome",
        "uniprot_id", "transcript_id", "protein_variant",
        "aa_ref", "aa_pos", "aa_alt", "am_pathogenicity", "am_class",
    ]
    df_target = pd.DataFrame(extracted_rows, columns=cols)
    counts_by_gene = df_target["gene_symbol"].value_counts().to_dict()
    print("[EXTRACT] Rows per target gene:")
    for g in TARGET_GENES:
        c = counts_by_gene.get(g, 0)
        print(f"  {g:6s}: {c:,} SNVs")

    df_target.to_parquet(TARGET_PARQUET_PATH, index=False)
    print(f"[OK] Saved {TARGET_PARQUET_PATH.name} ({len(df_target):,} rows)")

    # Proteome summary json
    mean_score = float(
        np.sum((np.arange(hist_bins) + 0.5) / hist_bins * hist_counts) / max(total_rows, 1)
    )
    # Also compute median from histogram
    cdf = np.cumsum(hist_counts) / max(total_rows, 1)
    med_bin = int(np.searchsorted(cdf, 0.5))
    median_approx = round((med_bin + 0.5) / hist_bins, 3)

    # Also summarize AlphaMissense_gene_hg38.tsv.gz
    gene_means_df = pd.read_csv(GENE_GZ_PATH, sep="\t", comment="#")
    gene_means_summary = {
        "n_transcripts": int(len(gene_means_df)),
        "mean_of_gene_means": float(gene_means_df["mean_am_pathogenicity"].mean()),
        "median_of_gene_means": float(gene_means_df["mean_am_pathogenicity"].median()),
    }

    summary = {
        "source": "Zenodo 10813168 (AlphaMissense_hg38.tsv.gz)",
        "total_snvs": int(total_rows),
        "unique_uniprot_ids": int(len(unique_uniprots)),
        "unique_transcripts": int(len(unique_transcripts)),
        "scan_seconds": round(elapsed, 2),
        "approx_mean_score": round(mean_score, 4),
        "approx_median_score": median_approx,
        "deepmind_thresholds": {
            "counts": dm_counts,
            "fractions": {k: round(v / total_rows, 6) for k, v in dm_counts.items()},
            "confident_fraction": round(
                (dm_counts["likely_benign"] + dm_counts["likely_pathogenic"]) / total_rows, 6
            ),
        },
        "deepmind_am_class_column": {
            "counts": dm_class_col_counts,
            "fractions": {k: round(v / total_rows, 6) for k, v in dm_class_col_counts.items()},
        },
        "clingen_svi_2025_thresholds": {
            "counts": cg_counts,
            "fractions": {k: round(v / total_rows, 6) for k, v in cg_counts.items()},
            "bp4_any_fraction": round(
                (cg_counts["BP4_strong_m3"] + cg_counts["BP4_moderate_m2"] + cg_counts["BP4_supporting_m1"]) / total_rows, 6
            ),
            "pp3_any_fraction": round(
                (cg_counts["PP3_supporting_p1"] + cg_counts["PP3_moderate_p2"] + cg_counts["PP3_p3"] + cg_counts["PP3_strong_p4"]) / total_rows, 6
            ),
            "confident_fraction": round(1.0 - cg_counts["Indeterminate_0"] / total_rows, 6),
        },
        "histogram_100bins": {
            "bin_edges": [round(i / hist_bins, 2) for i in range(hist_bins + 1)],
            "counts": [int(x) for x in hist_counts.tolist()],
        },
        "gene_summary_file": gene_means_summary,
        "target_gene_counts": {g: int(counts_by_gene.get(g, 0)) for g in TARGET_GENES},
    }
    PROTEOME_JSON_PATH.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"[OK] Saved {PROTEOME_JSON_PATH.name}")

    # Check if any gene has 0 rows
    missing = [g for g in TARGET_GENES if counts_by_gene.get(g, 0) < 1000]
    if missing:
        print(f"[WARN] Genes with <1000 extracted rows: {missing}")


def _extract_numeric_agg(val: Any, mode: str = "max") -> float | None:
    if val is None:
        return None
    nums: list[float] = []
    if isinstance(val, (int, float)):
        nums = [float(val)]
    elif isinstance(val, list):
        for x in val:
            if isinstance(x, (int, float)):
                nums.append(float(x))
            elif isinstance(x, str):
                try:
                    nums.append(float(x))
                except ValueError:
                    pass
    elif isinstance(val, str):
        try:
            nums = [float(val)]
        except ValueError:
            return None
    nums = [x for x in nums if np.isfinite(x)]
    if not nums:
        return None
    if mode == "min":
        return float(min(nums))
    if mode == "mean":
        return float(sum(nums) / len(nums))
    return float(max(nums))


def _get_nested(d: Any, keys: list[str]) -> Any:
    cur = d
    for k in keys:
        if isinstance(cur, dict):
            cur = cur.get(k)
        elif isinstance(cur, list):
            vals = []
            for item in cur:
                if isinstance(item, dict) and k in item:
                    vals.append(item[k])
            if not vals:
                return None
            cur = vals
        else:
            return None
    return cur


def _classify_clinvar_sig(rcv_obj: Any) -> tuple[str, str]:
    terms: list[str] = []
    if isinstance(rcv_obj, dict):
        sig = rcv_obj.get("clinical_significance")
        if isinstance(sig, str):
            terms.append(sig.strip())
        elif isinstance(sig, list):
            terms.extend([str(s).strip() for s in sig if s])
    elif isinstance(rcv_obj, list):
        for item in rcv_obj:
            if isinstance(item, dict):
                sig = item.get("clinical_significance")
                if isinstance(sig, str):
                    terms.append(sig.strip())
                elif isinstance(sig, list):
                    terms.extend([str(s).strip() for s in sig if s])

    norm = [t.lower() for t in terms if t]
    unique_raw = "; ".join(sorted(set(terms))) if terms else ""
    if not norm:
        return "Other", unique_raw

    has_path = any(("pathogenic" in t and "conflicting" not in t and "benign" not in t) for t in norm)
    has_ben = any(("benign" in t and "conflicting" not in t and "pathogenic" not in t) for t in norm)
    has_conflict = any("conflicting" in t for t in norm)
    has_vus = any("uncertain significance" in t for t in norm)

    if has_conflict or (has_path and has_ben):
        return "Conflicting/Other", unique_raw
    if has_path and not has_ben:
        return "Pathogenic/LP", unique_raw
    if has_ben and not has_path:
        return "Benign/LB", unique_raw
    if has_vus and not has_path and not has_ben:
        return "VUS", unique_raw
    return "Conflicting/Other", unique_raw


def fetch_clinvar_myvariant(genes: list[str]) -> None:
    print(f"[MYVARIANT] Fetching hg38 ClinVar + dbNSFP + gnomAD variants for {len(genes)} genes ...")
    base_url = "https://myvariant.info/v1/query"
    fields = ",".join([
        "chrom",
        "vcf",
        "clinvar.variant_id",
        "clinvar.rcv.clinical_significance",
        "clinvar.hgvs.protein",
        "dbnsfp.alphamissense",
        "dbnsfp.revel.score",
        "dbnsfp.sift.score",
        "dbnsfp.polyphen2.hdiv.score",
        "dbnsfp.cadd.phred",
        "gnomad_exome.af.af",
        "gnomad_genome.af.af",
        "dbnsfp.aaref",
        "dbnsfp.aaalt",
        "dbnsfp.aapos",
    ])
    session = requests.Session()
    records: list[dict[str, Any]] = []

    for gene in genes:
        query = f"clinvar.gene.symbol:{gene} AND dbnsfp.alphamissense.score:*"
        scroll_id = None
        gene_hits = 0
        expected_total = None

        while True:
            params: dict[str, Any] = {
                "q": query,
                "assembly": "hg38",
                "fields": fields,
                "fetch_all": "true",
                "size": 1000,
            }
            if scroll_id:
                params = {"scroll_id": scroll_id, "assembly": "hg38"}

            data = None
            for attempt in range(5):
                try:
                    r = session.get(base_url, params=params, timeout=45)
                    if r.status_code == 429 or r.status_code >= 500:
                        time.sleep(2 ** attempt)
                        continue
                    r.raise_for_status()
                    data = r.json()
                    break
                except Exception as exc:
                    if attempt == 4:
                        raise RuntimeError(f"MyVariant failed for {gene}: {exc}") from exc
                    time.sleep(2 ** attempt)

            if data is None:
                break
            if expected_total is None:
                expected_total = data.get("total", 0)
            hits = data.get("hits", [])
            if not hits:
                break

            for h in hits:
                vcf = h.get("vcf") or {}
                chrom_raw = str(h.get("chrom", "")).lstrip("chr")
                chrom = f"chr{chrom_raw}" if chrom_raw else ""
                pos_raw = vcf.get("position")
                ref = vcf.get("ref")
                alt = vcf.get("alt")
                if not (chrom and pos_raw and ref and alt):
                    continue
                if len(str(ref)) != 1 or len(str(alt)) != 1:
                    continue
                try:
                    pos = int(pos_raw)
                except ValueError:
                    continue

                cv = h.get("clinvar") or {}
                cv_label, cv_raw = _classify_clinvar_sig(cv.get("rcv"))
                hgvs_p = _get_nested(cv, ["hgvs", "protein"])
                if isinstance(hgvs_p, list):
                    hgvs_p_str = "; ".join(str(x) for x in hgvs_p[:3])
                elif hgvs_p is None:
                    hgvs_p_str = ""
                else:
                    hgvs_p_str = str(hgvs_p)

                db = h.get("dbnsfp") or {}
                am_score_db = _extract_numeric_agg(_get_nested(db, ["alphamissense", "score"]), "max")
                revel_score = _extract_numeric_agg(_get_nested(db, ["revel", "score"]), "max")
                sift_score = _extract_numeric_agg(_get_nested(db, ["sift", "score"]), "min")
                pp2_score = _extract_numeric_agg(_get_nested(db, ["polyphen2", "hdiv", "score"]), "max")
                cadd_phred = _extract_numeric_agg(_get_nested(db, ["cadd", "phred"]), "max")
                gn_ex = _extract_numeric_agg(_get_nested(h, ["gnomad_exome", "af", "af"]), "max")
                gn_gn = _extract_numeric_agg(_get_nested(h, ["gnomad_genome", "af", "af"]), "max")
                gnomad_af = max([x for x in [gn_ex, gn_gn] if x is not None], default=None)

                aa_ref_raw = db.get("aaref")
                aa_alt_raw = db.get("aaalt")
                aa_pos_raw = db.get("aapos")
                aa_ref = str(aa_ref_raw[0]) if isinstance(aa_ref_raw, list) and aa_ref_raw else (str(aa_ref_raw) if aa_ref_raw else "")
                aa_alt = str(aa_alt_raw[0]) if isinstance(aa_alt_raw, list) and aa_alt_raw else (str(aa_alt_raw) if aa_alt_raw else "")
                aa_pos = _extract_numeric_agg(aa_pos_raw, "min")

                records.append({
                    "myvariant_id": h.get("_id", ""),
                    "gene_symbol": gene,
                    "chrom": chrom,
                    "pos": pos,
                    "ref": str(ref),
                    "alt": str(alt),
                    "clinvar_variant_id": str(cv.get("variant_id", "")) if cv.get("variant_id") is not None else "",
                    "clinvar_group": cv_label,
                    "clinvar_raw_sig": cv_raw,
                    "clinvar_hgvs_p": hgvs_p_str,
                    "dbnsfp_aa_ref": aa_ref,
                    "dbnsfp_aa_alt": aa_alt,
                    "dbnsfp_aa_pos": int(aa_pos) if aa_pos is not None else -1,
                    "am_score_dbnsfp": am_score_db,
                    "revel_score": revel_score,
                    "sift_score": sift_score,
                    "polyphen2_hdiv_score": pp2_score,
                    "cadd_phred": cadd_phred,
                    "gnomad_exome_af": gn_ex,
                    "gnomad_genome_af": gn_gn,
                    "gnomad_af_max": gnomad_af,
                })
                gene_hits += 1

            scroll_id = data.get("_scroll_id")
            if not scroll_id or len(hits) == 0:
                break
            if expected_total and gene_hits >= expected_total:
                # One extra safeguard in case of scroll exhaustion
                break

        print(f"  {gene:6s}: fetched {gene_hits:,} SNV hits (MyVariant reported total={expected_total})")

    df_cv = pd.DataFrame(records)
    # Deduplicate by (chrom, pos, ref, alt, gene_symbol)
    df_cv = df_cv.drop_duplicates(subset=["gene_symbol", "chrom", "pos", "ref", "alt"]).reset_index(drop=True)

    # Left-join canonical Zenodo AlphaMissense scores
    df_am = pd.read_parquet(
        TARGET_PARQUET_PATH,
        columns=["gene_symbol", "chrom", "pos", "ref", "alt", "transcript_id", "protein_variant", "aa_pos", "am_pathogenicity", "am_class"],
    ).rename(columns={
        "am_pathogenicity": "am_pathogenicity_canonical",
        "am_class": "am_class_canonical",
        "transcript_id": "am_canonical_transcript",
        "protein_variant": "am_protein_variant",
        "aa_pos": "am_aa_pos",
    })
    df_am = df_am.drop_duplicates(subset=["gene_symbol", "chrom", "pos", "ref", "alt"])

    df_merged = df_cv.merge(df_am, on=["gene_symbol", "chrom", "pos", "ref", "alt"], how="left")
    # Effective AM score: canonical Zenodo preferred, fallback to dbNSFP max
    df_merged["am_score"] = df_merged["am_pathogenicity_canonical"].fillna(df_merged["am_score_dbnsfp"])

    df_merged.to_parquet(CLINVAR_PARQUET_PATH, index=False)
    print(f"[OK] Saved {CLINVAR_PARQUET_PATH.name} ({len(df_merged):,} unique SNVs)")
    print("[SUMMARY] ClinVar group counts:")
    print(df_merged["clinvar_group"].value_counts().to_string())
    matched_canon = df_merged["am_pathogenicity_canonical"].notna().sum()
    print(f"[JOIN] Matched canonical Zenodo AlphaMissense: {matched_canon:,} / {len(df_merged):,} ({matched_canon/len(df_merged)*100:.1f}%)")


def main() -> None:
    print("=== STEP 1: DOWNLOAD & EXTRACT REAL ALPHAMISSENSE + CLINVAR DATA ===")
    download_file_curl(ZENODO_GENE_URL, GENE_GZ_PATH, min_bytes=100_000)
    download_file_curl(ZENODO_HG38_URL, HG38_GZ_PATH, min_bytes=642_961_469)
    verify_md5(HG38_GZ_PATH, EXPECTED_HG38_MD5)
    verify_gzip_quick(GENE_GZ_PATH)
    verify_gzip_quick(HG38_GZ_PATH)

    uniprot_map = fetch_uniprot_map(TARGET_GENES)
    if not (TARGET_PARQUET_PATH.exists() and PROTEOME_JSON_PATH.exists()):
        stream_scan_alphamissense_hg38(uniprot_map)
    else:
        print(f"[SKIP] {TARGET_PARQUET_PATH.name} and {PROTEOME_JSON_PATH.name} already exist.")

    fetch_clinvar_myvariant(TARGET_GENES)
    print("=== STEP 1 COMPLETE ===")


if __name__ == "__main__":
    main()
