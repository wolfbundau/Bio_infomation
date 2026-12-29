"""
Step 4: Build a clean, well-documented, Colab- and local-compatible Jupyter Notebook
(AlphaMissense_Variant_Annotation_Lab.ipynb), execute it end-to-end, and export
AlphaMissense_Lab_Report.html.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import nbformat as nbf

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__file__).resolve().parent.parent
NB_PATH = ROOT / "AlphaMissense_Variant_Annotation_Lab.ipynb"
HTML_PATH = ROOT / "AlphaMissense_Lab_Report.html"


def build_notebook() -> nbf.NotebookNode:
    nb = nbf.v4.new_notebook()
    nb.metadata = {
        "kernelspec": {
            "display_name": "Python 3",
            "language": "python",
            "name": "python3",
        },
        "language_info": {
            "name": "python",
            "version": "3.11",
        },
        "colab": {
            "name": "AlphaMissense_Variant_Annotation_Lab.ipynb",
            "provenance": [],
        },
    }

    cells = []

    def md(text: str):
        cells.append(nbf.v4.new_markdown_cell(text.strip() + "\n"))

    def code(src: str):
        cells.append(nbf.v4.new_code_cell(src.strip() + "\n"))

    md("""
# Thực hành Chuyên sâu Google AlphaMissense: Chú giải & Diễn giải Biến thể Lâm sàng (Variant Annotation & Interpretation)

**Môn học:** Tin sinh học (2026.1) — Thực hành tương thích **Google Colab** & **Lab cá nhân (Local Python)**

### Mục tiêu bài Lab
1. **Phân tích toàn bộ kho dữ liệu chính thức Zenodo 10813168** (`AlphaMissense_hg38.tsv.gz`, ~71,7 triệu SNV missense người) và đối chiếu trực tiếp hai hệ ngưỡng:
   - Ngưỡng mặc định **DeepMind** (`< 0,34` / `0,34–0,564` / `> 0,564`).
   - Ngưỡng hiệu chuẩn lâm sàng **ClinGen SVI 2025** (*Bergquist et al., Genetics in Medicine 2025, Table 1*).
2. **Xây dựng & chạy Pipeline chú giải VCF thực tế (hg38)** đối chiếu chéo 2 nguồn độc lập:
   - Tra cứu cục bộ từ `AlphaMissense_hg38.tsv.gz`.
   - Gọi trực tiếp **Ensembl VEP REST API** (`AlphaMissense=1&CADD=1&REVEL=1&canonical=1`).
   - Kết hợp diễn giải sơ bộ theo khung **ACMG/AMP + ClinGen SVI 2025** kèm cờ cảnh báo sinh học.
3. **Kiểm chứng định lượng trên ClinVar hg38 thực tế** (so sánh `AlphaMissense` với `REVEL`, `CADD`, `PolyPhen-2`, `SIFT` qua `auROC`, `auPRC`, `Sensitivity`, `Specificity`, `PPV`, `NPV`, `LR+`).
4. **Thực nghiệm phản biện & giới hạn sinh học:**
   - Tác động của chuẩn ClinGen SVI 2025 lên phân loại `VUS`.
   - **Bẫy Oncogene Gain-of-Function (GoF)** trên `KRAS`, `IDH1`, `EGFR`.
   - Đối chiếu cơ chế trên `GCK` (`D205` lõi xúc tác LoF vs. `T65I` dị lập thể GoF).
   - Hồ sơ theo vị trí trên 3 gene sửa chữa DNA: `BRCA1`, `POLE`, `ATM`.
   - Giải thích toán học vì sao **độ nhạy cao (`92%`) vẫn có thể cho `NPV = 53%`** khi *prevalence* biến thể gây bệnh cao.
""")

    md("## Phần 1. Thiết lập môi trường (Tự nhận diện Google Colab / Lab cá nhân)")

    code("""
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from IPython.display import display, Image

# Tự động nhận diện môi trường Google Colab
IN_COLAB = "google.colab" in sys.modules
print(f"Môi trường chạy: {'Google Colab' if IN_COLAB else 'Lab cá nhân (Local)'}")

if IN_COLAB:
    # Trên Colab, cài thêm gói cần thiết (nếu chưa có) và tải dữ liệu từ Zenodo nếu chưa có cache
    import subprocess
    subprocess.run([sys.executable, "-m", "pip", "install", "-q", "pyarrow", "scikit-learn", "seaborn", "requests"], check=True)
    LAB_ROOT = Path("/content/alphamissense_lab")
    LAB_ROOT.mkdir(parents=True, exist_ok=True)
    DATA_DIR = LAB_ROOT / "data"
    OUT_DIR = LAB_ROOT / "outputs"
    DATA_DIR.mkdir(exist_ok=True)
    OUT_DIR.mkdir(exist_ok=True)
    # Lưu ý: Nếu chạy trên Colab từ đầu, tải tệp AlphaMissense_hg38.tsv.gz (~643 MB) bằng:
    # !wget -nc -O /content/alphamissense_lab/data/AlphaMissense_hg38.tsv.gz "https://zenodo.org/api/records/10813168/files/AlphaMissense_hg38.tsv.gz/content"
    # rồi chạy các script src/01_download_and_extract.py -> 02 -> 03.
else:
    LAB_ROOT = Path.cwd()
    if not (LAB_ROOT / "outputs").exists() and (LAB_ROOT / "alphamissense_lab" / "outputs").exists():
        LAB_ROOT = LAB_ROOT / "alphamissense_lab"
    DATA_DIR = LAB_ROOT / "data"
    OUT_DIR = LAB_ROOT / "outputs"

print("LAB_ROOT:", LAB_ROOT)
print("Dữ liệu trong data/:", sorted(p.name for p in DATA_DIR.glob("*") if p.is_file()))
print("Kết quả trong outputs/:", sorted(p.name for p in OUT_DIR.glob("*") if p.is_file()))
""")

    md("""
## Phần 2. Phân tích toàn Proteome người (~71,7 triệu SNV missense)

Đọc kết quả quét streaming toàn bộ tệp chính thức **`AlphaMissense_hg38.tsv.gz`** (Zenodo `10813168`) và đối chiếu tỷ lệ phân loại giữa **ngưỡng mặc định DeepMind** (`0,34 / 0,564`) và **ngưỡng hiệu chuẩn ClinGen SVI 2025** (`0,169 / 0,792 / 0,990`).
""")

    code("""
proto = json.loads((OUT_DIR / "proteome_wide_summary.json").read_text(encoding="utf-8"))

print(f"Nguồn dữ liệu          : {proto['source']}")
print(f"Tổng số SNV missense   : {proto['total_snvs']:,}")
print(f"Số UniProt ID duy nhất : {proto['unique_uniprot_ids']:,}")
print(f"Số transcript chuẩn    : {proto['unique_transcripts']:,}")
print(f"Điểm TB / Trung vị     : {proto['approx_mean_score']:.4f} / {proto['approx_median_score']:.3f}")

dm = proto["deepmind_thresholds"]
cg = proto["clingen_svi_2025_thresholds"]

comp_df = pd.DataFrame([
    {
        "Hệ ngưỡng": "DeepMind Default (0.34 / 0.564)",
        "Lành tính / BP4": f"{dm['counts']['likely_benign']:,} ({dm['fractions']['likely_benign']*100:.2f}%)",
        "Chưa rõ (Ambig./Indet.)": f"{dm['counts']['ambiguous']:,} ({dm['fractions']['ambiguous']*100:.2f}%)",
        "Gây bệnh / PP3": f"{dm['counts']['likely_pathogenic']:,} ({dm['fractions']['likely_pathogenic']*100:.2f}%)",
        "Độ phủ phân loại tự tin": f"{dm['confident_fraction']*100:.2f}%",
    },
    {
        "Hệ ngưỡng": "ClinGen SVI 2025 (0.169 / 0.792)",
        "Lành tính / BP4": f"{int(cg['counts']['BP4_strong_m3']+cg['counts']['BP4_moderate_m2']+cg['counts']['BP4_supporting_m1']):,} ({cg['bp4_any_fraction']*100:.2f}%)",
        "Chưa rõ (Ambig./Indet.)": f"{cg['counts']['Indeterminate_0']:,} ({cg['fractions']['Indeterminate_0']*100:.2f}%)",
        "Gây bệnh / PP3": f"{int(cg['counts']['PP3_supporting_p1']+cg['counts']['PP3_moderate_p2']+cg['counts']['PP3_p3']+cg['counts']['PP3_strong_p4']):,} ({cg['pp3_any_fraction']*100:.2f}%)",
        "Độ phủ phân loại tự tin": f"{cg['confident_fraction']*100:.2f}%",
    },
])
display(comp_df)

# Chi tiết 8 bậc ClinGen SVI 2025 trên toàn proteome
cg_detail = pd.DataFrame([
    {"Bậc ClinGen SVI 2025": k, "Số SNV": v, "Tỷ lệ (%)": round(cg["fractions"][k] * 100, 3)}
    for k, v in cg["counts"].items()
])
display(cg_detail)
""")

    code("""
display(Image(filename=str(OUT_DIR / "fig1_proteome_distribution_thresholds.png"), width=900))
""")

    md("""
## Phần 3. Pipeline Chú giải VCF (Local Zenodo + Live Ensembl VEP API) & Diễn giải ACMG/AMP

Trong phần này, ta kiểm tra tệp VCF lâm sàng thực tế (`sample_clinical_panel.vcf`) gồm các biến thể kinh điển được nhắc tới trong báo cáo:
- **`GCK`**: `D205` (lõi xúc tác LoF) vs. `T65I` (vùng dị lập thể GoF).
- **`BRCA1`**: `D96E` (ca nhạy PARP trong *Yazaki 2025*), `C61G`, đối chứng `Benign/LB` & `VUS`.
- **`ATM`**: `E158K` (ca kiểm soát u > 5 năm sau xạ trị trong *Yazaki 2025*).
- **`POLE`**: các hotspot sửa sai (`P286R`, `V411L`, `E277Q`, `S461P`) + biến thể ngoài vùng exonuclease.
- **`KRAS` / `IDH1` / `EGFR`**: các hotspot GoF + biến thể không phải hotspot nhưng bị chấm điểm cao (bẫy GoF).
- **`TP53`, `BRCA2`, `PALB2`**: đối chứng gây bệnh & lành tính chuẩn.

Đồng thời đối chiếu độ trùng khớp tuyệt đối giữa **tra cứu cục bộ Zenodo** và **plugin `AlphaMissense.pm` chạy trực tiếp qua Ensembl VEP REST API**.
""")

    code("""
conc = json.loads((OUT_DIR / "local_vs_vep_concordance.json").read_text(encoding="utf-8"))
print("=== KIỂM CHỨNG ĐỐI CHIẾU: LOCAL ZENODO vs. LIVE ENSEMBL VEP REST API ===")
for k, v in conc.items():
    print(f"  {k:25s}: {v}")

panel_df = pd.read_csv(OUT_DIR / "clinical_interpretation_table.csv")
cols_show = [
    "variant_id", "chrom", "pos", "ref", "alt",
    "am_pathogenicity", "vep_am_score", "dm_class_recomputed",
    "clingen_svi_2025_tier", "clingen_bayes_pts",
    "vep_revel", "vep_cadd_phred", "gnomad_af_max",
    "clinvar_group", "clinical_caveat_flags",
]
display(panel_df[cols_show])

print("\\n=== TRÍCH ĐOẠN TỆP VCF ĐÃ CHÚ GIẢI (sample_clinical_panel.annotated.vcf) ===")
vcf_lines = (OUT_DIR / "sample_clinical_panel.annotated.vcf").read_text(encoding="utf-8").splitlines()
for line in vcf_lines[:24]:
    print(line)
""")

    md("""
## Phần 4. Benchmark thực nghiệm trên ClinVar hg38 & Hiệu chuẩn ClinGen SVI 2025

Đánh giá hiệu năng thực tế của **AlphaMissense** so với `REVEL`, `CADD`, `PolyPhen-2` và `SIFT` trên toàn bộ biến thể **ClinVar hg38 (`Pathogenic/LP` vs. `Benign/LB`)** thu thập từ `MyVariant.info` trên 10 gene lâm sàng.
""")

    code("""
metrics_df = pd.read_csv(OUT_DIR / "clinvar_benchmark_metrics.csv")
display(metrics_df)
display(Image(filename=str(OUT_DIR / "fig2_clinvar_roc_prc_benchmark.png"), width=950))
""")

    md("### 4.1. Phân bố điểm ClinVar (`P/LP`, `B/LB`, `VUS`) & tỷ số khả dĩ thực nghiệm ($LR^+$) theo bậc ClinGen SVI 2025")

    code("""
cal_df = pd.read_csv(OUT_DIR / "clingen_vs_deepmind_calibration.csv")
display(cal_df)
display(Image(filename=str(OUT_DIR / "fig3_clingen_calibration_vus.png"), width=950))
""")

    md("""
## Phần 5. Phân tích phản biện: Bẫy Oncogene GoF, Hiệu năng theo Gene, Prevalence–NPV & Hồ sơ cấu trúc

Các thí nghiệm dưới đây kiểm chứng trực tiếp các hạn chế cốt lõi của AlphaMissense đã nêu trong báo cáo đọc hiểu:
1. **Bẫy Oncogene GoF:** Tỷ lệ SNV missense toàn gene bị gán cờ `likely_pathogenic` (`> 0,564`) và `PP3` (`≥ 0,792`) so với tỷ lệ vị trí hotspot GoF kinh điển trên `KRAS`, `IDH1`, `EGFR`.
2. **Độ chính xác phụ thuộc từng gene** (`auROC` riêng từng gene trên ClinVar).
3. **Giải thích thống kê cho `NPV = 53%`** trong *Kurtovic-Kozaric et al. (2024)* qua đường cong `Prevalence vs. NPV`.
4. **Bản đồ nhiệt đột biến bão hòa `KRAS` (codon 1–70) & Hồ sơ `GCK` (`D205` vs `T65I`)**.
5. **Hồ sơ dọc chuỗi 3 gene sửa chữa DNA (`BRCA1`, `POLE`, `ATM`)**.
""")

    code("""
sat_df = pd.read_csv(OUT_DIR / "gene_saturation_summary.csv")
display(sat_df)
display(Image(filename=str(OUT_DIR / "fig4_oncogene_gof_trap_and_gene_bias.png"), width=980))
""")

    code("""
display(Image(filename=str(OUT_DIR / "fig5_saturation_heatmaps_kras_gck.png"), width=960))
display(Image(filename=str(OUT_DIR / "fig6_ddr_positional_profiles.png"), width=960))
""")

    md("""
## Kết luận & Bài học thực hành

- **Trùng khớp dữ liệu:** Tra cứu cục bộ từ `AlphaMissense_hg38.tsv.gz` (Zenodo 10813168) và `Ensembl VEP REST API` cho kết quả **nhất quán hoàn toàn** (`Pearson r ≈ 1.000`).
- **Kỷ luật hiệu chuẩn:** Không bao giờ dùng trực tiếp nhãn `likely_pathogenic (> 0,564)` của DeepMind làm tiêu chí lâm sàng `PP3`. Phải chuyển sang ngưỡng hiệu chuẩn **ClinGen SVI 2025 (`≥ 0,792` cho `PP3 Supporting`, `≥ 0,990` cho `PP3 Strong`; `≤ 0,169` cho `BP4 Supporting`)**.
- **Nhận thức giới hạn sinh học:** AlphaMissense phản ánh áp lực chọn lọc tiến hóa và ngữ cảnh cấu trúc của chuỗi gốc (nghiêng về `LoF`), không thay thế được bằng chứng chức năng, tần số quần thể, phả hệ hay kiểm chứng riêng theo từng gene (đặc biệt trên oncogene `GoF` như `KRAS`, `IDH1`, `EGFR` và gene `POLE`).
- **Cách chạy lại trên Google Colab:** Tải tệp `AlphaMissense_Variant_Annotation_Lab.ipynb` lên [Google Colab](https://colab.research.google.com/), chạy ô cài đặt đầu tiên kèm `src/01_download_and_extract.py` → `02` → `03` (mất khoảng 3–6 phút trên Colab CPU để tải 643 MB và quét toàn bộ ~71,7 triệu SNV).
""")

    nb.cells = cells
    return nb


def main() -> None:
    print("=== STEP 4: BUILD, EXECUTE & EXPORT COLAB-READY NOTEBOOK ===")
    nb = build_notebook()
    nbf.write(nb, NB_PATH)
    print(f"[OK] Wrote {NB_PATH.name} ({len(nb.cells)} cells)")

    # Execute notebook in-place
    exec_cmd = [
        sys.executable, "-m", "jupyter", "nbconvert",
        "--to", "notebook", "--execute", "--inplace",
        "--ExecutePreprocessor.timeout=600",
        str(NB_PATH),
    ]
    print("[RUN] Executing notebook ...")
    res = subprocess.run(exec_cmd, cwd=str(ROOT), check=False, capture_output=True, text=True, encoding="utf-8", errors="replace")
    if res.returncode != 0:
        print("STDOUT:", res.stdout[-2000:])
        print("STDERR:", res.stderr[-2000:])
        raise RuntimeError(f"Notebook execution failed (rc={res.returncode})")
    print(f"[OK] Executed {NB_PATH.name} successfully")

    # Export self-contained HTML (embed images!)
    html_cmd = [
        sys.executable, "-m", "jupyter", "nbconvert",
        "--to", "html", "--embed-images",
        "--output", str(HTML_PATH.name),
        "--output-dir", str(ROOT),
        str(NB_PATH),
    ]
    print("[EXPORT] Exporting HTML with embedded images ...")
    res2 = subprocess.run(html_cmd, cwd=str(ROOT), check=False, capture_output=True, text=True, encoding="utf-8", errors="replace")
    if res2.returncode != 0:
        # Retry without --embed-images if older nbconvert doesn't support it
        html_cmd_fb = [
            sys.executable, "-m", "jupyter", "nbconvert",
            "--to", "html",
            "--output", str(HTML_PATH.name),
            "--output-dir", str(ROOT),
            str(NB_PATH),
        ]
        res3 = subprocess.run(html_cmd_fb, cwd=str(ROOT), check=False, capture_output=True, text=True, encoding="utf-8", errors="replace")
        if res3.returncode != 0:
            print("STDERR:", res3.stderr[-2000:])
            raise RuntimeError(f"HTML export failed (rc={res3.returncode})")
    print(f"[OK] Exported {HTML_PATH.name} ({HTML_PATH.stat().st_size / 1e6:.2f} MB)")

    # Verify zero cell errors
    nb_done = nbf.read(NB_PATH, as_version=4)
    errors = []
    for idx, c in enumerate(nb_done.cells):
        if c.cell_type == "code":
            for out in c.get("outputs", []):
                if out.get("output_type") == "error":
                    errors.append((idx, out.get("ename"), out.get("evalue")))
    if errors:
        raise RuntimeError(f"Notebook has execution errors: {errors}")
    print("[AUDIT] Verified 0 error outputs across all notebook cells.")
    print("=== STEP 4 COMPLETE ===")


if __name__ == "__main__":
    main()
