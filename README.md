# AlphaMissense Variant Annotation & Interpretation Lab

Phòng lab thực hành hoàn chỉnh (tương thích **Local Python** và **Google Colab**) phân tích kho dữ liệu chính thức **Google DeepMind AlphaMissense (`hg38`)** (~71,7 triệu SNV missense người), chú giải VCF thực tế qua **2 kênh độc lập** (`Local Zenodo/GCS` + `Live Ensembl VEP REST API`), benchmark đa công cụ trên **ClinVar hg38**, và kiểm chứng phản biện theo chuẩn **ClinGen SVI 2025**.

## Cấu trúc thư mục

```text
alphamissense_lab/
├── AlphaMissense_Variant_Annotation_Lab.ipynb   # Notebook tương thích Google Colab & Local (đã chạy sẵn)
├── AlphaMissense_Lab_Report.html                # Báo cáo HTML độc lập (nhúng sẵn 6 biểu đồ)
├── KET_QUA_THUC_HANH_ALPHAMISSENSE.md           # Báo cáo tổng hợp tiếng Việt
├── docs/
│   ├── Bao_cao_doc_hieu_AlphaMissense.pdf       # Báo cáo đọc hiểu chuyên sâu
│   └── AlphaMissense_giua_ki_v3.pptx            # Slide thuyết trình giữa kì
├── src/
│   ├── 01_download_and_extract.py               # Tải dữ liệu (MD5 verified), quét 71.7M SNV, fetch ClinVar
│   ├── 02_vcf_annotate_interpret.py             # Chú giải VCF (Local + Ensembl VEP API) & ACMG/ClinGen SVI
│   ├── 03_benchmark_and_critical_audit.py       # Benchmark ROC/PRC, LR+, GoF trap, Prevalence-NPV, 6 biểu đồ
│   └── build_and_run_notebook.py                # Tạo, thực thi và xuất HTML từ notebook
├── data/
│   ├── AlphaMissense_hg38.tsv.gz                # (Không đẩy lên GitHub: 613 MB > giới hạn 100 MB; tải tự động qua src/01)
│   ├── AlphaMissense_gene_hg38.tsv.gz           # Điểm TB theo transcript (19.233 transcript)
│   ├── gene_uniprot_map.json                    # Ánh xạ cố định 10 gene → UniProt reviewed (GCK = P35557)
│   ├── target_genes_am_hg38.parquet             # 96.131 SNV bão hòa trên 10 gene mục tiêu
│   ├── clinvar_10genes_hg38.parquet             # 37.546 biến thể ClinVar + dbNSFP + gnomAD hg38
│   └── sample_clinical_panel.vcf                # VCF lâm sàng đầu vào (30 biến thể hg38 thực)
└── outputs/
    ├── proteome_wide_summary.json               # Thống kê toàn bộ 71.697.556 SNV
    ├── local_vs_vep_concordance.json            # Kiểm chứng Local vs Ensembl VEP (r = 1.0, diff = 0.0)
    ├── sample_clinical_panel.annotated.vcf      # VCF đã chú giải đầy đủ trường INFO
    ├── clinical_interpretation_table.csv        # Bảng diễn giải chi tiết 30 biến thể
    ├── clinvar_benchmark_metrics.csv            # Bảng ROC/PRC/Sens/Spec/PPV/NPV đa công cụ
    ├── clingen_vs_deepmind_calibration.csv      # Bảng phân bố & LR+ thực nghiệm theo bậc ClinGen 2025
    ├── gene_saturation_summary.csv              # Tổng hợp đột biến bão hòa 10 gene & tỷ lệ báo giả GoF
    └── fig1_*.png ... fig6_*.png                # 6 biểu đồ 300 DPI
```

> **Lưu ý về dữ liệu lớn:** Tệp gốc `data/AlphaMissense_hg38.tsv.gz` (~613 MB) được loại trừ qua `.gitignore` vì vượt giới hạn 100 MB/file của GitHub. Khi clone về, chạy `python -u src/01_download_and_extract.py` (hoặc `wget` theo hướng dẫn Google Colab bên dưới) để tải tự động và xác thực MD5 (`9fd167735f16a1b87da6eb3e4c25fcb5`).

## Cách chạy lại trên máy cá nhân (Windows PowerShell)

```powershell
$env:PYTHONUTF8 = "1"
cd "d:\1_Kỳ học\2026.1\Tin sinh học\alphamissense_lab"
python -u src/01_download_and_extract.py
python -u src/02_vcf_annotate_interpret.py
python -u src/03_benchmark_and_critical_audit.py
python -u src/build_and_run_notebook.py
```

## Cách chạy trên Google Colab

1. Tải thư mục `alphamissense_lab` (hoặc tệp `AlphaMissense_Variant_Annotation_Lab.ipynb` + `src/`).
2. Mở notebook trên [Google Colab](https://colab.research.google.com/).
3. Trên Colab, tải dữ liệu bằng lệnh:
   ```bash
   wget -nc -O /content/alphamissense_lab/data/AlphaMissense_hg38.tsv.gz \
     "https://storage.googleapis.com/dm_alphamissense/AlphaMissense_hg38.tsv.gz"
   ```
   (hoặc bản tương đương trên Zenodo: `https://zenodo.org/api/records/10813168/files/AlphaMissense_hg38.tsv.gz/content`).
4. Chạy lần lượt `01_download_and_extract.py` → `02` → `03`, sau đó Run All trên notebook.
