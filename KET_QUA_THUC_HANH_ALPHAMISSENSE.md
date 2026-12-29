# Báo cáo Kết quả Thực hành Chuyên sâu: Google AlphaMissense (Variant Annotation & Interpretation)

> **Tất cả số liệu dưới đây đều được tính toán trực tiếp trên dữ liệu thật (không giả lập)** từ kho chính thức **DeepMind / Zenodo 10813168** (`AlphaMissense_hg38.tsv.gz`, MD5 xác thực `9fd167735f16a1b87da6eb3e4c25fcb5`), **Ensembl VEP REST API**, **UniProt REST API** và **MyVariant.info (ClinVar + dbNSFP + gnomAD hg38)**.

---

## 1. Tổng quan toàn Proteome người (71,70 triệu SNV missense)

Quét streaming toàn bộ `AlphaMissense_hg38.tsv.gz` (`642,96 MB`, `201,4 giây`):
- **Tổng số SNV missense:** `71.697.556` biến thể
- **Số UniProt ID duy nhất:** `19.117`
- **Số transcript chuẩn:** `19.233` (khớp tuyệt đối với công bố gốc *Science 2023*)
- **Điểm trung bình / trung vị xấp xỉ:** `0,4073` / `0,255` (phân bố 2 đỉnh rõ rệt ở hai đầu `~0,08` và `~0,99`)

### Đối chiếu ngưỡng mặc định DeepMind vs. chuẩn hiệu chuẩn ClinGen SVI 2025 (*Bergquist et al., 2025, Table 1*)

| Hệ ngưỡng | Lành tính / BP4 | Chưa rõ (Ambiguous / Indeterminate) | Gây bệnh / PP3 | Độ phủ phân loại tự tin |
| :--- | :---: | :---: | :---: | :---: |
| **DeepMind Default** (`<0,34` / `0,34–0,564` / `>0,564`) | 40.915.002 (**57,07%**) | 8.013.486 (**11,18%**) | 22.769.068 (**31,76%**) | **88,82%** |
| **ClinGen SVI 2025** (`≤0,169` / `0,170–0,791` / `≥0,792`) | 28.095.372 (**39,19%**) | 27.541.916 (**38,41%**) | 16.060.268 (**22,40%**) | **61,59%** |

**Phát hiện quan trọng:** Khi chuyển sang chuẩn lâm sàng **ClinGen SVI 2025**, vùng không đủ bằng chứng (`Indeterminate`, `0,170–0,791`) tăng **hơn 3,4 lần** (từ `11,18%` lên **`38,41%`**), khiến độ phủ phân loại tự tin giảm từ `88,82%` xuống **`61,59%`**. (Trong đó bậc `PP3 Strong ≥ 0,990` chiếm `4.351.334` SNV = **`6,07%`**; `BP4 (−3) ≤ 0,070` chiếm `3.297.616` SNV = **`4,60%`**.)

Biểu đồ: [fig1_proteome_distribution_thresholds.png](outputs/fig1_proteome_distribution_thresholds.png)

---

## 2. Pipeline Chú giải VCF (Local Zenodo + Live Ensembl VEP API) & Diễn giải ACMG/AMP

Đã tạo tệp VCF lâm sàng thực `data/sample_clinical_panel.vcf` gồm **30 biến thể missense hg38 tiêu biểu** gắn trực tiếp với báo cáo đọc hiểu, chú giải qua cả 2 kênh và xuất `outputs/sample_clinical_panel.annotated.vcf` + `outputs/clinical_interpretation_table.csv`:

### Kiểm chứng độ trùng khớp Local Zenodo vs. Ensembl VEP REST API (`AlphaMissense=1&CADD=1&REVEL=1`)
- Số biến thể khớp: **`30 / 30`**
- Sai lệch tuyệt đối lớn nhất (`max_abs_diff`): **`0.0`**
- Sai lệch trung bình (`mean_abs_diff`): **`0.0`**
- Hệ số tương quan **Pearson `r` = `1.0`**

### Một số biến thể điểm nhấn đáng chú ý khi vấn đáp

| Biến thể | Tọa độ hg38 | AM Score | Nhãn DeepMind | Bậc ClinGen SVI 2025 | ClinVar | Ý nghĩa thực tiễn / Phản biện |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **`GCK_D205V`** | `chr7:44149825 T>A` | **0,9997** | `likely_pathogenic` | **`PP3 Strong (+4)`** | `Pathogenic/LP` | Lõi xúc tác (LoF) → mô hình bắt chính xác tuyệt đối. |
| **`GCK_T65I`** | `chr7:44153315 G>A` | **0,3250** | `likely_benign` | **`Indeterminate (0)`** | *(unclassified)* | Đột biến hoạt hóa dị lập thể (GoF) → **AlphaMissense bỏ sót** (REVEL=0,820, CADD=28,5). |
| **`BRCA1_C61G`** | `chr17:43106487 A>C` | **0,9904** | `likely_pathogenic` | **`PP3 Strong (+4)`** | `Pathogenic/LP` | Đột biến miền RING kinh điển. |
| **`BRCA1_D96E`** | `chr17:43104881 G>T` | **0,8872** | `likely_pathogenic` | **`PP3 Supporting (+1)`** | `VUS` | Ca nhạy thuốc ức chế PARP (*Yazaki 2025*). |
| **`BRCA1_P871L`** | `chr17:43092919 G>A` | **0,0424** | `likely_benign` | **`BP4 (−3)`** | `Benign/LB` | Đa hình phổ biến (`gnomAD AF = 48,7%`, kích hoạt `BA1`). |
| **`ATM_E158K`** | `chr11:108235810 G>A` | **0,6092** | `likely_pathogenic` | **`Indeterminate (0)`** | *(unclassified)* | **Ví dụ đắt giá:** DeepMind gọi `LP`, nhưng ClinGen SVI 2025 xếp **`Indeterminate (0)`**! |
| **`POLE_P286R`** | `chr12:132676598 G>C` | **0,9962** | `likely_pathogenic` | **`PP3 Strong (+4)`** | `Pathogenic/LP` | Hotspot sửa sai miền exonuclease (`ED`). |
| **`POLE_E277Q`** | `chr12:132676626 C>G` | **0,9911** | `likely_pathogenic` | **`PP3 Strong (+4)`** | `VUS` | Ca tăng đột biến *Yazaki 2025*. |
| **`POLE_W865R`** | `chr12:132664117 A>G` | **1,0000** | `likely_pathogenic` | **`PP3 Strong (+4)`** | *(unclassified)* | Nằm ngoài miền exonuclease — cảnh báo phụ thuộc cơ chế từng gene. |
| **`KRAS_D57A`** | `chr12:25227354 T>G` | **0,9999** | `likely_pathogenic` | **`PP3 Strong (+4)`** | *(unclassified)* | Không phải hotspot GoF nhưng bị chấm cực cao → **bẫy Oncogene GoF**. |
| **`IDH1_K212I`** | `chr2:208243490 T>A` | **1,0000** | `likely_pathogenic` | **`PP3 Strong (+4)`** | *(unclassified)* | Không phải hotspot `R132` nhưng vẫn bị chấm `1,0000`. |
| **`TP53_P72R`** | `chr17:7676154 G>C` | **0,0724** | `likely_benign` | **`BP4 Moderate (−2)`** | `Benign/LB` | Đa hình lành tính kinh điển (`gnomAD AF = 66,8%`). |

---

## 3. Benchmark thực nghiệm trên ClinVar hg38 (10 gene, 37.546 biến thể)

Thu thập từ `MyVariant.info` (`hg38`, ghép khớp điểm chuẩn Zenodo `37.418 / 37.546 = 99,7%`):
- **`Benign/LB`:** `5.266` | **`Pathogenic/LP`:** `1.470` (tổng tập nhị phân: **`6.736` SNV**)
- **`VUS`:** `22.644` | **`Conflicting/Other`:** `8.166`

| Công cụ / Hệ ngưỡng | `n` | auROC | auPRC | Coverage (%) | Sens (%) | Spec (%) | PPV (%) | NPV (%) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **AlphaMissense** (DeepMind `0,34 / 0,564`) | 6.736 | **0,9642** | **0,9207** | 94,79 | 88,99 | 95,88 | 85,64 | 96,93 |
| **AlphaMissense** (ClinGen `0,169 / 0,792`) | 6.736 | **0,9642** | **0,9207** | 80,03 | 94,04 | **97,96** | **92,77** | **98,33** |
| **AlphaMissense** (ClinGen `≥0,990 / ≤0,070`) | 6.736 | **0,9642** | **0,9207** | 16,35 | **99,75** | **100,00** | **100,00** | **99,86** |
| **REVEL** (`0,50`) | 6.732 | 0,9494 | 0,9000 | 100,00 | 91,08 | 79,42 | 55,27 | 96,96 |
| **REVEL** (ClinGen `0,290 / 0,644`) | 6.732 | 0,9494 | 0,9000 | 70,83 | 95,84 | 90,48 | 79,44 | 98,27 |
| **CADD PHRED** (`20,0`) | 6.736 | 0,9563 | 0,8638 | 100,00 | 96,53 | 76,21 | 53,11 | 98,75 |
| **PolyPhen-2 HDIV** (`0,902`) | 6.680 | 0,8993 | 0,6713 | 100,00 | 87,58 | 76,55 | 51,20 | 95,64 |
| **SIFT** (`0,05`) | 6.732 | 0,8741 | 0,6172 | 100,00 | 93,46 | 58,18 | 38,42 | 96,96 |

### Tỷ số khả dĩ thực nghiệm ($LR^+$) theo bậc ClinGen SVI 2025 trên 6.736 SNV ClinVar

| Bậc ClinGen SVI 2025 | `P/LP` | `B/LB` | `VUS` (`%`) | **`LR+` thực nghiệm** |
| :--- | :---: | :---: | :---: | :---: |
| `BP4 (−3)` (`≤0,070`) | 1 | 694 | 1.054 (`4,65%`) | **0,005** |
| `BP4 Mod (−2)` (`0,071–0,099`) | 22 | 1.848 | 4.477 (`19,77%`) | **0,043** |
| `BP4 Supp (−1)` (`0,100–0,169`) | 47 | 1.589 | 5.539 (`24,46%`) | **0,106** |
| `Indeterminate (0)` (`0,170–0,791`) | 296 | 1.049 | 8.015 (**`35,40%`**) | **1,011** *(≈1:1, không phân tách)* |
| `PP3 Supp (+1)` (`0,792–0,905`) | 174 | 49 | 1.145 (`5,06%`) | **12,721** |
| `PP3 Mod (+2)` (`0,906–0,971`) | 288 | 29 | 1.086 (`4,80%`) | **35,576** |
| `PP3 (+3)` (`0,972–0,989`) | 236 | 8 | 568 (`2,51%`) | **105,678** |
| `PP3 Strong (+4)` (`≥0,990`) | **406** | **0** | 760 (`3,36%`) | **∞** *(406/406 đúng!)* |

- Với **22.644 biến thể VUS** trong 10 gene: ngưỡng DeepMind gán nhãn tự tin cho `89,8%` VUS (`66,1%` LB + `23,8%` LP), trong khi ClinGen SVI 2025 giữ lại **`35,4%` VUS ở mức `Indeterminate (0)`** (đúng hơn về mặt thận trọng lâm sàng).

Biểu đồ: [fig2_clinvar_roc_prc_benchmark.png](outputs/fig2_clinvar_roc_prc_benchmark.png) · [fig3_clingen_calibration_vus.png](outputs/fig3_clingen_calibration_vus.png)

---

## 4. Phản biện thực nghiệm: Bẫy Oncogene GoF, Hiệu năng theo Gene & Hồ sơ 3D/Miền chức năng

Kiểm chứng trên toàn bộ **`96.131` SNV đột biến bão hòa** của 10 gene (`outputs/gene_saturation_summary.csv`):

| Oncogene (GoF) | Tổng SNV | `AM > 0,564` (DeepMind LP) | `AM ≥ 0,792` (ClinGen PP3) | Tỷ lệ hotspot GoF kinh điển | Mức báo cao gấp |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`KRAS`** | 1.253 | **65,76%** *(báo cáo Palmisano 2026: 66,0%)* | **56,42%** | 2,55% *(codons 12/13/61/117/146)* | **×25,8** |
| **`IDH1`** | 2.765 | **54,36%** *(báo cáo Palmisano 2026: 54,0%)* | **44,01%** | 0,22% *(codon 132)* | **×250,5** |
| **`EGFR`** | 8.041 | **42,68%** *(báo cáo Palmisano 2026: 42,0%)* | **33,24%** | 0,37% *(codons 719/768/790/858/861)* | **×114,4** |

- Tỷ lệ `% likely_pathogenic` thực nghiệm trên `KRAS` (`65,76%`), `IDH1` (`54,36%`) và `EGFR` (`42,68%`) **tái lập gần như chính xác** số liệu trong *Palmisano et al. (2026)*!
- **Lưu ý quan trọng khi kiểm thử trên `ClinVar` theo từng gene:** `auROC` trên ClinVar đạt rất cao (`0,921 – 1,000`), kể cả ở **`POLE` (`0,953`)** và **`IDH1` (`1,000`)** — điều này minh họa rõ **bẫy `ClinVar` không thay thế được kiểm chứng chức năng đặc thù** (vì `IDH1` chỉ có 6 P/LP đều ở hotspot, `POLE` trên ClinVar chủ yếu chứa các biến thể mất chức năng/hotspot rõ rệt chứ không phản ánh tỷ lệ báo giả ngoài thực tế khi sàng lọc TMB/chữ ký đột biến ung thư!).
- **Biểu đồ:**
  - [fig4_oncogene_gof_trap_and_gene_bias.png](outputs/fig4_oncogene_gof_trap_and_gene_bias.png) *(A: Bẫy Oncogene GoF; B: auROC theo từng gene; C: Đường cong Prevalence vs. NPV giải thích `NPV=53%` của Kurtovic-Kozaric 2024)*
  - [fig5_saturation_heatmaps_kras_gck.png](outputs/fig5_saturation_heatmaps_kras_gck.png) *(Bản đồ nhiệt KRAS 1–70 aa & đối chiếu GCK D205V vs. T65I)*
  - [fig6_ddr_positional_profiles.png](outputs/fig6_ddr_positional_profiles.png) *(Hồ sơ miền chức năng dọc chuỗi BRCA1, POLE, ATM)*

---

## 5. Tài nguyên Lab & Cách mở lại / chạy trên Google Colab

- **Notebook thực hành đã chạy sẵn (0 lỗi):** [AlphaMissense_Variant_Annotation_Lab.ipynb](AlphaMissense_Variant_Annotation_Lab.ipynb)
- **Báo cáo HTML độc lập (đã nhúng toàn bộ biểu đồ, mở trực tiếp trên trình duyệt):** [AlphaMissense_Lab_Report.html](AlphaMissense_Lab_Report.html)
- **VCF đầu ra đã chú giải:** [outputs/sample_clinical_panel.annotated.vcf](outputs/sample_clinical_panel.annotated.vcf)
- **Bảng kết quả CSV/JSON:** [outputs/clinical_interpretation_table.csv](outputs/clinical_interpretation_table.csv) · [outputs/clinvar_benchmark_metrics.csv](outputs/clinvar_benchmark_metrics.csv) · [outputs/clingen_vs_deepmind_calibration.csv](outputs/clingen_vs_deepmind_calibration.csv) · [outputs/gene_saturation_summary.csv](outputs/gene_saturation_summary.csv) · [outputs/proteome_wide_summary.json](outputs/proteome_wide_summary.json)
