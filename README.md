# CellTwin-Heart

**Patient-Specific Cardiac Electrophysiology Digital Twin — Validated on Real Human Heart Failure RNA-seq (`GSE116250`, *n* = 64) & FDA CiPA Pharmacology (*n* = 12 drugs, 768 virtual trials)**

---

## Why This Project Exists
Drug-induced cardiotoxicity (QT prolongation → *Torsades de Pointes* → sudden cardiac death) is a leading cause of late-stage clinical trial failure. Traditional **single-channel hERG assays** produce false alarms (e.g., *verapamil* blocks hERG yet is clinically safe) and ignore **patient-specific cardiac remodeling**.

Organ-scale digital twins (such as the FDA-collaborative *Living Heart Project* and *TCS BioTwin Heart*) model whole-heart biomechanics and ECG from imaging and sensors. **The open research gap** is connecting **molecular/transcriptomic states** down at the gene level to **multi-channel cardiac electrophysiology** under real drug exposure.

`CellTwin-Heart` is a transparent, reproducible, open-data proof of concept that bridges:
1. **Real human cardiac RNA-seq** (*GSE116250*, Sweet et al., 2018): `n = 64` left-ventricle patients across **Non-Failing (`NF`, n=14)**, **Dilated Cardiomyopathy (`DCM`, n=37)**, and **Ischemic Cardiomyopathy (`ICM`, n=13)**.
2. **Real multi-channel drug pharmacology** (FDA `CiPA` repository, Li et al., 2017): 12 FDA training drugs with free therapeutic `Cmax` (nM), experimental `IC50` & Hill coefficients (`h`) across **`hERG (I_Kr)`, `I_CaL`, `I_Na`, `I_Ks`, `I_K1`**, and official clinical TdP risk labels (`Low` / `Intermediate` / `High`).

---

## Key Real-Data Results

### 1. Heart Failure Ion-Channel Remodeling (`GSE116250`)

![Real Human Heart Failure Ion-Channel Remodeling](figures/fig1_heart_failure_remodeling.svg)

Median expression (`RPKM`) relative to Non-Failing (`NF`) hearts *(using medians for robustness against extreme RNA-seq outlier entries observed in `SCN5A`)*:

| Gene | Channel / Role | NF Median (RPKM) | DCM Median (`log2FC`) | ICM Median (`log2FC`) |
| :--- | :--- | :---: | :---: | :---: |
| **`SCN5A`** | $I_{Na}$ (upstroke) | `85.00` | `78.86 (-0.108)` | `70.80 (-0.264)` |
| **`CACNA1C`** | $I_{CaL}$ (plateau) | `56.21` | `52.43 (-0.100)` | `53.12 (-0.081)` |
| **`KCNH2`** | $I_{Kr}$ / hERG (repolarization) | `81.65` | `57.95 (-0.495)` | `57.72 (-0.500)` |
| **`KCNQ1`** | $I_{Ks}$ (repolarization) | `18.64` | `20.32 (+0.124)` | `21.46 (+0.203)` |
| **`KCNJ2`** | $I_{K1}$ (resting potential) | `7.76` | `8.04 (+0.052)` | `7.97 (+0.039)` |
| **`GJA1`** | Cx43 (gap junction coupling) | `76.39` | `75.26 (-0.022)` | `90.70 (+0.248)` |

> **Real-data QC note:** Two raw `SCN5A` entries in `GSE116250_rpkm.txt.gz` contain extreme outlier values (`>10^9`), heavily skewing cohort *means*. Our pipeline uses **median normalization** and **ratio clipping (`[0.2, 3.0]`)** to remain robust.

### 2. Real Baseline Virtual-Heart Cohort Averages
Downregulation of **`KCNH2` (hERG)** in failing human myocardium naturally prolongs baseline ventricular `APD90`:
- **Non-Failing (`NF`, n=14):** `290.8 ms` (`RMP = -85.1 mV`, `CV proxy = 61.0 cm/s`)
- **DCM (`n=37`):** `316.1 ms` (**+25.3 ms**)
- **ICM (`n=13`):** `320.7 ms` (**+29.9 ms**)

### 3. Validation vs. Official FDA CiPA TdP Risk (768 Patient × Drug Trials @ 3× Free `Cmax`)

![FDA CiPA 12-Drug Virtual Trial ΔAPD90](figures/fig2_cipa_delta_apd90.svg)

![Validation Against Official FDA CiPA TdP Risk](figures/fig3_validation_spearman.svg)

| Method | Spearman `ρ` vs. FDA CiPA TdP Risk (`0/1/2`) |
| :--- | :---: |
| Naive single-channel **`hERG`-only block %** | `0.503` |
| **`CellTwin-Heart` NF `ΔAPD90`** (multi-channel + RNA-seq) | **`0.710`** |
| **`CellTwin-Heart` DCM `ΔAPD90`** (multi-channel + RNA-seq) | **`0.739`** |

**Highlight case — Verapamil (`Low` risk):** Blocks **45.9% of hERG** (triggering false alarms in hERG-only screening), *and* **55.1% of `ICaL`**. Because `CellTwin-Heart` models competing inward/outward currents, it predicts **`ΔAPD90 = -11.4 ms` (NF)** — correctly canceling the prolongation!

**Known limitation (documented transparently):** *Ranolazine* (`Low` risk) is still predicted as prolonging (`+103.4 ms`) because this compact 5-channel AP model does not yet include the **`I_NaL` (late sodium current)** block (`IC50 = 7,884 nM`). Adding `I_NaL` (as in full *CiPAORdv1.0*) is the immediate next upgrade.

---

## Repository Structure

```text
01_celltwin_heart/
├── data/
│   ├── raw/                        # FDA CiPA CSVs (tracked) & GSE116250 .txt.gz (gitignored)
│   └── processed/                  # Cleaned patient expression, metadata & merged drug table
├── src/
│   ├── 01_prepare_data.py          # Parses GSE116250 + FDA CiPA into processed CSVs
│   ├── 02_electrophysiology_model.py  # Hill equation block + buffered mRNA->g + AP simulator
│   ├── 03_run_celltwin_real.py     # Runs 64 x 12 = 768 patient-drug virtual trials & metrics
│   └── 04_generate_figures.py      # Publication-quality vector SVG chart generator
├── figures/
│   ├── fig1_heart_failure_remodeling.svg
│   ├── fig2_cipa_delta_apd90.svg
│   └── fig3_validation_spearman.svg
├── results/
│   ├── real_expression_summary.csv
│   ├── cipa_drug_risk_benchmark.csv
│   ├── celltwin_patient_matrix.csv
│   └── summary_metrics.json
├── requirements.txt
└── README.md
```

---

## Quick Start

```bash
pip install -r requirements.txt
python src/01_prepare_data.py
python src/03_run_celltwin_real.py
```

---

## Data Sources & Citations
1. **Human Heart RNA-seq (`GSE116250`):** Sweet ME et al. (2018). *Transcriptome analysis of human heart failure reveals dysregulated cardiac ion channels and sarcomeric remodeling.* NCBI GEO: `GSE116250`.
2. **FDA CiPA Pharmacology:** Li Z et al. (2017). *Improving the In Silico Assessment of Proarrhythmia Risk by Combining hERG Channel-Drug Binding Kinetics and Multichannel Pharmacology.* Circulation: Arrhythmia and Electrophysiology, 10(2), e004628. GitHub: `https://github.com/FDA/CiPA`.

---

## Disclaimer
This repository is an **educational and research prototype** built on public datasets. It is **not** a certified medical device or clinical diagnostic tool.
