"""
Step 1: Prepare Real Public Datasets for CellTwin-Heart

Inputs (in ../data/raw/):
  - GSE116250_rpkm.txt.gz          (Sweet et al., 2018; human LV RNA-seq, n=64)
  - GSE116250_series_matrix.txt.gz (NCBI GEO sample metadata: disease, age, sex)
  - CiPA_training_drugs.csv        (FDA CiPA repo: free Cmax [nM], TdP risk 0/1/2)
  - Li2017_IC50.csv                (Li et al., 2017: multi-channel IC50 [nM] & Hill h)

Outputs (in ../data/processed/):
  - patient_metadata.csv
  - cardiac_ion_channel_expression.csv
  - cipa_drugs_merged.csv
"""

from __future__ import annotations

import gzip
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = ROOT / "data" / "raw"
PROC_DIR = ROOT / "data" / "processed"
PROC_DIR.mkdir(parents=True, exist_ok=True)

# Core cardiac electrophysiology & coupling genes for the action-potential twin
CORE_GENES = ["SCN5A", "CACNA1C", "KCNH2", "KCNQ1", "KCNJ2", "GJA1", "SCN1B", "ATP2A2", "RYR2"]


def parse_geo_metadata(matrix_path: Path) -> pd.DataFrame:
    """Parse sample titles, GEO accessions, disease group, age, and sex."""
    titles, accessions, char_rows = [], [], []
    with gzip.open(matrix_path, "rt", encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("!Sample_title"):
                titles = [x.strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession"):
                accessions = [x.strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                char_rows.append([x.strip('"') for x in line.split("\t")[1:]])

    records = []
    for i, title in enumerate(titles):
        rec = {"sample_id": title, "geo_accession": accessions[i] if i < len(accessions) else ""}
        for crow in char_rows:
            if i >= len(crow):
                continue
            val = crow[i]
            if ":" in val:
                k, v = val.split(":", 1)
                rec[k.strip().lower()] = v.strip()
        records.append(rec)

    meta = pd.DataFrame(records)
    # Standardize disease group short label
    def _group(s: str) -> str:
        s_low = str(s).lower()
        if "non-failing" in s_low or s_low.startswith("nf"):
            return "NF"
        if "dilated" in s_low or "dcm" in s_low:
            return "DCM"
        if "ischemic" in s_low or "icm" in s_low:
            return "ICM"
        return str(s)

    if "disease" in meta.columns:
        meta["cohort"] = meta["disease"].apply(_group)
    else:
        meta["cohort"] = meta["sample_id"].str.replace(r"\d+", "", regex=True)
    return meta


def extract_cardiac_genes(rpkm_path: Path, genes: list[str]) -> pd.DataFrame:
    """Stream GSE116250 RPKM matrix and extract only the core cardiac genes."""
    df = pd.read_csv(rpkm_path, sep="\t", compression="gzip")
    sub = df[df["Common_name"].isin(genes)].copy()
    sub = sub.drop_duplicates(subset=["Common_name"], keep="first")
    sub = sub.set_index("Common_name").drop(columns=["Gene"], errors="ignore")
    # Transpose so rows = patients, columns = genes
    expr_t = sub.T
    expr_t.index.name = "sample_id"
    expr_t = expr_t.reset_index()
    # Reorder columns deterministically
    keep_cols = ["sample_id"] + [g for g in genes if g in expr_t.columns]
    return expr_t[keep_cols]


def merge_cipa_drugs() -> pd.DataFrame:
    """Merge FDA CiPA training drug list with Li et al. (2017) multi-channel IC50/h."""
    drugs = pd.read_csv(RAW_DIR / "CiPA_training_drugs.csv")
    ic50 = pd.read_csv(RAW_DIR / "Li2017_IC50.csv")
    merged = drugs.merge(ic50, on="drug", how="inner")
    risk_map = {0: "Low", 1: "Intermediate", 2: "High"}
    merged["risk_label"] = merged["CiPA"].map(risk_map)
    return merged.sort_values(["CiPA", "drug"], ascending=[False, True]).reset_index(drop=True)


def main():
    meta = parse_geo_metadata(RAW_DIR / "GSE116250_series_matrix.txt.gz")
    expr = extract_cardiac_genes(RAW_DIR / "GSE116250_rpkm.txt.gz", CORE_GENES)
    # Inner merge ensures every patient has both expression & metadata
    patient_expr = meta[["sample_id", "geo_accession", "cohort", "age", "sex"]].merge(
        expr, on="sample_id", how="inner"
    )
    cipa = merge_cipa_drugs()

    meta.to_csv(PROC_DIR / "patient_metadata.csv", index=False)
    patient_expr.to_csv(PROC_DIR / "cardiac_ion_channel_expression.csv", index=False)
    cipa.to_csv(PROC_DIR / "cipa_drugs_merged.csv", index=False)

    print("=== Data Preparation Complete ===")
    print(f"Real human LV patients (GSE116250): {len(patient_expr)}")
    print("Cohort counts:")
    print(patient_expr["cohort"].value_counts().to_string())
    print(f"\nExtracted genes: {[c for c in CORE_GENES if c in patient_expr.columns]}")
    print(f"FDA CiPA training drugs merged: {len(cipa)}")
    print(f"Saved processed CSVs to: {PROC_DIR}")


if __name__ == "__main__":
    main()
