"""
Step 3: Run CellTwin-Heart Virtual Clinical Trial on REAL Data

Evaluates:
  - 64 real human left-ventricle patients from GSE116250 (NF, DCM, ICM)
  - 12 real FDA CiPA training drugs with Li et al. (2017) multi-channel IC50 & Hill params
  - Compares naive single-channel hERG block vs. multi-channel CellTwin-Heart delta-APD90
    against official FDA CiPA clinical TdP risk labels (0=Low, 1=Intermediate, 2=High).

Outputs (in ../results/):
  - real_expression_summary.csv
  - cipa_drug_risk_benchmark.csv
  - celltwin_patient_matrix.csv
  - summary_metrics.json
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
PROC_DIR = ROOT / "data" / "processed"
RES_DIR = ROOT / "results"
RES_DIR.mkdir(parents=True, exist_ok=True)

# Import sibling module cleanly regardless of working directory
spec = importlib.util.spec_from_file_location(
    "ep_model", Path(__file__).parent / "02_electrophysiology_model.py"
)
ep = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ep)


def spearman_corr(x: np.ndarray, y: np.ndarray) -> float:
    """Dependency-free Spearman rank correlation."""
    rx = pd.Series(x).rank().to_numpy()
    ry = pd.Series(y).rank().to_numpy()
    if np.std(rx) == 0 or np.std(ry) == 0:
        return 0.0
    return float(np.corrcoef(rx, ry)[0, 1])


def summarize_real_expression(patients: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, float]]:
    nf = patients[patients["cohort"] == "NF"]
    nf_medians = {g: float(nf[g].median()) for g in ep.MODEL_GENES}

    rows = []
    for gene in ep.MODEL_GENES:
        row = {"Gene": gene}
        ref = max(nf_medians[gene], 1e-6)
        for cohort in ["NF", "DCM", "ICM"]:
            vals = patients[patients["cohort"] == cohort][gene]
            med = float(vals.median())
            row[f"{cohort}_median_RPKM"] = round(med, 2)
            row[f"{cohort}_mean_RPKM"] = round(float(vals.mean()), 2)
            if cohort != "NF":
                row[f"{cohort}_vs_NF_log2FC"] = round(float(np.log2(max(med, 1e-6) / ref)), 3)
        rows.append(row)
    return pd.DataFrame(rows), nf_medians


def run_virtual_trial(patients: pd.DataFrame, drugs: pd.DataFrame, nf_medians: dict[str, float], cmax_mult: float = 3.0):
    """Run all 64 real hearts x 12 real FDA CiPA drugs at baseline and cmax_mult x Cmax."""
    # Baseline per-patient AP metrics
    baseline_rows = []
    for _, prow in patients.iterrows():
        g_base = ep.expression_to_conductance(prow.to_dict(), nf_medians, alpha=0.55)
        m_base = ep.simulate_action_potential(g_base)
        baseline_rows.append({
            "sample_id": prow["sample_id"],
            "cohort": prow["cohort"],
            "age": prow["age"],
            "sex": prow["sex"],
            **{f"base_{k}": v for k, v in m_base.items()},
        })
    base_df = pd.DataFrame(baseline_rows)

    # Full 64 x 12 patient-drug matrix
    trial_rows = []
    drug_summary = []
    for _, drow in drugs.iterrows():
        conc = float(drow["therapeutic"]) * cmax_mult
        ddict = drow.to_dict()
        dfactors = ep.compute_drug_channel_blocks(ddict, conc)
        herg_block_pct = round((1.0 - dfactors["KCNH2"]) * 100.0, 1)
        ical_block_pct = round((1.0 - dfactors["CACNA1C"]) * 100.0, 1)
        ina_block_pct = round((1.0 - dfactors["SCN5A"]) * 100.0, 1)

        d_deltas = {"NF": [], "DCM": [], "ICM": []}
        d_apds = {"NF": [], "DCM": [], "ICM": []}

        for i, prow in patients.iterrows():
            g_drug = ep.expression_to_conductance(prow.to_dict(), nf_medians, alpha=0.55, drug_factors=dfactors)
            m_drug = ep.simulate_action_potential(g_drug)
            b_apd = float(base_df.loc[i, "base_APD90_ms"])
            delta_apd = m_drug["APD90_ms"] - b_apd
            coh = prow["cohort"]
            d_deltas[coh].append(delta_apd)
            d_apds[coh].append(m_drug["APD90_ms"])

            trial_rows.append({
                "sample_id": prow["sample_id"],
                "cohort": coh,
                "drug": drow["drug"],
                "CiPA_risk": int(drow["CiPA"]),
                "risk_label": drow["risk_label"],
                "conc_nM": round(conc, 2),
                "base_APD90_ms": round(b_apd, 1),
                "drug_APD90_ms": m_drug["APD90_ms"],
                "delta_APD90_ms": round(delta_apd, 1),
                "drug_Triangulation_ms": m_drug["Triangulation_ms"],
            })

        drug_summary.append({
            "drug": drow["drug"],
            "CiPA_risk": int(drow["CiPA"]),
            "risk_label": drow["risk_label"],
            "Cmax_nM": float(drow["therapeutic"]),
            f"Conc_{int(cmax_mult)}xCmax_nM": round(conc, 1),
            "hERG_block_pct": herg_block_pct,
            "ICaL_block_pct": ical_block_pct,
            "INa_block_pct": ina_block_pct,
            "NF_mean_delta_APD90_ms": round(float(np.mean(d_deltas["NF"])), 1),
            "DCM_mean_delta_APD90_ms": round(float(np.mean(d_deltas["DCM"])), 1),
            "ICM_mean_delta_APD90_ms": round(float(np.mean(d_deltas["ICM"])), 1),
            "NF_mean_APD90_ms": round(float(np.mean(d_apds["NF"])), 1),
            "DCM_mean_APD90_ms": round(float(np.mean(d_apds["DCM"])), 1),
            "ICM_mean_APD90_ms": round(float(np.mean(d_apds["ICM"])), 1),
        })

    return base_df, pd.DataFrame(trial_rows), pd.DataFrame(drug_summary)


def main():
    patients = pd.read_csv(PROC_DIR / "cardiac_ion_channel_expression.csv")
    drugs = pd.read_csv(PROC_DIR / "cipa_drugs_merged.csv")

    expr_summary, nf_medians = summarize_real_expression(patients)
    expr_summary.to_csv(RES_DIR / "real_expression_summary.csv", index=False)

    base_df, trial_df, drug_df = run_virtual_trial(patients, drugs, nf_medians, cmax_mult=3.0)
    trial_df.to_csv(RES_DIR / "celltwin_patient_matrix.csv", index=False)
    drug_df.to_csv(RES_DIR / "cipa_drug_risk_benchmark.csv", index=False)

    # Compare rank correlations against official FDA CiPA TdP risk label
    y_risk = drug_df["CiPA_risk"].to_numpy()
    rho_herg = spearman_corr(drug_df["hERG_block_pct"].to_numpy(), y_risk)
    rho_twin_nf = spearman_corr(drug_df["NF_mean_delta_APD90_ms"].to_numpy(), y_risk)
    rho_twin_dcm = spearman_corr(drug_df["DCM_mean_delta_APD90_ms"].to_numpy(), y_risk)

    cohort_base = base_df.groupby("cohort")[["base_APD90_ms", "base_RMP_mV", "base_CV_proxy_cm_s"]].mean().round(2)

    metrics = {
        "n_real_patients": int(len(patients)),
        "cohort_counts": patients["cohort"].value_counts().to_dict(),
        "n_fda_cipa_drugs": int(len(drugs)),
        "total_patient_drug_simulations": int(len(trial_df)),
        "cmax_multiplier": 3.0,
        "spearman_rho_hERG_only_vs_CiPA": round(rho_herg, 3),
        "spearman_rho_CellTwin_NF_deltaAPD90_vs_CiPA": round(rho_twin_nf, 3),
        "spearman_rho_CellTwin_DCM_deltaAPD90_vs_CiPA": round(rho_twin_dcm, 3),
        "baseline_cohort_means": cohort_base.to_dict(orient="index"),
    }
    with open(RES_DIR / "summary_metrics.json", "w", encoding="utf-8") as f:
        json.dump(metrics, f, indent=2)

    print("=== 1. Real GSE116250 Cardiac Ion-Channel Expression (NF vs DCM vs ICM) ===")
    print(expr_summary.to_string(index=False))

    print("\n=== 2. Real Baseline Virtual-Heart Cohort Averages ===")
    print(cohort_base.to_string())

    print("\n=== 3. FDA CiPA 12-Drug Virtual Trial at 3x Free Cmax ===")
    cols_show = [
        "drug", "risk_label", "hERG_block_pct", "ICaL_block_pct",
        "NF_mean_delta_APD90_ms", "DCM_mean_delta_APD90_ms", "ICM_mean_delta_APD90_ms"
    ]
    print(drug_df[cols_show].to_string(index=False))

    print("\n=== 4. Validation vs. Official FDA CiPA TdP Risk (Spearman rho) ===")
    print(f"  Naive hERG-only block %       : rho = {rho_herg:.3f}")
    print(f"  CellTwin-Heart NF ΔAPD90      : rho = {rho_twin_nf:.3f}")
    print(f"  CellTwin-Heart DCM ΔAPD90     : rho = {rho_twin_dcm:.3f}")
    print(f"\nTotal real patient × drug simulations completed: {len(trial_df)}")
    print(f"Saved results to: {RES_DIR}")


if __name__ == "__main__":
    main()
