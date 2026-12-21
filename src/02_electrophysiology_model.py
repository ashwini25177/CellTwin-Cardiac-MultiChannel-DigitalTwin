"""
Step 2: Biophysical Electrophysiology & Multi-Channel Hill Block Module

Combines:
  - Patient-specific ionic conductance scaling from real RNA-seq expression
    (with optional post-transcriptional uncertainty buffering: expr^alpha)
  - Real multi-channel pharmacology via the Hill equation (Li et al., 2017):
        unblocked_fraction = 1 / (1 + (conc_nM / IC50_nM)^h)
  - Simplified human ventricular action potential (AP) simulator returning
    APD50, APD90, Triangulation (APD90 - APD50), RMP, and CV_proxy.
"""

from __future__ import annotations

import numpy as np

MODEL_GENES = ["SCN5A", "CACNA1C", "KCNH2", "KCNQ1", "KCNJ2", "GJA1"]

# Map model gene -> corresponding Li2017_IC50 column prefix
GENE_TO_CHANNEL = {
    "SCN5A": ("INa_IC50", "INa_h"),
    "CACNA1C": ("ICaL_IC50", "ICaL_h"),
    "KCNH2": ("hERG_IC50", "hERG_h"),
    "KCNQ1": ("IKs_IC50", "IKs_h"),
    "KCNJ2": ("IK1_IC50", "IK1_h"),
}


def hill_unblocked_fraction(conc_nm: float, ic50_nm: float | None, h: float | None) -> float:
    """Return fraction of ionic current remaining unblocked at free drug conc_nm."""
    if conc_nm <= 0 or ic50_nm is None or np.isnan(ic50_nm) or ic50_nm <= 0:
        return 1.0
    hill = 1.0 if (h is None or np.isnan(h) or h <= 0) else float(h)
    return float(1.0 / (1.0 + (conc_nm / float(ic50_nm)) ** hill))


def compute_drug_channel_blocks(drug_row: dict, conc_nm: float) -> dict[str, float]:
    """Compute remaining current fraction (0..1) for each modeled cardiac gene/channel."""
    factors = {g: 1.0 for g in MODEL_GENES}
    for gene, (ic50_col, h_col) in GENE_TO_CHANNEL.items():
        factors[gene] = hill_unblocked_fraction(conc_nm, drug_row.get(ic50_col), drug_row.get(h_col))
    return factors


def expression_to_conductance(
    patient_expr: dict[str, float],
    nf_medians: dict[str, float],
    alpha: float = 0.55,
    drug_factors: dict[str, float] | None = None,
) -> dict[str, float]:
    """
    Convert a patient's real RNA-seq RPKM expression relative to the Non-Failing (NF)
    median into effective ionic conductance scaling factors.

    alpha < 1 models sub-linear mRNA-to-functional-protein buffering (well established
    for cardiac ion channels due to post-transcriptional trafficking/phosphorylation).
    """
    g = {}
    for gene in MODEL_GENES:
        ref = max(float(nf_medians[gene]), 1e-6)
        ratio = np.clip(float(patient_expr[gene]) / ref, 0.20, 3.0)
        g_val = float(ratio ** alpha)
        if drug_factors is not None:
            g_val *= float(drug_factors.get(gene, 1.0))
        g[gene] = g_val
    return g


def simulate_action_potential(g: dict[str, float], dt: float = 0.35, t_end: float = 650.0) -> dict[str, float]:
    """
    Fast, transparent human ventricular action potential surrogate capturing inward
    (I_Na, I_CaL) vs. outward (I_Kr/hERG, I_Ks, I_K1) current balance.
    Tuned so healthy median Non-Failing human baseline sits near ~285-305 ms APD90.
    """
    n_steps = int(t_end / dt)
    t = np.arange(n_steps) * dt
    V = np.zeros(n_steps)

    rmp = -85.0 + 12.0 * (1.0 - g["KCNJ2"])
    V[0] = rmp

    m_na, h_na = 0.0, 1.0
    d_ca, f_ca = 0.0, 1.0
    x_kr, x_ks = 0.0, 0.0

    C_m = 1.0
    g_na_max = 10.5 * g["SCN5A"]
    g_ca_max = 0.34 * g["CACNA1C"]
    g_kr_max = 0.085 * g["KCNH2"]
    g_ks_max = 0.045 * g["KCNQ1"]
    g_k1_max = 0.16 * g["KCNJ2"]

    E_Na, E_Ca, E_K = 50.0, 60.0, -85.0 + 10.0 * (1.0 - g["KCNJ2"])

    for i in range(1, n_steps):
        ti = t[i - 1]
        v = V[i - 1]
        I_stim = -35.0 if 20.0 <= ti <= 22.0 else 0.0

        m_inf = 1.0 / (1.0 + np.exp(-(v + 42.0) / 6.0))
        h_inf = 1.0 / (1.0 + np.exp((v + 68.0) / 6.0))
        m_na += dt * (m_inf - m_na) / 0.35
        h_na += dt * (h_inf - h_na) / (1.2 if v > -40 else 8.0)
        I_Na = g_na_max * (m_na ** 3) * h_na * (v - E_Na)

        d_inf = 1.0 / (1.0 + np.exp(-(v + 12.0) / 7.5))
        f_inf = 1.0 / (1.0 + np.exp((v + 28.0) / 8.0))
        d_ca += dt * (d_inf - d_ca) / 4.5
        f_ca += dt * (f_inf - f_ca) / 260.0
        I_CaL = g_ca_max * d_ca * f_ca * (v - E_Ca)

        xkr_inf = 1.0 / (1.0 + np.exp(-(v + 15.0) / 10.0))
        x_kr += dt * (xkr_inf - x_kr) / 120.0
        I_Kr = g_kr_max * x_kr * (v - E_K)

        xks_inf = 1.0 / (1.0 + np.exp(-(v + 5.0) / 12.0))
        x_ks += dt * (xks_inf - x_ks) / 240.0
        I_Ks = g_ks_max * (x_ks ** 2) * (v - E_K)

        k1_rect = 1.0 / (1.0 + np.exp((v + 55.0) / 12.0))
        I_K1 = g_k1_max * k1_rect * (v - E_K)

        dV = -(I_Na + I_CaL + I_Kr + I_Ks + I_K1 + I_stim) / C_m
        V[i] = np.clip(v + dt * dV, -100.0, 50.0)

    stim_idx = int(20.0 / dt)
    V_post = V[stim_idx:]
    t_post = t[stim_idx:] - 20.0
    peak_idx = int(np.argmax(V_post))
    peak_v = float(V_post[peak_idx])
    amp = max(peak_v - rmp, 1e-6)

    def _cross(frac: float) -> float:
        target = peak_v - frac * amp
        below = np.where(V_post[peak_idx:] <= target)[0]
        return float(t_post[-1]) if len(below) == 0 else float(t_post[peak_idx + below[0]])

    apd50 = _cross(0.50)
    apd90 = _cross(0.90)
    cv_proxy = 60.0 * np.sqrt(max(g["GJA1"] * g["SCN5A"], 1e-6))

    return {
        "RMP_mV": round(rmp, 2),
        "Peak_mV": round(peak_v, 2),
        "APD50_ms": round(apd50, 1),
        "APD90_ms": round(apd90, 1),
        "Triangulation_ms": round(apd90 - apd50, 1),
        "CV_proxy_cm_s": round(float(cv_proxy), 1),
    }
