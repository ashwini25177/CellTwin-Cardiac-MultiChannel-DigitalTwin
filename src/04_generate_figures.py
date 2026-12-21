"""
Step 4: Generate Publication-Quality Vector SVG Figures for CellTwin-Heart

Outputs crisp vector SVGs into ../figures/ (native rendering on GitHub READMEs):
  - fig1_heart_failure_remodeling.svg : Real GSE116250 log2FC across DCM & ICM vs NF
  - fig2_cipa_delta_apd90.svg         : FDA CiPA 12-drug ΔAPD90 (ms) @ 3x free Cmax
  - fig3_validation_spearman.svg      : Spearman rho vs official FDA CiPA TdP risk
"""

from __future__ import annotations

import json
from html import escape
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
RES_DIR = ROOT / "results"
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

FONT = "Segoe UI, -apple-system, BlinkMacSystemFont, Helvetica, Arial, sans-serif"


def _svg_header(w: int, h: int, title: str, subtitle: str) -> list[str]:
    return [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        f'<rect width="{w}" height="{h}" rx="10" fill="#ffffff" stroke="#e2e8f0" stroke-width="1.2"/>',
        f'<text x="28" y="34" font-family="{FONT}" font-size="17" font-weight="700" fill="#0f172a">{escape(title)}</text>',
        f'<text x="28" y="54" font-family="{FONT}" font-size="12" fill="#475569">{escape(subtitle)}</text>',
    ]


def make_fig1_remodeling():
    df = pd.read_csv(RES_DIR / "real_expression_summary.csv").iloc[::-1].reset_index(drop=True)
    w, h = 840, 420
    left, right, top, bot = 160, 70, 96, 56
    plot_w = w - left - right
    plot_h = h - top - bot
    max_abs = 0.65
    zero_x = left + plot_w / 2

    lines = _svg_header(
        w, h,
        "Real Human Heart Failure Ion-Channel Remodeling (GSE116250, n=64)",
        "Median log2 Fold-Change vs. Non-Failing (NF, n=14)  •  KCNH2 (hERG) drops ~-0.50 in both DCM & ICM",
    )

    lines.append(f'<rect x="{left}" y="68" width="12" height="12" rx="2" fill="#2563eb"/>')
    lines.append(f'<text x="{left + 17}" y="78" font-family="{FONT}" font-size="11" fill="#334155">DCM vs. NF (n=37)</text>')
    lines.append(f'<rect x="{left + 150}" y="68" width="12" height="12" rx="2" fill="#e11d48"/>')
    lines.append(f'<text x="{left + 167}" y="78" font-family="{FONT}" font-size="11" fill="#334155">ICM vs. NF (n=13)</text>')

    for tick in [-0.6, -0.4, -0.2, 0.0, 0.2, 0.4, 0.6]:
        x = zero_x + (tick / max_abs) * (plot_w / 2)
        stroke = "#475569" if tick == 0 else "#e2e8f0"
        dash = "" if tick == 0 else 'stroke-dasharray="3,3"'
        lines.append(f'<line x1="{x:.1f}" y1="{top}" x2="{x:.1f}" y2="{top + plot_h}" stroke="{stroke}" {dash}/>')
        lines.append(f'<text x="{x:.1f}" y="{top + plot_h + 18}" text-anchor="middle" font-family="{FONT}" font-size="11" fill="#64748b">{tick:+.1f}</text>')

    lines.append(f'<text x="{zero_x:.1f}" y="{h - 16}" text-anchor="middle" font-family="{FONT}" font-size="12" font-weight="600" fill="#334155">Median log2 Fold-Change (Disease / Non-Failing)</text>')

    rh = plot_h / len(df)
    bh = rh * 0.30
    for i, r in df.iterrows():
        yc = top + plot_h - (i + 0.5) * rh
        lines.append(f'<text x="{left - 12}" y="{yc + 4:.1f}" text-anchor="end" font-family="{FONT}" font-size="12" font-weight="700" fill="#1e293b">{escape(str(r["Gene"]))}</text>')
        for gi, (col_name, color, y_off) in enumerate([("DCM_vs_NF_log2FC", "#2563eb", -bh - 1.5), ("ICM_vs_NF_log2FC", "#e11d48", 1.5)]):
            val = float(r[col_name])
            bw = (abs(val) / max_abs) * (plot_w / 2)
            bx = zero_x if val >= 0 else zero_x - bw
            lines.append(f'<rect x="{bx:.1f}" y="{yc + y_off:.1f}" width="{max(bw, 1.5):.1f}" height="{bh:.1f}" rx="2.5" fill="{color}" opacity="0.9"/>')
            tx = zero_x + bw + 6 if val >= 0 else zero_x - bw - 6
            anc = "start" if val >= 0 else "end"
            lines.append(f'<text x="{tx:.1f}" y="{yc + y_off + bh - 3:.1f}" text-anchor="{anc}" font-family="{FONT}" font-size="10" fill="#334155">{val:+.2f}</text>')

    lines.append("</svg>")
    out = FIG_DIR / "fig1_heart_failure_remodeling.svg"
    out.write_text("\n".join(lines), encoding="utf-8")
    return out


def make_fig2_cipa():
    df = pd.read_csv(RES_DIR / "cipa_drug_risk_benchmark.csv").sort_values("NF_mean_delta_APD90_ms", ascending=True).reset_index(drop=True)
    w, h = 860, 480
    left, right, top, bot = 140, 80, 96, 56
    plot_w = w - left - right
    plot_h = h - top - bot
    min_v, max_v = -160.0, 380.0
    span = max_v - min_v
    zero_x = left + ((0.0 - min_v) / span) * plot_w

    risk_col = {"High": "#e11d48", "Intermediate": "#d97706", "Low": "#0f766e"}

    lines = _svg_header(
        w, h,
        "FDA CiPA 12-Drug Virtual Trial: Predicted ΔAPD90 (ms) @ 3× Free Cmax",
        "Non-Failing human virtual hearts (n=14)  •  Verapamil & Diltiazem correctly show shortening despite hERG block",
    )

    lx = left
    for lbl in ["High", "Intermediate", "Low"]:
        lines.append(f'<rect x="{lx}" y="68" width="12" height="12" rx="2" fill="{risk_col[lbl]}"/>')
        lines.append(f'<text x="{lx + 17}" y="78" font-family="{FONT}" font-size="11" fill="#334155">{lbl} TdP Risk</text>')
        lx += 130

    for tick in [-150, -50, 0, 100, 200, 300]:
        x = left + ((tick - min_v) / span) * plot_w
        stroke = "#475569" if tick == 0 else "#e2e8f0"
        dash = "" if tick == 0 else 'stroke-dasharray="3,3"'
        lines.append(f'<line x1="{x:.1f}" y1="{top}" x2="{x:.1f}" y2="{top + plot_h}" stroke="{stroke}" {dash}/>')
        lines.append(f'<text x="{x:.1f}" y="{top + plot_h + 18}" text-anchor="middle" font-family="{FONT}" font-size="11" fill="#64748b">{tick:+d}</text>')

    lines.append(f'<text x="{left + plot_w / 2:.1f}" y="{h - 16}" text-anchor="middle" font-family="{FONT}" font-size="12" font-weight="600" fill="#334155">Mean ΔAPD90 (ms) Relative to Baseline</text>')

    rh = plot_h / len(df)
    bh = rh * 0.62
    for i, r in df.iterrows():
        yc = top + plot_h - (i + 0.5) * rh
        val = float(r["NF_mean_delta_APD90_ms"])
        col = risk_col.get(str(r["risk_label"]), "#64748b")
        x_end = left + ((val - min_v) / span) * plot_w
        bx = min(zero_x, x_end)
        bw = abs(x_end - zero_x)
        lines.append(f'<text x="{left - 10}" y="{yc + 4:.1f}" text-anchor="end" font-family="{FONT}" font-size="11.5" font-weight="600" fill="#1e293b">{escape(str(r["drug"]))}</text>')
        lines.append(f'<rect x="{bx:.1f}" y="{yc - bh/2:.1f}" width="{max(bw, 2.0):.1f}" height="{bh:.1f}" rx="3.5" fill="{col}" opacity="0.9"/>')
        tx = x_end + 7 if val >= 0 else x_end - 7
        anc = "start" if val >= 0 else "end"
        lines.append(f'<text x="{tx:.1f}" y="{yc + 4:.1f}" text-anchor="{anc}" font-family="{FONT}" font-size="10.5" font-weight="600" fill="#334155">{val:+.1f} ms</text>')

    lines.append("</svg>")
    out = FIG_DIR / "fig2_cipa_delta_apd90.svg"
    out.write_text("\n".join(lines), encoding="utf-8")
    return out


def make_fig3_spearman():
    with open(RES_DIR / "summary_metrics.json", "r", encoding="utf-8") as f:
        m = json.load(f)

    items = [
        ("Naive hERG-Only\nBlock %", float(m["spearman_rho_hERG_only_vs_CiPA"]), "#94a3b8"),
        ("CellTwin-Heart\nNF ΔAPD90", float(m["spearman_rho_CellTwin_NF_deltaAPD90_vs_CiPA"]), "#2563eb"),
        ("CellTwin-Heart\nDCM ΔAPD90 ★", float(m["spearman_rho_CellTwin_DCM_deltaAPD90_vs_CiPA"]), "#0f766e"),
    ]
    w, h = 760, 380
    left, right, top, bot = 72, 40, 86, 76
    plot_w = w - left - right
    plot_h = h - top - bot

    lines = _svg_header(
        w, h,
        "Validation Against Official FDA CiPA TdP Arrhythmia Risk",
        "Spearman rank correlation (ρ) across the 12 FDA CiPA training drugs (higher = better risk ranking)",
    )

    for tick in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        y = top + plot_h * (1.0 - tick)
        lines.append(f'<line x1="{left}" y1="{y:.1f}" x2="{left + plot_w}" y2="{y:.1f}" stroke="#e2e8f0" stroke-dasharray="3,3"/>')
        lines.append(f'<text x="{left - 10}" y="{y + 4:.1f}" text-anchor="end" font-family="{FONT}" font-size="11" fill="#64748b">{tick:.1f}</text>')

    gw = plot_w / len(items)
    bw = gw * 0.42
    for i, (lbl, val, col) in enumerate(items):
        gc = left + (i + 0.5) * gw
        bh = val * plot_h
        by = top + plot_h - bh
        lines.append(f'<rect x="{gc - bw/2:.1f}" y="{by:.1f}" width="{bw:.1f}" height="{bh:.1f}" rx="5" fill="{col}" opacity="0.92"/>')
        lines.append(f'<text x="{gc:.1f}" y="{by - 10:.1f}" text-anchor="middle" font-family="{FONT}" font-size="14" font-weight="700" fill="#0f172a">ρ = {val:.3f}</text>')
        parts = lbl.split("\n")
        lines.append(f'<text x="{gc:.1f}" y="{top + plot_h + 22}" text-anchor="middle" font-family="{FONT}" font-size="12" font-weight="600" fill="#0f172a">{escape(parts[0])}</text>')
        lines.append(f'<text x="{gc:.1f}" y="{top + plot_h + 39}" text-anchor="middle" font-family="{FONT}" font-size="11.5" fill="#475569">{escape(parts[1])}</text>')

    lines.append(f'<text x="20" y="{top + plot_h / 2:.1f}" transform="rotate(-90 20 {top + plot_h / 2:.1f})" text-anchor="middle" font-family="{FONT}" font-size="12" font-weight="600" fill="#334155">Spearman ρ</text>')
    lines.append(f'<line x1="{left}" y1="{top + plot_h}" x2="{left + plot_w}" y2="{top + plot_h}" stroke="#64748b" stroke-width="1.2"/>')
    lines.append("</svg>")
    out = FIG_DIR / "fig3_validation_spearman.svg"
    out.write_text("\n".join(lines), encoding="utf-8")
    return out


def main():
    for fn in (make_fig1_remodeling, make_fig2_cipa, make_fig3_spearman):
        print(f"Generated figure: {fn()}")


if __name__ == "__main__":
    main()
