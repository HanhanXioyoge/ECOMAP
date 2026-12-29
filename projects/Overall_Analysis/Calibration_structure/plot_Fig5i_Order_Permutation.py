#!/usr/bin/env python3
"""
Fig. 5i: Controlled Workflow-Order Permutation Benchmark
- Typography, line widths, and panel scale harmonized with Q1.py
- Desaturated Morandi palette harmonized with Revised Fig. 5 (panels a–h)
Input : Q4_Order_Permutation_Results.xlsx
Output: Fig5i_Order_Permutation_v2.png (600 dpi) & Fig5i_Order_Permutation_v2.svg
"""

import os
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker

# ==============================================================================
# 1. Input and output paths
# ==============================================================================
FILE_Q4 = "Q4_Order_Permutation_Results.xlsx"
OUT_DIR = "."
os.makedirs(OUT_DIR, exist_ok=True)

# ==============================================================================
# 2. Match the typography and muted colors of Fig. 5a-h in Q1.py
# ==============================================================================
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 8.5,
    "axes.labelsize": 9.0,
    "axes.labelweight": "normal",
    "xtick.labelsize": 8.0,
    "ytick.labelsize": 8.0,
    "legend.fontsize": 7.6,
    "axes.linewidth": 0.75,
    "xtick.major.width": 0.75,
    "ytick.major.width": 0.75,
    "xtick.major.size": 3.0,
    "ytick.major.size": 3.0,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "svg.fonttype": "none",      # Keep SVG text editable in Illustrator and Inkscape
    "figure.dpi": 300,
    "savefig.dpi": 600,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.08,
})

# Colors from Fig. 5a-h
COL_GROWTH   = "#667FA3"   # Blue-gray for After and Test (A)
COL_EXCHANGE = "#B3925E"   # Warm ochre for PRESTO
COL_MAXMU    = "#BA846E"   # Terracotta for Before
COL_C13      = "#6D948A"   # Gray-green for Train (A)
COL_REF_BG   = "#EDF1F6"   # Pale background used in panels e, f and h
COL_INK      = "#2D3748"   # Charcoal outline used in Q1.py
COL_MUTED    = "#94A3B8"   # Muted gray

MOD_SPECS = [
    ("Rel_Growth",   "Constrained growth (Te)",   COL_GROWTH,   "o", 5.4),
    ("Rel_Exchange", "Constrained exchange (Te)", COL_EXCHANGE, "s", 5.0),
    ("Rel_MaxMu",    "Unconstrained max μ (Tr)",  COL_MAXMU,    "^", 6.0),
    ("Rel_C13",      r"$^{13}\mathrm{C}$ flux (Te)", COL_C13,   "D", 4.9),
]

# ==============================================================================
# 3. Load the data
# ==============================================================================
xls    = pd.ExcelFile(FILE_Q4)
df_sum = pd.read_excel(xls, sheet_name="Summary_Metrics")

orders = ["A", "B", "C", "D", "E"]
x_idx  = np.arange(len(orders))

# ==============================================================================
# 4. Fit the lower-right panel of Fig. 5 at 7.2 x 3.45 inches
# ==============================================================================
fig = plt.figure(figsize=(7.2, 3.45), facecolor="white")
gs  = fig.add_gridspec(1, 2, wspace=0.28, top=0.79, bottom=0.21, left=0.095, right=0.985)
ax1 = fig.add_subplot(gs[0, 0])
ax2 = fig.add_subplot(gs[0, 1])

for ax in (ax1, ax2):
    ax.axvspan(1 - 0.36, 1 + 0.36, color=COL_REF_BG, alpha=0.95, zorder=0)
    ax.axhline(1.0, color=COL_INK, linestyle="--", linewidth=0.85, zorder=1)
    ax.yaxis.grid(True, linestyle="--", alpha=0.32, color=COL_MUTED)
    ax.set_axisbelow(True)

# Left panel, E. coli (eciML1515)
sub_ec = df_sum[df_sum["Species"] == "eciML1515"].set_index("OrderCode").loc[orders]
offsets_ec = [-0.15, -0.05, 0.05, 0.15]

for (col, lbl, color, marker, ms), dx in zip(MOD_SPECS, offsets_ec):
    vals = sub_ec[col].values
    ax1.plot(x_idx + dx, vals, color=color, linewidth=1.35, alpha=0.72, zorder=2)
    ax1.scatter(x_idx + dx, vals, color=color, marker=marker, s=ms**2,
                edgecolors=COL_INK, linewidth=0.45, zorder=4, label=lbl)

# Match each value label to its line color
ax1.text(0 + 0.05, sub_ec.loc["A", "Rel_MaxMu"] + 0.06, "1.30×",
         ha="center", va="bottom", fontsize=7.0, color="#935E49", fontweight="bold")
ax1.annotate("+31% $^{13}$C",
             xy=(2 + 0.15, sub_ec.loc["C", "Rel_C13"] + 0.03),
             xytext=(2.5, 1.56), ha="center", va="bottom",
             fontsize=7.0, fontweight="bold", color="#4B7268",
             arrowprops=dict(arrowstyle="->", color="#4B7268", lw=0.75))
ax1.annotate("+68% Exch.",
             xy=(4 - 0.05, sub_ec.loc["E", "Rel_Exchange"] + 0.03),
             xytext=(3.75, 1.85), ha="center", va="bottom",
             fontsize=7.0, fontweight="bold", color="#8C6E3D",
             arrowprops=dict(arrowstyle="->", color="#8C6E3D", lw=0.75))

ax1.set_title(r"$\it{E.\ coli}$ (100% LP feas.)", fontsize=8.8, pad=6, color=COL_INK)
ax1.set_ylabel("Relative RMSE vs. B* (1.0×)")
ax1.set_xticks(x_idx)
ax1.set_xticklabels(["A", "B*", "C", "D", "E"])
ax1.set_xlim(-0.55, 4.55)
ax1.set_ylim(0.30, 2.10)
ax1.set_yticks([0.5, 1.0, 1.5, 2.0])
ax1.set_yticklabels(["0.5×", "1.0×", "1.5×", "2.0×"])

# Right panel, S. cerevisiae (ecYeast)
sub_sc = df_sum[df_sum["Species"] == "ecYeast"].set_index("OrderCode").loc[orders]
offsets_sc = [-0.11, 0.0, 0.11]

for (col, lbl, color, marker, ms), dx in zip(MOD_SPECS[:3], offsets_sc):
    vals = sub_sc[col].values
    ax2.plot(x_idx + dx, vals, color=color, linewidth=1.35, alpha=0.72, zorder=2)
    ax2.scatter(x_idx + dx, vals, color=color, marker=marker, s=ms**2,
                edgecolors=COL_INK, linewidth=0.45, zorder=4)

ax2.set_yscale("log", base=2)
ax2.set_ylim(0.60, 13.0)
ax2.set_yticks([0.75, 1.0, 2.0, 4.0, 8.0])
ax2.set_yticklabels(["0.75×", "1.0×", "2.0×", "4.0×", "8.0×"])
ax2.yaxis.set_minor_locator(mticker.NullLocator())

ax2.text(0 + 0.11, sub_sc.loc["A", "Rel_MaxMu"] * 1.13, "7.63×\n(0/8 exact)",
         ha="center", va="bottom", fontsize=6.9, color="#935E49", fontweight="bold")
ax2.text(2 + 0.11, sub_sc.loc["C", "Rel_MaxMu"] * 1.15, "2.49×\n(0/8 exact)",
         ha="center", va="bottom", fontsize=6.9, color="#935E49", fontweight="bold")
ax2.annotate("+13–16%\nExch.",
             xy=(4, sub_sc.loc["E", "Rel_Exchange"] * 1.05),
             xytext=(3.52, 2.10), ha="center", va="bottom",
             fontsize=6.9, fontweight="bold", color="#8C6E3D",
             arrowprops=dict(arrowstyle="->", color="#8C6E3D", lw=0.75))

ax2.set_title(r"$\it{S.\ cerevisiae}$ (100% LP feas.)", fontsize=8.8, pad=6, color=COL_INK)
ax2.set_xticks(x_idx)
ax2.set_xticklabels(["A", "B*", "C", "D", "E"])
ax2.set_xlim(-0.55, 4.55)

# Shared frameless legend above both panels
handles, labels = ax1.get_legend_handles_labels()
fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.54, 1.00),
           ncol=4, frameon=False, fontsize=7.4, handletextpad=0.35, columnspacing=0.95)

# Workflow key below the panels
fig.text(0.54, 0.035,
         "A: mSA→ABC   |   B* (Ref.): mSA→ABC→GAUKS   |   C: mSA→GAUKS→ABC   |   D: mSA→GAUKS→ABC→GAUKS   |   E: mSA→GAUKS",
         ha="center", va="bottom", fontsize=7.0, color=COL_INK)

# Use the same bold 12.5 pt panel label as Q1.py
fig.text(0.01, 0.99, "i", fontsize=12.5, fontweight="bold", color="#111827", va="top", ha="left")

png_out = os.path.join(OUT_DIR, "Fig5i_Order_Permutation_v2.png")
svg_out = os.path.join(OUT_DIR, "Fig5i_Order_Permutation_v2.svg")
fig.savefig(png_out, dpi=600)
fig.savefig(svg_out)
plt.close(fig)
print("Saved:", png_out, "and", svg_out)
