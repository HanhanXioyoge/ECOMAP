import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.lines import Line2D
from matplotlib.colors import to_rgba, to_rgb

# ==============================================================================
# 1. Paths
# ==============================================================================
CSV_FILE = 'all_model_rmse_flux.csv'
OUT_DIR = './figures_fig4'
os.makedirs(OUT_DIR, exist_ok=True)

df = pd.read_csv(CSV_FILE)
df = df[df['Status'] == 'OK'].copy()

# Use unweighted flux_JB for E. coli and flux for S. cerevisiae and C. glutamicum
ecoli_models = [
    ('mSA_ABC_SMF_flux_JB_GAUKS', 'mSA_ABC_SMF_GAUKS'),
    ('mSA_ABC_SMF_flux_JB',       'mSA_ABC_SMF'),
    ('mSA_ABC_SF_flux_JB_GAUKS',  'mSA_ABC_SF_GAUKS'),
    ('mSA_ABC_SF_flux_JB',        'mSA_ABC_SF'),
    ('mSA_ABC_S_flux_JB_GAUKS',   'mSA_ABC_S_GAUKS'),
    ('mSA_GAUKS',                 'mSA_GAUKS'),
    ('mSA',                       'mSA'),
    ('PRESTO',                    'PRESTO'),
    ('ECMpy',                     'ECMpy'),
    ('GECKO',                     'GECKO'),
    ('Init',                      'Init'),
]

yeast_models = [
    ('mSA_ABC_SMF_flux_GAUKS', 'mSA_ABC_SMF_GAUKS'),
    ('mSA_ABC_SMF_flux',       'mSA_ABC_SMF'),
    ('mSA_ABC_SF_flux_GAUKS',  'mSA_ABC_SF_GAUKS'),
    ('mSA_ABC_SF_flux',        'mSA_ABC_SF'),
    ('mSA_ABC_S_flux_GAUKS',   'mSA_ABC_S_GAUKS'),
    ('mSA_GAUKS',              'mSA_GAUKS'),
    ('mSA',                    'mSA'),
    ('ECMpy',                  'ECMpy'),
    ('GECKO',                  'GECKO'),
    ('PRESTO',                 'PRESTO'),
    ('Init',                   'Init'),
]

cglut_models = [
    ('mSA_ABC_SM_flux_GAUKS', 'mSA_ABC_SM_GAUKS'),
    ('mSA_ABC_SM_flux',       'mSA_ABC_SM'),
    ('mSA_ABC_S_flux_GAUKS',  'mSA_ABC_S_GAUKS'),
    ('mSA_GAUKS',             'mSA_GAUKS'),
    ('mSA',                   'mSA'),
    ('sSA',                   'sSA'),
    ('Init',                  'Init'),
]

# ==============================================================================
# 2. Figure colors and typography
# ==============================================================================
plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': 8.4,
    'axes.labelsize': 8.8,
    'xtick.labelsize': 7.8,
    'ytick.labelsize': 8.2,
    'legend.fontsize': 8.0,
    'axes.linewidth': 0.75,
    'xtick.major.width': 0.75,
    'ytick.major.width': 0.75,
    'xtick.major.size': 2.8,
    'ytick.major.size': 2.8,
    'axes.spines.top': False,
    'axes.spines.right': False,
    'svg.fonttype': 'none',      # Keep vector text editable
    'figure.dpi': 300,
    'savefig.dpi': 600,
    'savefig.bbox': 'tight',
    'savefig.pad_inches': 0.08
})

def blend_with_white(hex_col, alpha=0.22):
    """Blend with white to produce opaque RGB colors that hide the dashed lines underneath."""
    r, g, b = to_rgb(hex_col)
    return (alpha * r + (1 - alpha), alpha * g + (1 - alpha), alpha * b + (1 - alpha))

MOD_SPECS = [
    ('S_Growth_RMSE',   'Growth',    '#82ADD0', 'o', '{:.3f}'),  # Light blue
    ('S_Exchange_RMSE', 'Exchange',  '#FCD28C', 's', '{:.2f}'),  # Warm yellow
    ('M_RMSE',          'Max μ',     '#EB6368', '^', '{:.3f}'),  # Coral
    ('C13_RMSE',        r'$^{13}$C', '#D6D6D6', 'D', '{:.2f}'),  # Light gray
]

COL_INK     = '#1F2937'
COL_SUBTEXT = '#64748B'
COL_GOLD_BG = '#FFFBEB'
COL_BASE_BG = '#F8FAFC'
COL_DIV     = '#E2E8F0'
COL_SEP     = '#94A3B8'
COL_LINE_TR = '#94A3B8'  # Dashed lines for training observations
COL_LINE_TE = '#64748B'  # Solid lines for test observations

species_blocks = [
    ('a', 'eciML1515', r'$\it{E.\ coli}$ (eciML1515)',      ecoli_models, 7),
    ('b', 'ecYeast',   r'$\it{S.\ cerevisiae}$ (ecYeast)',  yeast_models, 7),
    ('c', 'eciCW773',  r'$\it{C.\ glutamicum}$ (eciCW773)', cglut_models, 6),
]

# ==============================================================================
# 3. Plot each species
# ==============================================================================
fig = plt.figure(figsize=(12.2, 13.6))
outer_gs = fig.add_gridspec(3, 1, height_ratios=[11, 11, 7.2], hspace=0.20)

for b_idx, (panel_let, sp, sp_title, mlist, n_ecomap) in enumerate(species_blocks):
    inner_gs = outer_gs[b_idx].subgridspec(1, 2, width_ratios=[1.25, 1.35], wspace=0.05)
    ax_left  = fig.add_subplot(inner_gs[0, 0])
    ax_right = fig.add_subplot(inner_gs[0, 1])

    n_m = len(mlist)
    pitch = 2.8
    y_centers = np.array([pitch * (n_m - 1 - i) for i in range(n_m)])
    y_tr_arr  = y_centers + 0.66   # Upper row for training data
    y_te_arr  = y_centers - 0.66   # Lower row for test data

    sub_sp = df[df['Species'] == sp]
    tr_df = sub_sp[sub_sp['Split'] == 'Train'].set_index('ModelName')
    te_df = sub_sp[sub_sp['Split'] == 'Test'].set_index('ModelName')

    raw_tr = np.full((n_m, 4), np.nan)
    raw_te = np.full((n_m, 4), np.nan)
    for r_idx, (m_raw, _) in enumerate(mlist):
        for c_idx, (m_key, _, _, _, _) in enumerate(MOD_SPECS):
            if m_raw in tr_df.index:
                raw_tr[r_idx, c_idx] = tr_df.loc[m_raw, m_key]
            if m_raw in te_df.index:
                raw_te[r_idx, c_idx] = te_df.loc[m_raw, m_key]

    # Log-transform and scale train and test values together within each species and metric
    norm_tr = np.full_like(raw_tr, np.nan)
    norm_te = np.full_like(raw_te, np.nan)
    for c_idx in range(4):
        combined = np.concatenate([raw_tr[:, c_idx], raw_te[:, c_idx]])
        valid = np.isfinite(combined) & (combined > 0)
        if np.any(valid):
            lvals = np.log10(combined[valid])
            lmin, lmax = lvals.min(), lvals.max()
            if lmax > lmin:
                tr_v = np.isfinite(raw_tr[:, c_idx]) & (raw_tr[:, c_idx] > 0)
                te_v = np.isfinite(raw_te[:, c_idx]) & (raw_te[:, c_idx] > 0)
                norm_tr[tr_v, c_idx] = (np.log10(raw_tr[tr_v, c_idx]) - lmin) / (lmax - lmin)
                norm_te[te_v, c_idx] = (np.log10(raw_te[te_v, c_idx]) - lmin) / (lmax - lmin)

    y_min = -pitch * 0.55
    y_max = (n_m - 1) * pitch + pitch * 0.55

    # Left panel. Paired rows on a normalized log10 scale
    ax_left.axhspan(y_centers[0] - pitch * 0.48, y_centers[0] + pitch * 0.48,
                    color=COL_GOLD_BG, zorder=0)
    if n_ecomap < n_m:
        y_sep = y_centers[n_ecomap] + pitch * 0.50
        ax_left.axhspan(y_min, y_sep, color=COL_BASE_BG, zorder=0)
        ax_left.axhline(y_sep, color=COL_SEP, linestyle='--', lw=0.9, zorder=2)

    for r_idx in range(n_m - 1):
        ax_left.axhline(y_centers[r_idx] - pitch * 0.50, color=COL_DIV, lw=0.55, zorder=1)

    for r_idx in range(n_m):
        y_tr, y_te = y_tr_arr[r_idx], y_te_arr[r_idx]

        # Training points with opaque light fills and thick outlines above dashed lines
        v_tr = norm_tr[r_idx, :]
        ok_tr = v_tr[np.isfinite(v_tr)]
        if len(ok_tr) >= 2:
            ax_left.plot([ok_tr.min(), ok_tr.max()], [y_tr, y_tr],
                         color=COL_LINE_TR, linestyle='--', lw=1.0, zorder=2)
        for c_idx, (_, _, col_hex, mk, _) in enumerate(MOD_SPECS):
            if np.isfinite(v_tr[c_idx]):
                ax_left.scatter(v_tr[c_idx], y_tr, marker=mk, s=36,
                                facecolor=blend_with_white(col_hex, alpha=0.22),
                                edgecolor=col_hex, linewidth=1.35, zorder=4)

        # Solid test points with thin white outlines above solid lines
        v_te = norm_te[r_idx, :]
        ok_te = v_te[np.isfinite(v_te)]
        if len(ok_te) >= 2:
            ax_left.plot([ok_te.min(), ok_te.max()], [y_te, y_te],
                         color=COL_LINE_TE, linestyle='-', lw=1.4, zorder=2)
        for c_idx, (_, _, col_hex, mk, _) in enumerate(MOD_SPECS):
            if np.isfinite(v_te[c_idx]):
                ax_left.scatter(v_te[c_idx], y_te, marker=mk, s=60,
                                facecolor=col_hex, edgecolor='white',
                                linewidth=0.75, zorder=5)

        ax_left.text(1.035, y_tr, 'Tr', va='center', ha='left', fontsize=6.6, color='#94A3B8')
        ax_left.text(1.035, y_te, 'Te', va='center', ha='left', fontsize=6.8, fontweight='bold', color=COL_INK)

    ax_left.set_xlim(-0.05, 1.10)
    ax_left.set_xticks([0.0, 0.25, 0.50, 0.75, 1.0])
    ax_left.set_xticklabels(['0', '0.25', '0.50', '0.75', '1'])
    ax_left.set_ylim(y_min, y_max)
    ax_left.set_yticks(y_centers)
    ax_left.set_yticklabels([m[1] for m in mlist], fontsize=8.1)
    ax_left.get_yticklabels()[0].set_fontweight('bold')
    ax_left.get_yticklabels()[0].set_color('#111827')
    ax_left.xaxis.grid(True, linestyle=':', alpha=0.45, color='#CBD5E1')
    ax_left.set_axisbelow(True)

    ax_left.text(-0.38, 1.018, panel_let, transform=ax_left.transAxes,
                 fontsize=13.0, fontweight='bold', color='#111827', va='bottom', ha='left')
    ax_left.text(-0.31, 1.018, sp_title, transform=ax_left.transAxes,
                 fontsize=9.6, fontweight='bold', color='#1F2937', va='bottom', ha='left')

    if b_idx == 2:
        ax_left.set_xlabel(r'Log-scaled normalized RMSE ($\log_{10}$ 0–1 per modality)', labelpad=6)

    # Right panel. Table with rounded data bars
    ax_right.set_xlim(0, 4.0)
    ax_right.set_ylim(y_min, y_max)
    ax_right.spines['left'].set_visible(False)
    ax_right.spines['bottom'].set_visible(False)
    ax_right.set_xticks([])
    ax_right.set_yticks([])

    ax_right.axhspan(y_centers[0] - pitch * 0.48, y_centers[0] + pitch * 0.48,
                     color=COL_GOLD_BG, zorder=0)
    if n_ecomap < n_m:
        y_sep = y_centers[n_ecomap] + pitch * 0.50
        ax_right.axhspan(y_min, y_sep, color=COL_BASE_BG, zorder=0)
        ax_right.axhline(y_sep, color=COL_SEP, linestyle='--', lw=0.9, zorder=3)

    for r_idx in range(n_m - 1):
        ax_right.axhline(y_centers[r_idx] - pitch * 0.50, color=COL_DIV, lw=0.55, zorder=1)
    for x_col in [1.0, 2.0, 3.0]:
        ax_right.axvline(x_col, color='#F1F5F9', lw=0.9, zorder=1)

    bar_x0, bar_max_w = 0.06, 0.50
    bar_h_tr, bar_h_te = 0.42, 0.64

    for r_idx in range(n_m):
        y_tr, y_te = y_tr_arr[r_idx], y_te_arr[r_idx]
        for c_idx, (_, _, col_hex, _, fmt_str) in enumerate(MOD_SPECS):
            # Training bars and raw values
            rv_tr, nv_tr = raw_tr[r_idx, c_idx], norm_tr[r_idx, c_idx]
            if np.isfinite(rv_tr):
                ax_right.add_patch(FancyBboxPatch(
                    (c_idx + bar_x0, y_tr - bar_h_tr / 2), bar_max_w, bar_h_tr,
                    boxstyle="round,pad=0.0,rounding_size=0.06",
                    facecolor='#F1F5F9', edgecolor='none', zorder=1))
                ax_right.add_patch(FancyBboxPatch(
                    (c_idx + bar_x0, y_tr - bar_h_tr / 2), max(0.035, nv_tr * bar_max_w), bar_h_tr,
                    boxstyle="round,pad=0.0,rounding_size=0.06",
                    facecolor=to_rgba(col_hex, alpha=0.35), edgecolor='none', zorder=2))
                ax_right.text(c_idx + 0.94, y_tr, fmt_str.format(rv_tr),
                              ha='right', va='center', fontsize=7.0, color=COL_SUBTEXT, zorder=3)
            else:
                ax_right.text(c_idx + 0.94, y_tr, '—', ha='right', va='center', fontsize=7.0, color='#CBD5E1', zorder=3)

            # Test bars and bold raw values
            rv_te, nv_te = raw_te[r_idx, c_idx], norm_te[r_idx, c_idx]
            if np.isfinite(rv_te):
                ax_right.add_patch(FancyBboxPatch(
                    (c_idx + bar_x0, y_te - bar_h_te / 2), bar_max_w, bar_h_te,
                    boxstyle="round,pad=0.0,rounding_size=0.08",
                    facecolor='#F1F5F9', edgecolor='none', zorder=1))
                ax_right.add_patch(FancyBboxPatch(
                    (c_idx + bar_x0, y_te - bar_h_te / 2), max(0.04, nv_te * bar_max_w), bar_h_te,
                    boxstyle="round,pad=0.0,rounding_size=0.08",
                    facecolor=to_rgba(col_hex, alpha=0.88), edgecolor='none', zorder=2))
                ax_right.text(c_idx + 0.94, y_te, fmt_str.format(rv_te),
                              ha='right', va='center', fontsize=7.4, fontweight='bold',
                              color='#111827', zorder=3)
            else:
                ax_right.text(c_idx + 0.94, y_te, '—', ha='right', va='center', fontsize=7.0, color='#CBD5E1', zorder=3)

    if b_idx == 0:
        for c_idx, (_, hdr, col_hex, _, _) in enumerate(MOD_SPECS):
            ax_right.text(c_idx + 0.50, y_max + 0.35, hdr, ha='center', va='bottom',
                          fontsize=8.4, fontweight='bold', color=COL_INK, clip_on=False)
            ax_right.plot([c_idx + 0.12, c_idx + 0.88], [y_max + 0.12, y_max + 0.12],
                          color=col_hex, lw=2.5, solid_capstyle='round', clip_on=False)

# ==============================================================================
# 4. Shared legend and figure export
# ==============================================================================
leg_handles = [
    Line2D([0], [0], marker='o', color='none', markerfacecolor='#82ADD0', markeredgecolor='white',
           markeredgewidth=0.6, markersize=7.2, label='Constrained growth (h⁻¹)'),
    Line2D([0], [0], marker='s', color='none', markerfacecolor='#FCD28C', markeredgecolor='white',
           markeredgewidth=0.6, markersize=6.6, label='Constrained exchange (mmol·gDW⁻¹·h⁻¹)'),
    Line2D([0], [0], marker='^', color='none', markerfacecolor='#EB6368', markeredgecolor='white',
           markeredgewidth=0.6, markersize=7.2, label='Unconstrained max growth (h⁻¹)'),
    Line2D([0], [0], marker='D', color='none', markerfacecolor='#D6D6D6', markeredgecolor='white',
           markeredgewidth=0.6, markersize=6.4, label=r'$^{13}$C internal flux (mmol·gDW⁻¹·h⁻¹)'),
    Line2D([0], [0], marker='o', color=COL_LINE_TE, lw=1.4, markerfacecolor=COL_INK, markeredgecolor='white',
           markeredgewidth=0.6, markersize=7.0, label='Lower row (Te, solid/thick bar): Held-out Test'),
    Line2D([0], [0], marker='o', color=COL_LINE_TR, linestyle='--', lw=1.0,
           markerfacecolor=blend_with_white(COL_INK, 0.22), markeredgecolor=COL_INK,
           markeredgewidth=1.2, markersize=5.8, label='Upper row (Tr, tinted/thin bar): Train'),
]
fig.legend(handles=leg_handles, loc='lower center', bbox_to_anchor=(0.50, 0.025),
           ncol=3, frameon=False, fontsize=8.0, columnspacing=1.4, handletextpad=0.5)

fig.savefig(os.path.join(OUT_DIR, 'Fig4_Nature_InCellBar_FluxJB.svg'))
fig.savefig(os.path.join(OUT_DIR, 'Fig4_Nature_InCellBar_FluxJB.png'), dpi=600)
plt.close(fig)
print("Saved SVG and 600-DPI PNG to:", os.path.abspath(OUT_DIR))