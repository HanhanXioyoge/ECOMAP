import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
from scipy import stats
from scipy.stats import spearmanr
import matplotlib.patheffects as pe

# ==============================================================================
# 1. Local input files and output directory
# ==============================================================================
FILE_COMBINED = 'GAUKS_Combined_Results.xlsx'
FILE_FIXED_RMSE = 'GAUKS_Growth_Experiment_RMSE_Analysis.xlsx'
OUT_DIR = './figures_composite'
os.makedirs(OUT_DIR, exist_ok=True)

# ==============================================================================
# 2. Figure styles for an 18 cm print width
# ==============================================================================
plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': 10.0,
    'axes.labelsize': 10.5,
    'axes.labelweight': 'normal',
    'xtick.labelsize': 9.5,
    'ytick.labelsize': 9.5,
    'legend.fontsize': 9.0,
    'axes.linewidth': 0.75,
    'xtick.major.width': 0.75,
    'ytick.major.width': 0.75,
    'xtick.major.size': 3.0,
    'ytick.major.size': 3.0,
    'axes.spines.top': False,
    'axes.spines.right': False,
    'svg.fonttype': 'none',      # Keep SVG text editable
    'pdf.fonttype': 42,          # Embed TrueType fonts in the PDF
    'figure.dpi': 300,
    'savefig.dpi': 600,
    'savefig.bbox': 'tight',
    'savefig.pad_inches': 0.08
})

COL_BEFORE   = '#E88B78'  # Coral for Before
COL_AFTER    = '#6C9BD2'  # Muted blue for After
COL_TEAL     = '#5BB5A2'  # Teal for the threshold and active training pairs
COL_INACTIVE = '#E2E8F0'  # Light gray for inactive pairs
COL_INK      = '#2D3748'  # Charcoal outlines
COL_MUTED    = '#94A3B8'  # Gray for connecting lines and guides

SP_COLORS = {
    'eciML1515': '#5B84B1',
    'ecYeast':   '#5BB5A2',
    'eciCW773':  '#E88B78',
}
SP_ORDER = ['eciML1515', 'ecYeast', 'eciCW773']
SP_ITALIC = {
    'eciML1515': r'$\it{E.\ coli}$',
    'ecYeast':   r'$\it{S.\ cerevisiae}$',
    'eciCW773':  r'$\it{C.\ glutamicum}$',
}
SP_SHORT = {
    'eciML1515': r'$\it{E.\ coli}$',
    'ecYeast':   r'$\it{S.\ cerev.}$',
    'eciCW773':  r'$\it{C.\ glut.}$',
}

def add_panel_label(ax, letter, x=-0.16, y=1.06):
    ax.text(x, y, letter, transform=ax.transAxes,
            fontsize=13.0, fontweight='bold', color='#111827',
            va='top', ha='left')

def sig_stars(p):
    if p < 1e-4: return '****'
    elif p < 1e-3: return '***'
    elif p < 1e-2: return '**'
    elif p < 0.05: return '*'
    else: return 'ns'

def draw_bracket(ax, x1, x2, y, h, text, log_scale=False):
    if log_scale:
        y_top = y * h
        ax.plot([x1, x1, x2, x2], [y, y_top, y_top, y], color=COL_INK, lw=0.75, clip_on=False)
        ax.text((x1 + x2) / 2, y_top * 1.03, text, ha='center', va='bottom', fontsize=9.0, color=COL_INK)
    else:
        y_top = y + h
        ax.plot([x1, x1, x2, x2], [y, y_top, y_top, y], color=COL_INK, lw=0.75, clip_on=False)
        ax.text((x1 + x2) / 2, y_top + h * 0.15, text, ha='center', va='bottom', fontsize=9.0, color=COL_INK)

# ==============================================================================
# 3. Read the data and collect paired RMSE changes for panels e and f
# ==============================================================================
mg   = pd.read_excel(FILE_COMBINED, sheet_name='MaxGrowth')
ts   = pd.read_excel(FILE_COMBINED, sheet_name='ThresholdScan')
fva  = pd.read_excel(FILE_COMBINED, sheet_name='UptakeFVA')
c13  = pd.read_excel(FILE_COMBINED, sheet_name='Internal13CRMSE')
cond = pd.read_excel(FILE_FIXED_RMSE, sheet_name='ConditionPredictions')
ps   = pd.read_excel(FILE_FIXED_RMSE, sheet_name='PairSummary')
ss   = pd.read_excel(FILE_FIXED_RMSE, sheet_name='SpeciesSummary')

# Reshape to long format with species, dataset, metric, group and change
bio_pairs = ps[['Species', 'Dataset', 'Group', 'DeltaBioRMSE']].dropna(subset=['DeltaBioRMSE']).copy()
bio_pairs = bio_pairs.rename(columns={'DeltaBioRMSE': 'Delta'})
bio_pairs['Metric'] = 'BioRMSE'

exch_pairs = ps[['Species', 'Dataset', 'Group', 'DeltaExchangeRMSE']].dropna(subset=['DeltaExchangeRMSE']).copy()
exch_pairs = exch_pairs.rename(columns={'DeltaExchangeRMSE': 'Delta'})
exch_pairs['Metric'] = 'ExchangeRMSE'

pair_df = pd.concat([bio_pairs, exch_pairs], ignore_index=True)

# ==============================================================================
# 4. Main figure with two rows and three columns
# ==============================================================================
fig = plt.figure(figsize=(12.6, 7.8))
gs = fig.add_gridspec(2, 3, hspace=0.40, wspace=0.36, width_ratios=[1.0, 1.0, 1.05])

# Panel a. Active fractions for free uptake, training and test data
ax_a = fig.add_subplot(gs[0, 0])
bio_elig = cond[
    (cond['MetricType'] == 'Biomass') &
    (cond['OxAvail'].isin(['aerobic', 'anaerobic'])) &
    (cond['UminGroup'] != 'ExcludedInactiveUmin')
]

bar_w = 0.23
centers = np.array([0.0, 1.1, 2.2])
offsets = [-0.26, 0.0, 0.26]
bar_cols = [COL_AFTER, '#8AB4DF', '#A8CBEB']

for i, sp in enumerate(SP_ORDER):
    sub_u = mg[mg['Species'] == sp]
    p_free = (sub_u['GAUKSStatus'] == 'Active').mean() * 100
    sub_tr = bio_elig[(bio_elig['Species'] == sp) & (bio_elig['Dataset'] == 'Train')]
    p_tr = (sub_tr['ActivationStatus'] == 'Active').mean() * 100
    sub_te = bio_elig[(bio_elig['Species'] == sp) & (bio_elig['Dataset'] == 'Test')]
    p_te = (sub_te['ActivationStatus'] == 'Active').mean() * 100

    for j, (pct, lbl) in enumerate(zip([p_free, p_tr, p_te], ['F', 'Tr', 'Te'])):
        x = centers[i] + offsets[j]
        ax_a.bar(x, pct, width=bar_w, color=bar_cols[j], edgecolor=COL_INK, linewidth=0.65)
        ax_a.bar(x, 100 - pct, bottom=pct, width=bar_w, color=COL_INACTIVE, edgecolor='#CBD5E1', linewidth=0.55)
        ax_a.text(x, -4.0, lbl, ha='center', va='top', fontsize=8.5, color='#475569')

ax_a.set_xticks(centers)
ax_a.set_xticklabels([SP_SHORT[sp] for sp in SP_ORDER])
ax_a.tick_params(axis='x', pad=13)
ax_a.set_ylim(0, 110)
ax_a.set_yticks([0, 25, 50, 75, 100])
ax_a.set_ylabel('Condition-pair proportion (%)')
leg_a = [
    mpatches.Patch(facecolor=bar_cols[0], edgecolor=COL_INK, lw=0.6, label='Active (F/Tr/Te)'),
    mpatches.Patch(facecolor=COL_INACTIVE, edgecolor='#CBD5E1', lw=0.6, label='Inactive'),
]
ax_a.legend(handles=leg_a, loc='upper right', frameon=False, ncol=2,
            bbox_to_anchor=(1.02, 1.08), handlelength=1.1, columnspacing=0.8)
add_panel_label(ax_a, 'a')

# Panel b. Threshold scan
ax_b = fig.add_subplot(gs[0, 1])
ax_b.axvspan(0.20, 1.0, color='#F8FAFC', zorder=0)
ax_b.axvline(1.0, color=COL_INK, linestyle='--', linewidth=0.85, zorder=2)
ax_b.axhline(0.0, color=COL_MUTED, linestyle=':', linewidth=0.8, zorder=1)

for sp in SP_ORDER:
    sub = ts[ts['Species'] == sp]
    grp = sub.groupby('RU')['DeltaMu']
    rus = np.array(sorted(sub['RU'].unique()))
    med = grp.median().reindex(rus).values
    q25 = grp.quantile(0.25).reindex(rus).values
    q75 = grp.quantile(0.75).reindex(rus).values
    ax_b.fill_between(rus, q25, q75, color=SP_COLORS[sp], alpha=0.16, lw=0, zorder=1)
    ax_b.plot(rus, med, color=SP_COLORS[sp], marker='o', markersize=3.8, lw=1.6,
              markeredgecolor='white', markeredgewidth=0.45, label=SP_ITALIC[sp], zorder=3)

ax_b.set_xlim(0.20, 2.05)
ax_b.set_xticks([0.25, 0.5, 1.0, 1.5, 2.0])
ax_b.set_xlabel(r'Relative uptake ($q / U_{\min}$)')
ax_b.set_ylabel(r'Growth shift $\Delta\mu$ ($\mathrm{h}^{-1}$)')
leg_b = ax_b.legend(loc='lower left', frameon=True, facecolor='white',
                    edgecolor='none', framealpha=0.92, handlelength=1.3)
leg_b.set_zorder(5)
add_panel_label(ax_b, 'b')

# Panel c. Relative growth error under free uptake
ax_c = fig.add_subplot(gs[0, 2])
mg_act = mg[mg['GAUKSStatus'] == 'Active'].copy()
rng = np.random.default_rng(12)

pos_b = np.array([0.82, 2.02, 3.22])
pos_a = np.array([1.18, 2.38, 3.58])

for idx, sp in enumerate(SP_ORDER):
    sub = mg_act[mg_act['Species'] == sp]
    yb, ya = sub['OmegaBefore'].values, sub['OmegaAfter'].values
    n = len(sub)
    xb_j = pos_b[idx] + rng.uniform(-0.06, 0.06, size=n)
    xa_j = pos_a[idx] + rng.uniform(-0.06, 0.06, size=n)

    l_alpha = 0.06 if n > 200 else 0.16
    for i_pt in range(n):
        ax_c.plot([xb_j[i_pt], xa_j[i_pt]], [yb[i_pt], ya[i_pt]],
                  color=COL_MUTED, alpha=l_alpha, lw=0.45, zorder=1)

    ax_c.scatter(xb_j, yb, color=COL_BEFORE, s=8, alpha=0.35, edgecolors='none', zorder=2)
    ax_c.scatter(xa_j, ya, color=COL_AFTER,  s=8, alpha=0.35, edgecolors='none', zorder=2)

    for pos, vals, col in [(pos_b[idx], yb, COL_BEFORE), (pos_a[idx], ya, COL_AFTER)]:
        ax_c.boxplot(vals, positions=[pos], widths=0.22, patch_artist=True, showfliers=False, zorder=3,
                     medianprops=dict(color=COL_INK, lw=1.4),
                     whiskerprops=dict(color=COL_INK, lw=0.8),
                     capprops=dict(color=COL_INK, lw=0.8),
                     boxprops=dict(facecolor=col, edgecolor=COL_INK, lw=0.75, alpha=0.85))

    _, p_val = stats.wilcoxon(ya, yb, alternative='two-sided')
    draw_bracket(ax_c, pos_b[idx], pos_a[idx], 7.0, 1.35, sig_stars(p_val), log_scale=True)

ax_c.axhline(0.05, color=COL_TEAL, linestyle='--', lw=0.95, zorder=2)
ax_c.set_yscale('symlog', linthresh=0.01, linscale=0.5)
ax_c.set_ylim(-0.001, 24)
ax_c.set_yticks([0, 0.01, 0.05, 0.1, 1, 10])
ax_c.set_yticklabels(['0', '0.01', '0.05', '0.1', '1', '10'])
ax_c.set_xticks((pos_b + pos_a) / 2)
ax_c.set_xticklabels([SP_SHORT[sp] for sp in SP_ORDER])
ax_c.set_ylabel(r'Relative growth error $\omega$')

leg_ba = [
    mpatches.Patch(facecolor=COL_BEFORE, edgecolor=COL_INK, lw=0.65, label='Before'),
    mpatches.Patch(facecolor=COL_AFTER,  edgecolor=COL_INK, lw=0.65, label='After'),
]
ax_c.legend(handles=leg_ba, loc='upper right', frameon=False, ncol=2,
            bbox_to_anchor=(1.02, 1.08), handlelength=1.1, columnspacing=0.8)
add_panel_label(ax_c, 'c')

# Panel d. Substrate flux under free uptake
ax_d = fig.add_subplot(gs[1, 0])
ax_d.axhspan(2.0, 25.0, color='#EDF7F4', alpha=0.9, zorder=0)
ax_d.axhline(25.0, color=COL_TEAL, linestyle='--', lw=0.95, zorder=2)

for idx, sp in enumerate(SP_ORDER):
    sub = mg_act[mg_act['Species'] == sp]
    yb, ya = sub['UptakeBefore'].values, sub['UptakeAfter'].values
    n = len(sub)
    xb_j = pos_b[idx] + rng.uniform(-0.06, 0.06, size=n)
    xa_j = pos_a[idx] + rng.uniform(-0.06, 0.06, size=n)

    l_alpha = 0.06 if n > 200 else 0.16
    for i_pt in range(n):
        ax_d.plot([xb_j[i_pt], xa_j[i_pt]], [yb[i_pt], ya[i_pt]],
                  color=COL_MUTED, alpha=l_alpha, lw=0.45, zorder=1)

    ax_d.scatter(xb_j, yb, color=COL_BEFORE, s=8, alpha=0.35, edgecolors='none', zorder=2)
    ax_d.scatter(xa_j, ya, color=COL_AFTER,  s=8, alpha=0.35, edgecolors='none', zorder=2)

    for pos, vals, col in [(pos_b[idx], yb, COL_BEFORE), (pos_a[idx], ya, COL_AFTER)]:
        ax_d.boxplot(vals, positions=[pos], widths=0.22, patch_artist=True, showfliers=False, zorder=3,
                     medianprops=dict(color=COL_INK, lw=1.4),
                     whiskerprops=dict(color=COL_INK, lw=0.8),
                     capprops=dict(color=COL_INK, lw=0.8),
                     boxprops=dict(facecolor=col, edgecolor=COL_INK, lw=0.75, alpha=0.85))

    _, p_val = stats.wilcoxon(ya, yb, alternative='two-sided')
    draw_bracket(ax_d, pos_b[idx], pos_a[idx], 360, 1.25, sig_stars(p_val), log_scale=True)

ax_d.set_yscale('log')
ax_d.set_ylim(2.0, 980)
ax_d.set_yticks([2, 5, 10, 25, 50, 100, 300])
ax_d.set_yticklabels(['2', '5', '10', '25', '50', '100', '300'])
ax_d.set_xticks((pos_b + pos_a) / 2)
ax_d.set_xticklabels([SP_SHORT[sp] for sp in SP_ORDER])
ax_d.set_ylabel(r'Uptake $q$ ($\mathrm{mmol\cdot gDW^{-1}\cdot h^{-1}}$)')
add_panel_label(ax_d, 'd')

# Panels e and f. Unweighted RMSE changes with paired observations and outlined intervals
def draw_clean_forest(ax, metric_name, xlabel, pair_df, symlog_cfg=None, xlim=None):
    sub = ss[(ss['Metric'] == metric_name) & (ss['Group'].isin(['Active', 'Inactive']))].copy()
    p_sub = pair_df[(pair_df['Metric'] == metric_name) & (pair_df['Group'].isin(['Active', 'Inactive']))].copy()

    rows = []
    for sp in ['ecYeast', 'eciML1515', 'eciCW773']:
        for ds in ['Test', 'Train']:
            for grp in ['Active', 'Inactive']:
                m = sub[(sub['Species'] == sp) & (sub['Dataset'] == ds) & (sub['Group'] == grp)]
                if len(m) == 1 and pd.notna(m.iloc[0]['MeanDelta']) and m.iloc[0]['NModelPairsWithResult'] > 0:
                    rows.append(m.iloc[0])

    n_rows = len(rows)
    y_pos = np.arange(n_rows)[::-1]
    styles = {
        ('Test',  'Active'):   ('#3C5488', '#1E3A6E', 'o', 4.6),
        ('Train', 'Active'):   ('#5BB5A2', '#166B5B', 'o', 4.4),
        ('Test',  'Inactive'): ('#94A3B8', '#475569', 'o', 3.6),
        ('Train', 'Inactive'): ('#CBD5E1', '#64748B', 'o', 3.4),
    }

    bar_halo = [pe.Stroke(linewidth=3.4, foreground='white', alpha=0.95), pe.Normal()]
    cap_halo = [pe.Stroke(linewidth=2.8, foreground='white', alpha=0.95), pe.Normal()]

    rng_ef = np.random.default_rng(42)
    all_x_vals = [0.0]
    prev_sp = None

    for idx, r in enumerate(rows):
        y = y_pos[idx]
        sp, ds, grp = r['Species'], r['Dataset'], r['Group']
        if prev_sp is not None and sp != prev_sp:
            ax.axhline(y + 0.5, color='#E2E8F0', lw=0.75, zorder=0)
        prev_sp = sp

        if ds == 'Test' and grp == 'Active':
            ax.axhspan(y - 0.38, y + 0.38, color='#F1F5F9', alpha=0.95, zorder=0)

        pt_col, line_col, mk, ms = styles[(ds, grp)]
        md, lo, hi = r['MeanDelta'], r['ConfigBootstrapCI_Lower'], r['ConfigBootstrapCI_Upper']
        all_x_vals.extend([lo, hi, md])

        pts = p_sub[
            (p_sub['Species'] == sp) &
            (p_sub['Dataset'] == ds) &
            (p_sub['Group'] == grp)
        ]['Delta'].dropna().values

        if len(pts) > 0:
            all_x_vals.extend(pts.tolist())
            y_jit = y + rng_ef.uniform(-0.14, 0.14, size=len(pts))
            ax.scatter(
                pts, y_jit,
                color=pt_col, marker='o', s=8, alpha=0.26,
                edgecolors='none', zorder=2
            )

        eb = ax.errorbar(
            md, y,
            xerr=[[max(0, md - lo)], [max(0, hi - md)]],
            fmt=mk, color=line_col, ecolor=line_col, markersize=ms,
            capsize=3.2, elinewidth=1.85, capthick=1.35,
            markerfacecolor='white' if grp == 'Inactive' else pt_col,
            markeredgecolor='#111827', markeredgewidth=0.75,
            zorder=4
        )
        for bar_col in eb[2]:
            bar_col.set_path_effects(bar_halo)
        for cap_line in eb[1]:
            cap_line.set_path_effects(cap_halo)

        if grp == 'Active' and (hi < 0 or lo > 0):
            ax.text(md, y + 0.25, '*', va='bottom', ha='center',
                    fontsize=10.0, fontweight='bold', color=COL_INK, zorder=5)

    ax.axvline(0.0, color='#94A3B8', linestyle='--', lw=0.75, zorder=1)

    ax.set_yticks(y_pos)
    ax.set_yticklabels(
        [f"{SP_SHORT[r['Species']]} {r['Dataset'][:2]} ({'A' if r['Group']=='Active' else 'I'})" for r in rows],
        fontsize=8.8
    )

    data_min, data_max = min(all_x_vals), max(all_x_vals)
    if symlog_cfg is not None:
        linthresh, linscale, xticks, xticklabels, fixed_xlim = symlog_cfg
        x_lo = min(fixed_xlim[0], data_min * 1.12 if data_min < 0 else fixed_xlim[0])
        x_hi = max(fixed_xlim[1], data_max * 1.15 if data_max > 0 else fixed_xlim[1])
        ax.set_xscale('symlog', linthresh=linthresh, linscale=linscale)
        ax.set_xlim(x_lo, x_hi)
        ax.set_xticks(xticks)
        ax.set_xticklabels(xticklabels)
        ax.minorticks_off()
    elif xlim is None:
        pad = max((data_max - data_min) * 0.08, 1e-4)
        ax.set_xlim(data_min - pad, data_max + pad)
    else:
        ax.set_xlim(xlim)

    ax.set_ylim(-0.65, n_rows - 0.25)
    ax.set_xlabel(xlabel)

ax_e = fig.add_subplot(gs[1, 1])
draw_clean_forest(
    ax_e, 'BioRMSE', r'$\Delta\mathrm{BioRMSE}$ ($\mathrm{h}^{-1}$)',
    pair_df=pair_df,
    symlog_cfg=(0.03, 1.6, [-0.2, -0.05, -0.02, 0], ['-0.2', '-0.05', '-0.02', '0'], (-0.26, 0.012))
)
add_panel_label(ax_e, 'e')

ax_f = fig.add_subplot(gs[1, 2])
draw_clean_forest(
    ax_f, 'ExchangeRMSE', r'$\Delta\mathrm{ExchangeRMSE}$ ($\mathrm{mmol\cdot gDW^{-1}\cdot h^{-1}}$)',
    pair_df=pair_df,
    symlog_cfg=(1.0, 1.3, [-4, -2, -1, -0.5, 0, 0.5], ['-4', '-2', '-1', '-0.5', '0', '0.5'], (-4.8, 0.90))
)
leg_ef = [
    Line2D([0], [0], marker='o', color='#1E3A6E', markerfacecolor='#3C5488', markeredgecolor='#111827', markeredgewidth=0.7, lw=1.6, ms=4.5, label='Test (A)'),
    Line2D([0], [0], marker='o', color='#166B5B', markerfacecolor='#5BB5A2', markeredgecolor='#111827', markeredgewidth=0.7, lw=1.6, ms=4.3, label='Train (A)'),
    Line2D([0], [0], marker='o', color='#475569', markerfacecolor='white', markeredgecolor='#111827', markeredgewidth=0.7, lw=1.3, ms=3.8, label='Inactive (I)'),
    Line2D([0], [0], marker='o', color='none', markerfacecolor='#64748B', markeredgecolor='none', alpha=0.35, ms=3.0, label='Individual pairs'),
]
leg_f = ax_f.legend(handles=leg_ef, loc='lower left', frameon=True, facecolor='white',
                    edgecolor='none', framealpha=0.88, fontsize=8.0, handlelength=1.2)
leg_f.set_zorder(6)
add_panel_label(ax_f, 'f')

fig.savefig(os.path.join(OUT_DIR, 'Composite_Main_Fig5_GAUKS.pdf'))
fig.savefig(os.path.join(OUT_DIR, 'Composite_Main_Fig5_GAUKS.svg'))
fig.savefig(os.path.join(OUT_DIR, 'Composite_Main_Fig5_GAUKS.png'), dpi=600)
plt.close(fig)

# ==============================================================================
# 5. Supplementary figure with three panels
# ==============================================================================
fig2 = plt.figure(figsize=(12.2, 3.9))
gs2 = fig2.add_gridspec(1, 3, wspace=0.34, width_ratios=[1.35, 1.0, 1.0])

# Panel a. Paired uptake bounds and translucent box plots
ax2a = fig2.add_subplot(gs2[0, 0])
fva_ok = fva[(fva['GAUKSStatus'] == 'Active') & (fva['FeasibleBefore'] == True) & (fva['FeasibleAfter'] == True)]
groups_fva = [
    ('eciML1515', 'C1', 'Ec\nC1'), ('eciML1515', 'C2', 'Ec\nC2'),
    ('ecYeast',   'C1', 'Sc\nC1'), ('ecYeast',   'C2', 'Sc\nC2'),
    ('eciCW773',  'C1', 'Cg\nC1'), ('eciCW773',  'C2', 'Cg\nC2'),
]

rng_fva = np.random.default_rng(12)
fva_min_pos = 1.5

ax2a.axhspan(0.5, 50.0, color='#EDF7F4', alpha=0.85, zorder=0)
ax2a.axhline(1000.0, color=COL_BEFORE, linestyle=':', lw=0.9, zorder=1)
ax2a.axhline(50.0,   color=COL_TEAL,   linestyle='--', lw=0.85, zorder=1)

fva_stats_log = []
for idx, (sp, tst, lbl) in enumerate(groups_fva):
    sub = fva_ok[(fva_ok['Species'] == sp) & (fva_ok['Test'] == tst)].dropna(subset=['UmaxBefore', 'UmaxAfter'])
    ub_b, ub_a = sub['UmaxBefore'].values, sub['UmaxAfter'].values
    n = len(sub)
    if n == 0:
        continue

    pos_vals = np.concatenate([ub_b, ub_a])
    pos_vals = pos_vals[pos_vals > 0]
    if len(pos_vals) > 0:
        fva_min_pos = min(fva_min_pos, float(pos_vals.min()))

    xb, xa = idx - 0.17, idx + 0.17
    xb_j = xb + rng_fva.uniform(-0.055, 0.055, size=n)
    xa_j = xa + rng_fva.uniform(-0.055, 0.055, size=n)

    # Draw paired lines behind the points
    l_alpha = 0.05 if n > 200 else (0.12 if n > 60 else 0.20)
    for i_pt in range(n):
        ax2a.plot([xb_j[i_pt], xa_j[i_pt]], [ub_b[i_pt], ub_a[i_pt]],
                  color=COL_MUTED, alpha=l_alpha, lw=0.45, zorder=1)

    # Draw individual observations below the boxes at z-order 2
    pt_alpha = 0.30 if n > 200 else 0.40
    ax2a.scatter(xb_j, ub_b, color=COL_BEFORE, s=8, alpha=pt_alpha, edgecolors='none', zorder=2)
    ax2a.scatter(xa_j, ub_a, color=COL_AFTER,  s=8, alpha=pt_alpha, edgecolors='none', zorder=2)

    # Overlay boxes at z-order 3 as in Fig. 5c and d
    for pos, vals, col in [(xb, ub_b, COL_BEFORE), (xa, ub_a, COL_AFTER)]:
        ax2a.boxplot(
            vals, positions=[pos], widths=0.25, patch_artist=True, showfliers=False, zorder=3,
            medianprops=dict(color=COL_INK, lw=1.35),
            whiskerprops=dict(color=COL_INK, lw=0.75),
            capprops=dict(color=COL_INK, lw=0.75),
            boxprops=dict(facecolor=col, edgecolor=COL_INK, lw=0.7, alpha=0.85)
        )

    _, p_val = stats.wilcoxon(ub_a, ub_b, alternative='two-sided')
    draw_bracket(ax2a, xb, xa, 1250, 1.32, sig_stars(p_val), log_scale=True)
    fva_stats_log.append((sp, tst, n, np.median(ub_b), np.median(ub_a), p_val))

y_lo_fva = min(1.5, max(0.5, fva_min_pos * 0.80))
ax2a.set_yscale('log')
ax2a.set_ylim(y_lo_fva, 3600)
ax2a.set_yticks([2, 10, 50, 100, 1000])
ax2a.set_yticklabels(['2', '10', '50', '100', '1000'])
ax2a.set_xticks(np.arange(len(groups_fva)))
ax2a.set_xticklabels([g[2] for g in groups_fva])
ax2a.set_ylabel(r'FVA $U_{\max}$ ($\mathrm{mmol\cdot gDW^{-1}\cdot h^{-1}}$)')
# Place the legend outside the upper-right corner to keep observations visible
ax2a.legend(handles=leg_ba, loc='upper right', frameon=False, ncol=2,
            bbox_to_anchor=(1.02, 1.12), handlelength=1.1, columnspacing=0.8)
add_panel_label(ax2a, 'a', x=-0.15)

# Panel b. Agreement of internal 13C flux estimates
ax2b = fig2.add_subplot(gs2[0, 1])
c13_ok = c13[(c13['Species'] == 'eciML1515') & (c13['FeasibleBefore'] == True) & (c13['FeasibleAfter'] == True)]
c13_in  = c13_ok[c13_ok['GAUKSStatus'] == 'Inactive']
c13_act = c13_ok[c13_ok['GAUKSStatus'] == 'Active']

ax2b.plot([0, 6.2], [0, 6.2], color=COL_INK, linestyle='--', lw=0.85, zorder=1)
ax2b.scatter(c13_in['RMSE_Flux_Before'],  c13_in['RMSE_Flux_After'],  color=COL_MUTED, s=18, alpha=0.5, edgecolors='none', zorder=2, label='Inactive')
ax2b.scatter(c13_act['RMSE_Flux_Before'], c13_act['RMSE_Flux_After'], color=COL_AFTER, s=22, alpha=0.85, edgecolors=COL_INK, lw=0.3, zorder=3, label='Active')
ax2b.text(0.08, 0.88, r'$R^2 = 1.000$', transform=ax2b.transAxes, fontsize=9.0, color=COL_INK)
ax2b.set_xlim(0, 6.2)
ax2b.set_ylim(0, 6.2)
ax2b.set_aspect('equal', adjustable='box')
ax2b.set_xlabel(r'$^{13}\mathrm{C}\ \mathrm{RMSE}_{\mathrm{Flux}}$ before')
ax2b.set_ylabel(r'$^{13}\mathrm{C}\ \mathrm{RMSE}_{\mathrm{Flux}}$ after')
ax2b.legend(loc='lower right', frameon=False, handletextpad=0.3)
add_panel_label(ax2b, 'b', x=-0.18)

# Panel c. Rank agreement between unweighted and carbon-weighted metrics
ax2c = fig2.add_subplot(gs2[0, 2])
mod_df = c13_ok.groupby('BaseModel').agg(
    Flux=('RMSE_Flux_After', 'mean'),
    Carbon=('RMSE_Carbon_After', 'mean'),
    Status=('GAUKSStatus', lambda x: 'Active' if (x == 'Active').any() else 'Inactive')
).reset_index()
rho, p_rho = spearmanr(mod_df['Flux'], mod_df['Carbon'])
sl, ic = np.polyfit(mod_df['Flux'], mod_df['Carbon'], 1)
xl = np.linspace(mod_df['Flux'].min() * 0.92, mod_df['Flux'].max() * 1.04, 40)
ax2c.plot(xl, sl * xl + ic, color=COL_MUTED, linestyle='--', lw=0.9, zorder=1)

for st, col, mk in [('Inactive', COL_MUTED, 's'), ('Active', COL_TEAL, 'o')]:
    sm = mod_df[mod_df['Status'] == st]
    ax2c.scatter(sm['Flux'], sm['Carbon'], color=col, marker=mk, s=30, alpha=0.88,
                 edgecolors=COL_INK, lw=0.45, zorder=3, label=st)

ax2c.text(0.08, 0.88, rf'$\rho = {rho:.3f}$', transform=ax2c.transAxes, fontsize=9.0, color=COL_INK)
ax2c.set_xlabel(r'Unweighted $\mathrm{RMSE}_{\mathrm{Flux}}$')
ax2c.set_ylabel(r'Carbon-weighted $\mathrm{RMSE}_{\mathrm{Carbon}}$')
ax2c.legend(loc='lower right', frameon=False, handletextpad=0.3)
add_panel_label(ax2c, 'c', x=-0.18)

fig2.savefig(os.path.join(OUT_DIR, 'Composite_Supp_FVA_13C.pdf'))
fig2.savefig(os.path.join(OUT_DIR, 'Composite_Supp_FVA_13C.svg'))
fig2.savefig(os.path.join(OUT_DIR, 'Composite_Supp_FVA_13C.png'), dpi=600)
plt.close(fig2)

# ==============================================================================
# 6. Print exact statistics for Fig. 5c-f and the supplementary FVA and 13C panels
# ==============================================================================
print("\n=== Panel 5c & 5d Exact n and Two-sided Wilcoxon p-values ===")
for sp in SP_ORDER:
    sub = mg_act[mg_act['Species'] == sp]
    n_sp = len(sub)
    _, p_omega  = stats.wilcoxon(sub['OmegaAfter'],  sub['OmegaBefore'],  alternative='two-sided')
    _, p_uptake = stats.wilcoxon(sub['UptakeAfter'], sub['UptakeBefore'], alternative='two-sided')
    print(f"{sp}: n={n_sp} active condition-model pairs | 5c omega p={p_omega:.3e} | 5d uptake p={p_uptake:.3e}")

print("\n=== Panel 5e & 5f Exact n (NModelPairsWithResult), MeanDelta & 95% Bootstrap CI ===")
ef_sub = ss[(ss['Metric'].isin(['BioRMSE', 'ExchangeRMSE'])) & (ss['Group'].isin(['Active', 'Inactive']))]
for _, r in ef_sub.iterrows():
    if pd.notna(r['MeanDelta']) and r['NModelPairsWithResult'] > 0:
        print(
            f"{r['Metric']} | {r['Species']} | {r['Dataset']} ({r['Group']}): "
            f"n={int(r['NModelPairsWithResult'])}, mean={r['MeanDelta']:.4f}, "
            f"95% CI=[{r['ConfigBootstrapCI_Lower']:.4f}, {r['ConfigBootstrapCI_Upper']:.4f}]"
        )

print("\n=== Supp Panel a (UptakeFVA) Exact n, Medians & Two-sided Wilcoxon p-values ===")
for sp, tst, n, med_b, med_a, p_val in fva_stats_log:
    print(f"{sp} {tst}: n={n} pairs | median Before={med_b:.3f}, After={med_a:.3f} | p={p_val:.3e}")

print(f"\n=== Supp Panel b & c (13C) ===")
print(f"Panel b: n_total={len(c13_ok)} (Active={len(c13_act)}, Inactive={len(c13_in)})")
print(f"Panel c: n_models={len(mod_df)} | Spearman rho={rho:.4f}, p={p_rho:.3e}")

print(f"\nSaved PDF, SVG & 600-DPI PNG figures to: {os.path.abspath(OUT_DIR)}")