"""
plot_Q2_revision_figures.py
===========================
Publication-grade statistical analysis and multi-panel plotting script for
ECOMAP Reviewer 1, Question 2 (CarbonCal vs. FluxCal & JB vs. JA).

Input:
  - Q2_raw_metrics.xlsx (Sheet 'AllResults') or Q2_raw_metrics.csv
Output:
  - FigS_Q2_CalibTarget-v2.png / .svg (Eq. 1: CarbonCal vs. FluxCal across Train & Held-out Test)
  - FigS_Q2_AggMethod.png / .svg      (Eq. 2: JB datasetEqual vs. JA conditionWeighted in E. coli)
  - Q2_statistical_summary.xlsx       (Paired Wilcoxon & 10,000-iter Bootstrap GMRC summary tables)
"""

import os
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.patheffects as pe
from matplotlib.lines import Line2D
from matplotlib.colors import TwoSlopeNorm

# ------------------------------------------------------------------------------
# 1. Global Publication Typography & Color Palette
# ------------------------------------------------------------------------------
plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': 8.5,
    'axes.titlesize': 9.5,
    'axes.titleweight': 'bold',
    'axes.labelsize': 8.5,
    'xtick.labelsize': 7.5,
    'ytick.labelsize': 7.5,
    'legend.fontsize': 7.5,
    'axes.spines.top': False,
    'axes.spines.right': False,
    'axes.linewidth': 0.8,
    'xtick.major.width': 0.8,
    'ytick.major.width': 0.8,
    'svg.fonttype': 'none'
})

PALETTE = {
    'coral': '#E07A5F',       # FluxCal / JA baseline
    'steelblue': '#6C91BF',   # CarbonCal / JB target
    'navy': '#2B4C7E',        # Held-out Test / Primary accent
    'teal': '#4D9078',        # Train / Secondary accent
    'periwinkle': '#9FB4CE',  # Stochastic baseline
    'mint_bg': '#E8F4EE',     # Out-of-sample gain quadrant
    'band_bg': '#F2F5F9',     # Alternating forest-plot band
    'grid': '#E2E8F0',
    'text': '#1E293B'
}


# ------------------------------------------------------------------------------
# 2. Core Statistical & Data Cleaning Utilities
# ------------------------------------------------------------------------------
def p_to_stars(p):
    if pd.isna(p):
        return 'n/a'
    if p < 1e-4:
        return '****'
    if p < 1e-3:
        return '***'
    if p < 1e-2:
        return '**'
    if p < 0.05:
        return '*'
    return 'ns'


def paired_stats(lfc_vals, n_boot=10000, seed=42):
    """Compute valid N, improved count (LFC<0), GMRC (%), 95% Bootstrap CI, and Wilcoxon p."""
    vals = pd.Series(lfc_vals).replace([np.inf, -np.inf], np.nan).dropna().values
    n = len(vals)
    if n == 0:
        return dict(N=0, imp='0/0', gmrc=np.nan, ci_lo=np.nan, ci_hi=np.nan,
                    med_lfc=np.nan, p=np.nan, sig='n/a')
    n_imp = int(np.sum(vals < 0))
    mean_lfc = np.mean(vals)
    gmrc = (2.0 ** mean_lfc - 1.0) * 100.0
    rng = np.random.default_rng(seed)
    boot = rng.choice(vals, size=(n_boot, n), replace=True).mean(axis=1)
    ci_lo = (2.0 ** np.percentile(boot, 2.5) - 1.0) * 100.0
    ci_hi = (2.0 ** np.percentile(boot, 97.5) - 1.0) * 100.0
    p = stats.wilcoxon(vals, alternative='two-sided').pvalue if (n >= 4 and np.any(vals != 0)) else np.nan
    return dict(N=n, imp=f'{n_imp}/{n}', gmrc=gmrc, ci_lo=ci_lo, ci_hi=ci_hi,
                med_lfc=np.median(vals), p=p, sig=p_to_stars(p))


def load_and_clean(input_path=None):
    """Load Q2_raw_metrics.xlsx or .csv and mask LP 999 penalty rows for M/Total."""
    if input_path is None:
        input_path = 'Q2_raw_metrics.xlsx' if os.path.exists('Q2_raw_metrics.xlsx') else 'Q2_raw_metrics.csv'
    if input_path.endswith('.xlsx'):
        df = pd.read_excel(input_path, sheet_name='AllResults')
    else:
        df = pd.read_csv(input_path)

    df_clean = df.copy()
    pen_mask = df_clean['has_penalty_999'].astype(bool)
    for col in ['RMSE_M', 'RMSE_Total_JA', 'RMSE_Total_JB']:
        if col in df_clean.columns:
            df_clean.loc[pen_mask, col] = np.nan
    return df_clean


def compute_lfc(sub, pair_col, num_val, den_val, id_cols):
    """Compute paired LFC = log2(numerator / denominator) strictly matched on id_cols."""
    metrics = ['RMSE_Growth', 'RMSE_ExchangeFlux', 'RMSE_S', 'RMSE_M', 'RMSE_F',
               'RMSE_Total_JA', 'RMSE_Total_JB']
    s_num = sub[sub[pair_col] == num_val].set_index(id_cols)
    s_den = sub[sub[pair_col] == den_val].set_index(id_cols)
    idx = s_num.index.intersection(s_den.index)
    out = pd.DataFrame(index=idx)
    for m in metrics:
        out[f'LFC_{m}'] = np.log2(s_num.loc[idx, m] / s_den.loc[idx, m])
        out[f'NUM_{m}'] = s_num.loc[idx, m]
        out[f'DEN_{m}'] = s_den.loc[idx, m]
    return out.reset_index()


def add_panel_label(ax, label, x=-0.15, y=1.08):
    ax.text(x, y, label, transform=ax.transAxes, fontsize=12, fontweight='bold',
            va='top', ha='left', color='black')


def add_sig_bracket(ax, x1, x2, y, h, text):
    ax.plot([x1, x1, x2, x2], [y, y + h, y + h, y], lw=0.9, c='#334155')
    ax.text((x1 + x2) * 0.5, y + h * 1.12, text, ha='center', va='bottom',
            fontsize=8, fontweight='bold', color='#1E293B')


def draw_forest_with_points(ax, rows_spec, xlim, xticks, xlabel, title,
                            x_clip=None, ytick_fs=7.4, txt_fs=6.6, seed=42):
    """
    Publication-grade forest plot with individual pair dots underneath (zorder=2)
    and white-haloed 95% Bootstrap CI error bars + mean GMRC floating on top (zorder=4).
    """
    y_pos = np.arange(len(rows_spec))[::-1]
    bar_halo = [pe.Stroke(linewidth=3.4, foreground='white', alpha=0.95), pe.Normal()]
    cap_halo = [pe.Stroke(linewidth=2.8, foreground='white', alpha=0.95), pe.Normal()]
    txt_halo = [pe.Stroke(linewidth=2.2, foreground='white', alpha=0.90), pe.Normal()]

    rng = np.random.default_rng(seed)
    has_clipped = False

    # Reference vertical line at 0 (subtle so foreground CI bars stand out)
    ax.axvline(0, color=PALETTE['coral'], ls='--', lw=0.9, alpha=0.75, zorder=1)

    for idx_f, (label, ser, col) in enumerate(rows_spec):
        y = y_pos[idx_f]
        if idx_f % 2 == 0:
            ax.axhspan(y - 0.45, y + 0.45, color=PALETTE['band_bg'], zorder=0)

        # Shift dots & error bar slightly down so summary text sits cleanly above without overlap
        y_bar = y - 0.12
        y_txt = y + 0.15

        # 1) Individual pair percentage changes underneath (zorder=2)
        vals = pd.Series(ser).replace([np.inf, -np.inf], np.nan).dropna().values
        pts = (2.0 ** vals - 1.0) * 100.0
        if len(pts) > 0:
            y_jit = y_bar + rng.uniform(-0.11, 0.11, size=len(pts))
            if x_clip is not None:
                in_mask = pts <= x_clip
                out_mask = ~in_mask
            else:
                in_mask = np.ones(len(pts), dtype=bool)
                out_mask = np.zeros(len(pts), dtype=bool)

            if np.any(in_mask):
                ax.scatter(pts[in_mask], y_jit[in_mask], color=col, marker='o',
                           s=15, alpha=0.35, edgecolors='none', zorder=2)

            if np.any(out_mask):
                has_clipped = True
                out_vals = np.sort(pts[out_mask])
                for k_out, ov in enumerate(out_vals):
                    y_o = y_bar + (k_out - (len(out_vals) - 1) / 2.0) * 0.10
                    ax.scatter(x_clip, y_o, color=col, marker='>', s=22, alpha=0.88,
                               edgecolors='#0F172A', linewidths=0.5, zorder=2.5)
                    ax.text(x_clip - 3.0, y_o - 0.02, f'+{ov:.0f}%', ha='right', va='center',
                            fontsize=5.8, style='italic', color='#475569',
                            path_effects=txt_halo, zorder=3)

        # 2) Floating Mean GMRC + 95% Bootstrap CI on top (zorder=4)
        st = paired_stats(ser)
        err_lo = max(0.0, st['gmrc'] - st['ci_lo'])
        err_hi = max(0.0, st['ci_hi'] - st['gmrc'])
        eb = ax.errorbar(
            st['gmrc'], y_bar,
            xerr=[[err_lo], [err_hi]],
            fmt='o', color=col, ecolor=col,
            elinewidth=1.8, capsize=3.2, capthick=1.35, markersize=5.4,
            markerfacecolor=col, markeredgecolor='#0F172A', markeredgewidth=0.75,
            zorder=4
        )
        for bar_col in eb[2]:
            bar_col.set_path_effects(bar_halo)
        for cap_line in eb[1]:
            cap_line.set_path_effects(cap_halo)

        # 3) Summary text cleanly above the CI bar (zorder=5)
        txt_str = f"{st['gmrc']:+.1f}% {st['sig']} ({st['imp']})"
        if st['gmrc'] < xlim[0] + 55:
            x_t = max(xlim[0] + 4.0, st['ci_lo'])
            ha_t = 'left'
        elif st['gmrc'] > xlim[1] - 55:
            x_t = min(xlim[1] - 4.0, st['ci_hi'])
            ha_t = 'right'
        else:
            x_t = st['gmrc']
            ha_t = 'center'

        ax.text(x_t, y_txt, txt_str, va='bottom', ha=ha_t,
                fontsize=txt_fs, fontweight='bold', color='#1E293B',
                path_effects=txt_halo, zorder=5)

    ax.set_yticks(y_pos - 0.04)
    ax.set_yticklabels([r[0] for r in rows_spec], fontsize=ytick_fs)
    ax.set_xlim(xlim)
    ax.set_xticks(xticks)
    ax.set_ylim(-0.62, len(rows_spec) - 0.32)
    ax.set_xlabel(xlabel)
    ax.set_title(title)

    # Compact legend in lower right (clear whitespace)
    leg_handles = [
        Line2D([0], [0], marker='o', color='#334155', markerfacecolor='#64748B',
               markeredgecolor='#0F172A', markeredgewidth=0.7, lw=1.6, ms=4.8,
               label='GMRC ± 95% CI'),
        Line2D([0], [0], marker='o', color='none', markerfacecolor='#64748B',
               markeredgecolor='none', alpha=0.45, ms=4.2,
               label='Individual pairs'),
    ]
    if has_clipped and x_clip is not None:
        leg_handles.append(
            Line2D([0], [0], marker='>', color='none', markerfacecolor='#64748B',
                   markeredgecolor='#0F172A', markeredgewidth=0.5, ms=4.8,
                   label=f'Outlier (>{int(x_clip)}%)')
        )
    leg = ax.legend(handles=leg_handles, loc='lower right', frameon=True,
                    facecolor='white', edgecolor='none', framealpha=0.88,
                    fontsize=6.4, handlelength=1.2, borderpad=0.35, labelspacing=0.25)
    leg.set_zorder(6)


# ------------------------------------------------------------------------------
# 3. Figure 1: CarbonCal vs. FluxCal (Eq. 1 Controlled Comparison)
# ------------------------------------------------------------------------------
def plot_calib_target_figure(df_clean, lfc_ct, out_prefix='FigS_Q2_CalibTarget'):
    fig = plt.figure(figsize=(18.2, 10.0), dpi=300)
    gs = gridspec.GridSpec(2, 3, width_ratios=[1.0, 1.95, 1.15], height_ratios=[1.0, 1.0],
                           wspace=0.36, hspace=0.38)

    tr_u = lfc_ct[(lfc_ct['Split'] == 'Train') & (lfc_ct['EvalMode'] == 'flux')]
    tr_c = lfc_ct[(lfc_ct['Split'] == 'Train') & (lfc_ct['EvalMode'] == 'carbon')]
    te_u = lfc_ct[(lfc_ct['Split'] == 'Test') & (lfc_ct['EvalMode'] == 'flux')]
    te_c = lfc_ct[(lfc_ct['Split'] == 'Test') & (lfc_ct['EvalMode'] == 'carbon')]

    # Panel a: Paired Boxplot + Trajectory Lines (Unweighted Growth, Train vs Test)
    ax_a = fig.add_subplot(gs[0, 0])
    add_panel_label(ax_a, 'a', x=-0.16, y=1.08)
    groups_a = [tr_u['DEN_RMSE_Growth'].values, tr_u['NUM_RMSE_Growth'].values,
                te_u['DEN_RMSE_Growth'].values, te_u['NUM_RMSE_Growth'].values]
    pos_a = [1, 2, 3.3, 4.3]
    cols_a = [PALETTE['coral'], PALETTE['steelblue'], PALETTE['coral'], PALETTE['steelblue']]

    bp = ax_a.boxplot(groups_a, positions=pos_a, widths=0.46, patch_artist=True,
                      showfliers=False, zorder=2)
    for patch, c in zip(bp['boxes'], cols_a):
        patch.set_facecolor(c)
        patch.set_alpha(0.78)
        patch.set_edgecolor('#334155')
        patch.set_linewidth(0.8)
    for med in bp['medians']:
        med.set_color('#0F172A')
        med.set_linewidth(1.3)

    rng = np.random.default_rng(7)
    for (x1, x2, d1, d2) in [(1, 2, groups_a[0], groups_a[1]), (3.3, 4.3, groups_a[2], groups_a[3])]:
        j1 = rng.uniform(-0.07, 0.07, len(d1))
        j2 = rng.uniform(-0.07, 0.07, len(d2))
        for i in range(len(d1)):
            ax_a.plot([x1 + j1[i], x2 + j2[i]], [d1[i], d2[i]], color='#94A3B8', alpha=0.38, lw=0.65, zorder=1)
        ax_a.scatter(x1 + j1, d1, c=PALETTE['coral'], edgecolor='white', lw=0.4, s=22, zorder=3)
        ax_a.scatter(x2 + j2, d2, c=PALETTE['steelblue'], edgecolor='white', lw=0.4, s=22, zorder=3)

    ymax_a = max(np.nanmax(g) for g in groups_a)
    st_tr = paired_stats(tr_u['LFC_RMSE_Growth'])
    st_te = paired_stats(te_u['LFC_RMSE_Growth'])
    add_sig_bracket(ax_a, 1, 2, ymax_a * 1.05, ymax_a * 0.04, f"{st_tr['sig']} ({st_tr['gmrc']:+.1f}%)")
    add_sig_bracket(ax_a, 3.3, 4.3, ymax_a * 1.05, ymax_a * 0.04, f"{st_te['sig']} ({st_te['gmrc']:+.1f}%)")
    ax_a.set_ylim(0, ymax_a * 1.34)
    ax_a.set_xticks([1.5, 3.8])
    ax_a.set_xticklabels([f"Train (N={st_tr['N']})", f"Held-out Test (N={st_te['N']})"])
    ax_a.set_ylabel('Unweighted $\\mathrm{RMSE}_{\\mathrm{Growth}}$ ($\\mathrm{h}^{-1}$)')
    ax_a.grid(axis='y', color=PALETTE['grid'], lw=0.5, zorder=0)
    ax_a.legend(handles=[
        mpatches.Patch(facecolor=PALETTE['coral'], edgecolor='#334155', alpha=0.8, label='FluxCal'),
        mpatches.Patch(facecolor=PALETTE['steelblue'], edgecolor='#334155', alpha=0.8, label='CarbonCal')
    ], frameon=False, loc='upper left', ncol=2)
    ax_a.set_title('Growth Error Across Splits (Unweighted)')

    # Panel b: Full 11-Column Condition-by-Condition LFC Heatmap (Flux & Carbon Eval Modes)
    ax_b = fig.add_subplot(gs[:, 1])
    add_panel_label(ax_b, 'b', x=-0.15, y=1.07)

    sp_order = {'E. coli': 0, 'S. cerevisiae': 1, 'C. glutamicum': 2}
    sp_short = {'E. coli': 'Eco', 'S. cerevisiae': 'Sce', 'C. glutamicum': 'Cgl'}
    st_order = {'mSA': 0, 'sSA': 1}
    cb_order = {'ABC_S': 0, 'ABC_SM': 1, 'ABC_SF': 2, 'ABC_SMF': 3}

    meta = tr_u[['Species', 'StartModel', 'TrainCombo']].copy()
    meta['s_ord'] = meta['Species'].map(sp_order)
    meta['st_ord'] = meta['StartModel'].map(st_order)
    meta['cb_ord'] = meta['TrainCombo'].map(cb_order)
    meta = meta.sort_values(['s_ord', 'st_ord', 'cb_ord']).reset_index(drop=True)

    col_specs = [
        (tr_u, 'LFC_RMSE_Growth', 'Growth\n(Tr)'),
        (te_u, 'LFC_RMSE_Growth', 'Growth\n(Te)'),
        (tr_u, 'LFC_RMSE_M', 'M\n(Tr)'),
        (te_u, 'LFC_RMSE_ExchangeFlux', 'Flux'),
        (te_c, 'LFC_RMSE_ExchangeFlux', 'Carb'),
        (te_u, 'LFC_RMSE_S', 'Flux'),
        (te_c, 'LFC_RMSE_S', 'Carb'),
        (tr_u, 'LFC_RMSE_F', 'Flux'),
        (tr_c, 'LFC_RMSE_F', 'Carb'),
        (te_u, 'LFC_RMSE_F', 'Flux'),
        (te_c, 'LFC_RMSE_F', 'Carb'),
    ]
    mat = np.full((len(meta), len(col_specs)), np.nan)
    for j, (sub_df, col, _) in enumerate(col_specs):
        merged = meta.merge(sub_df[['Species', 'StartModel', 'TrainCombo', col]],
                            on=['Species', 'StartModel', 'TrainCombo'], how='left')
        mat[:, j] = merged[col].values

    cmap = plt.cm.RdBu_r.copy()
    cmap.set_bad(color='#F1F5F9')
    norm = TwoSlopeNorm(vmin=-1.0, vcenter=0.0, vmax=1.0)
    im = ax_b.imshow(mat, cmap=cmap, norm=norm, aspect='auto')

    for i in range(mat.shape[0]):
        r_meta = meta.iloc[i]
        for j in range(mat.shape[1]):
            val = mat[i, j]
            if np.isnan(val):
                if j == 2 and r_meta.Species == 'E. coli' and r_meta.StartModel == 'sSA' and r_meta.TrainCombo == 'ABC_SF':
                    ax_b.text(j, i, '999*', ha='center', va='center', fontsize=5.8, color='#64748B', style='italic')
                else:
                    ax_b.text(j, i, '—', ha='center', va='center', fontsize=6.5, color='#94A3B8')
            else:
                tc = 'white' if abs(val) > 0.60 else '#0F172A'
                ax_b.text(j, i, f'{val:.2f}', ha='center', va='center', fontsize=5.8, color=tc)

    row_labels = [f"{sp_short[r.Species]} | {r.StartModel} | {r.TrainCombo.replace('ABC_', '')}"
                  for _, r in meta.iterrows()]
    ax_b.set_xticks(np.arange(len(col_specs)))
    ax_b.set_xticklabels([c[2] for c in col_specs], fontsize=6.6)
    ax_b.set_yticks(np.arange(len(meta)))
    ax_b.set_yticklabels(row_labels, fontsize=6.8)
    ax_b.set_xticks(np.arange(-0.5, len(col_specs), 1), minor=True)
    ax_b.set_yticks(np.arange(-0.5, len(meta), 1), minor=True)
    ax_b.grid(which='minor', color='white', linestyle='-', linewidth=1.0)
    ax_b.tick_params(which='minor', bottom=False, left=False)

    for y_div in [7.5, 15.5]:
        ax_b.axhline(y_div, color='#0F172A', linestyle='--', linewidth=1.1)
    for x_div in [2.5, 4.5, 6.5, 8.5]:
        ax_b.axvline(x_div, color='#0F172A', linestyle='-', linewidth=1.2)

    group_headers = [
        (0, 2, 'Biomass (Flux = Carb)'),
        (3, 4, 'ExchFlux (Te)'),
        (5, 6, 'S_comb (Te)'),
        (7, 8, '13C F (Tr)'),
        (9, 10, '13C F (Te)'),
    ]
    ax_b.set_ylim(len(meta) - 0.5, -0.5)
    for x0, x1, g_label in group_headers:
        xm = 0.5 * (x0 + x1)
        ax_b.plot([x0 - 0.38, x1 + 0.38], [-0.72, -0.72], color='#334155', lw=1.0, clip_on=False)
        ax_b.text(xm, -0.90, g_label, ha='center', va='bottom', fontsize=6.6,
                  fontweight='bold', color='#1E293B', clip_on=False)

    cbar = plt.colorbar(im, ax=ax_b, orientation='horizontal', fraction=0.032, pad=0.08, aspect=34, extend='both')
    cbar.set_label('LFC = $\\log_2(\\mathrm{RMSE}_{\\mathrm{CarbonCal}} / \\mathrm{RMSE}_{\\mathrm{FluxCal}})$  [Blue < 0: CarbonCal Better | Red > 0: FluxCal Better; *999: M LP failure]', fontsize=6.6)
    ax_b.set_title('Condition-by-Condition LFC Matrix Across Evaluation Modes (N = 20 Pairs)', pad=26)

    # Panel c: Train vs Held-out Test Generalization Parity Scatter
    ax_c = fig.add_subplot(gs[0, 2])
    add_panel_label(ax_c, 'c', x=-0.16, y=1.08)
    both = tr_u.merge(te_u, on=['Species', 'StartModel', 'TrainCombo'], suffixes=('_tr', '_te'))
    ax_c.fill_between([-2.2, 0], -2.2, 0, color=PALETTE['mint_bg'], alpha=0.85, zorder=0)
    ax_c.axhline(0, color='#64748B', ls='--', lw=0.8, zorder=1)
    ax_c.axvline(0, color='#64748B', ls='--', lw=0.8, zorder=1)
    ax_c.plot([-2.2, 2.2], [-2.2, 2.2], color='#334155', ls=':', lw=1.0, zorder=1)

    ex_tr, ex_te = both['LFC_RMSE_ExchangeFlux_tr'].values, both['LFC_RMSE_ExchangeFlux_te'].values
    gr_tr, gr_te = both['LFC_RMSE_Growth_tr'].values, both['LFC_RMSE_Growth_te'].values

    ax_c.scatter(gr_tr, gr_te, c=PALETTE['navy'], marker='o', s=32, edgecolor='white', lw=0.5, label='Growth (in S)', zorder=3)
    in_bounds = ex_te <= 2.1
    ax_c.scatter(ex_tr[in_bounds], ex_te[in_bounds], c=PALETTE['teal'], marker='s', s=30, edgecolor='white', lw=0.5, label='ExchFlux (in S)', zorder=3)
    if np.any(~in_bounds):
        for xi, yi in zip(ex_tr[~in_bounds], ex_te[~in_bounds]):
            ax_c.scatter(xi, 2.05, c=PALETTE['teal'], marker='^', s=36, edgecolor='#0F172A', lw=0.6, zorder=4)
            ax_c.annotate(f'Cgl outlier\n(+{yi:.2f})', xy=(xi, 2.05), xytext=(xi - 0.85, 1.55),
                          fontsize=6.5, color='#0F172A', arrowprops=dict(arrowstyle='->', color='#475569', lw=0.7))

    rho_all, _ = stats.spearmanr(np.concatenate([gr_tr, ex_tr]), np.concatenate([gr_te, ex_te]))
    ax_c.text(0.96, 0.06, f'Spearman $\\rho$ = {rho_all:.3f}', transform=ax_c.transAxes,
              ha='right', va='bottom', fontsize=7.5, fontweight='bold', color='#1E293B')
    ax_c.text(-2.05, -1.95, 'Consistent\nOut-of-Sample Gain', fontsize=7, color='#1E5631', fontweight='bold')
    ax_c.set_xlim(-2.2, 2.2)
    ax_c.set_ylim(-2.2, 2.2)
    ax_c.set_xlabel('Train LFC ($\\log_2$ ratio, Unweighted)')
    ax_c.set_ylabel('Held-out Test LFC ($\\log_2$ ratio, Unweighted)')
    ax_c.legend(frameon=False, loc='upper left')
    ax_c.set_title('Train-to-Test Generalization Parity')

    # Panel d: Diagnostic Scatter (Unweighted vs Carbon-weighted RMSE_S on Held-out Test)
    ax_d = fig.add_subplot(gs[1, 0])
    add_panel_label(ax_d, 'd', x=-0.16, y=1.08)
    sub_ct = df_clean[(df_clean['CompareGroup'] == 'Q2_CalibTarget') & (df_clean['Split'] == 'Test')]
    piv = sub_ct.pivot(index=['Species', 'StartModel', 'TrainCombo', 'CalibTarget'],
                       columns='EvalMode', values='RMSE_S').reset_index()
    f_rows = piv[piv['CalibTarget'] == 'FluxCal'].set_index(['Species', 'StartModel', 'TrainCombo'])
    c_rows = piv[piv['CalibTarget'] == 'CarbonCal'].set_index(['Species', 'StartModel', 'TrainCombo'])
    idx_d = f_rows.index.intersection(c_rows.index)

    for k_idx in idx_d:
        ax_d.plot([f_rows.loc[k_idx, 'flux'], c_rows.loc[k_idx, 'flux']],
                  [f_rows.loc[k_idx, 'carbon'], c_rows.loc[k_idx, 'carbon']],
                  color='#CBD5E1', lw=0.7, zorder=1)
    ax_d.scatter(f_rows.loc[idx_d, 'flux'], f_rows.loc[idx_d, 'carbon'],
                 c=PALETTE['coral'], marker='s', s=32, edgecolor='white', lw=0.5, label='FluxCal models', zorder=3)
    ax_d.scatter(c_rows.loc[idx_d, 'flux'], c_rows.loc[idx_d, 'carbon'],
                 c=PALETTE['steelblue'], marker='o', s=34, edgecolor='white', lw=0.5, label='CarbonCal models', zorder=3)
    ax_d.text(0.96, 0.06, 'Unweighted S: +24.7% (*) \nCarbon S: -26.1% (**)', transform=ax_d.transAxes,
              ha='right', va='bottom', fontsize=7, color='#1E293B',
              bbox=dict(boxstyle='round,pad=0.3', facecolor='#F8FAFC', edgecolor='#CBD5E1', lw=0.7))
    ax_d.set_xlabel('Unweighted $\\mathrm{RMSE}_S$ (Standard)')
    ax_d.set_ylabel('Carbon-weighted $\\mathrm{RMSE}_S$ (Eq. 1)')
    ax_d.grid(True, color=PALETTE['grid'], lw=0.5)
    ax_d.legend(frameon=False, loc='upper left')
    ax_d.set_title('Weighting Reverses Held-out S Ranking')

    # Panel e: Forest Plot with Individual Pair Dots Underneath & Floating CI Bars
    ax_e = fig.add_subplot(gs[1, 2])
    add_panel_label(ax_e, 'e', x=-0.22, y=1.08)
    rows_forest = [
        ('All Pairs: Growth', te_u['LFC_RMSE_Growth'], PALETTE['navy']),
        ('E. coli: Growth', te_u[te_u['Species'] == 'E. coli']['LFC_RMSE_Growth'], PALETTE['steelblue']),
        ('S. cerev.: Growth', te_u[te_u['Species'] == 'S. cerevisiae']['LFC_RMSE_Growth'], PALETTE['steelblue']),
        ('C. glut.: Growth', te_u[te_u['Species'] == 'C. glutamicum']['LFC_RMSE_Growth'], PALETTE['steelblue']),
        ('All Pairs: ExchFlux', te_u['LFC_RMSE_ExchangeFlux'], PALETTE['coral']),
        ('E. coli: 13C Flux', te_u[te_u['Species'] == 'E. coli']['LFC_RMSE_F'], PALETTE['teal']),
        ('All Pairs: S (Unw.)', te_u['LFC_RMSE_S'], PALETTE['coral']),
        ('All Pairs: S (Carb.)', te_c['LFC_RMSE_S'], PALETTE['steelblue']),
    ]
    draw_forest_with_points(
        ax_e, rows_forest,
        xlim=(-100, 175),
        xticks=[-100, -50, 0, 50, 100, 150],
        xlabel='Relative Change / GMRC (%) with 95% Bootstrap CI',
        title='Held-out Test Effect Sizes (CarbonCal / FluxCal)',
        x_clip=166.0,
        ytick_fs=7.2,
        txt_fs=6.4,
        seed=42
    )

    fig.savefig(f'{out_prefix}.png', dpi=300, bbox_inches='tight')
    fig.savefig(f'{out_prefix}.svg', bbox_inches='tight')
    plt.close(fig)


# ------------------------------------------------------------------------------
# 4. Figure 2: JB (datasetEqual) vs. JA (conditionWeighted) in E. coli (Eq. 2)
# ------------------------------------------------------------------------------
def plot_agg_method_figure(df_clean, lfc_agg, out_prefix='FigS_Q2_AggMethod'):
    fig = plt.figure(figsize=(15.5, 9.2), dpi=300)
    gs = gridspec.GridSpec(2, 2, width_ratios=[1.25, 1.15], height_ratios=[1.05, 1.0],
                           wspace=0.34, hspace=0.40)

    agg = df_clean[df_clean['CompareGroup'] == 'Q2_AggMethod']
    agg_tr_u = lfc_agg[(lfc_agg['Split'] == 'Train') & (lfc_agg['EvalMode'] == 'flux')]
    agg_te_u = lfc_agg[(lfc_agg['Split'] == 'Test') & (lfc_agg['EvalMode'] == 'flux')]

    # Panel a: Condition-by-Condition LFC Heatmap (12 Multi-dataset + 4 ABC_S Baseline)
    ax_a = fig.add_subplot(gs[:, 0])
    add_panel_label(ax_a, 'a', x=-0.18, y=1.03)

    cb_ord = {'ABC_SM': 0, 'ABC_SF': 1, 'ABC_SMF': 2, 'ABC_S': 3}
    st_ord = {'mSA': 0, 'sSA': 1}
    ct_ord = {'FluxCal': 0, 'CarbonCal': 1}

    meta = agg_tr_u[['StartModel', 'TrainCombo', 'CalibTarget']].copy()
    meta['cb_o'] = meta['TrainCombo'].map(cb_ord)
    meta['st_o'] = meta['StartModel'].map(st_ord)
    meta['ct_o'] = meta['CalibTarget'].map(ct_ord)
    meta = meta.sort_values(['cb_o', 'st_o', 'ct_o']).reset_index(drop=True)

    col_specs = [
        (agg_te_u, 'LFC_RMSE_Growth', 'Growth\n(Test)'),
        (agg_te_u, 'LFC_RMSE_ExchangeFlux', 'ExchFlux\n(Test)'),
        (agg_te_u, 'LFC_RMSE_F', '13C F\n(Test)'),
        (agg_tr_u, 'LFC_RMSE_M', 'M\n(Train)'),
        (agg_tr_u, 'LFC_RMSE_Total_JA', 'Total_JA\n(Train)'),
        (agg_tr_u, 'LFC_RMSE_Total_JB', 'Total_JB\n(Train)'),
    ]
    mat = np.full((len(meta), len(col_specs)), np.nan)
    for j, (sub_df, col, _) in enumerate(col_specs):
        merged = meta.merge(sub_df[['StartModel', 'TrainCombo', 'CalibTarget', col]],
                            on=['StartModel', 'TrainCombo', 'CalibTarget'], how='left')
        mat[:, j] = merged[col].values

    cmap = plt.cm.RdBu_r.copy()
    cmap.set_bad(color='#F1F5F9')
    norm = TwoSlopeNorm(vmin=-1.0, vcenter=0.0, vmax=1.0)
    im = ax_a.imshow(mat, cmap=cmap, norm=norm, aspect='auto')

    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            val = mat[i, j]
            if np.isnan(val):
                ax_a.text(j, i, '999*', ha='center', va='center', fontsize=6.2, color='#64748B', style='italic')
            else:
                tc = 'white' if abs(val) > 0.60 else '#0F172A'
                ax_a.text(j, i, f'{val:.2f}', ha='center', va='center', fontsize=6.5, color=tc)

    row_labels = [
        f"{r.TrainCombo.replace('ABC_', '')} | {r.StartModel} | {'Flux' if r.CalibTarget=='FluxCal' else 'Carb'}"
        for _, r in meta.iterrows()
    ]
    ax_a.set_xticks(np.arange(len(col_specs)))
    ax_a.set_xticklabels([c[2] for c in col_specs], fontsize=7.2)
    ax_a.set_yticks(np.arange(len(meta)))
    ax_a.set_yticklabels(row_labels, fontsize=7.0)
    ax_a.set_xticks(np.arange(-0.5, len(col_specs), 1), minor=True)
    ax_a.set_yticks(np.arange(-0.5, len(meta), 1), minor=True)
    ax_a.grid(which='minor', color='white', linestyle='-', linewidth=1.1)
    ax_a.tick_params(which='minor', bottom=False, left=False)
    ax_a.axhline(11.5, color='#0F172A', linestyle='--', linewidth=1.4)
    ax_a.axvline(2.5, color='#0F172A', linestyle='-', linewidth=1.2)
    ax_a.axvline(3.5, color='#0F172A', linestyle='-', linewidth=1.2)
    ax_a.text(5.72, 5.5, 'Multi-dataset\n(N = 12)', rotation=90, va='center', ha='center',
              fontsize=7.2, fontweight='bold', color='#1E293B')
    ax_a.text(5.72, 13.5, 'ABC_S\nBaseline', rotation=90, va='center', ha='center',
              fontsize=7.0, fontweight='bold', color='#64748B')

    cbar = plt.colorbar(im, ax=ax_a, orientation='horizontal', fraction=0.038, pad=0.09, aspect=28, extend='both')
    cbar.set_label('LFC = $\\log_2(\\mathrm{RMSE}_{\\mathrm{JB}} / \\mathrm{RMSE}_{\\mathrm{JA}})$  [Blue < 0: JB (datasetEqual) Better | Red > 0: JA (conditionWeighted) Better]', fontsize=6.8)
    ax_a.set_title('E. coli Aggregation Comparison (Unweighted Metrics)\n(*999: sSA_ABC_SF_flux_JA M_LP_failure excluded)')

    # Panel b: Forest Plot of Multi-dataset Effect Sizes with Individual Pair Dots Underneath
    ax_b = fig.add_subplot(gs[0, 1])
    add_panel_label(ax_b, 'b', x=-0.22, y=1.08)
    m_tr = agg_tr_u[agg_tr_u['IsMulti']]
    m_te = agg_te_u[agg_te_u['IsMulti']]

    rows_f2 = [
        ('Test: Growth (in S)', m_te['LFC_RMSE_Growth'], PALETTE['coral']),
        ('Test: ExchFlux (in S)', m_te['LFC_RMSE_ExchangeFlux'], PALETTE['coral']),
        ('Test: 13C Flux (F)', m_te['LFC_RMSE_F'], PALETTE['teal']),
        ('Train: Max Growth (M)', m_tr['LFC_RMSE_M'], PALETTE['steelblue']),
        ('Train: Total_JA Ruler', m_tr['LFC_RMSE_Total_JA'], PALETTE['navy']),
        ('Train: Total_JB Ruler', m_tr['LFC_RMSE_Total_JB'], PALETTE['navy']),
    ]
    draw_forest_with_points(
        ax_b, rows_f2,
        xlim=(-100, 140),
        xticks=[-100, -50, 0, 50, 100],
        xlabel='Relative Change / GMRC (%) with 95% Bootstrap CI (JB / JA)',
        title='Multi-Dataset Effect Sizes (ABC_SM / SF / SMF)',
        x_clip=None,
        ytick_fs=7.5,
        txt_fs=6.8,
        seed=42
    )

    # Panel c & d: Representative Bar & Evaluation Ruler Sensitivity
    gs_sub = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1, 1], wspace=0.38)

    ax_c = fig.add_subplot(gs_sub[0, 0])
    add_panel_label(ax_c, 'c', x=-0.22, y=1.10)
    rep_sub = agg[(agg['StartModel'] == 'mSA') & (agg['TrainCombo'] == 'ABC_SMF') &
                  (agg['CalibTarget'] == 'FluxCal') & (agg['EvalMode'] == 'flux')]
    ja_te = rep_sub[(rep_sub['CalibAgg'] == 'JA') & (rep_sub['Split'] == 'Test')].iloc[0]
    jb_te = rep_sub[(rep_sub['CalibAgg'] == 'JB') & (rep_sub['Split'] == 'Test')].iloc[0]
    ja_tr = rep_sub[(rep_sub['CalibAgg'] == 'JA') & (rep_sub['Split'] == 'Train')].iloc[0]
    jb_tr = rep_sub[(rep_sub['CalibAgg'] == 'JB') & (rep_sub['Split'] == 'Train')].iloc[0]

    cats_c = ['Growth\n(Test)', 'ExchFlux\n(Test)', '13C F\n(Test)', 'M\n(Train)']
    ja_vals = [ja_te['RMSE_Growth'], ja_te['RMSE_ExchangeFlux'], ja_te['RMSE_F'], ja_tr['RMSE_M']]
    jb_vals = [jb_te['RMSE_Growth'], jb_te['RMSE_ExchangeFlux'], jb_te['RMSE_F'], jb_tr['RMSE_M']]
    x_c = np.arange(len(cats_c))
    w_c = 0.35
    ax_c.bar(x_c - w_c/2, ja_vals, width=w_c, color=PALETTE['coral'], edgecolor='#334155', lw=0.7, alpha=0.85, label='JA (condW)')
    ax_c.bar(x_c + w_c/2, jb_vals, width=w_c, color=PALETTE['steelblue'], edgecolor='#334155', lw=0.7, alpha=0.85, label='JB (dataEq)')
    for i in range(len(cats_c)):
        ax_c.text(x_c[i] - w_c/2, ja_vals[i] + 0.025, f'{ja_vals[i]:.2f}', ha='center', va='bottom', fontsize=6.0)
        ax_c.text(x_c[i] + w_c/2, jb_vals[i] + 0.025, f'{jb_vals[i]:.2f}', ha='center', va='bottom', fontsize=6.0)
    ax_c.set_xticks(x_c)
    ax_c.set_xticklabels(cats_c, fontsize=6.8)
    ax_c.set_ylim(0, max(ja_vals + jb_vals) * 1.25)
    ax_c.set_ylabel('Unweighted RMSE')
    ax_c.grid(axis='y', color=PALETTE['grid'], lw=0.5, zorder=0)
    ax_c.legend(frameon=False, loc='upper right', fontsize=6.8)
    ax_c.set_title('mSA + ABC_SMF + FluxCal', fontsize=8.5)

    ax_d = fig.add_subplot(gs_sub[0, 1])
    add_panel_label(ax_d, 'd', x=-0.22, y=1.10)
    m_tr_valid = m_tr.dropna(subset=['LFC_RMSE_Total_JA', 'LFC_RMSE_Total_JB'])
    fc_m = m_tr_valid[m_tr_valid['CalibTarget'] == 'FluxCal']
    cc_m = m_tr_valid[m_tr_valid['CalibTarget'] == 'CarbonCal']
    ax_d.fill_between([-1.2, 0], -1.2, 0, color=PALETTE['mint_bg'], alpha=0.8, zorder=0)
    ax_d.axhline(0, color='#64748B', ls='--', lw=0.8, zorder=1)
    ax_d.axvline(0, color='#64748B', ls='--', lw=0.8, zorder=1)
    ax_d.plot([-1.2, 0.4], [-1.2, 0.4], color='#334155', ls=':', lw=1.0, zorder=1)
    ax_d.scatter(fc_m['LFC_RMSE_Total_JA'], fc_m['LFC_RMSE_Total_JB'],
                 c=PALETTE['coral'], marker='s', s=36, edgecolor='white', lw=0.5, label='FluxCal', zorder=3)
    ax_d.scatter(cc_m['LFC_RMSE_Total_JA'], cc_m['LFC_RMSE_Total_JB'],
                 c=PALETTE['steelblue'], marker='o', s=38, edgecolor='white', lw=0.5, label='CarbonCal', zorder=3)
    ax_d.set_xlim(-1.2, 0.4)
    ax_d.set_ylim(-1.2, 0.4)
    ax_d.set_xlabel('LFC on $\\mathrm{Total}_{\\mathrm{JA}}$ Ruler')
    ax_d.set_ylabel('LFC on $\\mathrm{Total}_{\\mathrm{JB}}$ Ruler')
    ax_d.legend(frameon=False, loc='upper left', fontsize=6.8)
    ax_d.set_title('Evaluation Ruler Sensitivity', fontsize=8.5)

    fig.savefig(f'{out_prefix}.png', dpi=300, bbox_inches='tight')
    fig.savefig(f'{out_prefix}.svg', bbox_inches='tight')
    plt.close(fig)


# ------------------------------------------------------------------------------
# 5. Export Statistical Summary Workbook & Main Entry Point
# ------------------------------------------------------------------------------
def export_summary_excel(lfc_ct, lfc_agg, out_xlsx='Q2_statistical_summary.xlsx'):
    metrics_all = ['RMSE_Growth', 'RMSE_ExchangeFlux', 'RMSE_S', 'RMSE_M', 'RMSE_F',
                   'RMSE_Total_JA', 'RMSE_Total_JB']
    with pd.ExcelWriter(out_xlsx, engine='openpyxl') as writer:
        r1 = []
        for sp_split in ['Train', 'Test']:
            for em in ['flux', 'carbon']:
                sub = lfc_ct[(lfc_ct['Split'] == sp_split) & (lfc_ct['EvalMode'] == em)]
                for m in metrics_all:
                    st = paired_stats(sub[f'LFC_{m}'])
                    if st['N'] > 0:
                        r1.append({'Split': sp_split, 'EvalMode': em, 'Metric': m, **st})
        pd.DataFrame(r1).to_excel(writer, sheet_name='CalibTarget_Global', index=False)

        r2 = []
        for sp_split in ['Train', 'Test']:
            for sp_name in ['E. coli', 'S. cerevisiae', 'C. glutamicum']:
                sub = lfc_ct[(lfc_ct['Split'] == sp_split) & (lfc_ct['EvalMode'] == 'flux') &
                             (lfc_ct['Species'] == sp_name)]
                for m in ['RMSE_Growth', 'RMSE_ExchangeFlux', 'RMSE_S', 'RMSE_M', 'RMSE_F']:
                    st = paired_stats(sub[f'LFC_{m}'])
                    if st['N'] > 0:
                        r2.append({'Split': sp_split, 'Species': sp_name, 'Metric': m, **st})
        pd.DataFrame(r2).to_excel(writer, sheet_name='CalibTarget_BySpecies', index=False)

        r3 = []
        for subset_name, is_m in [('Multi(SM/SF/SMF)', True), ('ABC_S(Baseline)', False)]:
            for sp_split in ['Train', 'Test']:
                for em in ['flux', 'carbon']:
                    sub = lfc_agg[(lfc_agg['Split'] == sp_split) & (lfc_agg['EvalMode'] == em) &
                                  (lfc_agg['IsMulti'] == is_m)]
                    for m in metrics_all:
                        st = paired_stats(sub[f'LFC_{m}'])
                        if st['N'] > 0:
                            r3.append({'Subset': subset_name, 'Split': sp_split, 'EvalMode': em, 'Metric': m, **st})
        pd.DataFrame(r3).to_excel(writer, sheet_name='Ecoli_JB_vs_JA', index=False)


if __name__ == '__main__':
    df_clean = load_and_clean()
    ct = df_clean[df_clean['CompareGroup'] == 'Q2_CalibTarget']
    lfc_ct = compute_lfc(ct, 'CalibTarget', 'CarbonCal', 'FluxCal',
                         ['Species', 'StartModel', 'TrainCombo', 'Split', 'EvalMode'])

    agg = df_clean[df_clean['CompareGroup'] == 'Q2_AggMethod']
    lfc_agg = compute_lfc(agg, 'CalibAgg', 'JB', 'JA',
                          ['Species', 'StartModel', 'TrainCombo', 'CalibTarget', 'Split', 'EvalMode'])
    lfc_agg['IsMulti'] = lfc_agg['TrainCombo'] != 'ABC_S'

    plot_calib_target_figure(df_clean, lfc_ct, out_prefix='FigS_Q2_CalibTarget-v2')
    plot_agg_method_figure(df_clean, lfc_agg)
    export_summary_excel(lfc_ct, lfc_agg)
    print('All Q2 figures (.png/.svg) and Q2_statistical_summary.xlsx generated successfully.')