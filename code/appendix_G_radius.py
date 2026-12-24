"""
Appendix G (R1): Delhey et al. (2011) Trust-Radius Replication vs. Network Analysis
===================================================================================

Reviewer 3 asks what results the Delhey et al. (2011, ASR) trust-radius method
produces on this paper's data when applied separately to WVS Waves 6 and 7, and
how those results differ from the network analysis. This appendix runs the
"same data, parallel estimands" comparison:

Step 1. Delhey radius, replicated per country-wave (82 weighted OLS regressions):
        InGroup  = mean(Family, Neighborhood, Known)     # trust radius "inner"
        OutGroup = mean(Stranger, OtherReligion, OtherNationality)
        GT_i = a + b_in * InGroup_i + b_out * OutGroup_i + e_i   (weighted OLS)
        RadiusDifference = b_out - b_in
        Radius = (b_out - b_in + 1) / 2                    # Delhey 0-1 scale

Step 2. Wave comparison of the radius across the 41 common countries:
        paired t, bootstrap CI, sign-flip permutation, Cohen's d, rank stability.

Step 3. Parallel network estimand. Delhey aggregates targets into in/out
        composites and regresses GT on them; the network estimates conditional
        (partial) associations of GT with each target. To compare like with
        like, we build the analogous in/out contrast from the EBICglasso edge
        weights:
        NetworkIn  = mean edge(GT-Family,  GT-Neighborhood, GT-Know)
        NetworkOut = mean edge(GT-Stranger, GT-OtherReligion, GT-OtherNationality)
        NetworkContrast = NetworkOut - NetworkIn
        and correlate levels (W6, W7) and changes (W7-W6) with the Delhey
        radius. Robustness: same contrast from unregularized partial
        correlations (Appendix F) instead of EBICglasso.

Step 4. Radius-adjusted general trust (Delhey et al. 2011 Sec. "radius-weighted
        trust"): AdjustedGT = MeanGT * Radius; ranking changes vs raw MeanGT.

Outputs (self-contained):
  tables/TableG1_delhey_summary.csv
  tables/TableG2_method_correspondence.csv
  tables/TableG4_country_results.csv
  tables/TableG3_adjusted_GT.csv
  figures/FigureG1.pdf/.png
  appendixG_summary.txt
"""
import os
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# ----------------------------------------------------------------------
# Paths
# ----------------------------------------------------------------------
from paths import DERIVED, PRIVATE, FIGURES, TABLES
BASE = str(DERIVED)
TBL, FIG, LOG, OD = str(TABLES), str(FIGURES), str(TABLES), str(TABLES)
import sys
FROM_PRIVATE = "--private" in sys.argv

SEED = 20260830
rng = np.random.default_rng(SEED)
NBOOT = 10000

IN_NODES = ['Family', 'Neighborhood', 'Know']
OUT_NODES = ['Stranger', 'OtherReligion', 'OtherNationality']

country_names = {
    32: 'Argentina', 36: 'Australia', 51: 'Armenia', 76: 'Brazil', 152: 'Chile',
    156: 'China', 158: 'Taiwan', 170: 'Colombia', 196: 'Cyprus', 218: 'Ecuador',
    276: 'Germany', 344: 'Hong Kong', 356: 'India', 368: 'Iraq', 392: 'Japan',
    398: 'Kazakhstan', 400: 'Jordan', 410: 'South Korea', 417: 'Kyrgyzstan',
    422: 'Lebanon', 434: 'Libya', 458: 'Malaysia', 484: 'Mexico', 504: 'Morocco',
    528: 'Netherlands', 566: 'Nigeria', 586: 'Pakistan', 604: 'Peru',
    608: 'Philippines', 642: 'Romania', 643: 'Russia', 702: 'Singapore',
    716: 'Zimbabwe', 764: 'Thailand', 788: 'Tunisia', 792: 'Turkey',
    804: 'Ukraine', 818: 'Egypt', 840: 'United States', 858: 'Uruguay',
    860: 'Uzbekistan'}

# ----------------------------------------------------------------------
# Load individual-level weighted data (same cleaned samples as main analysis)
# ----------------------------------------------------------------------
if FROM_PRIVATE:
    w6 = pd.read_csv(PRIVATE / 'wvs6_trust_weighted.csv')
    w7 = pd.read_csv(PRIVATE / 'wvs7_trust_weighted.csv')
    common = sorted(pd.read_csv(f'{BASE}/common_countries.csv')['country'].astype(int))
    assert len(common) == 41
    
    # Orientation (Delhey et al. 2011 convention: higher = more trust everywhere).
    # GT is coded 1 = "most people can be trusted" / 2 = "need to be careful":
    # recode to 1 = trust / 0 = careful. Trust items are coded 1 = "trust
    # completely" / 4 = "do not trust at all": reverse-score to 1-4 with higher =
    # more trust. This keeps b_in / b_out positive and gives the radius its
    # Delhey interpretation (radius > .5 = GT aligned relatively more with
    # distant targets).
    for df in (w6, w7):
        df['GT01'] = np.where(df['GT'] == 1, 1.0, 0.0)
        for col in IN_NODES + OUT_NODES:
            df[col] = 5.0 - df[col]
    
    
    def wls(X, y, w):
        """Weighted least squares. X: (n, p) with intercept column. Returns beta, SE."""
        W = w[:, None]
        XtWX = X.T @ (X * W)
        XtWy = X.T @ (y * w)
        beta = np.linalg.solve(XtWX, XtWy)
        resid = y - X @ beta
        dof = len(y) - X.shape[1]
        s2 = (w * resid ** 2).sum() / dof
        cov = s2 * np.linalg.inv(XtWX)
        return beta, np.sqrt(np.diag(cov))
    
    
    # ----------------------------------------------------------------------
    # STEP 1 — Delhey radius per country-wave (82 weighted OLS regressions)
    # ----------------------------------------------------------------------
    rows = []
    for c in common:
        for wave, df in (('W6', w6), ('W7', w7)):
            d = df[df['country'] == c]
            ingroup = d[IN_NODES].mean(axis=1).to_numpy()
            outgroup = d[OUT_NODES].mean(axis=1).to_numpy()
            gt = d['GT01'].to_numpy()
            w = d['weight'].to_numpy()
            X = np.column_stack([np.ones(len(d)), ingroup, outgroup])
            beta, se = wls(X, gt, w)
            b_in, b_out = beta[1], beta[2]
            rows.append({
                'country': c,
                'country_name': country_names[c],
                'wave': wave,
                'n': len(d),
                'b_in': b_in, 'se_in': se[1],
                'b_out': b_out, 'se_out': se[2],
                'radius_diff': b_out - b_in,
                'radius': (b_out - b_in + 1) / 2,
                'mean_GT': np.average(gt, weights=w),
            })
    delhey = pd.DataFrame(rows)
    assert len(delhey) == 82
    delhey.to_csv(f'{TBL}/delhey_country_wave_regressions.csv', index=False)
    
else:
    delhey = pd.read_csv(DERIVED / "delhey_country_wave_regressions.csv")
    common = sorted(delhey.country.unique())

# Country-level wide format
rad = delhey.pivot(index='country', columns='wave',
                   values=['b_in', 'b_out', 'radius_diff', 'radius', 'mean_GT', 'n'])
rad.columns = [f'{a}_{b.lower()}' for a, b in rad.columns]
rad = rad.reset_index().merge(
    pd.DataFrame({'country': common, 'country_name': [country_names[c] for c in common]}),
    on='country')
rad['d_radius'] = rad['radius_w7'] - rad['radius_w6']
rad['d_b_in'] = rad['b_in_w7'] - rad['b_in_w6']
rad['d_b_out'] = rad['b_out_w7'] - rad['b_out_w6']

# ----------------------------------------------------------------------
# STEP 2 — Wave comparison of the Delhey radius (41 paired countries)
# ----------------------------------------------------------------------
def paired_stats(x):
    x = np.asarray(x, dtype=float)
    n = len(x)
    mean, sd = x.mean(), x.std(ddof=1)
    t, p = stats.ttest_1samp(x, 0)
    d = mean / sd
    # bootstrap CI (resample countries)
    bm = np.array([rng.choice(x, n, replace=True).mean() for _ in range(NBOOT)])
    boot_ci = np.percentile(bm, [2.5, 97.5])
    # sign-flip permutation (exact-expectation Monte Carlo)
    flips = rng.choice([-1.0, 1.0], size=(NBOOT, n))
    pm = np.abs((flips * x).mean(axis=1))
    perm_p = (1 + int(np.sum(pm >= abs(mean)))) / (NBOOT + 1)
    return dict(mean=mean, sd=sd, t=t, p=p, d=d,
                boot_lo=boot_ci[0], boot_hi=boot_ci[1], perm_p=perm_p)

def fmt_p(p):
    return '< .001' if p < 0.001 else f'{p:.3f}'

w6_rad = rad['radius_w6'].to_numpy()
w7_rad = rad['radius_w7'].to_numpy()
d_rad = rad['d_radius'].to_numpy()

res_radius = paired_stats(d_rad)
res_bin = paired_stats(rad['d_b_in'].to_numpy())
res_bout = paired_stats(rad['d_b_out'].to_numpy())

n_increase = int((d_rad > 0).sum())
n_decrease = int((d_rad < 0).sum())
n_equal = int((d_rad == 0).sum())

# Sign test for median change
sign_test = stats.binomtest(n_increase, n_increase + n_decrease, 0.5,
                            alternative='two-sided')

# Wilcoxon signed-rank as distribution-free check
wil = stats.wilcoxon(w7_rad, w6_rad)

# Cross-wave rank stability
rho_w6w7, rho_w6w7_p = stats.spearmanr(w6_rad, w7_rad)
r_w6w7, r_w6w7_p = stats.pearsonr(w6_rad, w7_rad)

# Largest movers
big_movers = rad.reindex(rad['d_radius'].abs().sort_values(ascending=False).index)[
    ['country_name', 'radius_w6', 'radius_w7', 'd_radius']].head(5)

tableH1_rows = [
    # measure, W6 mean (SD), W7 mean (SD), W7-W6 mean, 95% CI, p, d
    ('Mean b_in', rad['b_in_w6'].mean(), rad['b_in_w6'].std(ddof=1),
     rad['b_in_w7'].mean(), rad['b_in_w7'].std(ddof=1),
     res_bin['mean'], res_bin['boot_lo'], res_bin['boot_hi'],
     fmt_p(res_bin['p']), res_bin['d']),
    ('Mean b_out', rad['b_out_w6'].mean(), rad['b_out_w6'].std(ddof=1),
     rad['b_out_w7'].mean(), rad['b_out_w7'].std(ddof=1),
     res_bout['mean'], res_bout['boot_lo'], res_bout['boot_hi'],
     fmt_p(res_bout['p']), res_bout['d']),
    ('Mean radius', rad['radius_w6'].mean(), rad['radius_w6'].std(ddof=1),
     rad['radius_w7'].mean(), rad['radius_w7'].std(ddof=1),
     res_radius['mean'], res_radius['boot_lo'], res_radius['boot_hi'],
     fmt_p(res_radius['p']), res_radius['d']),
]
tableH1 = pd.DataFrame(tableH1_rows, columns=[
    'Measure', 'W6 mean', 'W6 SD', 'W7 mean', 'W7 SD', 'W7-W6 mean',
    'CI lower', 'CI upper', 'p (paired t)', "Cohen's d"])
for col in ['W6 mean', 'W6 SD', 'W7 mean', 'W7 SD', 'W7-W6 mean', 'CI lower',
            'CI upper', "Cohen's d"]:
    tableH1[col] = tableH1[col].round(3)
tableH1.to_csv(f'{TBL}/TableG1_delhey_summary.csv', index=False)

# Descriptive extras saved alongside (not in the compact tex table)
extras = pd.DataFrame([
    ('Radius range W6', f'{w6_rad.min():.3f} - {w6_rad.max():.3f}'),
    ('Radius range W7', f'{w7_rad.min():.3f} - {w7_rad.max():.3f}'),
    ('Countries with radius increase', f'{n_increase}/41'),
    ('Countries with radius decrease', f'{n_decrease}/41'),
    ('Sign test p (increase vs decrease)', fmt_p(sign_test.pvalue)),
    ('Wilcoxon signed-rank p (W7 vs W6)', fmt_p(wil.pvalue)),
    ('Sign-flip permutation p (mean d_radius)', fmt_p(res_radius['perm_p'])),
    ('Rank stability W6 vs W7: Spearman rho',
     f'{rho_w6w7:.3f} (p = {fmt_p(rho_w6w7_p)})'),
    ('Rank stability W6 vs W7: Pearson r',
     f'{r_w6w7:.3f} (p = {fmt_p(r_w6w7_p)})'),
], columns=['Statistic', 'Value'])
extras.to_csv(f'{TBL}/TableG1_extras.csv', index=False)

# ----------------------------------------------------------------------
# STEP 3 — Network in/out contrast and correspondence with Delhey radius
# ----------------------------------------------------------------------
ed = pd.read_csv(DERIVED / 'country_edge_weights_weighted.csv')

def net_contrast(edf, suffix):
    out = []
    for c in common:
        sub = edf[edf['country'] == c].set_index('edge')
        nin = np.mean([sub.at[f'GT-{n}', suffix] for n in IN_NODES])
        nout = np.mean([sub.at[f'GT-{n}', suffix] for n in OUT_NODES])
        gts = sub.at['GT-Stranger', suffix]
        out.append({'country': c, f'net_in_{suffix}': nin, f'net_out_{suffix}': nout,
                    f'net_contrast_{suffix}': nout - nin, f'gt_stranger_{suffix}': gts})
    return pd.DataFrame(out)

net_ebic = net_contrast(ed, 'wvs6').merge(net_contrast(ed, 'wvs7'), on='country')
net_ebic['d_net_contrast'] = net_ebic['net_contrast_wvs7'] - net_ebic['net_contrast_wvs6']
net_ebic['d_gt_stranger'] = net_ebic['gt_stranger_wvs7'] - net_ebic['gt_stranger_wvs6']

# Robustness: unregularized partial correlations (Appendix F)
pc = pd.read_csv(DERIVED / 'partial_corr_edge_weights.csv')
net_pcor = net_contrast(pc, 'wvs6').merge(net_contrast(pc, 'wvs7'), on='country')
net_pcor['d_net_contrast'] = net_pcor['net_contrast_wvs7'] - net_pcor['net_contrast_wvs6']

cmp_df = rad.merge(net_ebic, on='country').merge(
    net_pcor[['country', 'net_contrast_wvs6', 'net_contrast_wvs7', 'd_net_contrast']],
    on='country', suffixes=('', '_pcor'))

# Correspondence table (Table G2)
def corr_row(label, x, y):
    r, rp = stats.pearsonr(x, y)
    rho, rhop = stats.spearmanr(x, y)
    return {'Comparison': label, 'Pearson r': round(r, 3),
            'Pearson p': fmt_p(rp), 'Spearman rho': round(rho, 3),
            'Spearman p': fmt_p(rhop)}

tableH2 = pd.DataFrame([
    corr_row('Delhey radius vs. network contrast (EBICglasso), W6',
             cmp_df['radius_w6'], cmp_df['net_contrast_wvs6']),
    corr_row('Delhey radius vs. network contrast (EBICglasso), W7',
             cmp_df['radius_w7'], cmp_df['net_contrast_wvs7']),
    corr_row('Change: d radius vs. d network contrast (EBICglasso)',
             cmp_df['d_radius'], cmp_df['d_net_contrast']),
    corr_row('Change: d radius vs. d GT-Stranger edge (EBICglasso)',
             cmp_df['d_radius'], cmp_df['d_gt_stranger']),
    corr_row('Delhey radius vs. network contrast (partial corr), W6',
             cmp_df['radius_w6'], cmp_df['net_contrast_wvs6_pcor']),
    corr_row('Delhey radius vs. network contrast (partial corr), W7',
             cmp_df['radius_w7'], cmp_df['net_contrast_wvs7_pcor']),
    corr_row('Change: d radius vs. d network contrast (partial corr)',
             cmp_df['d_radius'], cmp_df['d_net_contrast_pcor']),
])
tableH2.to_csv(f'{TBL}/TableG2_method_correspondence.csv', index=False)

# Target-specific change (what aggregation can hide): mean GT-edge changes
gt_edge_change = ed[ed['edge'].str.startswith('GT-')].groupby('edge')['diff'].mean()

# Country-level table (Table G4)
tableH3 = cmp_df[[
    'country_name', 'radius_w6', 'radius_w7', 'd_radius',
    'net_contrast_wvs6', 'net_contrast_wvs7', 'd_net_contrast',
    'd_gt_stranger']].copy()
tableH3 = tableH3.sort_values('d_radius', ascending=False)
for col in tableH3.columns[1:]:
    tableH3[col] = tableH3[col].round(3)
tableH3.to_csv(f'{TBL}/TableG4_country_results.csv', index=False)

# ----------------------------------------------------------------------
# STEP 4 — Radius-adjusted general trust (Delhey et al. 2011)
# ----------------------------------------------------------------------
rad['adjusted_gt_w6'] = rad['mean_GT_w6'] * rad['radius_w6']
rad['adjusted_gt_w7'] = rad['mean_GT_w7'] * rad['radius_w7']
rad['d_mean_gt'] = rad['mean_GT_w7'] - rad['mean_GT_w6']
rad['d_adjusted_gt'] = rad['adjusted_gt_w7'] - rad['adjusted_gt_w6']

# Ranks (1 = most trusting). Compare raw vs adjusted within each wave.
adj_rows = []
for wave in ('w6', 'w7'):
    raw_rank = rad[f'mean_GT_{wave}'].rank(ascending=False)
    adj_rank = rad[f'adjusted_gt_{wave}'].rank(ascending=False)
    shift = adj_rank - raw_rank
    rho, rhop = stats.spearmanr(raw_rank, adj_rank)
    max_up = rad.loc[shift.idxmax(), 'country_name']
    max_down = rad.loc[shift.idxmin(), 'country_name']
    adj_rows.append({
        'Wave': wave.upper(),
        'Spearman rho (raw vs adjusted ranks)': round(rho, 3),
        'p': fmt_p(rhop),
        'Mean |rank shift|': round(shift.abs().mean(), 1),
        'Max rank gain': f"{int(shift.max())} ({max_up})",
        'Max rank loss': f"{int(shift.min())} ({max_down})",
        'Rank shifts > 5': int((shift.abs() > 5).sum()),
    })
tableH4 = pd.DataFrame(adj_rows)
tableH4.to_csv(f'{TBL}/TableG3_adjusted_GT.csv', index=False)

res_gt = paired_stats(rad['d_mean_gt'].to_numpy())
res_adjgt = paired_stats(rad['d_adjusted_gt'].to_numpy())
rho_change, rho_change_p = stats.spearmanr(rad['d_mean_gt'], rad['d_adjusted_gt'])

# ----------------------------------------------------------------------
# Figures
# ----------------------------------------------------------------------
# Figure G1: three-panel scatter of Delhey radius vs network contrast
fig, axes = plt.subplots(1, 3, figsize=(15, 4.8))
panels = [
    ('A. Wave 6', cmp_df['net_contrast_wvs6'], cmp_df['radius_w6']),
    ('B. Wave 7', cmp_df['net_contrast_wvs7'], cmp_df['radius_w7']),
    ('C. Change (W7 − W6)', cmp_df['d_net_contrast'], cmp_df['d_radius']),
]
for ax, (title, x, y) in zip(axes, panels):
    ax.scatter(x, y, s=42, color='#5B8DB8', alpha=0.8, edgecolor='white',
               linewidth=0.8, zorder=3)
    r, _ = stats.pearsonr(x, y)
    rho, _ = stats.spearmanr(x, y)
    m, b = np.polyfit(x, y, 1)
    xs = np.linspace(x.min(), x.max(), 100)
    ax.plot(xs, m * xs + b, color='#C0392B', linestyle='--', linewidth=1.6,
            zorder=2, alpha=0.85)
    ax.set_title(f'{title}\nPearson r = {r:.2f}, Spearman ρ = {rho:.2f}',
                 fontweight='bold', fontsize=11)
    ax.set_xlabel('Network in/out contrast (GT edges)', fontsize=10)
    ax.set_ylabel('Delhey trust radius', fontsize=10)
    ax.grid(alpha=0.25, zorder=0)
    if 'Change' in title:
        ax.axhline(0, color='gray', linewidth=0.6, linestyle=':')
        ax.axvline(0, color='gray', linewidth=0.6, linestyle=':')
fig.suptitle('Figure G1. Delhey et al. (2011) trust radius vs. network in/out contrast '
             '(41 common countries)', fontweight='bold', y=1.02)
plt.tight_layout()
plt.savefig(f'{FIG}/FigureG1.pdf', dpi=300, bbox_inches='tight')
plt.savefig(f'{FIG}/FigureG1.png', dpi=300, bbox_inches='tight')
plt.close()

# ----------------------------------------------------------------------
# Summary text file
# ----------------------------------------------------------------------
with open(f'{OD}/appendixG_summary.txt', 'w') as f:
    f.write('Appendix G (R1): Delhey et al. (2011) radius replication vs. network analysis\n')
    f.write('=' * 74 + '\n\n')
    f.write(f'82 weighted OLS regressions (41 countries x 2 waves), seed {SEED}, '
            f'{NBOOT} bootstrap/permutation draws.\n\n')
    f.write('--- Table G1: Delhey summary ---\n')
    f.write(tableH1.to_string(index=False) + '\n\n')
    f.write(extras.to_string(index=False) + '\n\n')
    f.write('Largest movers (|d radius|):\n')
    f.write(big_movers.to_string(index=False) + '\n\n')
    f.write('--- Table G2: method correspondence ---\n')
    f.write(tableH2.to_string(index=False) + '\n\n')
    f.write('--- Mean GT-edge change by target (EBICglasso) ---\n')
    f.write(gt_edge_change.round(4).to_string() + '\n\n')
    f.write('--- Step 4: radius-adjusted GT ---\n')
    f.write(tableH4.to_string(index=False) + '\n')
    f.write(f"d MeanGT = {res_gt['mean']:.3f} (p = {fmt_p(res_gt['p'])}), "
            f"d AdjustedGT = {res_adjgt['mean']:.3f} (p = {fmt_p(res_adjgt['p'])}), "
            f"Spearman(dGT, dAdjGT) = {rho_change:.3f}\n\n")
    f.write('Saved: TableG1-G4 CSVs, FigureG1 (pdf/png).\n')

print(open(f'{OD}/appendixG_summary.txt').read())
print('=== Appendix G complete ===')
