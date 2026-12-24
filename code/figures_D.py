import matplotlib
matplotlib.use("Agg")
"""
Regenerate Appendix D figures with new names that encode the country count
(n25 = 25-country three-wave panel), for easy comparison across versions.

Reads already-computed results:
  - country_edge_weights_three_wave.csv  (25-country panel, polychoric)
  - common_countries_verified.csv        (the verified 25 common countries)
  - TableD1 / TableD2 CSVs

Outputs (new names, with _n25):
  figure/FigureD1.{pdf,png}
  figure/FigureD2.{pdf,png}
  figure/FigureD3.{pdf,png}   (NEW: eligible vs common)
"""

import os
import numpy as np
import pandas as pd
from itertools import combinations
from scipy import stats
import matplotlib.pyplot as plt
import warnings
warnings.filterwarnings('ignore')

from paths import DERIVED, FIGURES
out = str(DERIVED)
figdir = str(FIGURES)
ed = pd.read_csv(f'{out}/country_edge_weights_three_wave.csv')

def canon(e):
    a, b = e.split('-')
    return '-'.join(sorted([a, b]))
ed['edge'] = ed['edge'].apply(canon)
edges = sorted(ed.edge.unique())
countries = sorted(ed.country.unique())
N = len(countries)
print(f"Panel: {N} countries, {len(edges)} edges")

# ---- D1 cross-national structural similarity by wave ----
def cross_similarity(col):
    rs = []
    for a, b in combinations(countries, 2):
        va = ed[ed.country == a].set_index('edge').reindex(edges)[col].values
        vb = ed[ed.country == b].set_index('edge').reindex(edges)[col].values
        m = ~(np.isnan(va) | np.isnan(vb))
        if m.sum() > 2:
            r, _ = stats.pearsonr(va[m], vb[m]); rs.append(r)
    return np.array(rs)

sim = {col: cross_similarity(col) for col in ['wv5', 'wvs6', 'wvs7']}
npairs = len(sim['wv5'])

# ======================================================================
# Figure D1 (n25): cross-national structural similarity by wave
# ======================================================================
fig, ax = plt.subplots(figsize=(9, 6.5))
positions = [0, 1, 2]
colors = {'wv5': '#9b59b6', 'wvs6': '#e74c3c', 'wvs7': '#27ae60'}
labels = ['Wave 5', 'Wave 6', 'Wave 7']
for i, col in enumerate(['wv5', 'wvs6', 'wvs7']):
    rs = sim[col]
    vp = ax.violinplot(rs, positions=[i], showmeans=False, showmedians=False, widths=0.7)
    for pc in vp['bodies']:
        pc.set_facecolor(colors[col]); pc.set_alpha(0.55)
        pc.set_edgecolor('#2C3E50'); pc.set_linewidth(1.4)
    np.random.seed(7)
    jit = np.random.normal(i, 0.05, len(rs))
    ax.scatter(jit, rs, s=12, color=colors[col], alpha=0.45,
               edgecolors='white', linewidths=0.3, zorder=3)
    m = rs.mean(); se = rs.std(ddof=1) / np.sqrt(len(rs))
    ci = [m - 1.96 * se, m + 1.96 * se]
    ax.plot([i - 0.25, i + 0.25], [m, m], color='#2C3E50', linewidth=2.5, zorder=5)
    ax.plot([i, i], ci, color='#2C3E50', linewidth=2, zorder=4)
    ax.plot([i - 0.1, i + 0.1], [ci[0], ci[0]], color='#2C3E50', linewidth=2, zorder=4)
    ax.plot([i - 0.1, i + 0.1], [ci[1], ci[1]], color='#2C3E50', linewidth=2, zorder=4)
    ax.text(i, 0.40, f'M = {m:.3f}\n(n = {len(rs)} pairs)', ha='center',
            fontsize=8.5, color='#34495E')

ax.set_xticks(positions)
ax.set_xticklabels(labels, fontsize=11)
ax.set_ylabel('Structural Similarity (Pearson r)', fontsize=12)
ax.set_ylim(0.3, 1.0)
ax.set_title(f'Cross-National Structural Similarity of Interpersonal Trust Networks\n'
             f'across WVS Waves 5–7 (Weighted Polychoric; N = {N} countries, {npairs} pairs/wave)',
             fontsize=11.5, fontweight='bold', pad=10)
ax.grid(axis='y', alpha=0.3); ax.set_axisbelow(True)
for spine in ax.spines.values():
    spine.set_color('#BDC3C7')
ax.text(0.5, -0.12,
        f'Note. Violin plots show distributions of pairwise Pearson correlations between '
        f'country-specific 21-edge\nvectors within each wave. Each wave uses the same '
        f'{N}-country three-wave panel ({npairs} country pairs). Caps = 95% CI; bars = mean.',
        transform=ax.transAxes, ha='center', fontsize=8, color='#7F8C8D')
plt.tight_layout()
plt.savefig(f'{figdir}/FigureD1.pdf', bbox_inches='tight')
plt.savefig(f'{figdir}/FigureD1.png', dpi=300, bbox_inches='tight')
plt.close()
print(f"Saved FigureD1.{{pdf,png}}")

# ======================================================================
# Figure D2 (n25): mean GT-Stranger across waves
# ======================================================================
gt = ed[ed.edge == 'GT-Stranger'].set_index('country')
v5, v6, v7 = gt['wv5'], gt['wvs6'], gt['wvs7']
comp = {}
for a, b, la, lb in [(v5, v6, 'W5', 'W6'), (v6, v7, 'W6', 'W7'), (v5, v7, 'W5', 'W7')]:
    d = (b - a).dropna()
    t, p = stats.ttest_1samp(d, 0)
    comp[f'{la}-{lb}'] = dict(diff=d.mean(), t=t, p=p, d=d.mean() / d.std(ddof=1))

fig, ax = plt.subplots(figsize=(8.5, 6))
waves_lbl = ['Wave 5', 'Wave 6', 'Wave 7']
means = [v5.mean(), v6.mean(), v7.mean()]
sds = [v5.std(ddof=1), v6.std(ddof=1), v7.std(ddof=1)]
ses = [s / np.sqrt(len(gt)) for s in sds]
ci_lo = [m - 1.96 * se for m, se in zip(means, ses)]
ci_hi = [m + 1.96 * se for m, se in zip(means, ses)]
x = np.arange(3)

ax.errorbar(x, means, yerr=[[m - lo for m, lo in zip(means, ci_lo)],
                            [hi - m for m, hi in zip(means, ci_hi)]],
            fmt='o-', color='#2C3E50', ecolor='#e74c3c', elinewidth=2,
            capsize=6, markersize=10, markerfacecolor='#e74c3c',
            markeredgecolor='#2C3E50', linewidth=2, zorder=3)
ax.fill_between(x, ci_lo, ci_hi, color='#e74c3c', alpha=0.12, zorder=1)
for xi, m, lo, hi in zip(x, means, ci_lo, ci_hi):
    ax.annotate(f'{m:.3f}\n[95% CI {lo:.3f}, {hi:.3f}]', (xi, m),
                textcoords='offset points', xytext=(12, 0), fontsize=9, va='center')

c67 = comp['W6-W7']
ax.annotate(f"W6→W7: p = {c67['p']:.3f}, d = {c67['d']:.2f}",
            xy=(1.5, (means[1] + means[2]) / 2), xytext=(1.5, max(ci_hi) + 0.03),
            ha='center', fontsize=9.5, color='#C0392B', fontweight='bold',
            arrowprops=dict(arrowstyle='->', color='#C0392B', lw=1.2))

ax.set_xticks(x)
ax.set_xticklabels(waves_lbl, fontsize=11)
ax.set_ylabel('GT-Stranger edge weight', fontsize=12)
ax.set_ylim(min(ci_lo) - 0.03, max(ci_hi) + 0.06)
ax.set_title(f'Mean GT-Stranger Edge Weight across WVS Waves 5, 6, and 7\n'
             f'(Weighted Polychoric; N = {N} countries common to all three waves)',
             fontsize=11.5, fontweight='bold', pad=10)
ax.grid(axis='y', alpha=0.3); ax.set_axisbelow(True)
for spine in ax.spines.values():
    spine.set_color('#BDC3C7')
ax.text(0.5, -0.13,
        f'Note. Points = mean GT-Stranger edge weight per wave; error bands = 95% CI.\n'
        f'Longitudinal paired t-tests based on the {N} countries common to all three waves.',
        transform=ax.transAxes, ha='center', fontsize=8, color='#7F8C8D')
plt.tight_layout()
plt.savefig(f'{figdir}/FigureD2.pdf', bbox_inches='tight')
plt.savefig(f'{figdir}/FigureD2.png', dpi=300, bbox_inches='tight')
plt.close()
print(f"Saved FigureD2.{{pdf,png}}")

# ======================================================================
# Figure D3 (NEW): eligible vs common country counts by wave
#   - from raw-data verification: W5=51, W6=59, W7=66 eligible;
#     common to all three = 25.
# ======================================================================
coverage = pd.read_csv(DERIVED / 'country_coverage.csv')
eligible = dict(zip(coverage.wave, coverage.eligible_countries))
common_n = N  # 25

fig, ax = plt.subplots(figsize=(8.5, 6))
waves = list(eligible.keys())
elig_vals = list(eligible.values())
x = np.arange(len(waves))
w = 0.55
bars = ax.bar(x, elig_vals, w, color=['#9b59b6', '#e74c3c', '#27ae60'], alpha=0.75,
              edgecolor='#2C3E50', linewidth=1.3, zorder=3)
for xi, v in zip(x, elig_vals):
    ax.text(xi, v + 1.2, f'{v}', ha='center', fontsize=12, fontweight='bold',
            color='#2C3E50')
# horizontal line for the 3-wave common panel
ax.axhline(common_n, color='#C0392B', linestyle='--', linewidth=2, zorder=2)
ax.text(len(waves) - 0.5, common_n + 1.5,
        f'Common to all 3 waves = {common_n}',
        ha='right', fontsize=10.5, color='#C0392B', fontweight='bold')

ax.set_xticks(x)
ax.set_xticklabels(waves, fontsize=11)
ax.set_ylabel('Number of eligible countries (n ≥ 50, valid trust + weight)', fontsize=10.5)
ax.set_ylim(0, max(elig_vals) + 12)
ax.set_title('Country Coverage across WVS Waves 5–7\n'
             '(eligible countries per wave vs. three-wave common panel)',
             fontsize=11.5, fontweight='bold', pad=10)
ax.grid(axis='y', alpha=0.3); ax.set_axisbelow(True)
for spine in ax.spines.values():
    spine.set_color('#BDC3C7')
ax.text(0.5, -0.14,
        'Note. Bars = countries surviving the four design filters in each wave '
        '(valid trust items, positive survey\nweight, n ≥ 50). Dashed line = the '
        f'{common_n} countries present and eligible in all three waves (the analysis panel).',
        transform=ax.transAxes, ha='center', fontsize=8, color='#7F8C8D')
plt.tight_layout()
plt.savefig(f'{figdir}/FigureD3.pdf', bbox_inches='tight')
plt.savefig(f'{figdir}/FigureD3.png', dpi=300, bbox_inches='tight')
plt.close()
print(f"Saved FigureD3.{{pdf,png}}")

print("\nDone.")
