# Adapted from the supplied revision script. Only paths, output numbering,
# and PNG preview resolution changed; EPS output uses white-background alpha flattening.
import matplotlib
matplotlib.use("Agg")
"""
Figure 5: Country-level GT-Stranger longitudinal change.
Panel A: WVS6 vs WVS7 scatter with y=x diagonal (countries above = strengthening).
Panel B: per-country paired error bars (WVS6 blue / WVS7 red) with 95% bootstrap CIs,
         sorted by WVS6 edge weight.
Merges R1/figure/fig2 and fig5 into one academic two-panel figure.
"""

import pandas as pd, numpy as np
import matplotlib.pyplot as plt
from eps_export import save_eps
from scipy import stats
import warnings
warnings.filterwarnings('ignore')
# journal requirements: vector PDF/EPS with editable text (fonttype 42), PNG at 1200 dpi (line art)
plt.rcParams['pdf.fonttype']=42
plt.rcParams['ps.fonttype']=42

from paths import DERIVED, FIGURES
base = str(DERIVED)
out = str(FIGURES)

ci = pd.read_csv(f'{base}/gt_stranger_bootstrap_ci.csv')

region_map = {
    'Argentina':'Latin America','Australia':'East Asia & Pacific','Armenia':'Europe & Central Asia',
    'Brazil':'Latin America','Chile':'Latin America','China':'East Asia & Pacific',
    'Taiwan':'East Asia & Pacific','Colombia':'Latin America','Cyprus':'Europe & Central Asia',
    'Ecuador':'Latin America','Germany':'Europe & Central Asia','Hong Kong':'East Asia & Pacific',
    'India':'South Asia','Iraq':'Middle East','Japan':'East Asia & Pacific',
    'Kazakhstan':'Europe & Central Asia','Jordan':'Middle East','South Korea':'East Asia & Pacific',
    'Kyrgyzstan':'Europe & Central Asia','Lebanon':'Middle East','Libya':'Middle East',
    'Malaysia':'East Asia & Pacific','Mexico':'Latin America','Morocco':'Middle East',
    'Netherlands':'Europe & Central Asia','Nigeria':'Sub-Saharan Africa','Pakistan':'South Asia',
    'Peru':'Latin America','Philippines':'East Asia & Pacific','Romania':'Europe & Central Asia',
    'Russia':'Europe & Central Asia','Singapore':'East Asia & Pacific','Zimbabwe':'Sub-Saharan Africa',
    'Thailand':'East Asia & Pacific','Tunisia':'Middle East','Turkey':'Europe & Central Asia',
    'Ukraine':'Europe & Central Asia','Egypt':'Middle East','United States':'North America',
    'Uruguay':'Latin America','Uzbekistan':'Europe & Central Asia'}
region_colors = {
    'East Asia & Pacific':'#e41a1c','Europe & Central Asia':'#377eb8',
    'Latin America':'#4daf4a','Middle East':'#984ea3','North America':'#ff7f00',
    'South Asia':'#d4a017','Sub-Saharan Africa':'#a65628'}
ci['region']=ci['country_name'].map(region_map)

d = ci['wvs7']-ci['wvs6']
t,p=stats.ttest_1samp(d,0)
md=d.mean(); cohens_d=md/d.std(ddof=1)
n_above=int((d>0).sum())

fig,(axA,axB)=plt.subplots(1,2,figsize=(17,7.5), gridspec_kw={'width_ratios':[1,1.25]})

# ---------- Panel A: scatter W6 vs W7 with y=x ----------
lims=[-0.05, max(ci.wvs6.max(), ci.wvs7.max())+0.05]
axA.plot(lims, lims, 'k--', alpha=0.6, linewidth=1.5, label='y = x (no change)')
# EPS does not support transparency: use a pre-blended very pale green instead of alpha
axA.fill_between(lims, lims, lims[1], color='#f1faf3', zorder=0)
for _,r in ci.iterrows():
    col=region_colors.get(r['region'],'gray')
    axA.scatter(r['wvs6'], r['wvs7'], c=col, s=70, alpha=0.85, edgecolors='white', linewidths=0.5, zorder=3)
    axA.annotate(r['country_name'], (r['wvs6'], r['wvs7']), fontsize=6, alpha=0.7,
                 xytext=(3,3), textcoords='offset points', zorder=4)
axA.set_xlim(lims); axA.set_ylim(lims)
axA.set_xlabel('GT-Stranger edge weight — Wave 6', fontsize=11)
axA.set_ylabel('GT-Stranger edge weight — Wave 7', fontsize=11)
axA.set_title(f'(A) WVS6 vs WVS7 scatter\n{n_above}/{len(ci)} countries above diagonal (strengthened)',
              fontsize=11, fontweight='bold')
axA.grid(alpha=0.3); axA.set_axisbelow(True)
import matplotlib.patches as mpatches
handlesA=[mpatches.Patch(color=region_colors[r], label=r) for r in region_colors if r in set(ci.region)]
handlesA.append(mpatches.Patch(color='#b5dbc7', label='Strengthened'))
axA.legend(handles=handlesA, loc='upper left', fontsize=7, framealpha=0.95)

# ---------- Panel B: paired error bars sorted by W6 ----------
srt = ci.sort_values('wvs6').reset_index(drop=True)
x = np.arange(len(srt)); width=0.38
axB.errorbar(x-width/2, srt['wvs6'],
             yerr=[srt['wvs6']-srt['wvs6_ci_lower'], srt['wvs6_ci_upper']-srt['wvs6']],
             fmt='o', color='#377eb8', ecolor='#377eb8', elinewidth=0.8, capsize=2,
             markersize=5, label='WVS6 (95% CI)', alpha=0.9, zorder=3)
axB.errorbar(x+width/2, srt['wvs7'],
             yerr=[srt['wvs7']-srt['wvs7_ci_lower'], srt['wvs7_ci_upper']-srt['wvs7']],
             fmt='o', color='#e41a1c', ecolor='#e41a1c', elinewidth=0.8, capsize=2,
             markersize=5, label='WVS7 (95% CI)', alpha=0.9, zorder=3)
for i,row in srt.iterrows():
    axB.plot([i-width/2, i+width/2], [row['wvs6'], row['wvs7']], color='gray', linewidth=0.5, alpha=0.5, zorder=1)
axB.axhline(0, color='black', linestyle='--', linewidth=0.8, alpha=0.6)
axB.set_xticks(x); axB.set_xticklabels(srt['country_name'], rotation=70, ha='right', fontsize=7)
axB.set_xlabel('Country (sorted by WVS6 edge weight)', fontsize=11)
axB.set_ylabel('GT-Stranger edge weight', fontsize=11)
axB.set_title(f'(B) Per-country WVS6 vs WVS7 with 95% bootstrap CI\n'
              f'Mean Δ={md:+.3f}, t({len(ci)-1})={t:.2f}, p={p:.4f}, d={cohens_d:.2f}',
              fontsize=11, fontweight='bold')
axB.legend(loc='upper left', fontsize=9)
axB.grid(axis='y', alpha=0.3); axB.set_axisbelow(True)

fig.suptitle('Longitudinal Change in the GT-Stranger Edge across Countries',
             fontsize=13, fontweight='bold', y=1.01)
plt.tight_layout()
save_eps(plt.gcf(), f'{out}/Figure5.eps')
plt.savefig(f'{out}/Figure5.pdf', bbox_inches='tight')
plt.savefig(f'{out}/Figure5.png', dpi=300, bbox_inches='tight')
plt.close()
print(f"Saved: {out}/Figure5.pdf/.png")
