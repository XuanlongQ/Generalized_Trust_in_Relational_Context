# Adapted from the supplied revision script. Only paths, output numbering,
# and PNG preview resolution changed; EPS output uses white-background alpha flattening.
import matplotlib
matplotlib.use("Agg")
"""
Figure 2: Structural correspondence of interpersonal trust networks.
Violin/scatter "gourd" plot: within-country (W6<->W7, scatter) and cross-country
(W6, W7 violin) structural similarity, R1 weighted polychoric.
"""

import pandas as pd, numpy as np
from scipy import stats
from itertools import combinations
import matplotlib.pyplot as plt
from eps_export import save_eps
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
import warnings
warnings.filterwarnings('ignore')
# journal requirements: vector PDF/EPS with editable text (fonttype 42), PNG at 1200 dpi (line art)
plt.rcParams['pdf.fonttype']=42
plt.rcParams['ps.fonttype']=42

from paths import DERIVED, FIGURES
base = str(DERIVED)
out = str(FIGURES)

ed = pd.read_csv(f'{base}/country_edge_weights_weighted.csv')
edges = ed.edge.unique()
countries = ed.country.unique()

# within-country W6<->W7 similarity
within=[]
for c,sub in ed.groupby('country'):
    w6=sub.set_index('edge').reindex(edges)['wvs6'].values
    w7=sub.set_index('edge').reindex(edges)['wvs7'].values
    m=~(np.isnan(w6)|np.isnan(w7))
    if m.sum()>2:
        r,_=stats.pearsonr(w6[m],w7[m]); within.append(r)
within=np.array(within)

# cross-country
def cross(wave):
    rs=[]
    for a,b in combinations(countries,2):
        va=ed[ed.country==a].set_index('edge').reindex(edges)[wave].values
        vb=ed[ed.country==b].set_index('edge').reindex(edges)[wave].values
        m=~(np.isnan(va)|np.isnan(vb))
        if m.sum()>2:
            r,_=stats.pearsonr(va[m],vb[m]); rs.append(r)
    return np.array(rs)
c6=cross('wvs6'); c7=cross('wvs7')

print(f"within M={within.mean():.3f} SD={within.std(ddof=1):.3f} n={len(within)}")
print(f"cross W6 M={c6.mean():.3f} SD={c6.std(ddof=1):.3f} n={len(c6)}")
print(f"cross W7 M={c7.mean():.3f} SD={c7.std(ddof=1):.3f} n={len(c7)}")

fig,ax=plt.subplots(figsize=(10,7))
positions=[0,1,2]
group_labels=['Within-Country\n(W6↔W7)','Cross-Country\n(W6)','Cross-Country\n(W7)']
scatter_color='#3498DB'; vcol_w6='#E74C3C'; vcol_w7='#27AE60'; ref_color='#95A5A6'
high_threshold=0.85

# within: scatter with jitter + mean±SD band
np.random.seed(1)
x_jitter=np.random.normal(0,0.08,len(within))
ax.scatter(x_jitter, within, color=scatter_color, s=40, alpha=0.7,
           edgecolors='white', linewidths=0.5, zorder=3)
wm,ws=within.mean(),within.std(ddof=1)
ax.plot([-0.2,0.2],[wm,wm], color='#2C3E50', linewidth=2, zorder=4)
ax.fill_between([-0.2,0.2], wm-ws, wm+ws, color=scatter_color, alpha=0.2, zorder=2)

# cross W6 violin
v1=ax.violinplot(c6, positions=[1], showmeans=False, showmedians=False, widths=0.6)
for pc in v1['bodies']:
    pc.set_facecolor(vcol_w6); pc.set_alpha(0.6); pc.set_edgecolor('#2C3E50'); pc.set_linewidth(1.5)
m6=np.mean(c6); ax.plot([0.7,1.3],[m6,m6], color='#C0392B', linewidth=3, zorder=5)

# cross W7 violin
v2=ax.violinplot(c7, positions=[2], showmeans=False, showmedians=False, widths=0.6)
for pc in v2['bodies']:
    pc.set_facecolor(vcol_w7); pc.set_alpha(0.6); pc.set_edgecolor('#2C3E50'); pc.set_linewidth(1.5)
m7=np.mean(c7); ax.plot([1.7,2.3],[m7,m7], color='#1E8449', linewidth=3, zorder=5)

ax.axhline(y=high_threshold, color=ref_color, linestyle='--', linewidth=1.5, alpha=0.8, zorder=1)
ax.set_xlim(-0.5,2.7); ax.set_ylim(0.4,1.02)
ax.set_xticks(positions); ax.set_xticklabels(group_labels, fontsize=11)
ax.set_ylabel('Structural Similarity (Pearson r)', fontsize=12)
ax.set_xlabel('')

# annotations
ax.text(0,0.42,f'n = {len(within)}', ha='center', fontsize=9, color='#7F8C8D')
ax.text(1,0.42,f'n = {len(c6)}', ha='center', fontsize=9, color='#7F8C8D')
ax.text(2,0.42,f'n = {len(c7)}', ha='center', fontsize=9, color='#7F8C8D')
ax.text(-0.35,wm,f'{wm:.2f}', ha='right', va='center', fontsize=9, fontweight='bold', color='#2C3E50')
ax.text(1.35,m6,f'{m6:.2f}', ha='left', va='center', fontsize=9, fontweight='bold', color='#C0392B')
ax.text(2.35,m7,f'{m7:.2f}', ha='left', va='center', fontsize=9, fontweight='bold', color='#1E8449')

ax.set_title('Structural Correspondence of Interpersonal Trust Networks\n'
             f'Within-country: M={wm:.2f} (SD {ws:.2f}) | '
             f'Cross-country W6: M={c6.mean():.2f} | Cross-country W7: M={c7.mean():.2f}',
             fontsize=12, fontweight='bold', pad=12)
ax.grid(axis='y', alpha=0.3, linestyle='-', linewidth=0.5); ax.set_axisbelow(True)
for spine in ax.spines.values(): spine.set_color('#BDC3C7')

legend_elements=[
    Line2D([0],[0],marker='o',color='w',markerfacecolor=scatter_color,markersize=8,label='Individual countries (within)'),
    Patch(facecolor=scatter_color,alpha=0.2,edgecolor=scatter_color,label='Mean ± SD (within)'),
    Patch(facecolor=vcol_w6,alpha=0.6,edgecolor='#2C3E50',label='Cross-country distribution (W6)'),
    Patch(facecolor=vcol_w7,alpha=0.6,edgecolor='#2C3E50',label='Cross-country distribution (W7)'),
    Line2D([0],[0],color='#2C3E50',linewidth=3,label='Mean'),
]
ax.legend(handles=legend_elements, loc='lower right', fontsize=9, framealpha=0.95, edgecolor='#BDC3C7')

plt.tight_layout()
save_eps(plt.gcf(), f'{out}/Figure2.eps')
plt.savefig(f'{out}/Figure2.pdf', bbox_inches='tight')
plt.savefig(f'{out}/Figure2.png', dpi=300, bbox_inches='tight')
plt.close()
print(f"Saved: {out}/Figure2.pdf/.eps/.png")
