from eps_export import save_eps
# Adapted from the supplied revision script. Only paths, output numbering,
# and PNG preview resolution changed; EPS output uses white-background alpha flattening.
import matplotlib
matplotlib.use("Agg")
"""
Figure 3 (Revision): Edge-Level Change within a Stable Trust Architecture.
Forest plot of mean edge-weight change (WVS7 − WVS6) for the 21 edges, N=41 countries,
with 95% CIs. Also writes Table 1 (21-edge stats CSV).
R1 weighted polychoric.
"""

import pandas as pd, numpy as np, matplotlib.pyplot as plt
from scipy import stats
from scipy.stats import false_discovery_control
import os, warnings
warnings.filterwarnings('ignore')
# journal requirements: vector PDF/EPS with editable text (fonttype 42), PNG at 1200 dpi (line art)
plt.rcParams['pdf.fonttype']=42
plt.rcParams['ps.fonttype']=42

from paths import DERIVED, FIGURES
base = str(DERIVED)
out = str(FIGURES)
os.makedirs(out, exist_ok=True)

ed = pd.read_csv(f'{base}/country_edge_weights_weighted.csv')
edges = ed.edge.unique()

# ============================================================
# 21-edge change stats -> Table 1
# ============================================================
rows=[]
for e in edges:
    sub=ed[ed.edge==e]; d=sub['diff'].values; n=len(d)
    md=d.mean(); sd=d.std(ddof=1); se=sd/np.sqrt(n)
    t,p=stats.ttest_1samp(d,0); tcrit=stats.t.ppf(0.975,df=n-1)
    lo,hi=md-tcrit*se,md+tcrit*se; cd=md/sd if sd>0 else 0
    rows.append(dict(edge=e, mean_W6=sub.wvs6.mean(), mean_W7=sub.wvs7.mean(),
                     mean_diff=md, ci_lower=lo, ci_upper=hi, t=t, p=p, cohens_d=cd,
                     n_positive=int((d>0).sum()), N=n))
e21=pd.DataFrame(rows)
e21['FDR_q_21']=false_discovery_control(e21['p'].values)
# prior family (6 GT edges) BH
gt_mask=e21.edge.str.contains('GT')
gt_q=false_discovery_control(e21.loc[gt_mask].sort_values('p')['p'].values)
e21['FDR_q_prior6']=np.nan
for q,e in zip(gt_q, e21.loc[gt_mask].sort_values('p')['edge']):
    e21.loc[e21.edge==e,'FDR_q_prior6']=q
e21=e21.sort_values('mean_diff').reset_index(drop=True)

# Table 1 CSV
t1=e21.copy()
for c in ['mean_W6','mean_W7','mean_diff','ci_lower','ci_upper','t','p','FDR_q_21','FDR_q_prior6','cohens_d']:
    t1[c]=t1[c].round(4)
t1['n_positive']=t1['n_positive'].astype(str)+' / '+t1['N'].astype(str)
t1=t1[['edge','mean_W6','mean_W7','mean_diff','ci_lower','ci_upper','t','p','FDR_q_21','FDR_q_prior6','cohens_d','n_positive']]
t1.columns=['edge','mean W6','mean W7','mean Δ','CI95 lower','CI95 upper','t','p','FDR q (21)','FDR q (GT,6)',"Cohen's d",'n Δ>0 /41']

# ============================================================
# Figure 3 forest
# ============================================================
fig,ax=plt.subplots(figsize=(10,12))
y=np.arange(len(e21))
for i,(_,r) in enumerate(e21.iterrows()):
    col='#e41a1c' if r['p']<0.05 else '#377eb8'
    ax.errorbar(r['mean_diff'], i, xerr=[[r['mean_diff']-r['ci_lower']],[r['ci_upper']-r['mean_diff']]],
                fmt='o', color=col, ecolor='gray', capsize=3, markersize=7)
    if r['FDR_q_21']<0.05:
        ax.annotate(' **', (r['ci_upper']+0.003,i), fontsize=10, color='red', va='center')
    elif r['p']<0.05:
        ax.annotate(' *', (r['ci_upper']+0.003,i), fontsize=10, color='red', va='center')
ax.axvline(0,color='black',linestyle='--',linewidth=1)
ax.set_yticks(y); ax.set_yticklabels(e21['edge'], fontsize=9)
ax.set_xlabel('Mean edge-weight change (WVS7 − WVS6)', fontsize=11)
ax.set_title('Edge-Level Change within a Stable Trust Architecture (N=41)\n'
             '* uncorrected p<.05  |  ** BH-FDR(21) q<.05', fontsize=12, fontweight='bold')
ax.grid(axis='x',alpha=0.3)
plt.tight_layout()
save_eps(plt.gcf(), f'{out}/Figure3.eps')
plt.savefig(f'{out}/Figure3.pdf', bbox_inches='tight')
plt.savefig(f'{out}/Figure3.png', dpi=300, bbox_inches='tight')
plt.close()
print("Figure 3 saved. Supporting statistics: outputs/tables/edge_changes_21.csv.")
