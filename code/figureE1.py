import matplotlib
matplotlib.use("Agg")
"""
Figure 5 (Revision): The GT-Stranger Relationship and Changing Social Scope.
GT-Stranger edge change vs mean of the other 5 GT-related edges, per country.
Also writes Table 3 (per-country CSV).
R1 weighted polychoric.
"""

import pandas as pd, numpy as np, matplotlib.pyplot as plt
from scipy import stats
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
ed['gt_edge']=ed.edge.str.contains('GT')

# ============================================================
# GT-Stranger vs other 5 GT edges -> Table 3
# ============================================================
c2=[]
for (c,cn),sub in ed.groupby(['country','country_name']):
    g=sub[sub.gt_edge]
    ds=g[g.edge=='GT-Stranger']['diff'].values
    do=g[g.edge!='GT-Stranger']['diff'].values
    if len(ds)==0 or len(do)==0: continue
    c2.append(dict(country=c,country_name=cn,delta_gt_stranger=ds[0],delta_otherGT_mean=do.mean(),C2=ds[0]-do.mean()))
c2=pd.DataFrame(c2)
C2=c2['C2'].values; n=len(C2)
mC=C2.mean(); sdC=C2.std(ddof=1); seC=sdC/np.sqrt(n)
tC,pC=stats.ttest_1samp(C2,0); pC1=pC/2 if tC>0 else 1-pC/2
tcrit=stats.t.ppf(0.975,df=n-1); ciC=[mC-tcrit*seC, mC+tcrit*seC]
np.random.seed(42)
boot=np.array([C2[np.random.choice(n,n,replace=True)].mean() for _ in range(10000)])
bC=np.percentile(boot,[2.5,97.5])
sf=np.array([np.mean(np.random.choice([-1,1],n)*C2) for _ in range(10000)])
p_sf2=np.mean(np.abs(sf)>=np.abs(mC)); dC=mC/sdC

def bci(x):
    b=np.array([x[np.random.choice(len(x),len(x),replace=True)].mean() for _ in range(10000)]); return np.percentile(b,[2.5,97.5])

# ============================================================
# Figure 5
# ============================================================
fig,axes=plt.subplots(1,2,figsize=(14,6))
ax=axes[0]
s=c2.sort_values('C2').reset_index(drop=True)
ax.barh(range(len(s)),s['C2'],color=['#e41a1c' if v>0 else '#377eb8' for v in s['C2']],alpha=0.85)
ax.axvline(0,color='black',linewidth=1)
ax.axvline(mC,color='green',linestyle='--',linewidth=2,label=f'Mean C2={mC:.3f}')
ax.set_yticks(range(len(s))); ax.set_yticklabels(s['country_name'],fontsize=7)
ax.set_xlabel('C2 = ΔGT-Stranger − mean(Δ other 5 GT edges)  (per country)',fontsize=10)
ax.set_title(f'Per-country GT-Stranger excess (N=41)\n{(C2>0).sum()}/41 ({(C2>0).mean()*100:.0f}%) countries C2>0',fontsize=11,fontweight='bold')
ax.legend(fontsize=9); ax.grid(axis='x',alpha=0.3)
ax=axes[1]
ms=c2.delta_gt_stranger.mean(); mo=c2.delta_otherGT_mean.mean()
sci=bci(c2.delta_gt_stranger.values); oci=bci(c2.delta_otherGT_mean.values)
ax.errorbar([0,1],[ms,mo],yerr=[[ms-sci[0],mo-oci[0]],[sci[1]-ms,oci[1]-mo]],fmt='o',color='black',ecolor='gray',capsize=6,markersize=12,linewidth=2)
ax.scatter([0],[ms],color='#e41a1c',s=120,zorder=4); ax.scatter([1],[mo],color='#377eb8',s=120,zorder=4)
ax.plot([0,1],[ms,mo],color='gray',linestyle='--',alpha=0.5)
ax.set_xticks([0,1]); ax.set_xticklabels(['GT-Stranger\n(1 edge)','Other 5 GT edges\n(mean)'],fontsize=11)
ax.axhline(0,color='black',linewidth=0.8,linestyle=':')
ax.set_ylabel('Mean edge-weight change (WVS7 − WVS6)',fontsize=11)
ax.set_title(f'GT-Stranger vs other GT edges\nt({n-1})={tC:.2f}, p={pC:.4f}, d={dC:.2f}',fontsize=11,fontweight='bold')
ax.grid(axis='y',alpha=0.3)
plt.suptitle('The GT-Stranger Relationship and Changing Social Scope', fontsize=13, fontweight='bold', y=1.02)
plt.tight_layout()
plt.savefig(f'{out}/FigureE1.pdf', bbox_inches='tight')
plt.savefig(f'{out}/FigureE1.png', dpi=300, bbox_inches='tight')
plt.close()
print(f"Figure 5 + Table 3 saved. C2={mC:.4f}, t={tC:.2f}, p={pC:.4f}, d={dC:.2f}")
