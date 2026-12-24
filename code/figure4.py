from eps_export import save_eps
# Adapted from the supplied revision script. Only paths, output numbering,
# and PNG preview resolution changed; EPS output uses white-background alpha flattening.
import matplotlib
matplotlib.use("Agg")
"""
Figure 4 (Revision): Temporal Change Concentrated around Generalized Trust.
GT-related (6 edges) vs non-GT (15 edges) mean edge-weight change, per country.
Also writes Table 2 (per-country GT concentration CSV).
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
# GT concentration per country -> Table 2
# ============================================================
gtc=[]
for (c,cn),sub in ed.groupby(['country','country_name']):
    gtm=sub.loc[sub.gt_edge,'diff'].mean(); ngtm=sub.loc[~sub.gt_edge,'diff'].mean()
    gtc.append(dict(country=c,country_name=cn,mean_gt_change=gtm,mean_nongt_change=ngtm,D=gtm-ngtm))
gtc=pd.DataFrame(gtc)
D=gtc['D'].values; n=len(D)
mD=D.mean(); sdD=D.std(ddof=1); seD=sdD/np.sqrt(n)
tD,pD=stats.ttest_rel(gtc['mean_gt_change'],gtc['mean_nongt_change'])
tcrit=stats.t.ppf(0.975,df=n-1); ciD=[mD-tcrit*seD, mD+tcrit*seD]
np.random.seed(42)
boot=np.array([D[np.random.choice(n,n,replace=True)].mean() for _ in range(10000)])
bD=np.percentile(boot,[2.5,97.5])
sf=np.array([np.mean(np.random.choice([-1,1],n)*D) for _ in range(10000)])
p_sf=np.mean(np.abs(sf)>=np.abs(mD)); dD=mD/sdD

def bci(x):
    b=np.array([x[np.random.choice(len(x),len(x),replace=True)].mean() for _ in range(10000)]); return np.percentile(b,[2.5,97.5])

# ============================================================
# Figure 4
# ============================================================
fig,axes=plt.subplots(1,2,figsize=(14,6))
ax=axes[0]
s=gtc.sort_values('D').reset_index(drop=True)
ax.barh(range(len(s)),s['D'],color=['#e41a1c' if v>0 else '#377eb8' for v in s['D']],alpha=0.85)
ax.axvline(0,color='black',linewidth=1)
ax.axvline(mD,color='green',linestyle='--',linewidth=2,label=f'Mean D={mD:.3f}')
ax.set_yticks(range(len(s))); ax.set_yticklabels(s['country_name'],fontsize=7)
ax.set_xlabel('D = Δ(GT-related, 6) − Δ(non-GT, 15)  (per country)',fontsize=10)
ax.set_title(f'Per-country GT concentration (N=41)\n{(D>0).sum()}/41 ({(D>0).mean()*100:.0f}%) countries D>0',fontsize=11,fontweight='bold')
ax.legend(fontsize=9); ax.grid(axis='x',alpha=0.3)
ax=axes[1]
mg=gtc.mean_gt_change.mean(); mn=gtc.mean_nongt_change.mean()
gci=bci(gtc.mean_gt_change.values); nci=bci(gtc.mean_nongt_change.values)
ax.errorbar([0,1],[mg,mn],yerr=[[mg-gci[0],mn-nci[0]],[gci[1]-mg,nci[1]-mn]],fmt='o',color='black',ecolor='gray',capsize=6,markersize=12,linewidth=2)
ax.scatter([0],[mg],color='#e41a1c',s=120,zorder=4); ax.scatter([1],[mn],color='#377eb8',s=120,zorder=4)
ax.plot([0,1],[mg,mn],color='gray',linestyle='--',alpha=0.5)
ax.set_xticks([0,1]); ax.set_xticklabels(['GT-related\n(6 edges)','non-GT\n(15 edges)'],fontsize=11)
ax.axhline(0,color='black',linewidth=0.8,linestyle=':')
ax.set_ylabel('Mean edge-weight change (WVS7 − WVS6)',fontsize=11)
ax.set_title(f'GT edges strengthened more\nt({n-1})={tD:.2f}, p<.001, d={dD:.2f}',fontsize=11,fontweight='bold')
ax.grid(axis='y',alpha=0.3)
plt.suptitle('Temporal Change Concentrated around Generalized Trust', fontsize=13, fontweight='bold', y=1.02)
plt.tight_layout()
save_eps(plt.gcf(), f'{out}/Figure4.eps')
plt.savefig(f'{out}/Figure4.pdf', bbox_inches='tight')
plt.savefig(f'{out}/Figure4.png', dpi=300, bbox_inches='tight')
plt.close()
print(f"Figure 4 saved. D={mD:.4f}, t={tD:.2f}, p={pD:.5f}, d={dD:.2f}")
