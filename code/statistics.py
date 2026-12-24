"""Recompute manuscript statistics from country-level derived estimates.
Country pairs are descriptive observations; no independence-based cross-country p tests.
"""
import json
import numpy as np
import pandas as pd
from scipy import stats
from paths import DERIVED,TABLES,VALIDATION,ROOT

def paired(x):
    x=np.asarray(x,float); n=len(x); mean=x.mean();sd=x.std(ddof=1); t,p=stats.ttest_1samp(x,0)
    lo,hi=stats.t.interval(.95,n-1,loc=mean,scale=sd/np.sqrt(n))
    return dict(n=n,mean=float(mean),sd=float(sd),ci_lower=float(lo),ci_upper=float(hi),t=float(t),p=float(p),d=float(mean/sd),positive=int((x>0).sum()))
def structure(ed,cols=('wvs6','wvs7')):
    a=ed.pivot(index='country',columns='edge',values=cols[0]);b=ed.pivot(index='country',columns='edge',values=cols[1]);
    within=np.array([stats.pearsonr(x,y).statistic for x,y in zip(a.values,b.values)])
    cross=[np.corrcoef(m)[np.triu_indices(len(m),1)] for m in [a,b]]
    return a,b,within,cross
ed=pd.read_csv(DERIVED/'country_edge_weights_weighted.csv')
assert not ed.duplicated(['country','edge']).any()
assert ed.groupby('country').size().eq(21).all() and ed.country.nunique()==41
assert np.isfinite(ed[['wvs6','wvs7','diff']]).all().all()
assert np.allclose(ed['diff'],ed.wvs7-ed.wvs6,atol=1e-12)
a,b,within,cross=structure(ed)
summary={'structural':dict(within_mean=within.mean(),within_sd=within.std(ddof=1),cross_w6=cross[0].mean(),cross_w7=cross[1].mean())}
rows=[]
for edge,sub in ed.groupby('edge',sort=False):
 r=dict(edge=edge,wvs6=sub.wvs6.mean(),wvs7=sub.wvs7.mean(),**paired(sub['diff']));rows.append(r)
t=pd.DataFrame(rows);t['q21']=stats.false_discovery_control(t.p);t['q6']=np.nan;mask=t.edge.str.startswith('GT-');t.loc[mask,'q6']=stats.false_discovery_control(t.loc[mask,'p'])
t.to_csv(TABLES/'edge_changes_21.csv',index=False)
summary['gt_stranger']=t.set_index('edge').loc['GT-Stranger'].to_dict()
# Within-country averaging precedes each paired test.
g=[]
for (c,name),sub in ed.groupby(['country','country_name'],sort=True):
 v=sub.set_index('edge');gt=sub.edge.str.startswith('GT-');ing=['GT-Family','GT-Neighborhood','GT-Know'];out=['GT-Stranger','GT-OtherReligion','GT-OtherNationality']
 dg=sub.loc[gt,'diff'].mean(); dn=sub.loc[~gt,'diff'].mean(); ds=v.at['GT-Stranger','diff'];other=sub.loc[gt & sub.edge.ne('GT-Stranger'),'diff'].mean();di=v.loc[ing,'diff'].mean();do=v.loc[out,'diff'].mean()
 g.append(dict(country=c,country_name=name,GT_change=dg,nonGT_change=dn,concentration=dg-dn,GT_stranger_change=ds,other5_change=other,stranger_excess=ds-other,in_change=di,out_change=do,scope_change=do-di))
g=pd.DataFrame(g);g.to_csv(TABLES/'country_contrasts.csv',index=False)
for key,col in [('GT_concentration','concentration'),('stranger_excess','stranger_excess'),('scope','scope_change')]:summary[key]=paired(g[col])
summary['in_change']=g.in_change.mean();summary['out_change']=g.out_change.mean()
# Manuscript Table 2: each GT edge and scope contrast.
t2=t[mask].copy();t2.to_csv(TABLES/'Table2_GT_edges.csv',index=False)
pd.DataFrame([dict(measure='Scope contrast',**summary['scope'])]).to_csv(TABLES/'Table2_scope.csv',index=False)
# B1 country-level descriptives and B2 alternative metrics, no invalid n=21 CIs.
pd.DataFrame({'country':a.index,'country_name':[ed.loc[ed.country.eq(c),'country_name'].iloc[0] for c in a.index],'temporal_r':within}).to_csv(TABLES/'TableB1.csv',index=False)
metric=[]
for name,fun in [('Pearson r',lambda x,y:stats.pearsonr(x,y).statistic),('Spearman rho',lambda x,y:stats.spearmanr(x,y).statistic),('Cosine similarity',lambda x,y:np.dot(x,y)/(np.linalg.norm(x)*np.linalg.norm(y)))]:
 w=np.mean([fun(x,y) for x,y in zip(a.values,b.values)]);cr=[]
 for mat in [a.values,b.values]:cr.append(np.mean([fun(mat[i],mat[j]) for i in range(len(mat)) for j in range(i+1,len(mat))]))
 metric.append(dict(metric=name,within=w,cross_w6=cr[0],cross_w7=cr[1]))
pd.DataFrame(metric).to_csv(TABLES/'TableB2.csv',index=False)
# E1 country GT-Stranger estimates.
ed[ed.edge.eq('GT-Stranger')].to_csv(TABLES/'TableE1.csv',index=False)
# Three-wave D tables.
d3=pd.read_csv(DERIVED/'country_edge_weights_three_wave.csv');d3['edge']=d3.edge.map(lambda e:'-'.join(sorted(e.split('-'))));rows=[]
for wave in ['wv5','wvs6','wvs7']:
 mat=d3.pivot(index='country',columns='edge',values=wave);rs=np.corrcoef(mat)[np.triu_indices(len(mat),1)]
 rows.append(dict(wave=wave,countries=len(mat),pairs=len(rs),mean=rs.mean(),median=np.median(rs),sd=rs.std(ddof=1),minimum=rs.min(),maximum=rs.max()))
pd.DataFrame(rows).to_csv(TABLES/'TableD1.csv',index=False)
gt=d3[d3.edge.eq('GT-Stranger')].set_index('country');rows=[]
for x,y in [('wv5','wvs6'),('wvs6','wvs7'),('wv5','wvs7')]:rows.append(dict(comparison=f'{x}-{y}',**paired(gt[y]-gt[x])))
pd.DataFrame(rows).to_csv(TABLES/'TableD2_comparisons.csv',index=False)
pd.DataFrame([dict(wave=x,mean=gt[x].mean(),sd=gt[x].std(ddof=1),n=len(gt)) for x in ['wv5','wvs6','wvs7']]).to_csv(TABLES/'TableD2.csv',index=False)
summary['three_wave']=rows
# Independently check MGM summary from edge vectors, not cached summaries.
mg=pd.read_csv(DERIVED/'country_edge_weights_mgm.csv');ma,mb,mw,mc=structure(mg)
summary['mgm']=dict(within=mw.mean(),cross_w6=mc[0].mean(),cross_w7=mc[1].mean(),gt_w6=ma['GT-Stranger'].mean(),gt_w7=mb['GT-Stranger'].mean(),**{'gt_change_'+k:v for k,v in paired(mb['GT-Stranger']-ma['GT-Stranger']).items()})
mgrows=[]
for edge,sub in mg.groupby('edge',sort=False): mgrows.append(dict(edge=edge,wvs6=sub.wvs6.mean(),wvs7=sub.wvs7.mean(),**paired(sub['diff'])))
mgtable=pd.DataFrame(mgrows);mgtable['q21']=stats.false_discovery_control(mgtable.p)
mgtable.to_csv(TABLES/'MGM_edge_changes_21.csv',index=False)
summary['mgm']['gt_q21']=float(mgtable.set_index('edge').at['GT-Stranger','q21'])
summary['estimator_agreement']={
 'GT_w6':stats.pearsonr(ma['GT-Stranger'],a['GT-Stranger']).statistic,
 'GT_w7':stats.pearsonr(mb['GT-Stranger'],b['GT-Stranger']).statistic,
 'GT_change':stats.pearsonr(mb['GT-Stranger']-ma['GT-Stranger'],b['GT-Stranger']-a['GT-Stranger']).statistic,
 'temporal':stats.pearsonr(mw,within).statistic,
 'full_network_mean':np.mean([stats.pearsonr(x,y).statistic for x,y in zip(np.vstack([ma.values,mb.values]),np.vstack([a.values,b.values]))]),
 'full_network_MAD':float(np.mean(np.abs(np.vstack([ma.values,mb.values])-np.vstack([a.values,b.values]))))}
# CI point estimates must agree with primary networks exactly (within export precision).
ci=pd.read_csv(DERIVED/'gt_stranger_bootstrap_ci.csv').set_index('country').sort_index()
assert len(ci)==41
for w,mat in [('wvs6',a),('wvs7',b)]:
 assert np.allclose(ci[w],mat['GT-Stranger'],atol=1e-12)
 assert np.isfinite(ci[[w+'_ci_lower',w+'_ci_upper']]).all().all()
 assert (ci[w+'_ci_lower']<=ci[w+'_ci_upper']).all()
summary['data_integrity']={'countries':41,'edges':21,'networks':82,'bootstrap_point_estimates_match':True}
# Check manuscript rounding for central quantitative claims.
checks=[]
def check(label,value,target,tol):checks.append(dict(check=label,value=float(value),manuscript=float(target),tolerance=tol,status='PASS' if abs(value-target)<=tol else 'MISMATCH'))
for key,target in [('within_mean',.836),('cross_w6',.766),('cross_w7',.781)]:check(key,summary['structural'][key],target,.0005)
for key,target,tol in [('mean',.061,.0005),('p',.0026,.00005),('d',.50,.005),('q21',.055,.0005),('q6',.016,.0005),('positive',31,0)]:check('GT-Stranger '+key,summary['gt_stranger'][key],target,tol)
for key,target,tol in [('mean',.026,.0005),('t',5.50,.005),('d',.86,.005),('positive',32,0)]:check('GT concentration '+key,summary['GT_concentration'][key],target,tol)
for key,target,tol in [('mean',.003,.0005),('sd',.072,.0005),('p',.759,.0005),('positive',19,0)]:check('Scope '+key,summary['scope'][key],target,tol)
check('GT-Stranger excess d',summary['stranger_excess']['d'],.31,.005)
for key,target in [('GT_w6',.784),('GT_w7',.905),('GT_change',.808),('temporal',.737),('full_network_mean',.915),('full_network_MAD',.055)]:check('C.2 '+key,summary['estimator_agreement'][key],target,.0005)
for key,target in [('within',.817),('cross_w6',.786),('cross_w7',.781)]:check('C.1 MGM '+key,summary['mgm'][key],target,.0005)
check('C.3 MGM GT Wave6',summary['mgm']['gt_w6'],.133,.0005)
check('C.3 MGM GT Wave7',summary['mgm']['gt_w7'],.253,.0005)
check('C.3 MGM GT p',summary['mgm']['gt_change_p'],.0000591,.00000005)
check('C.3 MGM GT q21',summary['mgm']['gt_q21'],.00124,.000005)
pd.DataFrame(checks).to_csv(VALIDATION/'manuscript_checks.csv',index=False)
(VALIDATION/'recomputed_results.json').write_text(json.dumps(summary,indent=2,default=lambda x:float(x)))
print(json.dumps(summary,indent=2,default=lambda x:float(x)))
print('Manuscript checks:',pd.DataFrame(checks).status.value_counts().to_dict())
