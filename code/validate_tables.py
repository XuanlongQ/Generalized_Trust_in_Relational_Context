"""Compare reproduced tables with the final manuscript reference tables."""
from pathlib import Path
import pandas as pd,numpy as np,json,re,shutil
from paths import ROOT, DERIVED
p=ROOT
r=json.loads((p/'outputs/validation/recomputed_results.json').read_text())
print('MGM q',r['mgm']['gt_q21'])
rows=[]
def val(s):
 try:return float(str(s).strip().replace('−','-'))
 except:return np.nan
def record(k,a,b,tol=.0005):rows.append(dict(check=k,recomputed=float(a),manuscript=float(b),tolerance=tol,status='PASS' if abs(a-b)<=tol+1e-12 else 'MISMATCH'))
# B2 alternative metrics, actual manuscript displays only two decimal digits.
a=pd.read_csv(p/'outputs/tables/TableB2.csv');b=pd.read_csv(p/'reference/tables/TableB2.csv')
for i in range(3):
 for j,c in enumerate(['within','cross_w6','cross_w7'],1):record('B2 '+a.iloc[i]['metric']+' '+c,a.iloc[i][c],val(b.iloc[i,j]),.005)
# D1 descriptive means, medians, SDs: pair count is not used for inferential tests.
a=pd.read_csv(p/'outputs/tables/TableD1.csv');b=pd.read_csv(p/'reference/tables/TableD1.csv')
for i in range(3):
 for c,col in [('mean','Mean'),('median','Median'),('sd','SD')]:record('D1 '+str(a.iloc[i]['wave'])+' '+c,a.iloc[i][c],val(b.iloc[i][col]))
# A1 retained sample counts: public aggregate inputs vs manuscript, not a raw-data check.
b=pd.read_csv(p/'reference/tables/TableA1.csv')
for w,col in [('wvs6','wvs6_final'),('wvs7','wvs7_final')]:
 d=pd.read_csv(DERIVED/'sample_sizes_by_country.csv');d=d[pd.to_numeric(d.country_code,errors='coerce').notna()].copy();d['country_code']=d.country_code.astype(int);d=d.set_index('country_code')[w+'_final']
 for _,row in b.iterrows():
  if str(row.iloc[0])=='TOTAL':record('A1 '+w+' TOTAL',d.sum(),val(row[col]),0)
  else:record('A1 '+w+' '+str(int(row.iloc[0])),d.at[int(row.iloc[0])],val(row[col]),0)
# G1 values and bootstrap intervals compared at the manuscript's 3-decimal precision.
a=pd.read_csv(p/'outputs/tables/TableG1_delhey_summary.csv');b=pd.read_csv(p/'reference/tables/TableG1.csv')
for i in range(3):
 record('G1 row '+str(i+1)+' change',a.iloc[i]['W7-W6 mean'],val(b.iloc[i,3]))
 bounds=[float(x.replace('−','-')) for x in re.findall(r'[−-]?\d*\.\d+',b.iloc[i,4])]
 for c,v in zip(['CI lower','CI upper'],bounds):record('G1 row '+str(i+1)+' '+c,a.iloc[i][c],v)
 record('G1 row '+str(i+1)+' p',val(a.iloc[i]['p (paired t)']),val(b.iloc[i,5]))
# Freshly generated permutation tables vs the final manuscript tables, at exported precision.
src=p/'reference/tables'
for suf in ['primary','robustness']:
 a=pd.read_csv(p/f'outputs/tables/TableF{1 if suf=="primary" else 2}_node_label_permutation_{suf}.csv');b=pd.read_csv(src/f'TableF{1 if suf=="primary" else 2}.csv')
 for c,refc in [('Observed mean r','Observed r'),('Permutation mean','Permutation M'),('Null SD','Null SD')]:
  for i in range(3):record('F '+suf+' '+str(i)+' '+c,a.iloc[i][c],val(b.iloc[i][refc]),0)
pd.DataFrame(rows).to_csv(p/'outputs/validation/supplementary_table_checks.csv',index=False)
print('table checks',pd.DataFrame(rows).status.value_counts().to_dict())
print(pd.DataFrame(rows).query('status != "PASS"').to_string(index=False))
# Store observed Python versions without local executable paths.
import sys,importlib.metadata as m
(p/'outputs/validation/Python_environment.txt').write_text('Python '+sys.version.split()[0]+'\n'+'\n'.join(x+'=='+m.version(x) for x in ['numpy','pandas','scipy','matplotlib','statsmodels'])+'\n')
