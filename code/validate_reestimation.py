"""Compare independently re-estimated networks with frozen country-level edges."""
import argparse,json
from pathlib import Path
import pandas as pd,numpy as np
from paths import DERIVED,VALIDATION
p=argparse.ArgumentParser();p.add_argument('--primary',type=Path);p.add_argument('--three-wave',type=Path);p.add_argument('--partial',type=Path);p.add_argument('--mgm',type=Path);p.add_argument('--radius',type=Path);a=p.parse_args();rows=[]
for label,folder,filename in [('primary',a.primary,'country_edge_weights_weighted.csv'),('three_wave',a.three_wave,'country_edge_weights_three_wave.csv'),('partial',a.partial,'partial_corr_edge_weights.csv'),('mgm',a.mgm,'country_edge_weights_mgm.csv')]:
 if folder is None:continue
 ref=pd.read_csv(DERIVED/filename);new=pd.read_csv(folder/filename)
 for d in [ref,new]:d['edge']=d.edge.map(lambda x:'-'.join(sorted(x.split('-'))))
 assert not ref.duplicated(['country','edge']).any() and not new.duplicated(['country','edge']).any()
 m=ref.merge(new,on=['country','edge'],validate='one_to_one');assert len(m)==len(ref)==len(new)
 for wave in ['wv5','wvs6','wvs7']:
  if wave not in ref:continue
  diff=np.abs(m[wave+'_x']-m[wave+'_y']);limit=1e-10 if label=='mgm' else 1e-4
  rows.append(dict(analysis=label,wave=wave,n_edges=len(m),max_absolute_error=diff.max(),tolerance=limit,status='PASS' if diff.max()<=limit else 'MISMATCH'))
if a.radius is not None:
 ref=pd.read_csv(DERIVED/'delhey_country_wave_regressions.csv');new=pd.read_csv(a.radius/'delhey_country_wave_regressions.csv');m=ref.merge(new,on=['country','wave'],validate='one_to_one');assert len(m)==82
 for col in ['b_in','b_out','radius','mean_GT']:
  diff=np.abs(m[col+'_x']-m[col+'_y']);rows.append(dict(analysis='Delhey_WLS',wave=col,n_edges=82,max_absolute_error=diff.max(),tolerance=1e-10,status='PASS' if diff.max()<=1e-10 else 'MISMATCH'))
pd.DataFrame(rows).to_csv(VALIDATION/'estimation_checks.csv',index=False);print(pd.DataFrame(rows).to_string(index=False))
