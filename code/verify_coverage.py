"""Verify all-wave coverage using original WVS .dta data, not the locked samples."""
from pathlib import Path
import argparse
import pandas as pd
p=argparse.ArgumentParser();p.add_argument('--raw-dir',type=Path,required=True);p.add_argument('--out-dir',type=Path,required=True);a=p.parse_args();a.out_dir.mkdir(parents=True,exist_ok=True)
specs=[('Wave 5','WV5_Data_Stata_v20180912.dta',['V2','V23','V125','V126','V127','V128','V129','V130','V259']),('Wave 6','WV6_Data_stata_v20201117.dta',['V2','V24','V102','V103','V104','V105','V106','V107','V258']),('Wave 7','WVS_Cross-National_Wave_7_stata_v6_0.dta',['B_COUNTRY','Q57','Q58','Q59','Q60','Q61','Q62','Q63','W_WEIGHT'])]
sets=[];rows=[]
for wave,file,cols in specs:
 d=pd.read_stata(a.raw_dir/file,columns=cols,convert_categoricals=False);d.columns=['country','GT','Family','Neighborhood','Know','Stranger','OtherReligion','OtherNationality','weight']
 valid=d.GT.between(1,2)&d.iloc[:,2:8].apply(lambda x:x.between(1,4)).all(axis=1)&d.weight.notna()&d.weight.gt(0)
 sizes=d[valid].groupby('country').size();eligible=set(sizes[sizes.ge(50)].index.astype(int));sets.append(eligible);rows.append(dict(wave=wave,eligible_countries=len(eligible)))
common=sorted(set.intersection(*sets));pd.DataFrame({'country':common}).to_csv(a.out_dir/'common_countries_three_wave.csv',index=False)
for r in rows:r['three_wave_panel']=len(common)
pd.DataFrame(rows).to_csv(a.out_dir/'country_coverage.csv',index=False)
print(rows,common)
