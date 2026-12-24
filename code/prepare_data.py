"""Prepare private WVS input files. Original raw .dta files are user-supplied.
Run: python code/prepare_data.py --raw-dir /path/to/WVS --out-dir /path/to/private
"""
import argparse
from pathlib import Path
import pandas as pd
from paths import DERIVED
p=argparse.ArgumentParser();p.add_argument('--raw-dir',type=Path,required=True);p.add_argument('--out-dir',type=Path,required=True);args=p.parse_args();args.out_dir.mkdir(parents=True,exist_ok=True)
items=['GT','Family','Neighborhood','Know','Stranger','OtherReligion','OtherNationality']
specs=[('wv5','WV5_Data_Stata_v20180912.dta',['V2','V23','V125','V126','V127','V128','V129','V130','V259']),('wvs6','WV6_Data_stata_v20201117.dta',['V2','V24','V102','V103','V104','V105','V106','V107','V258']),('wvs7','WVS_Cross-National_Wave_7_stata_v6_0.dta',['B_COUNTRY','Q57','Q58','Q59','Q60','Q61','Q62','Q63','W_WEIGHT'])]
names=pd.read_csv(DERIVED/'country_edge_weights_weighted.csv')[['country','country_name']].drop_duplicates().merge(pd.read_csv(DERIVED/'country_region.csv'),on='country').rename(columns={'region_name':'region'}).set_index('country')
coverage=[]
for wave,filename,cols in specs:
 file=args.raw_dir/filename
 if not file.exists():
  if wave=='wv5': print('Wave5 unavailable; skipping optional three-wave preparation');continue
  raise FileNotFoundError(file)
 d=pd.read_stata(file,columns=cols,convert_categoricals=False).rename(columns=dict(zip(cols,['country']+items+['weight'])))
 initial=d.groupby('country').size()
 # Mirror supplied historical preparation: W6 range filters; W7 positive codes.
 # Wave5 uses the explicit valid category ranges documented in Appendix D.
 if wave=='wvs7': valid=d[items].gt(0).all(axis=1)
 else: valid=d.GT.between(1,2)&d[items[1:]].apply(lambda x:x.between(1,4)).all(axis=1)
 d=d[valid&d.weight.notna()&d.weight.gt(0)].copy()
 count=d.groupby('country').size();eligible=set(count[count.ge(50)].index.astype(int));coverage.append(dict(wave=wave,eligible_countries=len(eligible)))
 locked=pd.read_csv(DERIVED/('common_countries_three_wave.csv' if wave=='wv5' else 'common_countries.csv')).country
 if wave!='wv5':d=d[d.country.isin(locked)]
 # Wave5 retained broadly; estimator itself applies the 25-country panel.
 d=d.drop(columns=['country_name','region'],errors='ignore').merge(names.reset_index(),on='country',how='left')
 d.to_csv(args.out_dir/f'{wave}_trust_weighted.csv',index=False)
 pd.DataFrame({'initial':initial,'final':d.groupby('country').size()}).to_csv(args.out_dir/f'{wave}_sample_counts.csv')
 print(wave,len(d),'respondents',d.country.nunique(),'countries')
pd.DataFrame(coverage).to_csv(args.out_dir/'country_coverage.csv',index=False)
