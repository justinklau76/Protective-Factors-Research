"""Export aggregate numerical sources for the four manuscript tables."""
import argparse
from pathlib import Path
import pandas as pd
p=argparse.ArgumentParser(); p.add_argument('--results',default='results'); a=p.parse_args(); f=Path(a.results)
d=pd.read_csv(f/'descriptive.csv'); demo=d.variable.isin(['overall','age_group','female','race','hispanic']); d[demo].to_csv(f/'Table_1.csv',index=False); d[~demo].to_csv(f/'Table_2.csv',index=False)
r=pd.read_csv(f/'primary.csv'); r[r.term!='Intercept'].to_csv(f/'Table_3.csv',index=False)
terms=['communication','volunteer','activity','support','bedtime']; result=pd.DataFrame(index=terms)
for name in ['primary','ethnicity','multiple_imputation','current']:
    x=pd.read_csv(f/(name+'.csv')).set_index('term').loc[terms]; result[name]=[f'{r.OR:.3f} ({r.lower:.3f}-{r.upper:.3f})' for r in x.itertuples()]; result[name+'_q']=x.q
result.to_csv(f/'Table_4.csv',index_label='factor')
