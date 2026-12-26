"""Reproduce the independent numerical check of the three nested models.

Shared data preparation follows reanalysis.py; coefficient optimization and
stratum-by-stratum covariance are independently implemented. No microdata
are written. Optional comparison uses a fresh full run of reanalysis.py.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("dataset", help="Private CAHMI combined NSCH CSV")
parser.add_argument("--reference",type=Path,default=Path(__file__).resolve().parent/"results")
parser.add_argument("--reproduced",type=Path,help="Results directory of an optional full repeat run")
parser.add_argument("--out",type=Path,default=Path("verification_reproduced"))
args=parser.parse_args()
args.out.mkdir(parents=True,exist_ok=True)
mapping={
 'age':('SC_AGE_YEARS',range(18)), 'female':('SC_SEX',[1,2]), 'race':('SC_RACE_R',[1,2,3,4,5,7]), 'hispanic':('SC_HISPANIC_R',[1,2]),
 'poverty':('povlev4_2324',range(1,5)), 'children':('TOTKIDS_R',range(1,5)), 'language':('HHLanguage_2324',[1,2]), 'education':('AdultEduc_2324',range(1,5)), 'family':('famstruct5_2324',range(1,6)),
 'bullying':('bullied_2324',range(1,6)), 'ace':('ACEct_2324',range(11)), 'activity':('PhysAct_2324',range(1,5)), 'bedtime':('BedTime_2324',range(1,5)), 'sleep':('HrsSleep_2324',[1,2]), 'screen':('ScreenTime_2324',range(1,6)), 'meals':('MealTogether_2324',range(1,5)), 'communication':('ShareIdeas_2324',range(1,4)), 'volunteer':('volunteer_2324',[1,2]), 'support':('NbhdSupp_2324',[1,2]), 'neighborhood_safety':('NbhdSafe_2324',range(1,4)), 'school_safety':('SchlSafe_2324',range(1,4)), 'mentor':('mentor_2324',[1,2]), 'activities':('AftSchAct_2324',[1,2]), 'attendance':('EventPart_2324',range(1,5)), 'parent_support':('EmSupport_2324',[1,2]), 'amenities':('NbhdAmenities_2324',range(5))}
imp=[f'FPL_I{i}' for i in range(1,7)]
raw=pd.read_csv(args.dataset,usecols=list({v[0] for v in mapping.values()}|set(imp+['A1_MENTHEALTH','CurrIns_2324','USUALGO','K2Q32A','K2Q32B','FIPSST','STRATUM','HHID','fwc_2324'])),dtype={'HHID':str})
d=pd.DataFrame(index=raw.index)
for k,(c,valid) in mapping.items(): d[k]=raw[c].where(raw[c].isin(valid))
for k in ['female','language']: d[k]=d[k]-1
for k in ['hispanic','sleep','volunteer','support','mentor','activities','parent_support']: d[k]=2-d[k]
for k in ['bedtime','attendance']: d[k]=5-d[k]
for k in ['communication','neighborhood_safety','school_safety']: d[k]=4-d[k]
d['ever']=raw.K2Q32A.map({1:1,2:0}); d['current']=raw.K2Q32B.map({1:1,2:0}); d.loc[d.ever==0,'current']=0
d['caregiver_mh']=raw.A1_MENTHEALTH.map({1:1,2:1,3:2,4:3,5:3}); d['insurance']=raw.CurrIns_2324.map({1:1,2:0}); d['usual_preventive']=raw.USUALGO.map({1:1,2:0}); d['w']=raw.fwc_2324; d['older']=(d.age>=15).astype(int); d['age_group']=np.where(d.older,'15-17','12-14')
# One selected child per household. Full-sample stratum sizes are retained.
assert raw.HHID.is_unique, 'Household IDs not unique; cluster aggregation required.'
h=pd.factorize(pd.MultiIndex.from_arrays([raw.FIPSST,raw.STRATUM]))[0]; nh=np.bincount(h); df=len(raw)-len(nh)
assert min(nh)>1 and (d.w>0).all()
base=['age','female','poverty','children','race','language','education','family']; risk=['bullying','ace']; factors=[]
factors=['activity','bedtime','sleep','screen','meals','communication','volunteer','support','neighborhood_safety','school_safety','mentor','activities','attendance','parent_support','amenities']
ordinal=['activity','bedtime','screen','meals','communication','neighborhood_safety','school_safety','attendance','amenities']
catbase=['race','education','family']; eligible=d.age.between(12,17); desc=d[eligible & d.ever.notna()].copy(); cc=desc.dropna(subset=base+risk+factors).copy()
print('Survey, eligible, valid, complete:',len(d),eligible.sum(),len(desc),len(cc),'strata:',len(nh),flush=True)
def design(frame,cols,cats=catbase):
    arrays=[np.ones(len(frame))]; terms=['Intercept']
    for k in cols:
        if k in cats:
            levels=sorted(frame[k].unique())
            for v in levels[1:]: arrays.append((frame[k]==v).to_numpy(float)); terms.append(f'{k}:{v:g}')
        else: arrays.append(frame[k].to_numpy(float)); terms.append(k)
    X=np.column_stack(arrays)
    if not np.isfinite(X).all(): raise ValueError('Incomplete design matrix')
    return X,terms

cols=base+risk+factors
checks=[]
for name,c in zip(["model1","model2","primary"],[base,base+risk,cols]):
    X,names=design(cc,c)
    y=cc.ever.to_numpy()
    w=cc.w.to_numpy()
    w=w/w.mean()
    def fun(b):
        eta=X@b
        return np.sum(w*(np.logaddexp(0,eta)-y*eta)), X.T@(w*(expit(eta)-y))
    fit=minimize(fun,np.zeros(len(names)),jac=True,method="BFGS",options={"gtol":1e-7,"maxiter":300})
    b=fit.x
    ph=expit(X@b)
    sc=X*(w*(y-ph))[:,None]
    M=np.zeros((len(names),len(names)))
    for s,n in enumerate(nh):
        a=sc[h[cc.index]==s]
        totals=a.sum(axis=0)
        M+=(a.T@a-np.outer(totals,totals)/n)*n/(n-1)
    inv=np.linalg.inv(X.T@(X*(w*ph*(1-ph))[:,None]))
    se=np.sqrt(np.diag(inv@M@inv))
    stored=pd.read_csv(args.reference/(name+".csv"))
    assert list(stored.term)==names
    db=float(np.max(abs(b-stored.beta)))
    ds=float(np.max(abs(se-stored.se)))
    grad=float(np.max(abs(fun(b)[1])))
    passed=db<1e-5 and ds<1e-6
    checks.append(dict(model=name,n=len(cc),max_abs_beta_diff=db,max_abs_se_diff=ds,max_abs_gradient=grad,pass_tolerance=passed))
    print(name,"max coefficient difference",db,"max SE difference",ds,"max gradient",grad,flush=True)
    assert passed
pd.DataFrame(checks).to_csv(args.out/"nested_model_check.csv",index=False)
labels=["Less than 1 hour","1 hour","2 hours","3 hours","4 or more hours"]
counts=pd.DataFrame([dict(screen_code=i,category=label,n=int((cc.screen==i).sum()),denominator=len(cc)) for i,label in enumerate(labels,1)])
assert counts.n.sum()==len(cc)
counts.to_csv(args.out/"screen_time_counts.csv",index=False)
print(counts.to_string(index=False))
if args.reproduced:
    rows=[]
    for f in sorted(args.reference.glob("*.csv")):
        a=pd.read_csv(f); b=pd.read_csv(args.reproduced/f.name)
        assert a.shape==b.shape and list(a.columns)==list(b.columns),f.name
        mx=0.0
        for c in a:
            if pd.api.types.is_numeric_dtype(a[c]):
                assert np.allclose(a[c],b[c],rtol=1e-7,atol=1e-10,equal_nan=True),(f.name,c)
                delta=(a[c]-b[c]).abs().max()
                if pd.notna(delta):mx=max(mx,float(delta))
            else:assert a[c].fillna("").equals(b[c].fillna("")),(f.name,c)
        rows.append(dict(file=f.name,rows=len(a),columns=len(a.columns),max_abs_numeric_diff=mx,pass_tolerance=True))
        print(f.name,"matches full rerun",flush=True)
    assert len(rows)==15
    pd.DataFrame(rows).to_csv(args.out/"repeat_run_comparison.csv",index=False)
else:
    print("Full repeat-run comparison skipped. Supply --reproduced after running reanalysis.py.")
