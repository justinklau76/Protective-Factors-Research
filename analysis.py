"""Reconstructed analysis for Lau and Soni, 2023-2024 NSCH. Python 3.10+."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import patsy
import statsmodels.api as sm
from scipy import stats
from scipy.special import expit
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.outliers_influence import variance_inflation_factor

P = argparse.ArgumentParser(); P.add_argument('dataset'); P.add_argument('--out',default='results'); args=P.parse_args()
out=Path(args.out); out.mkdir(parents=True,exist_ok=True)
# Explicit valid codes: do not treat legitimate skips as negative answers.
mapping={
 'age':('SC_AGE_YEARS',range(18)), 'female':('SC_SEX',[1,2]), 'race':('SC_RACE_R',[1,2,3,4,5,7]), 'hispanic':('SC_HISPANIC_R',[1,2]),
 'poverty':('povlev4_2324',range(1,5)), 'children':('TOTKIDS_R',range(1,5)), 'language':('HHLanguage_2324',[1,2]), 'education':('AdultEduc_2324',range(1,5)), 'family':('famstruct5_2324',range(1,6)),
 'bullying':('bullied_2324',range(1,6)), 'ace':('ACEct_2324',range(11)), 'activity':('PhysAct_2324',range(1,5)), 'bedtime':('BedTime_2324',range(1,5)), 'sleep':('HrsSleep_2324',[1,2]), 'screen':('ScreenTime_2324',range(1,6)), 'meals':('MealTogether_2324',range(1,5)), 'communication':('ShareIdeas_2324',range(1,4)), 'volunteer':('volunteer_2324',[1,2]), 'support':('NbhdSupp_2324',[1,2]), 'neighborhood_safety':('NbhdSafe_2324',range(1,4)), 'school_safety':('SchlSafe_2324',range(1,4)), 'mentor':('mentor_2324',[1,2]), 'activities':('AftSchAct_2324',[1,2]), 'attendance':('EventPart_2324',range(1,5)), 'parent_support':('EmSupport_2324',[1,2]), 'amenities':('NbhdAmenities_2324',range(5))}
imp=[f'FPL_I{i}' for i in range(1,7)]
raw=pd.read_csv(args.dataset,usecols=list({v[0] for v in mapping.values()}|set(imp+['K2Q32A','K2Q32B','FIPSST','STRATUM','HHID','fwc_2324'])),dtype={'HHID':str})
d=pd.DataFrame(index=raw.index)
for k,(c,valid) in mapping.items(): d[k]=raw[c].where(raw[c].isin(valid))
for k in ['female','language']: d[k]=d[k]-1
for k in ['hispanic','sleep','volunteer','support','mentor','activities','parent_support']: d[k]=2-d[k]
for k in ['bedtime','attendance']: d[k]=5-d[k]
for k in ['communication','neighborhood_safety','school_safety']: d[k]=4-d[k]
d['ever']=raw.K2Q32A.map({1:1,2:0}); d['current']=raw.K2Q32B.map({1:1,2:0}); d.loc[d.ever==0,'current']=0
d['w']=raw.fwc_2324; d['older']=(d.age>=15).astype(int); d['age_group']=np.where(d.older,'15-17','12-14')
# One selected child per household. Full-sample stratum sizes are retained.
assert raw.HHID.is_unique, 'Household IDs not unique; cluster aggregation required.'
h=pd.factorize(pd.MultiIndex.from_arrays([raw.FIPSST,raw.STRATUM]))[0]; nh=np.bincount(h); df=len(raw)-len(nh)
assert min(nh)>1 and (d.w>0).all()
def meat(scores,idx):
    # Domain-excluded rows have zero score; center using FULL stratum counts.
    hh=h[np.asarray(idx)]; sums=np.zeros((len(nh),scores.shape[1])); np.add.at(sums,hh,scores)
    correction=nh/(nh-1)
    return scores.T@(scores*correction[hh,None])-sums.T@(sums*(correction/nh)[:,None])
base=['age','female','poverty','children','race','language','education','family']; risk=['bullying','ace']; factors=[]
factors=['activity','bedtime','sleep','screen','meals','communication','volunteer','support','neighborhood_safety','school_safety','mentor','activities','attendance','parent_support','amenities']
ordinal=['activity','bedtime','screen','meals','communication','neighborhood_safety','school_safety','attendance','amenities']
catbase=['race','education','family']; eligible=d.age.between(12,17); desc=d[eligible & d.ever.notna()].copy(); cc=desc.dropna(subset=base+risk+factors).copy()
print('Survey, eligible, valid, complete:',len(d),eligible.sum(),len(desc),len(cc),'strata:',len(nh),flush=True)
def formula(cols,cats): return ' + '.join(f'C({x})' if x in cats else x for x in cols)
def fit(frame,cols,cats=catbase,outcome='ever',extra='',hc=False):
    y,X=patsy.dmatrices(outcome+' ~ '+formula(cols,cats)+extra,frame,return_type='dataframe'); y=np.asarray(y).ravel(); a=X.to_numpy(); w=frame.loc[X.index,'w'].to_numpy(); w=w/w.mean()
    mod=sm.GLM(y,a,family=sm.families.Binomial(),var_weights=w).fit(cov_type='HC1' if hc else 'nonrobust'); b=np.asarray(mod.params); mu=expit(a@b)
    if hc: cov=np.asarray(mod.cov_params()); crit=stats.norm.ppf(.975); dist=stats.norm
    else:
        bread=np.linalg.inv(a.T@(a*(w*mu*(1-mu))[:,None])); cov=bread@meat(a*(w*(y-mu))[:,None],X.index)@bread; crit=stats.t.ppf(.975,df); dist=stats.t(df)
    se=np.sqrt(np.diag(cov)); p=2*dist.sf(abs(b/se)); tab=pd.DataFrame(dict(term=X.columns,beta=b,se=se,OR=np.exp(b),lower=np.exp(b-crit*se),upper=np.exp(b+crit*se),p=p,n=len(y)))
    return tab,b,cov,X

def fdr(t,mask):
    t=t.copy(); t['q']=np.nan; t.loc[mask,'q']=multipletests(t.loc[mask,'p'],method='fdr_bh')[1]; return t
def save(t,name): t.to_csv(out/(name+'.csv'),index=False)
def exposure_fdr(t): return fdr(t,t.term.isin(factors))
for i,cols in enumerate([base,base+risk,base+risk+factors],1):
    save(fit(desc,cols,hc=True)[0],f'original_HC1_model{i}'); t,b,V,X=fit(cc,cols); save(t,f'model{i}')
primary=exposure_fdr(t); save(primary,'primary')
cols=base+risk+factors+['hispanic']; eth,_,_,Xe=fit(cc,cols); save(exposure_fdr(eth),'ethnicity'); save(exposure_fdr(fit(cc,cols,outcome='current')[0]),'current')
# Prevalence and its linearized standard error.
rows=[]
for k in ['overall','age_group','female','race','hispanic']+factors:
    groups=[(1,desc)] if k=='overall' else desc.groupby(k)
    for level,g in groups:
        w=g.w.to_numpy(); y=g.ever.to_numpy(); m=np.average(y,weights=w); sc=(w*(y-m)/w.sum())[:,None]; se=np.sqrt(meat(sc,g.index)[0,0]); rows.append([k,level,len(g),y.sum(),y.mean(),m,se,m-1.96*se,m+1.96*se])
save(pd.DataFrame(rows,columns='variable level n cases raw_prevalence weighted_prevalence se lower upper'.split()),'descriptive')
save(desc[ ['ever']+base+risk+factors].isna().sum().rename('missing').rename_axis('variable').reset_index(),'missing')
rows=[]
for label,g in [('included',cc),('excluded',desc.loc[~desc.index.isin(cc.index)])]:
    for k in ['ever','age','female','hispanic','poverty','race']:
        if k in ['ever','age','female','hispanic']: rows.append([label,k,'mean',len(g),np.average(g[k],weights=g.w)])
        else:
            for lev in sorted(g[k].dropna().unique()): rows.append([label,k,lev,len(g),np.average(g[k]==lev,weights=g.w)])
save(pd.DataFrame(rows,columns=['group','variable','level','n','weighted_value']),'selection')
# Categorical models and design-based Wald F tests.
def wald(R,b,V):
    z=R@b; f=float(z@np.linalg.solve(R@V@R.T,z)/len(R)); return f,stats.f.sf(f,len(R),df)
def indices(X,k): return [i for i,n in enumerate(X.columns) if n==k or n.startswith('C('+k+')[')]
ct,cb,cv,cx=fit(cc,cols,catbase+ordinal+['poverty','bullying']); save(ct,'categorical')
rows=[]
for k in factors:
    ix=indices(cx,k); F,p=wald(np.eye(len(cb))[ix],cb,cv); rows.append([k,len(ix),F,p])
joint=pd.DataFrame(rows,columns=['factor','df','F','p']); save(fdr(joint,np.ones(len(joint),bool)),'categorical_joint')
rows=[]
for label,cats in [('screen_only',catbase+['screen']),('full_categorical',catbase+ordinal+['poverty','bullying'])]:
    tt,bb,vv,xx=fit(cc,cols,cats); save(tt,'screen_'+label); R=np.eye(len(bb))[indices(xx,'screen')]; F,p=wald(R,bb,vv); # coefficients for categories 2..5 must be 1,2,3,4 times slope
    Rnl=R[1:]-np.arange(2,5)[:,None]*R[0]; Fn,pn=wald(Rnl,bb,vv); rows.append([label,F,p,Fn,pn])
save(pd.DataFrame(rows,columns=['model','overall_F','overall_p','nonlinear_F','nonlinear_p']),'screen_tests')
# Standardization: conditional coefficient uncertainty, not full population uncertainty.
rows=[]; w=cc.w.to_numpy(); w=w/w.sum()
for k in factors:
    for lev in sorted(cc[k].unique()):
        new=cc.copy(); new[k]=lev; a=np.asarray(patsy.build_design_matrices([cx.design_info],new)[0]); pr=expit(a@cb); m=w@pr; grad=a.T@(w*pr*(1-pr)); se=np.sqrt(grad@cv@grad); rows.append([k,lev,m,m-1.96*se,m+1.96*se])
save(pd.DataFrame(rows,columns=['factor','level','probability','lower','upper']),'predicted')
# Six poverty imputations, pooled on log-odds scale.
bs=[]; vs=[]
for k in imp:
    frame=cc.copy(); frame['poverty']=pd.cut(raw.loc[frame.index,k],[-np.inf,100,200,400,np.inf],right=False,labels=[1,2,3,4]).astype(int); tt,bb,vv,xx=fit(frame,cols); bs.append(bb); vs.append(vv)
bs=np.array(bs); b=bs.mean(axis=0); W=np.mean(vs,axis=0); B=np.cov(bs,rowvar=False); T=W+(1+1/6)*B; se=np.sqrt(np.diag(T)); r=(1+1/6)*np.diag(B)/np.diag(W); nu=5*(1+1/np.maximum(r,1e-15))**2; crit=stats.t.ppf(.975,nu)
mi=pd.DataFrame(dict(term=xx.columns,OR=np.exp(b),lower=np.exp(b-crit*se),upper=np.exp(b+crit*se),p=2*stats.t.sf(abs(b/se),nu))); save(exposure_fdr(mi),'multiple_imputation')
# Exploratory interactions and VIFs.
rows=[]
for modifier in ['female','older']:
    for k in factors:
        c=cols+(['older'] if modifier=='older' else []); tt,_,_,_=fit(cc,c,extra=f' + {modifier}:{k}'); z=tt[tt.term==f'{modifier}:{k}'].iloc[0]; rows.append([modifier,k,z.OR,z.lower,z.upper,z.p])
inter=pd.DataFrame(rows,columns=['modifier','factor','OR','lower','upper','p']); save(fdr(inter,np.ones(len(inter),bool)),'interactions')
save(pd.DataFrame({'term':Xe.columns[1:],'VIF':[variance_inflation_factor(Xe.to_numpy(),i) for i in range(1,Xe.shape[1])]}),'vif')
print('Done:',out)
