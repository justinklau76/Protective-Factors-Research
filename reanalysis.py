"""Reviewer-requested reanalysis of CAHMI combined NSCH, 2023–24.
Use private data locally. No individual-level data are written.
"""
import argparse, json, sys, platform
from pathlib import Path
import numpy as np, pandas as pd, scipy
from scipy import stats
from scipy.special import expit, softmax
from scipy.spatial import cKDTree
P=argparse.ArgumentParser(); P.add_argument('dataset'); P.add_argument('--out',default='results'); P.add_argument('--imputations',type=int,default=20); P.add_argument('--sweeps',type=int,default=3); args=P.parse_args()
out=Path(args.out); out.mkdir(parents=True,exist_ok=True)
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
def save(t,name): t.to_csv(out/(name+'.csv'),index=False)
def bh(p):
    p=np.asarray(p); ix=np.argsort(p); v=np.minimum.accumulate((p[ix]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]; q=np.empty(len(p)); q[ix]=np.minimum(v,1); return q
def exposure_fdr(t):
    t=t.copy(); mask=t.term.isin(factors); t.loc[mask,'q']=bh(t.loc[mask,'p']); return t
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
def weighted_fit(frame,cols,cats=catbase,outcome='ever'):
    X,terms=design(frame,cols,cats); y=frame[outcome].to_numpy(float); w=frame.w.to_numpy(); w=w/w.mean()
    b=np.zeros(X.shape[1])
    for i in range(80):
        p=expit(X@b); bread=X.T@(X*(w*p*(1-p))[:,None]); score=X.T@(w*(y-p)); delta=np.linalg.solve(bread,score); b+=delta
        if np.max(abs(delta))<1e-9: break
    else: raise RuntimeError('Binary fit failed to converge')
    p=expit(X@b); bread=np.linalg.inv(X.T@(X*(w*p*(1-p))[:,None])); V=bread@meat(X*(w*(y-p))[:,None],frame.index)@bread
    return b,V,terms
def tab(b,V,terms,n,dof=df):
    se=np.sqrt(np.diag(V)); cr=stats.t.ppf(.975,dof); p=2*stats.t.sf(abs(b/se),dof)
    return pd.DataFrame(dict(term=terms,beta=b,se=se,OR=np.exp(b),lower=np.exp(b-cr*se),upper=np.exp(b+cr*se),p=p,n=n))
cols=base+risk+factors
for i,c in enumerate([base,base+risk,cols],1):
    b,V,names=weighted_fit(cc,c); save(exposure_fdr(tab(b,V,names,len(cc))) if i==3 else tab(b,V,names,len(cc)),['model1','model2','primary'][i-1])
print('primary done',flush=True)
b,V,names=weighted_fit(cc,cols+['hispanic']); save(exposure_fdr(tab(b,V,names,len(cc))),'ethnicity')
# Same-sample adjustment for ascertainment variables: original model versus original + variable.
rows=[]
for k in ['caregiver_mh','insurance','usual_preventive']:
    g=cc.dropna(subset=[k]); a,C,nm=weighted_fit(g,cols); b,V,nn=weighted_fit(g,cols+[k],catbase+['caregiver_mh'])
    t0=tab(a,C,nm,len(g)).set_index('term'); t1=tab(b,V,nn,len(g)).set_index('term')
    for f in factors:
        r0=t0.loc[f]; r1=t1.loc[f]; rows.append(dict(added=k,factor=f,n=len(g),base_OR=r0.OR,base_lower=r0.lower,base_upper=r0.upper,adjusted_OR=r1.OR,adjusted_lower=r1.lower,adjusted_upper=r1.upper,base_beta=r0.beta,adjusted_beta=r1.beta,delta_beta=r1.beta-r0.beta,adjusted_p=r1.p))
save(pd.DataFrame(rows),'ascertainment')
# Outcome groups: absent history, past diagnosis only, current diagnosis.
d['group']=np.select([d.ever.eq(0),d.ever.eq(1)&d.current.eq(0),d.ever.eq(1)&d.current.eq(1)],[0,1,2],default=np.nan)
groups=d.loc[desc.index].dropna(subset=['group']); g=groups.loc[groups.index.intersection(cc.index)]
def prevalence(frame,var,lev):
    w=frame.w.to_numpy(); y=frame[var].eq(lev).to_numpy(float); m=np.average(y,weights=w); sc=(w*(y-m)/w.sum())[:,None]; se=np.sqrt(meat(sc,frame.index)[0,0]); return m,se,m-1.96*se,m+1.96*se
rows=[]
for label,fr in [('descriptive',groups),('complete_case',g)]:
    for k in range(3): rows.append([label,k,len(fr),int(fr.group.eq(k).sum()),*prevalence(fr,'group',k)])
save(pd.DataFrame(rows,columns=['sample','group','denominator','n','weighted','se','lower','upper']),'outcome_groups')
# joint weighted multinomial logit with no history as reference, covariance includes cross-equation terms.
X,names=design(g,cols); y=g.group.to_numpy(int); w=g.w.to_numpy(); w/=w.mean(); Y=np.column_stack([y==1,y==2]).astype(float); p=X.shape[1]; B=np.zeros((2,p))
for step in range(80):
    probs=softmax(np.column_stack([np.zeros(len(X)),X@B.T]),axis=1)[:,1:]; H=np.block([[X.T@(X*(w*probs[:,i]*((i==j)-probs[:,j]))[:,None]) for j in range(2)] for i in range(2)])
    score=((w[:,None]*(Y-probs)).T@X).ravel(); delta=np.linalg.solve(H,score).reshape(2,p); B+=delta
    if np.max(abs(delta))<1e-9: break
else: raise RuntimeError('Multinomial failed to converge')
probs=softmax(np.column_stack([np.zeros(len(X)),X@B.T]),axis=1)[:,1:]; H=np.block([[X.T@(X*(w*probs[:,i]*((i==j)-probs[:,j]))[:,None]) for j in range(2)] for i in range(2)])
bread=np.linalg.inv(H); sc=np.column_stack([X*(w*(Y[:,i]-probs[:,i]))[:,None] for i in range(2)]); V=bread@meat(sc,g.index)@bread
eye=np.eye(p); contrasts={'past_vs_none':np.column_stack([eye,0*eye]),'current_vs_none':np.column_stack([0*eye,eye]),'current_vs_past':np.column_stack([-eye,eye])}; tables=[]
for lab,R in contrasts.items():
    t=tab(R@B.ravel(),R@V@R.T,names,len(g)); t['contrast']=lab; tables.append(t)
t=pd.concat(tables,ignore_index=True); mask=t.term.isin(factors); t.loc[mask,'q_45']=bh(t.loc[mask,'p']); save(t,'multinomial')
# Demographic distributions and missingness; denominators explicit.
rows=[]
for sample,fr in [('all_valid',desc),('complete',cc),('excluded',desc.loc[~desc.index.isin(cc.index)])]:
    for k in ['age','female','race','hispanic','poverty','children','language','education','family','bullying','ace','ever']:
        v=fr.dropna(subset=[k])
        for lev in sorted(v[k].unique()):
            m,se,lo,hi=prevalence(v,k,lev); rows.append([sample,k,lev,len(v),int(v[k].eq(lev).sum()),m,se,lo,hi])
save(pd.DataFrame(rows,columns=['sample','variable','level','denominator','n','weighted','se','lower','upper']),'demographics')
rows=[]
for groupvar in ['overall','ever','female','hispanic','poverty','race','age_group']:
    gs=[('all',desc)] if groupvar=='overall' else desc.groupby(groupvar)
    for lev,g0 in gs:
        for k in cols+['hispanic','caregiver_mh','insurance','usual_preventive']:
            m=g0[k].isna(); rows.append([groupvar,lev,k,len(g0),int(m.sum()),m.mean(),np.average(m,weights=g0.w)])
save(pd.DataFrame(rows,columns=['group_variable','level','variable','denominator','missing','raw_fraction','weighted_fraction']),'missingness')
# Standard sensitivity: categorical ordinal exposures; global Wald F and nonlinear screen test.
b,V,names=weighted_fit(cc,cols+['hispanic'],catbase+ordinal+['poverty','bullying']); save(tab(b,V,names,len(cc)),'categorical')
rows=[]
for k in factors:
    ind=[i for i,n in enumerate(names) if n==k or n.startswith(k+':')]; z=b[ind]; vv=V[np.ix_(ind,ind)]; F=float(z@np.linalg.solve(vv,z)/len(ind)); rows.append([k,len(ind),F,stats.f.sf(F,len(ind),df)])
t=pd.DataFrame(rows,columns=['factor','df','F','p']);t['q']=bh(t.p);save(t,'categorical_joint')
# Contrast categorical screen coefficients against the linear score restriction.
ind=[i for i,n in enumerate(names) if n.startswith('screen:')]
R=np.eye(len(b))[ind]; L=R[1:]-np.arange(2,5)[:,None]*R[0]
z=L@b; F=float(z@np.linalg.solve(L@V@L.T,z)/len(L))
save(pd.DataFrame([dict(F=F,df_num=len(L),df_den=df,p=stats.f.sf(F,len(L),df))]),'screen_nonlinear')
# Alternative model without adversity adjustments: exploratory, not causal.
b0,V0,nm0=weighted_fit(cc,base+factors);save(exposure_fdr(tab(b0,V0,nm0,len(cc))),'no_adversity')

# Pooled Census poverty sensitivity, with Hispanic ethnicity as in original analysis.
def pool(bs,vs,names,n):
    bs=np.array(bs); W=np.mean(vs,axis=0); m=len(bs); B=np.cov(bs,rowvar=False); T=W+(1+1/m)*B
    r=(1+1/m)*np.diag(B)/np.diag(W); nu=np.minimum(df,(m-1)*(1+1/np.maximum(r,1e-15))**2)
    return exposure_fdr(tab(bs.mean(axis=0),T,names,n,nu))
bs=[];vs=[]
for k in imp:
    fr=cc.copy(); fr['poverty']=pd.cut(raw.loc[fr.index,k],[-np.inf,100,200,400,np.inf],right=False,labels=[1,2,3,4]).astype(int)
    b,V,names=weighted_fit(fr,cols+['hispanic']);bs.append(b);vs.append(V)
save(pool(bs,vs,names,len(cc)),'poverty_imputations')
m,se,lo,hi=prevalence(desc,'ever',1)
meta=dict(full_n=len(d),adolescent_n=int(eligible.sum()),valid_lifetime_n=len(desc),lifetime_cases=int(desc.ever.sum()),current_status_missing=int(desc.current.isna().sum()),complete_case_n=len(cc),full_strata=len(nh),min_psu_per_stratum=int(nh.min()),max_psu_per_stratum=int(nh.max()),design_df=int(df),weighted_lifetime=m,lifetime_lower=lo,lifetime_upper=hi,python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__)
(out/'metadata.json').write_text(json.dumps(meta,indent=2))
print('new models done',flush=True)
# Sensitivity to missing predictors: chained equations with Bayesian-bootstrap probability
# matching on categorical-response linear probability fits; donor values preserve categories.
# Include outcome, all analysis variables, ethnicity, log child weight, and fixed stratum
# indicators in each imputation model. Missing outcome excluded (same descriptive domain).
# Bootstrap-weighted ridge regression estimates conditional category probabilities.
# Draw uniformly among 5 nearest probability-vector donors. Not a fully validated design-based MI.
rng=np.random.default_rng(20261225)
mi_cols=cols+['hispanic','ever']; missing=desc[mi_cols].isna(); levels={k:np.sort(desc[k].dropna().unique()) for k in mi_cols}
initial=desc[mi_cols].copy()
for k in mi_cols:
    idx=missing[k]; vals=initial.loc[~idx,k].to_numpy(); initial.loc[idx,k]=rng.choice(vals,size=idx.sum(),replace=True)
design_aux=np.column_stack([np.log(desc.w.to_numpy()),pd.get_dummies(h[desc.index],drop_first=True,dtype=float).to_numpy()])
def encode(fr,k):
    xx=[np.ones(len(fr)),*design_aux.T]
    for v in mi_cols:
        if v==k: continue
        if v in ['race','family','education']:
            xx.extend((fr[v].to_numpy()==z).astype(float) for z in levels[v][1:])
        else: xx.append(fr[v].to_numpy(float))
    return np.column_stack(xx)
bs=[];vs=[]
for j in range(args.imputations):
    fr=initial.copy()
    for k in mi_cols:
        if missing[k].any(): fr.loc[missing[k],k]=rng.choice(desc.loc[~missing[k],k].to_numpy(),size=missing[k].sum())
    for sweep in range(args.sweeps):
        for k in mi_cols:
            mask=missing[k].to_numpy()
            if not mask.any(): continue
            a=encode(fr,k); obs=a[~mask]; target=fr.loc[~mask,k].to_numpy(); cats=levels[k]; z=(target[:,None]==cats).astype(float)
            bw=rng.exponential(size=len(obs)); Xt=obs.T*bw; penalty=np.eye(obs.shape[1])*0.02; penalty[0,0]=0
            coef=np.linalg.solve(Xt@obs+penalty,Xt@z)
            preds=obs@coef; query=a[mask]@coef
            _,ix=cKDTree(preds).query(query,k=5); donor=ix[np.arange(len(query)),rng.integers(0,5,size=len(query))]
            fr.loc[mask,k]=target[donor]
    fr['w']=desc.w
    b,V,names=weighted_fit(fr,cols);bs.append(b);vs.append(V)
    print('imputation',j+1,flush=True)
if len(bs)>1: save(pool(bs,vs,names,len(desc)),'predictor_imputation')
meta.update(imputations=args.imputations,sweeps=args.sweeps,seed=20261225); (out/'metadata.json').write_text(json.dumps(meta,indent=2))
