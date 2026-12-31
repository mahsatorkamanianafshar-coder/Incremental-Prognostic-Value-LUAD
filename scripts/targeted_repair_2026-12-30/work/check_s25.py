"""Recalculate the S25 calibration and prediction errors from the archived fits.
Run with Python 3.10+, numpy, pandas and scipy. Data stay local.
Usage: python check_s25.py S25.zip [new_results_directory]
"""
from pathlib import Path
from hashlib import sha256
from io import BytesIO
import re, sys, zipfile, lzma, struct
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.integrate import trapezoid

src = Path(sys.argv[1])
out = Path(sys.argv[2] if len(sys.argv)>2 else 'recheck')
out.mkdir(exist_ok=True, parents=True)
def save(rows,name):
    df = pd.DataFrame(rows)
    df.to_csv(out/(name+'.tsv'), index=False, sep='\t', float_format='%.12g')
    return df
def check(a,b,tol=1e-9):
    np.testing.assert_allclose(a,b,rtol=0,atol=tol)
if sha256(src.read_bytes()).hexdigest()!='de0bead86eff2c5c983904f4432350d50f7b9592c8ffa8163492f97640b78939':
    raise ValueError('This script only reads the exact October 18 reissue of S25.')
z=zipfile.ZipFile(src)
def read(name):
    return z.read('M20_inner_crossfit_2026-10-16/'+name)
def tab(name):
    return pd.read_csv(BytesIO(read(name+'.tsv')),sep='\t',float_precision='round_trip')
def rds(name):
    return lzma.decompress(read('results/model/redesign/'+name+'.rds'))
def real(data,offset,n):
    # Read a numeric vector at its XDR length marker in this hash-locked archive.
    if data[offset-1]!=14 or struct.unpack_from('>I',data,offset)[0]!=n:
        raise ValueError('Unexpected RDS layout')
    return np.frombuffer(data,'>f8',n,offset+4).astype(float)
def baseline(t,e,lp,grid):
    # Breslow estimator for a fixed predictor on its original scale
    u,idx=np.unique(t,return_inverse=True)
    d=np.bincount(idx,weights=e)
    risk=np.bincount(idx,weights=np.exp(lp))[::-1].cumsum()[::-1]
    H=np.r_[0.,np.cumsum(d/risk)]
    return H[np.searchsorted(u,grid,side='right')]
def refit(t,e,x):
    # Full five-variable Cox partial likelihood with Breslow ties
    times,d=np.unique(t[e==1],return_counts=True)
    risk=(times[:,None]<=t).astype(float)
    b=np.zeros(x.shape[1])
    for k in range(30):
        w = risk*np.exp(x@b)
        w /= w.sum(axis=1)[:,None]
        mean = w@x
        grad = e@x - d@mean
        info = x.T@((d@w)[:,None]*x) - mean.T@(d[:,None]*mean)
        step = np.linalg.solve(info,grad)
        b += step
        if np.max(abs(step)) < 1e-12: return b
    raise ArithmeticError('Cox fit did not converge')
def slope(t,e,s,group=None):
    # Efron tied-event score, with optional separate risk sets by outer fold.
    if group is None: group=np.zeros(len(t))
    blocks=[]
    for f in np.unique(group):
        ix=group==f
        a,b,x=t[ix],e[ix],s[ix]
        x=x-x.mean()
        u,k=np.unique(a,return_inverse=True)
        d=np.bincount(k,weights=b).astype(int)
        event=np.repeat(np.arange(len(d)),d)
        frac=(np.arange(len(event))-(np.cumsum(d)-d)[event])/d[event]
        blocks.append((x,b,k,event,frac))
    def score(beta):
        total=0.
        for x,b,k,event,frac in blocks:
            weights=np.exp(beta*x)
            def sums(w):
                risk=np.bincount(k,weights=w)[::-1].cumsum()[::-1]
                return risk[event]-frac*np.bincount(k,weights=w*b)[event]
            total += x@b - (sums(weights*x)/sums(weights)).sum()
        return total
    return brentq(score,-5,5,xtol=1e-13)
def te(d):
    return d.OS_time.to_numpy(float),d.OS_event.to_numpy(int)
def km(t,e,grid,left=False):
    u,k=np.unique(t,return_inverse=True)
    at_risk=np.bincount(k)[::-1].cumsum()[::-1]
    S=np.r_[1.,np.cumprod(1.-np.bincount(k,weights=e)/at_risk)]
    return S[np.searchsorted(u,grid,side='left' if left else 'right')]
def errors(t,e,grid):
    # Same left-limit censoring weights as the source at both patient and grid times.
    G_i=np.maximum(km(t,1-e,t,True),1e-6)
    G_t=np.maximum(km(t,1-e,grid,True),1e-6)
    alive=t[:,None]>grid
    wt=np.where(alive,1/G_t,(e/G_i)[:,None])
    def evaluate(S):
        curve=np.mean(wt*(alive-S)**2,axis=0)
        return curve,trapezoid(curve,grid)/(grid[-1]-grid[0])
    return evaluate
def surv(lp,H):
    return np.exp(-np.exp(lp[:,None])*H)
def harrell(t,e,lp,group=None):
    i,j=np.where((e[:,None]==1)&((t[:,None]<t)|((t[:,None]==t)&(e==0))))
    if group is not None:
        inside=group[i]==group[j]
        i,j=i[inside],j[inside]
    return np.mean((lp[i]>lp[j])+0.5*(lp[i]==lp[j]))

haz=tab('final_audit/complete_frozen_baseline_hazards')
grid=tab('final_audit/external_probability_time_grid').time_days.to_numpy()
horizons=[365,1095,1825]
hi=np.searchsorted(grid,horizons)
check(grid[hi],horizons)
def get_H(name):
    d=haz[haz.model==name]
    return np.r_[0.,d.cumulative_baseline_hazard][np.searchsorted(d.time_days,grid,side='right')],d.calibration_slope.iloc[0]
hc,gc=get_H('Clinical_only')
hj,gj=get_H('Combined')
frozen=rds('frozen_incremental_joint_model')
betas=tab('final_audit/clinical_only_coefficients')
b=real(frozen,9410,5)
mu=real(frozen,15698,5)
X=real(frozen,25166,1760).reshape(352,5,order='F')
t,e=real(frozen,40912,704).reshape(2,352)
eta=real(frozen,9857,352)
check(b,betas.coefficient)
check(mu,[X[:,0].mean(),0,0,0,0])
check(eta,(X-mu)@b)
check(e.sum(),127)
coef=refit(t,e,X)
check(b,coef,1e-7)
offset=mu@b
d=haz[haz.model=='Clinical_only']
check(baseline(t,e,eta*gc,d.time_days),d.cumulative_baseline_hazard)
check(baseline(t,e,X@coef,grid),hc*np.exp(-gc*offset),1e-7)
save(betas.assign(cox_means=mu,refit_coefficient=coef,reference_shift=mu*b),'clinical_refit')
print('Reference shift, hazard ratio, joint multiplier, max coefficient difference:',offset,np.exp(offset*gc),gj,max(abs(coef-b)))

# Repeat-specific validation, one contribution per patient per repeat.
oof=tab('results/model/nested_cv/paired_oof_predictions')
archive=tab('tables/model/nested_incremental_value_by_repeat').set_index('repetition')
foldrows=[]
reference_C=tab('output_audit/repeat_level_fold_stratified_cindex')
reference_C=reference_C.query("variant=='inner_crossfit'").set_index(['repetition','model'])
check(oof.groupby('patient_id').size().values,10)
for r,q in oof.groupby('repetition'):
    t1,e1=te(q)
    check([q.patient_id.nunique(),e1.sum()],[352,127])
    check(np.sort(t1),np.sort(t))
    folds=q.outer_fold.to_numpy()
    for key,name in [('clinical','Clinical_only'),('combined','Combined')]:
        old=slope(t1,e1,q[key+'_lp'].to_numpy())
        check(old,archive.loc[r,'calibration_slope_'+name],1e-7)
        raw=q[key+'_lp_raw_unscaled'].to_numpy()
        C=harrell(t1,e1,q[key+'_lp'].to_numpy(),folds)
        check(C,reference_C.loc[(r,name),'fold_stratified_C'])
        row=dict(repeat=r,model=key,fold_stratified_C=C,archived_standardized_coefficient=old,
                 standardized_fold_stratified=slope(t1,e1,q[key+"_lp"].to_numpy(),folds),
                 raw_LP_fold_stratified=slope(t1,e1,raw,folds))
        # Descriptive checks of the predictions after training-only recalibration.
        for yr in [1,3,5]:
            S=q[f'{key}_surv_{yr}y'].to_numpy()
            if not ((S>0)&(S<1)).all(): raise ValueError('boundary probability')
            row[f'log_cumulative_hazard_{yr}y_fold_stratified']=slope(t1,e1,np.log(-np.log(S)),folds)
        foldrows.append(row)
res=save(foldrows,'internal_slopes_by_repeat')
summary=res.drop(columns='repeat').groupby('model').agg(['mean','min','max']).T
print(summary)
save(summary.rename_axis(index=['measure','statistic']).reset_index(),'internal_summary')

# Recover the archived OOF matrices and verify row ordering at all three horizons.
dense=rds('dense_oof_survival_predictions')
grid0=real(dense,108,102)
check(grid0,grid)
grid=grid0
mats=[]
for m in re.finditer(rb'\x00\x00\x02\x0e(.{4})',dense,re.S):
    n=struct.unpack('>I',m.group(1))[0]
    if n in (70*102,71*102):
        mats.append(real(dense,m.start()+4,n).reshape(102,-1).T)
check(len(mats),150)
metrics=[]
def add(analysis,model,t,e,P):
    c,ibs=errors(t,e,grid)(P)
    vals=dict(analysis=analysis,n=len(t),events=int(e.sum()),model=model,IBS_30_1825=ibs)
    for j in hi:
        days=str(int(grid[j]))
        vals['S_'+days]=np.mean(P[:,j])
        vals['Brier_'+days]=c[j]
        vals['at_risk_'+days]=np.sum(t>=grid[j])
    metrics.append(vals)
    return c,ibs
def km_pred(t,e):
    return np.broadcast_to(km(t,e,grid),(len(t),len(grid)))
ref_oof=tab('output_audit/IPCW_Brier_102_time_points')
for r,q in oof.groupby('repetition'):
    t1,e1=te(q)
    for k,key,name in [(0,'clinical','Clinical_only'),(2,'combined','Combined')]:
        P=np.vstack(mats[(r-1)*15+k:r*15:3])
        check(P[:,hi],q[[f'{key}_surv_{yr}y' for yr in [1,3,5]]])
        c,ibs=add(f'TCGA_OOF_{r}',key,t1,e1,P)
        check(c,ref_oof.loc[(ref_oof.repetition==r)&(ref_oof.model==name),'IPCW_Brier'])
        check(ibs,archive.loc[r,'IBS_'+name])
add('TCGA_development','KM_same_sample',t,e,km_pred(t,e))
external=tab('final_audit/external_patient_predictions_1y_3y_5y')
ref=tab('tables/external_validation/external_incremental_validation').set_index('analysis')
refcurves=tab('final_audit/external_Brier_curves_102_points')
second=tab('results/model/redesign/secondary_internal_predictions')
refsec=tab('tables/model/secondary_internal_validation')
slopes=[]
for k,key,g,H in [(0,'clinical',gc,hc),(1,'combined',gj,hj)]:
    t1,e1=te(second)
    lp=second[key+'_lp'].to_numpy()
    S=surv(lp*g,H)
    c,ibs=add('TCGA_secondary',key,t1,e1,S)
    check(ibs,refsec.IBS.iloc[k])
    check(c[hi],refsec.iloc[k][['Brier_1y','Brier_3y','Brier_5y']].to_numpy(float))
    b0=slope(t1,e1,lp)
    check(b0,refsec.calibration_slope.iloc[k],1e-7)
    slopes.append(dict(analysis='TCGA_secondary',model=key,raw_LP_slope=b0,
                       frozen_multiplier=g,applied_LP_slope=slope(t1,e1,lp*g)))
add('TCGA_secondary','KM_same_sample',t1,e1,km_pred(t1,e1))
sets={}
for analysis,row in ref.iterrows():
    q=external[external.cohort==row.cohort]
    if analysis=='GSE31210_excluding_22_flagged':
        q=q[~q.prognosis_exclusion_flag]
    t1,e1=te(q)
    check([len(q),e1.sum()],[row.n,row.events])
    raw=q.clinical_lp.to_numpy()
    joint=q.combined_lp.to_numpy()
    clin=(raw-offset)*gc
    comb=joint*gj
    original=surv(raw*gc,hc)
    fixed=surv(clin,hc)
    together=surv(comb,hj)
    check(fixed,surv(raw,baseline(t,e,X@coef,grid)),1e-7)
    for key,lp,g,oldS in [('clinical',raw,gc,original),('combined',joint,gj,together)]:
        check(oldS[:,hi],q[[f'{key}_survival_{day}d' for day in horizons]])
        name=key if key=='combined' else 'clinical_archived'
        c,ibs=add(analysis,name,t1,e1,oldS)
        check(c,refcurves.loc[(refcurves.analysis==analysis)&(refcurves.model==key),'IPCW_Brier'])
        check(ibs,row[key+'_IBS'])
        check(harrell(t1,e1,lp),row[key+'_cindex'])
        raw_slope=slope(t1,e1,lp)
        check(raw_slope,row[key+'_calibration_slope'],1e-7)
        slopes.append(dict(analysis=analysis,model=key,raw_LP_slope=raw_slope,
                       frozen_multiplier=g,applied_LP_slope=slope(t1,e1,clin if key=='clinical' else comb)))
    check(harrell(t1,e1,clin),row.clinical_cindex)
    add(analysis,'clinical_corrected',t1,e1,fixed)
    add(analysis,'KM_same_sample',t1,e1,km_pred(t1,e1))
    # Separate post hoc diagnostic. Keep coefficients fixed and fit only the
    # baseline hazard in each external cohort. Never use these as validation.
    for key,lp in [('clinical',clin),('combined',comb)]:
        post=surv(lp,baseline(t1,e1,lp,grid))
        add(analysis,key+'_local_baseline_diagnostic',t1,e1,post)
    sets[analysis]=(t1,e1,original,fixed,together)
print(save(slopes,'secondary_external_slopes').to_string(index=False))
metrics=pd.DataFrame(metrics)
metrics.loc[metrics.analysis.str.startswith('TCGA_OOF_'),'analysis']='TCGA_development'
metrics=metrics.groupby(['analysis','model'],as_index=False,sort=False).mean(numeric_only=True)
for col in ['n','events','at_risk_365','at_risk_1095','at_risk_1825']:
    metrics[col]=metrics[col].astype(int)
print(save(metrics,'prediction_errors').to_string(index=False))

# Recreate the original indices for the three consecutive batches generated
# by set.seed(94001) and sample(..., replace=TRUE) in S25 script 21.
# Verify the draws against every archived external Brier and IBS replicate.
def index_batches(sizes,count=1000):
    seed=94001
    vals=[]
    for _ in range(51+624):
        seed=(69069*seed+1) % 2**32
        vals.append(seed)
    gen=np.random.RandomState(1)
    gen.set_state(('MT19937',np.array(vals[51:],dtype=np.uint32),624,0,0.))
    digits=gen.randint(0,2**32,size=4*count*sum(sizes),dtype=np.uint32)>>16
    start=0
    for n in sizes:
        raw=digits[start:start+4*count*n]&((1<<(n-1).bit_length())-1)
        chosen=np.flatnonzero(raw<n)[:count*n]
        start+=chosen[-1]+1
        yield raw[chosen].reshape(count,n)
bs=tab('tables/external_validation/external_incremental_bootstrap_replicates')
intervals=[]
def stats(fn,P):
    c,ibs=fn(P)
    return np.r_[c[hi],ibs]
for (analysis,(t1,e1,original,fixed,together)),idx in zip(sets.items(),index_batches([len(x[0]) for x in sets.values()])):
    old=bs[(bs.analysis==analysis)&bs.metric.isin(['Brier','IBS'])]
    prior=old[['clinical','combined']].to_numpy().reshape(1000,4,2)
    replicates=[]
    for k,ix in enumerate(idx):
        fn=errors(t1[ix],e1[ix],grid)
        a,b,c=[stats(fn,s[ix]) for s in (original,fixed,together)]
        check(a,prior[k,:,0],1e-8)
        check(c,prior[k,:,1],1e-8)
        replicates.append(c-b)
    fn=errors(t1,e1,grid)
    est=stats(fn,together)-stats(fn,fixed)
    for j,key in enumerate(['Brier_365','Brier_1095','Brier_1825','IBS_30_1825']):
        lo,hi95=np.quantile(np.array(replicates)[:,j],[.025,.975])
        intervals.append(dict(analysis=analysis,metric=key,observed_combined_minus_corrected_clinical=est[j],
                              bootstrap_mean=np.mean(np.array(replicates)[:,j]),lower95=lo,upper95=hi95))
print(save(intervals,'paired_external_differences').to_string(index=False))
