from pathlib import Path
import re,json,io,zipfile,lzma,struct
import numpy as np,pandas as pd
from scipy.optimize import brentq
from scipy.integrate import trapezoid
root=next(Path('input').glob('M20*'))
out=Path('revised/Final_repair_audit');out.mkdir(exist_ok=True)
# Reuse previously validated local metrics.
src=Path('work/check_s25.py').read_text()
exec(src[src.index('def real('):src.index('haz=tab(')])
def check(a,b,tol=1e-9):np.testing.assert_allclose(a,b,rtol=0,atol=tol)
oof=pd.read_table(root/'results/model/nested_cv/paired_oof_predictions.tsv')
original=oof.copy()
s=Path('LUAD_Repair_Colab.R').read_text().split('settings <- function()')[1]
rows=[''.join(json.loads(q) for q in re.findall(r'"(?:[^"\\]|\\.)*"',x)) for x in re.findall(r'paste0\((.*?)\n\s*\)',s,re.S)]
spec=pd.read_table(io.StringIO('r\tk\tu_warn\ta_warn\tn_u\tn_a\tgenes\ts4\tactive\ts25\tspec\talpha\trule\tn25\tn_test\tn_event\told_C\tclinical_C\tpairs\ttop_check\tvalidation_indices\tclinical_ranks\tcombined_ranks\n'+'\n'.join(rows)))
z=zipfile.ZipFile('upload/LUAD_Repair_Colab_Results.zip')
cap=z.read(next(n for n in z.namelist() if n.startswith('LUAD_Repair_cap'))).decode()
pmm=Path('upload/LUAD_PMM_Check_20261230_201120.txt').read_text()
def part(s,key):
 block=s.split('['+key+']\n')[1].split('\n[')[0]
 # Last section may have log messages; keep the contiguous TSV lines.
 ls=block.splitlines()
 return pd.read_table(io.StringIO('\n'.join([ls[0]]+[x for x in ls[1:] if '\t' in x])))
pm=part(pmm,'PMM_summary');assert len(pm)==3 and pm.imputations.sum()==60 and pm.cap_violations.sum()==0
pm.to_csv(out/'PMM_replay_summary.tsv',sep='\t',index=False)
grid=np.unique(np.r_[np.linspace(30,1825,100),365,1095,1825]);hi=np.searchsorted(grid,[365,1095,1825])
dense=lzma.decompress((root/'results/model/redesign/dense_oof_survival_predictions.rds').read_bytes())
check(real(dense,108,102),grid)
mats=[]
for m in re.finditer(rb'\x00\x00\x02\x0e(.{4})',dense,re.S):
 n=struct.unpack('>I',m.group(1))[0]
 if n in (70*102,71*102):mats.append(real(dense,m.start()+4,n).reshape(102,-1).T)
assert len(mats)==150
P={key:np.vstack(mats[j::3]) for j,key in enumerate(['clinical','gene','combined'])}
before={k:v.copy() for k,v in P.items()}
for k,v in P.items():check(v[:,hi],oof[[f'{k}_surv_{yr}y' for yr in [1,3,5]]])
def update(r,k,t,pr,sv,rawcol,lpcol,mat):
 ix=oof.index[(oof.repetition==r)&(oof.outer_fold==k)]
 assert len(ix)==len(pr) and np.array_equal(pr.position,np.arange(1,len(ix)+1))
 check(sv.day,grid);S=sv.iloc[:,1:].to_numpy().T;assert S.shape==(len(ix),102)
 assert np.all((S>=0)&(S<=1)) and np.all(np.diff(S,axis=1)<=1e-10)
 oof.loc[ix,f'{t}_lp']=pr[lpcol].values;oof.loc[ix,f'{t}_lp_raw_unscaled']=pr[rawcol].values
 P[t][ix]=S
 for j,yr in enumerate([1,3,5]):oof.loc[ix,f'{t}_surv_{yr}y']=S[:,hi[j]]
pr=part(cap,'Revised_predictions_r09_o01')
update(9,1,'combined',pr,part(cap,'Revised_survival_grid_r09_o01'),'unscaled_lp','lp',P)
check(P['combined'][oof.index[(oof.repetition==9)&(oof.outer_fold==1)]][:,hi],pr[['S_365','S_1095','S_1825']])
onlycap=oof.copy()
for r,k in [(2,1),(4,3),(6,1)]:
 key=f'r{r:02d}_o{k:02d}';pr=part(pmm,'Predictions_'+key)
 update(r,k,'clinical',pr,part(pmm,'Survival_clinical_'+key),'clinical_raw','clinical_lp',P)
 update(r,k,'combined',pr,part(pmm,'Survival_corrected_'+key),'corrected_raw','corrected_lp',P)
 # No cap breach in the PMM replay; original and corrected match.
 check(pr.original_lp,pr.corrected_lp)
 check(pr.original_raw,pr.corrected_raw)
 check(part(pmm,'Survival_original_'+key),part(pmm,'Survival_corrected_'+key))
# Validate patient order against embedded archive indices.
ids={}
seed=20261016;vals=[]
for _ in range(51+624):
 seed=(69069*seed+1)%2**32;vals.append(seed)
gen=np.random.RandomState(1)
gen.set_state(('MT19937',np.array(vals[51:],dtype=np.uint32),624,0,0.))
raw=(gen.randint(0,2**32,size=4*1000*352,dtype=np.uint32)>>16)&511
ind=raw[raw<352][:1000*352].reshape(1000,352)
W=np.vstack([np.ones(352,dtype='int64'),np.array([np.bincount(x,minlength=352) for x in ind])])
res=np.zeros((1001,5));repeats=[]
for r in range(1,11):
 tot=np.zeros((1001,6))
 for k in range(1,6):
  a=spec[(spec.r==r)&(spec.k==k)].iloc[0];q=original[(original.repetition==r)&(original.outer_fold==k)];ix=q.index
  di=np.array(a.validation_indices.split('|'),int)-1
  for i,j in zip(di,q.patient_id):
   if i in ids:assert ids[i]==j
   ids[i]=j
  t=q.OS_time.values;e=q.OS_event.values
  i,j=np.where((e[:,None]==1)&((t[:,None]<t)|((t[:,None]==t)&(e[None,:]==0))))
  assert len(i)==a.pairs
  def credit(v):return (v[i]>v[j]).astype(float)+.5*(v[i]==v[j])
  c=credit(q.clinical_lp.values);o=credit(q.combined_lp.values)
  check([c.mean(),o.mean()],[a.clinical_C,a.old_C])
  c1=credit(oof.loc[ix,'clinical_lp'].values);n1=credit(oof.loc[ix,'combined_lp'].values);n0=credit(onlycap.loc[ix,'combined_lp'].values)
  tot+=(W[:,di[i]]*W[:,di[j]])@np.column_stack([np.ones(len(i)),c,o,n0,c1,n1])
 res+=tot[:,1:]/tot[:,0,None]/10
 repeats.append(tot[0,1:]/tot[0,0])
b=pd.read_table(root/'tables/model/redesign/primary_estimand_aligned/patient_cluster_bootstrap_replicates.tsv')
check(res[1:,:2],b[['crossfit_clinical','crossfit_combined']].values)
outrows=[]
for ver,c,n in [('archived',0,1),('single_cap_fold_only',0,2),('targeted_harmonized_repair',3,4)]:
 delta=res[:,n]-res[:,c]
 outrows.append(dict(version=ver,clinical_C=res[0,c],combined_C=res[0,n],delta_C=delta[0],lower95=np.quantile(delta[1:],.025),upper95=np.quantile(delta[1:],.975)))
summ=pd.DataFrame(outrows);summ.to_csv(out/'C_index_summary.tsv',sep='\t',index=False);print(summ.to_string(index=False))
pd.DataFrame(res[1:],columns=['archived_clinical','archived_combined','single_cap_fold_only_combined','repaired_clinical','repaired_combined']).to_csv(out/'conditional_bootstrap.tsv',sep='\t',index=False)
# Per-repeat point metrics, raw-LP calibration and mean Brier.
metrics=[]
for r,q in oof.groupby('repetition'):
 for key in ['clinical','combined','gene']:
  ix=q.index;t,e=te(q);f=q.outer_fold.values
  for ver,frame,Ps in [('archived',original,before),('targeted_harmonized_repair',oof,P)]:
   scores=frame.loc[ix,f'{key}_lp'].values
   rr=frame.loc[ix,f'{key}_lp_raw_unscaled'].values
   c,ibs=errors(t,e,grid)(Ps[key][ix])
   C=harrell(t,e,scores,f)
   row=dict(repeat=r,version=ver,model=key,C=C,IBS=ibs,raw_slope=slope(t,e,rr,f))
   for j,yr in enumerate([1,3,5]):row['Brier_'+str(yr)+'y']=c[hi[j]]
   metrics.append(row)
d=pd.DataFrame(metrics);d.to_csv(out/'repeat_metrics.tsv',sep='\t',index=False)
print(d.groupby(['version','model'])[['C','IBS','raw_slope','Brier_1y','Brier_3y','Brier_5y']].agg(['mean','std','min','max']).round(6).to_string())
# Predictions retained for complete future audit, original archives stay intact.
oof.to_csv(out/'repaired_oof_predictions.tsv',sep='\t',index=False)
np.savez_compressed(out/'repaired_dense_probabilities.npz',grid=grid,clinical=P['clinical'],combined=P['combined'],gene=P['gene'])
