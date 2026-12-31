from pathlib import Path
import re,json,zipfile,io
import numpy as np,pandas as pd
root=next(Path('input').glob('M20*'))
oof=pd.read_table(root/'results/model/nested_cv/paired_oof_predictions.tsv')
s=Path('LUAD_Repair_Colab.R').read_text().split('settings <- function()')[1]
rows=[''.join(json.loads(q) for q in re.findall(r'"(?:[^"\\]|\\.)*"',x)) for x in re.findall(r'paste0\((.*?)\n\s*\)',s,re.S)]
spec=pd.read_table(io.StringIO('r\tk\tu_warn\ta_warn\tn_u\tn_a\tgenes\ts4\tactive\ts25\tspec\talpha\trule\tn25\tn_test\tn_event\told_C\tclinical_C\tpairs\ttop_check\tvalidation_indices\tclinical_ranks\tcombined_ranks\n'+'\n'.join(rows)))
z=zipfile.ZipFile('upload/LUAD_Repair_Colab_Results.zip')
cap=z.read(next(n for n in z.namelist() if n.startswith('LUAD_Repair_cap'))).decode()
p=pd.read_table(io.StringIO(cap.split('[Revised_predictions_r09_o01]\n')[1].split('\n[')[0].strip()))
assert len(p)==71
# Validate coefficient identity for r09_o01 against archived per-gene values
co=pd.read_table(io.StringIO(cap.split('[Coefficients_r09_o01_m1]\n')[1].split('\n[')[0].strip()))
old_co=pd.read_table(root/'results/model/redesign/outer_fold_all_gene_coefficients.tsv')
old_co=old_co[(old_co.repetition==9)&(old_co.outer_fold==1)&(old_co.model=='Combined')].set_index('gene_name')
assert (co.original!=0).sum()==17 and (co.corrected!=0).sum()==15
print('coefficient max abs difference',np.max(np.abs(old_co.loc[co.gene,'coefficient'].values-co.original)))
np.testing.assert_allclose(old_co.loc[co.gene,'coefficient'].values,co.original,atol=1e-5,rtol=0)
seed=20261016
vals=[]
for _ in range(51+624):
 seed=(69069*seed+1)%2**32
 vals.append(seed)
gen=np.random.RandomState(1)
gen.set_state(('MT19937',np.array(vals[51:],dtype=np.uint32),624,0,0.))
raw=(gen.randint(0,2**32,size=4*1000*352,dtype=np.uint32)>>16)&511
ind=raw[raw<352][:1000*352].reshape(1000,352)
W=np.vstack([np.ones(352,dtype='int64'),np.array([np.bincount(x,minlength=352) for x in ind])])
res=np.zeros((1001,3))
ids={}
for r in range(1,11):
 tot=np.zeros((1001,4))
 for k in range(1,6):
  a=spec[(spec.r==r)&(spec.k==k)].iloc[0]; q=oof[(oof.repetition==r)&(oof.outer_fold==k)]
  ix=np.array(a.validation_indices.split('|'),int)-1
  assert len(ix)==len(q)
  for i,j in zip(ix,q.patient_id):
   if i in ids: assert ids[i]==j
   ids[i]=j
  t=q.OS_time.values;e=q.OS_event.values
  i,j=np.where((e[:,None]==1)&((t[:,None]<t)|((t[:,None]==t)&(e[None,:]==0))))
  assert len(i)==a.pairs
  def credit(v):return (v[i]>v[j]).astype(float)+.5*(v[i]==v[j])
  c=credit(q.clinical_lp.values);o=credit(q.combined_lp.values)
  assert abs(c.mean()-a.clinical_C)<1e-10 and abs(o.mean()-a.old_C)<1e-10
  assert np.array_equal(c,credit(np.array(a.clinical_ranks.split('|'),float))) and np.array_equal(o,credit(np.array(a.combined_ranks.split('|'),float)))
  n=credit(p.lp.values) if (r,k)==(9,1) else o
  if (r,k)==(9,1):print('fold C old new',o.mean(),n.mean())
  mat=np.column_stack([np.ones(len(i)),c,o,n])
  tot+=(W[:,ix[i]]*W[:,ix[j]])@mat
 res+=tot[:,1:]/tot[:,0,None]/10
b=pd.read_table(root/'tables/model/redesign/primary_estimand_aligned/patient_cluster_bootstrap_replicates.tsv')
print('maximum bootstrap original difference',np.max(abs(res[1:,:2]-b[['crossfit_clinical','crossfit_combined']].values)))
np.testing.assert_allclose(res[1:,:2],b[['crossfit_clinical','crossfit_combined']].values,atol=1e-10,rtol=0)
for k in [1,2]:
 delta=res[:,k]-res[:,0]
 print('original' if k==1 else 'single fold provisional',res[0,0],res[0,k],delta[0],np.quantile(delta[1:],[.025,.975]))
