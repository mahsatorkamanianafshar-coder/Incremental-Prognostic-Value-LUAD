from pathlib import Path
import numpy as np,pandas as pd,io,zipfile,lzma,struct,re
from scipy.integrate import trapezoid
from scipy.optimize import brentq
root=next(Path('input').glob('M20*'));out=Path('revised/Final_repair_audit')
o=pd.read_table(root/'results/model/nested_cv/paired_oof_predictions.tsv');q=pd.read_table(out/'repaired_oof_predictions.tsv')
src=Path('work/check_s25.py').read_text();exec(src[src.index('def real('):src.index('haz=tab(')])
def check(a,b,tol=1e-8):np.testing.assert_allclose(a,b,atol=tol,rtol=0)
P=np.load(out/'repaired_dense_probabilities.npz');grid=P['grid'];hi=np.searchsorted(grid,[365,1095,1825])
dense=lzma.decompress((root/'results/model/redesign/dense_oof_survival_predictions.rds').read_bytes())
mats=[]
for m in re.finditer(rb'\x00\x00\x02\x0e(.{4})',dense,re.S):
 n=struct.unpack('>I',m.group(1))[0]
 if n in (70*102,71*102):mats.append(real(dense,m.start()+4,n).reshape(102,-1).T)
before={key:np.vstack(mats[j::3]) for j,key in enumerate(['clinical','gene','combined'])}
# Patient order follows the original dplyr group order for string IDs.
ids=sorted(o.patient_id.unique());idmap={k:i for i,k in enumerate(ids)}
ii=np.array([idmap[a] for a in o.patient_id])
t,e=te(o.drop_duplicates('patient_id').set_index('patient_id').loc[ids])
def aggregate(a):
 b=np.zeros((352,a.shape[1]));np.add.at(b,ii,a/10);return b
old=np.stack([aggregate(before[k]) for k in ['clinical','combined']])
new=np.stack([aggregate(P[k]) for k in ['clinical','combined']])
seed=93001;vals=[]
for _ in range(51+624):
 seed=(69069*seed+1)%2**32;vals.append(seed)
gen=np.random.RandomState(1);gen.set_state(('MT19937',np.array(vals[51:],dtype=np.uint32),624,0,0.))
raw=(gen.randint(0,2**32,size=4*1000*352,dtype=np.uint32)>>16)&511
ind=raw[raw<352][:1000*352].reshape(1000,352)
b0=pd.read_table(root/'tables/model/paired_delta_brier_bootstrap.tsv')
b1=pd.read_table(root/'tables/model/paired_delta_ibs_bootstrap.tsv')
result=[]
for j,ix in enumerate(ind):
 fn=errors(t[ix],e[ix],grid)
 oldstat=[];newstat=[]
 for model in [0,1]:
  curve,ibs=fn(old[model,ix]);oldstat.append(np.r_[curve[hi],ibs])
  curve,ibs=fn(new[model,ix]);newstat.append(np.r_[curve[hi],ibs])
 prior=np.vstack([b0.loc[b0.replicate==j+1,['clinical','combined']].values.T,b1.loc[b1.replicate==j+1,['clinical','combined']].values.T]) if False else np.column_stack([b0.loc[b0.replicate==j+1,['clinical','combined']].values.T,b1.loc[b1.replicate==j+1,['clinical','combined']].values.T])
 check(oldstat,prior)
 result.append(newstat)
r=np.array(result);diff=r[:,1]-r[:,0]
pd.DataFrame(dict(metric=['Brier_365','Brier_1095','Brier_1825','IBS'],mean_delta=diff.mean(0),lower95=np.quantile(diff,.025,axis=0),upper95=np.quantile(diff,.975,axis=0))).to_csv(out/'patient_averaged_prediction_error.tsv',sep='\t',index=False)
print(pd.read_table(out/'patient_averaged_prediction_error.tsv').to_string(index=False))
# Coefficient table: first imputation only, not pooled selection.
c=pd.read_table(root/'results/model/redesign/outer_fold_all_gene_coefficients.tsv')
c=c[c.model=='Combined'].copy()
original=c.copy()
z=zipfile.ZipFile('upload/LUAD_Repair_Colab_Results.zip');cap=z.read(next(n for n in z.namelist() if n.startswith('LUAD_Repair_cap'))).decode()
pmm=Path('upload/LUAD_PMM_Check_20261230_201120.txt').read_text()
def part(s,key):
 lines=s.split('['+key+']\n')[1].split('\n[')[0].splitlines()
 return pd.read_table(io.StringIO('\n'.join([lines[0]]+[x for x in lines[1:] if '\t' in x])))
for r,k,report in [(9,1,cap),(2,1,pmm),(4,3,pmm),(6,1,pmm)]:
 co=part(report,f'Coefficients_r{r:02d}_o{k:02d}_m1')
 for row in co.itertuples():
  ix=(c.repetition==r)&(c.outer_fold==k)&(c.gene_name==row.gene)
  assert ix.sum()==1
  c.loc[ix,'coefficient']=row.corrected
panel=['CCNB1','KIF14','GTSE1','FAM83A','CCNA2','CENPF','KIF20A','PRKCE','CDKN3','TFAP2A']
rows=[]
for g in panel:
 b=c.loc[(c.gene_name==g)&(c.coefficient!=0),'coefficient']
 a=original.loc[(original.gene_name==g)&(original.coefficient!=0),'coefficient']
 rows.append(dict(gene=g,old_n=len(a),selected_n=len(b),positive=(b>0).sum(),negative=(b<0).sum(),median=b.median()))
pd.DataFrame(rows).to_csv(out/'selection_frequency.tsv',sep='\t',index=False)
print(pd.DataFrame(rows).to_string(index=False))
