from pathlib import Path
import numpy as np,pandas as pd,matplotlib.pyplot as plt
from scipy.stats import t
root=Path('results/matched_factorial_v2')
x=pd.read_csv(root/'production/evaluations.csv')
y=pd.read_csv(root/'production/paired_contrasts.csv')
methods=['DESeq2','edgeR_LRT','edgeR_QL','limma_voom']
key=['replicate','rho','imbalance']
full=key+['method','adjusted']
grid=pd.MultiIndex.from_product([range(1,31),[0,.5],[0,1],methods,[0,1]],names=full)
assert len(x)==960 and x.set_index(full).index.sort_values().equals(grid.sort_values())
assert (x['rank']==2+x.adjusted).all() and (x.discoveries==x.TP+x.FP).all()
assert (x[['TP','FP','retained']]%1==0).all().all() and (x[['TP','FP']]>=0).all().all()
np.testing.assert_allclose(x.FDP,x.FP/x.discoveries.clip(lower=1),atol=1e-13,rtol=0)
np.testing.assert_allclose(x.power,x.TP/300,atol=1e-13,rtol=0)
for f in (root/'four_cell_audit').glob('*.csv'):
 a=pd.read_csv(f);b=pd.read_csv(Path('production_checked')/f.name)
 b=b[b.replicate<=2]
 print(f.name,len(a))
 if 'normalization' in f.name:
  print(a.groupby('normalization').warnings.sum())
  assert a.factors_valid.all() and len(a)==24
  print('factor max diff',abs(a.factor_max-b.factor_max).max())
 else:pd.testing.assert_frame_equal(a,b,check_dtype=False,atol=1e-10,rtol=1e-10)
c=pd.read_csv('production_checked/four_cell_diagnostics.csv')
z=x.merge(c,on=key,validate='many_to_one')
assert len(z)==960 and (z.retained_x==z.retained_y).all() and (z.TP<=z.truth_retained).all() and (z.FP<=z.retained_x-z.truth_retained).all()
x['FDP']=x.FP/x.discoveries.clip(lower=1);x['power']=x.TP/300
rows=[]
for (m,j),g in x.groupby(['method','adjusted']):
 for p in ['FDP','power']:
  mat=g.pivot(index='replicate',columns=['rho','imbalance'],values=p)
  a,b,c,d=[mat[k] for k in [(0,0),(.5,0),(0,1),(.5,1)]]
  for k,v in dict(imbalance=(c-a+d-b)/2,dependence=(b-a+d-c)/2,interaction=(d-b)-(c-a)).items():
   e=v.mean();se=v.sem();h=t.ppf(.975,29)*se
   rows.append([m,j,p,k,30,e,se,e-h,e+h])
r=pd.DataFrame(rows,columns=y.columns)
keys=list(y.columns[:4])
assert len(y)==48 and r.set_index(keys).sort_index().index.equals(y.set_index(keys).sort_index().index)
err=(r.set_index(keys)-y.set_index(keys)).abs().max()
print(err);assert err.max()<1e-12
r.to_csv('recomputed.csv',index=False)
x.groupby(['method','adjusted','rho','imbalance'])[['FDP','power']].mean().to_csv('cell_means.csv')
print('PASS 960 rows, 120 dataset retention counts, 48 contrasts')
fig,axes=plt.subplots(2,3,figsize=(10,6.2),sharey=True)
for i,k in enumerate(['imbalance','dependence','interaction']):
 for j,p in enumerate(['FDP','power']):
  ax=axes[j,i];ax.axvline(0,color='#8898a6',ls='--',lw=1)
  for adj,col,marker in [(0,'#ac471d','o'),(1,'#006879','s')]:
   w=r.query('contrast==@k and metric==@p and adjusted==@adj').set_index('method').loc[methods]
   ax.errorbar(100*w.estimate,np.arange(4)[::-1]+(.12 if not adj else -.12),xerr=100*(w.upper-w.estimate),color=col,fmt=marker,capsize=3,lw=1.6,label=['Unadjusted','Batch adjusted'][adj])
  ax.set_yticks(range(4),['limma-voom','edgeR QL','edgeR LRT','DESeq2']);ax.set_ylim(-.5,3.5);ax.spines[['right','top','left']].set_visible(False);ax.tick_params(axis='y',length=0)
  ax.set_title(['Allocation imbalance','Gene dependence','Interaction'][i] if not j else '',fontweight='bold',fontsize=12)
  if not i:ax.set_ylabel(['Mean FDP','Power'][j],fontweight='bold',fontsize=12)
fig.legend(*axes[0,0].get_legend_handles_labels(),loc='upper center',ncol=2,frameon=False)
fig.supxlabel('Change in percentage points   •   Pointwise 95% Monte Carlo intervals',fontsize=11)
fig.tight_layout(rect=[0,.03,1,.93])
for ext in ['pdf','png']:fig.savefig('Figures/Figure_5.'+ext,dpi=400)
