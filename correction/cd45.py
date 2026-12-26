"""Check all rows, barcodes and TCC totals. Use only the deposited 9000-cell example."""
import csv,itertools as it
import numpy as np,pandas as pd
from pathlib import Path
from scipy.io import mmread
from scipy.stats import chi2
from sklearn.linear_model import LogisticRegression
import statsmodels.api as sm
from collections import Counter
p=Path('../10x_example-logR')
def read(f):
 with (p/f).open() as g: return list(csv.reader(g,delimiter='\t'))
labels=np.loadtxt(p/'cell.labels',str)
cells=np.loadtxt(p/'matrix.cells',str)
print(pd.crosstab([s.split('-')[-1] for s in cells],labels))
X=mmread(p/'matrix.tcc.mtx.gz').tocsr()
print(X.shape,X.nnz,len(np.unique(cells)))
assert X.shape[0]==len(cells)==len(labels)==len(np.unique(cells))
assert (X.data>=0).all() and (X.data%1==0).all()
totals=X.sum(axis=0).A1
tx=dict(read('TX_to_ENSG.csv'));gs=dict(read('ENSG_to_name.csv'))
tag=[a for a in gs if gs[a]=='PTPRC']
print('IDs',tag)
rows=[];seen=set();ambiguous=Counter()
for k,v in read('matrix.ec'):
 j=int(k); seen.add(j)
 g=set(tx[i] for i in v.split(','))
 nam=set(gs[a] for a in g)
 if totals[j]>27: ambiguous[len(g),len(nam)]+=1
 if 'PTPRC' in nam: rows.append((j,','.join(sorted(g)),','.join(sorted(nam)),totals[j]))
assert seen==set(range(X.shape[1]))
print('n_pass',sum(ambiguous.values()),'n_symbol_vs_ID',sum(n for (a,b),n in ambiguous.items() if b==1 and a>1))
t=pd.DataFrame(rows,columns=['id','ids','names','counts'])

print(t.query('counts>27'))
idx=[62333,214260,214261,69896,223213,76094,214262]
assert set(t.query('counts>27 and names=="PTPRC"').id)==set(idx)
Z=X[:,idx].toarray()
out=[]
for a,b in [('Naive','Mem'),('Naive','Cyto'),('Cyto','Mem')]:
 mask=(labels==a)|(labels==b);y=(labels[mask]==a).astype(int)
 for k,w in [('TCC',Z[mask]),('sum',Z[mask].sum(axis=1)[:,None])]:
  assert np.linalg.matrix_rank(sm.add_constant(w))==w.shape[1]+1
  for C in [1.,1000.,None]:
   if C:
    m=LogisticRegression(C=C,solver='liblinear',tol=1e-4,max_iter=500,random_state=1).fit(w,y)
    eta=np.einsum("ij,j->i",w,m.coef_[0])+m.intercept_[0]
   else:
    design=sm.add_constant(w)
    fit=sm.Logit(y,design).fit(disp=0)
    eta=np.einsum('ij,j->i',design,fit.params)
   ll=(y*eta-np.logaddexp(eta,0)).sum()
   LR=2*(ll+len(y)*np.log(2)); pv=chi2.sf(LR,w.shape[1])
   out.append([a,b,k,w.shape[1],str(C),LR,pv])
r=pd.DataFrame(out,columns=['group1','group2','predictors','df','C','statistic','p'])
r.to_csv('cd45.csv',index=False);print(r.to_string(index=False))

ref_p=np.array([9.16495524228e-06,.721686604101,.000279477161797])
assert np.allclose(r[(r.predictors=='TCC') & (r.C=='1.0')].p,ref_p,rtol=1e-5,atol=1e-10)
assert np.allclose(r[(r.predictors=='TCC') & (r.C=='1000.0')].p,[9.01702446217608e-06,.7203043494006982,.0002714576285260956],rtol=1e-5)
