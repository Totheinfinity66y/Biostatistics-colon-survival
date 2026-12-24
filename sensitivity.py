"""Exploratory sensitivity analysis. Run after analyze.py."""
import pandas as pd,numpy as np
import os
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
Path("results").mkdir(exist_ok=True)
from scipy.stats import norm
import hashlib
assert hashlib.sha256(open('data/colon.csv','rb').read()).hexdigest()=='6f3472a64f696e3195daa198f054180c3e4c66408f7fb8c548c6f4c7b8f898ee'
d=pd.read_csv('data/colon.csv').query('etype == 2').copy()
assert d.id.is_unique and len(d)==929
def km(a,t=5*365.25):
 m=a.groupby('time').status.agg(['sum','size'])
 y=len(a)-m['size'].cumsum()+m['size']
 m=m[m.index<=t]
 y=y.loc[m.index]
 q=m['sum']
 s=(1-q/y).prod()
 return s, s*s*(q/(y*(y-q))).sum()
z=norm.ppf(.975)
def ci(u,v):
 return np.array([u,u-z*np.sqrt(v),u+z*np.sqrt(v)])*100
def contrast(a,grp):
 vals=[]
 for i in (0,1):
  b=a[grp==i];o=b[b.rx=='Obs'];f=b[b.rx=='Lev+5FU']
  so,vo=km(o);sf,vf=km(f)
  vals.append((sf-so,vf+vo))
  print(f'group={i} n={len(b)} Obs {len(o)} combo {len(f)} S={so:.4f},{sf:.4f} gain (pp)',ci(*vals[-1]).round(3))
 u=vals[1][0]-vals[0][0];v=sum(a[1] for a in vals)
 print('gain difference (pp)',ci(u,v).round(3),'p=',2*norm.sf(abs(u/np.sqrt(v))))
 return ci(u,v)
c=d[d.nodes.notna()]; pos=c[c.nodes>=1]
cases=[('Original',d,d.node4),('Complete',c,c.node4),('Count >4',c,c.nodes>4),('Count >=4',c,c.nodes>=4),('Positive >4',pos,pos.nodes>4),('Positive >=4',pos,pos.nodes>=4)]
results=[]
for label,s,g in cases:
 print(label,len(s));results.append([label,len(s),*contrast(s,g)])
pd.DataFrame(results,columns=['scenario','n','delta_pp','lower','upper']).to_csv('results/sensitivity.csv',index=False)
print('exactly 4:',len(c[c.nodes==4]))
# Paired within-arm patient bootstrap (preserve group sizes by treatment, not by node count).
# Both cuts are applied to each resample. The Lev arm has zero weight in these contrasts.
rng=np.random.default_rng(20261224)
B=10000
def simulate(a):
 a=a.sort_values('time')
 t=a.time.to_numpy();e=a.status.to_numpy();n=len(a)
 first=np.flatnonzero(np.r_[True,t[1:]!=t[:-1]])
 order=t[first]<=5*365.25
 masks=[a.nodes.to_numpy()>4,a.nodes.to_numpy()>=4]
 def surv(w):
  den=np.cumsum(w[:,::-1],axis=1)[:,::-1][:,first][:,order]
  num=np.add.reduceat(w*e,first,axis=1)[:,order]
  return (1-np.divide(num,den,out=np.zeros_like(den,dtype=float),where=den>0)).prod(axis=1)
 def diff(w,m):
  return surv(w*m)-surv(w*(~m))
 def estimate(w):return diff(w,masks[1])-diff(w,masks[0])
 boot=[]
 for i in range(B//250):
  w=rng.multinomial(n,np.ones(n)/n,size=250)
  boot.append(estimate(w))
 return estimate(np.ones((1,n)))[0],np.concatenate(boot)
f,fb=simulate(c[c.rx=='Lev+5FU']);o,ob=simulate(c[c.rx=='Obs'])
assert np.isclose(100*(f-o),results[3][2]-results[2][2])
print('Change after reclassification, pp. Estimate, percentile 95% CI:',100*(f-o),100*np.quantile(fb-ob,[.025,.975]))
print(pd.crosstab(c.rx,c.nodes==4))

lo,hi=100*np.quantile(fb-ob,[.025,.975])
pd.DataFrame([dict(contrast='D_ge4_minus_D_gt4',B=B,seed=20261224,
                   estimate_pp=100*(f-o),lower=lo,upper=hi)]).to_csv(
                   'results/bootstrap.csv',index=False)
