"""Colon cancer survival reanalysis. Run with Python 3.10+, numpy, pandas and scipy. All paths relative to script."""
from pathlib import Path
import os, sys, hashlib
from urllib.request import urlopen
import numpy as np
import pandas as pd
from scipy.stats import chi2,norm
os.chdir(Path(__file__).resolve().parent)
for f in ['results','data','figures']: Path(f).mkdir(exist_ok=True)
path=Path('data/colon.csv')
if '--download' in sys.argv or not path.exists():
    b=urlopen('https://vincentarelbundock.github.io/Rdatasets/csv/survival/colon.csv',timeout=40).read()
    if hashlib.sha256(b).hexdigest()!='6f3472a64f696e3195daa198f054180c3e4c66408f7fb8c548c6f4c7b8f898ee':
        raise RuntimeError('Upstream data changed. Review before updating.')
    if path.exists() and b!=path.read_bytes(): raise RuntimeError('Remote file changed. Original preserved. Compare versions before use.')
    path.write_bytes(b)
raw=pd.read_csv(path)
assert len(raw)==1858 and (pd.crosstab(raw.id,raw.etype)==1).all().all()
d=raw.query('etype==2').copy().sort_values('id')
assert d.id.is_unique and len(d)==929 and not d[['id','time','status','rx','age','sex','node4']].isna().any().any()
assert set(d.status)=={0,1} and (d.time>0).all()
rx=['Obs','Lev','Lev+5FU']
assert set(d.rx)==set(rx)
z=norm.ppf(.975)
year=365.25
def save(name,a):
    pd.DataFrame(a).to_csv('results/'+name+'.csv',index=False)
d['discrepancy']=np.select([d.nodes.isna(), d.nodes.gt(4)!=d.node4],['missing','conflict'],'ok')
d.to_csv('data/os.csv',index=False)
save('node_audit',d.query("discrepancy!='ok'")[['id','nodes','node4','discrepancy']])
save('missing',d.isna().sum().rename('missing').reset_index())
print(hashlib.sha256(path.read_bytes()).hexdigest(),d.discrepancy.value_counts())
def km(g):
    a=g.groupby('time').status.agg(['size','sum']).reset_index()
    risk=len(g)-a['size'].cumsum()+a['size']
    deaths=a['sum']
    surv=(1-deaths/risk).cumprod()
    green=(deaths/(risk*(risk-deaths))).cumsum()
    se=surv*np.sqrt(green)
    w=z*np.sqrt(green)/abs(np.log(surv))
    return pd.DataFrame(dict(time=a.time,risk=risk,deaths=deaths,censors=a['size']-deaths,S=surv,se=se,
                   lower=surv**np.exp(w),upper=surv**np.exp(-w)))
def logrank(groups):
    times=np.unique(np.concatenate([g.time[g.status==1] for g in groups]))
    Y=np.array([len(g)-np.searchsorted(np.sort(g.time),times) for g in groups]).T
    E=np.array([g.time[g.status==1].value_counts().reindex(times,fill_value=0) for g in groups]).T
    y=Y.sum(1);e=E.sum(1);p=Y/y[:,None]
    u=(E-e[:,None]*p).sum(0)[:-1]
    V=sum(m*(n-m)/(n-1)*(np.diag(q)-np.outer(q,q)) for n,m,q in zip(y,e,p) if n>1)[:-1,:-1]
    stat=u@np.linalg.solve(V,u)
    return dict(chisq=stat,df=len(u),p=chi2.sf(stat,len(u)))
sets={'All':d,'node0':d[d.node4==0],'node1':d[d.node4==1]}
summ=[];curves=[];risk=[];lr=[];base=[]
for name,g in sets.items():
    lr.append(dict(group=name,**logrank([g[g.rx==r] for r in rx])))
    for r in rx+['Pooled']:
        a=g if r=='Pooled' else g[g.rx==r]
        b=km(a);curves.append(b.assign(group=name,rx=r))
        u=b[b.time<=5*year].iloc[-1]
        summ.append(dict(group=name,rx=r,n=len(a),events=a.status.sum(),censored=len(a)-a.status.sum(),
                         deaths5=a.status[a.time<=5*year].sum(),**u[['S','se','lower','upper']].to_dict()))
        risk.append(dict(group=name,rx=r,**{str(t):int((a.time>=year*t).sum()) for t in range(10)}))
        if name=='All':
            base.append(dict(rx=r,n=len(a),mean_age=a.age.mean(),sd_age=a.age.std(),men=a.sex.sum(),high=a.node4.sum(),
                             missing_nodes=a.nodes.isna().sum(),conflicts=(a.discrepancy=='conflict').sum(),deaths=a.status.sum()))
lr.append(dict(group='node4',**logrank([sets['node0'],sets['node1']])))
save('baseline',base);save('km',pd.concat(curves));save('year5',summ);save('at_risk',risk);save('logrank',lr)
print(pd.DataFrame(summ).round(4).to_string(index=False),lr)
ss=pd.DataFrame(summ).set_index(['rx','group'])
diff=[]
for r in rx[1:]:
    vals={}
    for k in sets:
        u,v=ss.loc[(r,k)],ss.loc[('Obs',k)]
        vals[k]=[u.S-v.S,u.se**2+v.se**2]
    vals['high_minus_low']=[vals['node1'][0]-vals['node0'][0],vals['node1'][1]+vals['node0'][1]]
    for k,(est,var) in vals.items():
        s=np.sqrt(var)
        diff.append(dict(arm=r,group=k,diff_pp=100*est,lower=100*(est-z*s),upper=100*(est+z*s),p=2*norm.sf(abs(est/s))))
save('absolute',diff);print(pd.DataFrame(diff).round(4))
# Cox partial likelihood. One row per failure, Efron correction within tied event sets.
def fit(g,interaction=False,strata=False):
    g=g.sort_values('time')
    tr=(g.rx.to_numpy()[:,None]==rx[1:])*1.
    node=g.node4.to_numpy()
    X=np.c_[tr,node,g.age-60,g.sex]
    names=['Lev','Lev+5FU','node4','age_year','male']
    if interaction:
        X=np.c_[X,tr*node[:,None]]
        names+=['Lev:node4','Lev+5FU:node4']
    if strata:
        X=np.delete(X,2,axis=1); names.remove('node4')
    t=g.time.to_numpy(); event=g.status.to_numpy()==1
    def prepare(mask):
        x=X[mask];time=t[mask];e=event[mask]
        te,rev,ne=np.unique(time[e],return_inverse=True,return_counts=True)
        ix=np.searchsorted(time,te)
        j=np.arange(sum(e))-np.repeat(np.cumsum(ne)-ne,ne)
        f=(j/ne[rev])[:,None]
        H=np.column_stack([np.ones(len(x)),x,(x[:,:,None]*x[:,None,:]).reshape(len(x),-1)])
        s=np.cumprod(1-ne/(len(x)-ix))
        transform=1-np.r_[1,s[:-1]][rev]
        def one(beta):
            w=H*np.exp(x@beta)[:,None]
            sums=np.cumsum(w[::-1],axis=0)[::-1][ix][rev]-f*np.add.reduceat(w[e],(np.cumsum(ne)-ne),axis=0)[rev]
            means=sums[:,1:]/sums[:,:1]
            p=len(beta);m=means[:,:p];var=means[:,p:].reshape(-1,p,p)-m[:,:,None]*m[:,None,:]
            return x[e]@beta-np.log(sums[:,0]),x[e]-m,var,transform
        return one
    blocks=[prepare(node==i) for i in (0,1)] if strata else [prepare(np.ones(len(t),bool))]
    beta=np.zeros(X.shape[1])
    for _ in range(35):
        ll,u,v,tm=[np.concatenate(q) for q in zip(*[block(beta) for block in blocks])]
        info=v.sum(0); delta=np.linalg.solve(info,u.sum(0))
        if np.max(abs(delta))<1e-11: break
        beta+=delta
    else: raise RuntimeError('Cox fit failed')
    cov=np.linalg.inv(info)
    # Score tests for interactions of model terms with 1-KM(t-), accounting for nuisance parameters.
    tm-=tm.mean();score=tm@u
    cross=np.einsum('i,ijk->jk',tm,v)
    efficient=np.einsum('i,ijk->jk',tm**2,v)-cross.T@cov@cross
    ph=[]
    for k in ['rx','node4','age_year','male','rx:node4','GLOBAL']:
        ids=[i for i,n in enumerate(names) if k=='GLOBAL' or k==n or (k=='rx' and i<2) or (k=='rx:node4' and ':' in n)]
        if not ids:continue
        a=score[ids];test=a@np.linalg.solve(efficient[np.ix_(ids,ids)],a)
        ph.append(dict(term=k,chisq=test,df=len(a),p=chi2.sf(test,len(a))))
    def contrast(weights,label):
        b=np.array([weights.get(n,0) for n in names])
        m=b@beta;s=np.sqrt(b@cov@b)
        return dict(term=label,logHR=m,se=s,HR=np.exp(m),lower=np.exp(m-z*s),upper=np.exp(m+z*s),p=2*norm.sf(abs(m/s)))
    coefs=[contrast({n:1},n) for n in names]
    if interaction:
        for r in rx[1:]:
            coefs.append(contrast({r:1,r+':node4':1},r+'_high'))
    return ll.sum(),coefs,ph
models=[];phs=[];tests=[]
def pair(data,scenario,strata=False):
    l=[]
    for inter in [False,True]:
        ll,coeff,ph=fit(data,inter,strata)
        l.append(ll)
        label='interaction' if inter else 'main'
        for src,target in [(coeff,models),(ph,phs)]:
            target.extend([dict(scenario=scenario,model=label,**row) for row in src])
    stat=2*(l[1]-l[0]);tests.append(dict(scenario=scenario,n=len(data),deaths=data.status.sum(),ll_main=l[0],ll_full=l[1],chisq=stat,df=2,p=chi2.sf(stat,2)))
pair(d,'primary')
pair(d,'stratified_baseline',True)
c=d.dropna(subset=['nodes']).copy()
pair(c,'complete_original')
c['node4']=(c.nodes>4).astype(int)
pair(c,'count_gt4')
pair(d[d.discrepancy=='ok'],'concordant')
for k,a in [('cox',models),('ph',phs),('interaction',tests)]:save(k,a)
print(pd.DataFrame(models).iloc[:14].to_string(index=False))
print(pd.DataFrame(phs).iloc[:18].to_string(index=False))
print(pd.DataFrame(tests).to_string(index=False))
