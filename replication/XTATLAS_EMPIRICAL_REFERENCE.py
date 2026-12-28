# XTATLAS v0.7.0 independent Python reference fit; requires pandas, numpy, scipy.
# python XTATLAS_EMPIRICAL_REFERENCE.py XTATLAS_BOS_PANEL.dta
import pandas as pd,numpy as np
from scipy.special import expit
from scipy.optimize import minimize
from scipy.stats import t, f
import sys
D=pd.read_stata(sys.argv[1] if len(sys.argv)>1 else 'XTATLAS_BOS_PANEL.dta',convert_categoricals=False)
D=D.sort_values(['episode','round']).reset_index(drop=True)
D['regime']=(D.cont_gain>(D.temptation-D.reward+D.punishment-D.sucker)).astype(int)
D['dw']=np.log1p(D.delta/(1-D.delta)*D.reward/100)-np.log1p(D.delta/(1-D.delta)*D.punishment/100)
# primary all games; article sample excludes first 3 as sensitivity
def fit(D):
 D=D.copy().reset_index(drop=True)
 r,y,rv,dc,dd,dw=D[['regime','choice','rival','dcoop','dcomp','dw']].to_numpy().T
 dc/=100;dd/=100
 N=len(D); reset=D['round'].values==1
 rounds=D['round'].values
 # arrays of within-game predecessor indices
 rr=[np.flatnonzero(rounds==i) for i in range(1,rounds.max()+1)]
 def ev(p,details=False):
  k=np.exp(p[:2]);l=expit(p[2:4]);w=np.exp(p[4]);K=k[r.astype(int)];L=l[r.astype(int)]
  b=np.full(N,.5);db=np.zeros((N,2))
  for ix in rr[1:]:
   j=ix-1
   b[ix]=b[j]+L[j]*(rv[j]-b[j])
   db[ix]=(1-L[j,None])*db[j]+(L[j]*(1-L[j])*(rv[j]-b[j]))[:,None]*np.column_stack([1-r[j],r[j]])
  z=K*(dd+b*(dc-dd)+w*dw); pr=expit(z)
  J=np.column_stack([z*(1-r),z*r,K*(dc-dd)*db[:,0],K*(dc-dd)*db[:,1],K*w*dw])
  scores=(y-pr)[:,None]*J
  nll=np.sum(np.logaddexp(0,z)-y*z)
  return (nll, -scores.sum(0),pr,scores,b) if details else (nll/N,-scores.mean(0))
 starts=[np.array(x) for x in [[0,0,-1,-1,0],[1,1,-2,-2,1],[2,2,1,1,-1],[1,1,0,0,0]]]
 fits=[minimize(ev,s,jac=True,method='L-BFGS-B',bounds=[(-9,9)]*5,options={'ftol':1e-13,'gtol':1e-9,'maxiter':1500}) for s in starts]
 for a in fits:print('fit',a.success,a.fun,a.x,np.max(np.abs(a.jac)))
 opt=min(fits,key=lambda a:a.fun); p=opt.x
 v,g,pr,s,b=ev(p,True)
 h=1e-4; H=np.column_stack([(ev(p+np.eye(5)[i]*h)[1]-ev(p-np.eye(5)[i]*h)[1])*N/(2*h) for i in range(5)]); H=(H+H.T)/2
 print('H eigen', np.linalg.eigvalsh(H),'cond',np.linalg.cond(H),'natural',np.r_[np.exp(p[:2]),expit(p[2:4]),np.exp(p[4])])
 cs=pd.DataFrame(s).groupby(D.session_id).sum().values; G=len(cs);V=np.linalg.inv(H)@cs.T@cs@np.linalg.inv(H)*G/(G-1)
 se=np.sqrt(np.diag(V));print('se',se,'p',2*t.sf(np.abs(p/se),G-1))
 C=np.array([[-1,1,0,0,0],[0,0,-1,1,0]]); diff=C@p; Q=C@V@C.T; print('test diff',diff,2*t.sf(np.abs(diff/np.sqrt(np.diag(Q))),G-1),'joint',f.sf(diff@np.linalg.inv(Q)@diff/2,2,G-1))
 l0= sum(y*np.log(y.mean())+(1-y)*np.log(1-y.mean())); print('ll',-v,'r2',1+v/l0,'brier',np.mean((y-pr)**2),'acc',np.mean((pr>=.5)==y))
 from scipy.stats import rankdata
 natural=np.r_[np.exp(p[:2]),expit(p[2:4]),np.exp(p[4])]
 J=np.diag(np.r_[natural[:2],natural[2:4]*(1-natural[2:4]),natural[4]])
 Vn=J@V@J
 nd=C@natural; ns=np.sqrt(np.diag(C@Vn@C.T));print('natural diff',nd,'se',ns,'p',2*t.sf(np.abs(nd/ns),G-1))
 ranks=rankdata(pr); n1=y.sum(); n0=N-n1
 print('MSE RMSE MAE AUC R2SSE baseline',np.mean((y-pr)**2),np.sqrt(np.mean((y-pr)**2)),np.mean(abs(y-pr)),(ranks[y==1].sum()-n1*(n1+1)/2)/(n1*n0),1-(np.sum((y-pr)**2)/np.sum((y-y.mean())**2)),max(y.mean(),1-y.mean()))
 print('near', (pr<1e-6).mean(),(pr>1-1e-6).mean())
 return p
print('ALL',len(D));fit(D)
print('ARTICLE',D.analysis_sample.sum());fit(D[D.analysis_sample==1])
