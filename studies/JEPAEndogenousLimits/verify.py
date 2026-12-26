#!/usr/bin/env python3
"""Supporting exact finite enumeration and numerical checks. Not a formal proof."""
import os
os.environ.setdefault('MPLCONFIGDIR','/tmp/jepa-endogenous-mpl')
import numpy as np
from scipy.special import rel_entr
from scipy.linalg import null_space
from itertools import product,combinations
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
import math,csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
rng=np.random.default_rng(902630)
count=0
def check(b):
 global count
 assert b
 count+=1
# Exact finite-window interventional law equality. C0 uniform, next C biased by action.
start=count; policies=0
for L in [1,2,3]:
 for H in [1,2,3]:
  for rep in range(5):
   # arbitrary table f on L innovation coordinates and controlled coordinate
   table=rng.integers(0,4,size=(2**L,2))
   # innovation indices from -L to H, C indices 0..H
   for aa in product([0,1],repeat=H):
    P=[defaultdict(F),defaultdict(F)]
    for u in product([0,1],repeat=H+L+1):
     for c in product([0,1],repeat=H+1):
      mass=F(1,2**(H+L+2))
      for t,a in enumerate(aa):
       mass*=F(3,4) if c[t+1]==a else F(1,4)
      for lag in [0,1]:
       z=[]
       for t in range(H+1):
        ix=sum(u[t+L-lag-j]*2**j for j in range(L))
        z.append(int(table[ix,c[t]]))
       P[lag][tuple(z)]+=mass
    check(P[0]==P[1]);check(sum(P[0].values(),F(0))==1)
print('Exact rational finite-window latent path equality / normalization:',count-start)
# Rational adaptive policy test. U paths pre-sampled, C action-dependent, deterministic policy.
start=count
for H in range(1,5):
 L=2
 for rep in range(12):
  table=rng.integers(0,4,size=(2**L,2)); rule=rng.integers(0,2,size=(H,4))
  P=[defaultdict(F),defaultdict(F)]
  for lag in [0,1]:
   blind=F(0);total=F(0)
   for u in product([0,1],repeat=H+L+1):
    for c in product([0,1],repeat=H+1):
     z=[]; aa=[]
     mass=F(1,2**(H+L+2))
     for t in range(H+1):
      ix=sum(u[t+L-lag-j]*2**j for j in range(L))
      z.append(int(table[ix,c[t]]))
      if t<H:
       a=int(rule[t,z[-1]]);aa.append(a)
       mass*=F(3,4) if c[t+1]==a else F(1,4)
     P[lag][(tuple(z),tuple(aa))]+=mass
     blind+=mass*sum(aa[t]==u[t+L] for t in range(H));total+=mass
   check(total==1)
   if lag:check(blind==F(H,2))
  check(P[0]==P[1])
print('Exact adaptive exploration path equality and delayed chance decisions:',count-start)
# Deficient anchor rows produce disjoint distributions and every horizon blind on uniform reversible examples.
start=count;maxnull=0.
for n in range(3,20):
 for m in range(0,n-1):
  A=rng.normal(size=(m,n));Q=null_space(np.vstack([np.ones(n),A]));v=Q[:,0];v/=max(abs(v))
  p=np.maximum(v,0);q=np.maximum(-v,0);p/=p.sum();q/=q.sum()
  err=np.linalg.norm(A@(p-q));maxnull=max(maxnull,err)
  check(abs(p.sum()-1)<1e-12 and abs(q.sum()-1)<1e-12 and np.dot(p,q)==0)
  check(err<1e-11)
  payoff=(v>0).astype(float)
  check(abs(p@payoff-1)<1e-12 and abs(q@payoff)<1e-12)
  J=np.ones((n,n))/n
  Ps=[J-.8*np.outer(v,v)/n,J+.8*np.outer(v,v)/n]
  for P in Ps:
   check(P.min()>0 and np.allclose(P.sum(1),1) and np.allclose(P,P.T))
   check(np.linalg.norm(P@A.T-J@A.T)<1e-11)
  M=np.eye(n)
  for i in rng.integers(0,2,size=8):
   M=M@Ps[i];check(np.linalg.norm(M@A.T-J@A.T)<1e-11)
print('Rank-deficient anchor disjoint witness, reversible all-horizon blindness:',count-start,'max contrast residual',maxnull)
# Weighted conditional law defect equals posterior pairwise distance; sketch comparison for stochastic encoders.
def defects(p,mu,w,nu,Q,G=None):
 n,a,y=p.shape;post=mu[:,None]*Q;prob=post.sum(0);post=post/prob
 v=p/np.sqrt(nu[None,:,:])
 if G is not None:v=v@G.T
 mean=np.einsum('xz,xaj->zaj',post,v)
 diff=v[:,None,:,:]-mean[None,:,:,:]
 direct=np.einsum('xz,a,xza->',mu[:,None]*Q,w,np.sum(diff**2,axis=3))
 pairs=0.
 for ai in range(a):
  d=np.sum((v[:,None,ai]-v[None,:,ai])**2,axis=2)
  pairs+=.5*w[ai]*np.einsum('z,xz,yz,xy->',prob,post,post,d)
 return direct,pairs
start=count;maxerr=0.;curve=[]
for rep in range(360):
 n=int(rng.integers(3,22));a=int(rng.integers(1,5));y=int(rng.integers(5,30));k=int(rng.integers(2,8))
 p=rng.dirichlet(np.ones(y),size=(n,a));mu=rng.dirichlet(np.ones(n));w=rng.dirichlet(np.ones(a));nu=rng.dirichlet(np.ones(y)*2,size=a);Q=rng.dirichlet(np.ones(k),size=n)
 G=rng.normal(size=(int(rng.integers(2,36)),y));G/=np.sqrt(G.shape[0])
 d,dp=defects(p,mu,w,nu,Q);e,ep=defects(p,mu,w,nu,Q,G)
 err=max(abs(d-dp),abs(e-ep));maxerr=max(maxerr,err);check(err<1e-10)
 v=p/np.sqrt(nu[None]);ratios=[]
 for ai in range(a):
  for i,j in combinations(range(n),2):
   u=v[i,ai]-v[j,ai];ratios.append(np.linalg.norm(G@u)**2/np.linalg.norm(u)**2)
 check(d*min(ratios)-1e-10<=e<=d*max(ratios)+1e-10)
 # chi-squared-reference bounds TV of exact conditional mixtures
 pp=mu[:,None]*Q;mass=pp.sum(0);post=pp/mass;bar=np.einsum('xz,xay->zay',post,p)
 TV2=np.einsum('xz,a,xza->',pp,w,(.5*np.sum(abs(p[:,None]-bar[None]),axis=3))**2)
 check(TV2<=d/4+1e-12)
print('Stochastic-encoder posterior pairwise sketch and TV certificate:',count-start,'max identity residual',maxerr)
# Fixed simplex sketch: separate distortion diagnostics.
n=64;V=np.eye(n)*np.sqrt(n)
for m in [4,8,16,32,64,128,256,512]:
 dev=[]
 for rep in range(20):
  G=rng.normal(size=(m,n))/np.sqrt(m);Z=V@G.T
  D=np.sum((Z[:,None]-Z[None,:])**2,axis=2)/(2*n)
  a=D[np.triu_indices(n,1)]
  dev.append(np.max(np.abs(a-1)))
 curve.append((m,float(np.median(dev)),float(np.quantile(dev,.9))))
# MDP actual full / lifted optimal control and certificate with exact occupancy coverage for two policies.
def opt(P,R):
 H,n,a,y=R.shape;v=np.zeros(n);pi=np.zeros((H,n),int)
 for t in range(H-1,-1,-1):
  q=np.sum(P*(R[t]+v[None,None,:]),axis=2)
  pi[t]=q.argmax(1);v=q.max(1)
 return v,pi
def run(P,R,pi,init,mu,w):
 s=init.copy();val=0.;C=0.
 for t in range(len(pi)):
  p=P[np.arange(len(s)),pi[t]]
  val+=np.sum(s[:,None]*p*R[t,np.arange(len(s)),pi[t]])
  C=max(C,np.max(s/(mu*w[pi[t]])))
  s=s@p
 return val,C
start=count;minslack=math.inf
for rep in range(450):
 n=int(rng.integers(4,12));a=int(rng.integers(2,5));H=int(rng.integers(1,10))
 p=rng.dirichlet(np.ones(n)*2,size=(n,a));mu=rng.dirichlet(np.ones(n)*5);w=np.ones(a)/a;nu=np.ones((a,n))/n
 lab=rng.integers(0,max(2,n//2),size=n);z=np.unique(lab);bar=np.stack([np.einsum('x,xay->ay',mu[lab==l]/mu[lab==l].sum(),p[lab==l]) for l in z])
 lift=bar[np.searchsorted(z,lab)]
 D=np.einsum('x,a,xay->',mu,w,(p-lift)**2/nu[None])
 K=np.einsum('x,a,xay->',mu,w,rel_entr(p,lift))
 beta=np.min(lift/nu[None])
 R=rng.uniform(0,1,size=(H,n,a,n));R=np.repeat(R[:,0:1],n,axis=1)  # rewards depend only on action,next state
 i=rng.dirichlet(np.ones(n));v,pi=opt(p,R);vb,pib=opt(lift,R)
 V,C1=run(p,R,pi,i,mu,w);Vb,C2=run(p,R,pib,i,mu,w);C=max(C1,C2);reg=V-Vb
 bound1=H*(H+1)/2*np.sqrt(C*D);bound2=H*np.sqrt(2*H*C*D/beta);bound3=H*np.sqrt(2*H*C*K)
 check(abs(V-i@v)<1e-11)
 check(reg>=-1e-10 and reg<=min(H,bound1,bound2,bound3)+1e-10)
 minslack=min(minslack,min(H,bound1,bound2,bound3)-reg)
print('Finite-horizon lifted-model policy calibration with explicit coverage:',count-start,'min slack',minslack)
# Sharp finite-menu contrast radius and witness.
def meb(V):
 K=len(V);best=None
 for k in range(1,K+1):
  for I in combinations(range(K),k):
   V0=V[list(I)];a=V0[0]
   if k==1:c=a;w=np.array([1.])
   else:
    A=V0[1:]-a;u=np.linalg.solve(A@A.T,.5*np.sum(A*A,axis=1));c=a+A.T@u;w=np.r_[1-u.sum(),u]
   r=np.linalg.norm(V0[0]-c)
   if np.min(w)>=-1e-9 and np.max(np.linalg.norm(V-c,axis=1))<=r+1e-8:
    if best is None or r<best[0]:best=(r,c,np.array(I),w)
 return best
start=count;maxerr=0.
for K in range(2,8):
 for rep in range(32):
  edges=list(combinations(range(K),2));weights=rng.dirichlet(np.ones(len(edges))) if rep else np.ones(len(edges))/len(edges)
  L=np.zeros((K,K))
  for (i,j),w in zip(edges,weights):
   v=np.eye(K)[i]-np.eye(K)[j];L+=w*np.outer(v,v)
  e,U=np.linalg.eigh(L);M=(U[:,1:]*(1/np.sqrt(e[1:])))@U[:,1:].T;V=M  # columns symmetrical = vertices rows
  radius,c,I,w=meb(V);r=(V[I]-c)@M
  Delta=np.einsum('i,ij,jk,ik->',w,r,L,r)
  regret=np.dot(w,r.max(1))-np.max(w@r)
  err=abs(regret-radius*np.sqrt(max(0,Delta)));maxerr=max(maxerr,err);check(err<1e-8)
  check(radius>=(K-1)/np.sqrt(2*K)-1e-10)
  if rep==0:check(abs(radius-(K-1)/np.sqrt(2*K))<1e-9)
# star exact
K=4;L=np.zeros((K,K))
for j in range(1,K):
 v=np.eye(K)[0]-np.eye(K)[j];L+=np.outer(v,v)/3
e,U=np.linalg.eigh(L);M=(U[:,1:]*(1/np.sqrt(e[1:])))@U[:,1:].T
check(abs(meb(M)[0]-np.sqrt(2))<1e-10)
print('Sharp contrast-graph ball witnesses and complete-design optimum:',count-start,'max equality residual',maxerr)
with (ROOT/'sketch_distortion.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['anchor_dimension','median_max_relative_distortion','p90_max_relative_distortion']);w.writerows(curve)
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
fig,ax=plt.subplots(1,2,figsize=(10,3.7),layout='constrained')
ax[0].axis('off');ax[0].set(xlim=(0,1),ylim=(0,1));ax[0].set_title('A. Identical latent-path laws')
for y,label,col in [(0.73,'Current encoder', '#32668c'),(.37,'Delayed encoder','#b55b36')]:
 ax[0].text(.03,y,label,weight='bold',color=col)
 for i,t in enumerate(['t−1','t','t+1']):
  ax[0].text(.52+.19*i,y+.11,t,ha='center',fontsize=9,color='gray')
  s=['Uₜ₋₁','Uₜ','Uₜ₊₁'][i] if y>.5 else ['Uₜ₋₂','Uₜ₋₁','Uₜ'][i]
  ax[0].text(.52+.19*i,y-.065,s,ha='center',bbox=dict(boxstyle='round,pad=.3',fc='white',ec=col,lw=1.3),fontsize=11)
 ax[0].text(.12,y-.13,'success 1' if y>.5 else 'success 1/q',color=col,fontsize=11)
ax[0].text(.50,.07,'Same joint latent laws under every fixed action word',ha='center',fontsize=9)
ax[1].set_title('B. Frozen sketch of a 64-state simplex')
arr=np.array(curve);ax[1].loglog(arr[:,0],arr[:,1],'o-',color='#32668c',label='Median of max pair error');ax[1].loglog(arr[:,0],arr[:,2],'s--',color='#b55b36',label='90th percentile')
ax[1].axhline(.5,ls=':',color='gray');ax[1].set(xlabel='Anchor coordinates',ylabel='Maximum relative distance-squared error');ax[1].grid(alpha=.18);ax[1].legend(fontsize=8,frameon=False)
fig.savefig(ROOT/'anchor_boundary.pdf',bbox_inches='tight');fig.savefig(ROOT/'anchor_boundary.png',dpi=230,bbox_inches='tight')
print('TOTAL',count,'assertions passed; NumPy',np.__version__,'SciPy',__import__('scipy').__version__)
