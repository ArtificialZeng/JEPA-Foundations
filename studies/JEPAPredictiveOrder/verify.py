#!/usr/bin/env python3
"""Finite exhaustive/LP checks of the order theorems; no neural training."""
import os
os.environ.setdefault('MPLCONFIGDIR','/tmp/jepa-order-mpl')
import numpy as np
from scipy.optimize import linprog
from scipy.stats import binom
from itertools import product,combinations
from math import comb,log,sqrt
import math,csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
rng=np.random.default_rng(1285)
count=0
def check(c, msg=''):
    global count
    assert c,msg
    count+=1
def cube(n):return np.array(list(product([-1,1],repeat=n)),dtype=int)
def subs(n,k=None):
    if k is None:k=n
    return [I for r in range(k+1) for I in combinations(range(n),r)]
def walsh(X,sets):
    return np.stack([np.prod(X[:,I],axis=1) if I else np.ones(len(X)) for I in sets],axis=1)
def marginal(X,p,I):
    if not I:return np.array([p.sum()])
    idx=((X[:,I]+1)//2)@(2**np.arange(len(I)))
    return np.bincount(idx,weights=p,minlength=2**len(I))
# Every proper group marginal equal; every full witness has the signed moment.
start=count
for n in range(1,9):
    X=cube(n+1); chi=np.prod(X,axis=1)
    for rho in [0.2,.7,1.]:
      for a in [-1,1]:
        p=(1+a*rho*chi)/len(X);q=(1-a*rho*chi)/len(X)
        for I in subs(n+1,n):
            check(np.max(np.abs(marginal(X,p,I)-marginal(X,q,I)))<1e-14)
        check(abs(np.dot(p,chi)-a*rho)<1e-14)
        check(abs(np.dot(q,chi)+a*rho)<1e-14)
print('Proper parity marginal equality and full-group moment:',count-start)
# Two-step uniform mixing and rank one nilpotent centered operator.
start=count
for n in range(1,7):
    S=cube(n+1); N=len(S); x=S[:,:n];y=S[:,n];par=np.prod(x,axis=1)
    for rho in [.25,.8,1.]:
      for a in [-1,1]:
       T=(1+rho*a*par[:,None]*y[None,:])/N
       J=np.ones_like(T)/N;center=T-J
       check(np.max(np.abs(T.sum(1)-1))<1e-12)
       check(np.max(np.abs(T.sum(0)-1))<1e-12)
       check(np.max(np.abs(T@T-J))<1e-12)
       check(abs(np.linalg.norm(center,'fro')-rho)<1e-12)
       check(np.max(np.abs(center@center))<1e-12)
print('Fully observed Markov chain mixing, stationarity and rank-one moments:',count-start)
# Exact Fourier response extraction and objective-signal formulas for arbitrary bounded g.
start=count;err=0.
for n in range(1,7):
    X=cube(n); N=len(X); allsets=subs(n); W=walsh(X,allsets)
    Z=cube(n+1)
    for rep in range(8):
        g=rng.uniform(-.85,.85,N); h=rng.uniform(-.85,.85,N)
        gh=W.T@g/N;hh=W.T@h/N
        masks=allsets;probs=rng.dirichlet(np.ones(len(masks)))
        c=np.array([sum(p for S,p in zip(masks,probs) if set(I)<=set(S)) for I in allsets])
        signal=0.;chisq=0.;kl=0.
        for S,p in zip(masks,probs):
            idx=[i for i,I in enumerate(allsets) if set(I)<=set(S)]
            gs=W[:,idx]@gh[idx];hs=W[:,idx]@hh[idx]
            signal+=p*np.mean(gs**2)
            chisq+=p*np.mean((gs)**2)
            u=(1+gs)/2; v=(1+hs)/2
            kl+=p*np.mean(u*np.log(u/v)+(1-u)*np.log((1-u)/(1-v)))
            for j in idx:
                check(abs(np.mean(gs*W[:,j])-gh[j])<1e-12)
        exact=np.sum(c*gh**2);err=max(err,abs(signal-exact))
        check(abs(signal-exact)<1e-12);check(abs(chisq-exact)<1e-12)
        delta=np.sum(c*(gh-hh)**2)
        check(.5*delta-1e-12<=kl<=delta/(1-.85**2)+1e-12)
print('Arbitrary Fourier coefficients, coverage signal and KL bounds:',count-start,'max error',err)
# L1 approximation vs dual h, including noisy coefficient tolerance.
start=count;maxerr=0.
for n in range(2,7):
    X=cube(n);N=len(X)
    for r in range(n):
        W=walsh(X,subs(n,r));K=W.shape[1]
        for j in range(4):
            q=rng.uniform(-1,1,N)
            for eps in [0.,.04,.2]:
                # primal max E q h with |h|<=1, abs lower coefficients <=eps/2.
                pr=linprog(-q/N,A_ub=np.vstack([W.T,-W.T])/N,b_ub=np.full(2*K,eps/2),bounds=[(-1,1)]*N,method='highs')
                # min mean absolute residual + eps/2 L1(coeff)
                A=np.block([[W,-W,-np.eye(N)],[-W,W,-np.eye(N)]])
                du=linprog(np.r_[np.full(2*K,eps/2),np.full(N,1/N)],A_ub=A,b_ub=np.r_[q,-q],bounds=(0,None),method='highs')
                check(pr.success and du.success)
                er=abs(-pr.fun-du.fun);maxerr=max(maxerr,er);check(er<5e-8)
print('L1 policy-value ambiguity and approximate coefficient dual:',count-start,'max LP gap',maxerr)
# General causal H=2 polytope with binary o0,o1,o2 / a0,a1.
A=cube(2);O=cube(3);D=len(A)*len(O)
rows=[]; rhs=[]
for ai in range(len(A)):
    row=np.zeros((len(A),len(O)));row[ai]=1;rows.append(row.ravel());rhs.append(1)
# Prefix distributions o0 common across all actions, and o0,o1 common within a0.
for ai in range(1,len(A)):
 for o in [-1,1]:
    row=np.zeros((len(A),len(O)));row[0,O[:,0]==o]=1;row[ai,O[:,0]==o]=-1
    rows.append(row.ravel());rhs.append(0)
for a0 in [-1,1]:
 ais=np.flatnonzero(A[:,0]==a0)
 for oo in product([-1,1],repeat=2):
    ix=np.all(O[:,:2]==oo,axis=1);row=np.zeros((len(A),len(O)));row[ais[0],ix]=1;row[ais[1],ix]=-1
    rows.append(row.ravel());rhs.append(0)
C=np.array(rows);c=np.array(rhs)
# deterministic interventional tables (128 deterministic causal trees)
P=[]
for c0 in [-1,1]:
 for c1 in product([-1,1],repeat=2):
  for c2 in product([-1,1],repeat=4):
   p=np.zeros((len(A),len(O)))
   for ai,(a0,a1) in enumerate(A):
    oo=[c0,c1[(a0+1)//2],c2[ai]]
    p[ai,np.flatnonzero(np.all(O==oo,axis=1))[0]]=1
   P.append(p.ravel())
P=np.array(P);check(np.max(abs(P@C.T-c))<1e-12)
start=count;maxerr=0.
for k in [1,2,3]:
 M=[]
 for ai in range(len(A)):
  for I in subs(3,k):
   for oo in product([-1,1],repeat=len(I)):
    row=np.zeros((len(A),len(O)));ix=np.all(O[:,I]==oo,axis=1) if I else np.ones(len(O),bool)
    row[ai,ix]=1;M.append(row.ravel())
 M=np.array(M); K=len(M); PM=P@M.T
 for j in range(12):
  v=rng.normal(size=D)/4
  if j%3==0:v=M.T@rng.normal(size=K)+C.T@rng.normal(size=len(C))
  for eps in [0.,.03,.15]:
   pr=linprog(np.r_[-v,v],A_ub=np.block([[M,-M],[-M,M]]),b_ub=np.full(2*K,eps),
              A_eq=np.block([[C,np.zeros_like(C)],[np.zeros_like(C),C]]),b_eq=np.r_[c,c],bounds=(0,None),method='highs')
   vv=P@v
   # (P v - PM lambda)<=U and -(P v-PM lambda)<=-L
   du=linprog(np.r_[np.full(2*K,eps),1,-1],
       A_ub=np.block([[-PM,PM,-np.ones((len(P),1)),np.zeros((len(P),1))],
                       [PM,-PM,np.zeros((len(P),1)),np.ones((len(P),1))]]),
       b_ub=np.r_[-vv,vv],bounds=[(0,None)]*(2*K)+[(None,None)]*2,method='highs')
   check(pr.success and du.success);e=abs(-pr.fun-du.fun);maxerr=max(maxerr,e);check(e<1e-7)
   if eps==0 and (j%3==0 or k==3):check(abs(pr.fun)<1e-8)
print('Finite causal response-polytopes, robust oscillation LP dual:',count-start,'max LP gap',maxerr)
# Response regret dual vs primal via enumerating cube-section vertices.
start=count;maxerr=0.
for n in [2,3]:
 X=cube(n);N=len(X)
 for r in [0,1]:
  W=walsh(X,subs(n,r)); K=W.shape[1]; M=W.T/N
  for j in range(6):
   g=np.zeros(N) if j==0 else rng.uniform(-1,1,N)
   alpha=M@g; verts=[]
   for free in combinations(range(N),K):
    free=list(free);fixed=[i for i in range(N) if i not in free]
    A0=M[:,free]
    if np.linalg.matrix_rank(A0)<K:continue
    for sgn in product([-1,1],repeat=len(fixed)):
     p=np.zeros(N);p[fixed]=sgn;p[free]=np.linalg.solve(A0,alpha-M[:,fixed]@p[fixed])
     if np.max(abs(p))<=1+1e-9:verts.append(np.clip(p,-1,1))
   V=np.unique(np.round(verts,11),axis=0);check(len(V)>0)
   a=np.mean(abs(V),axis=1); J=len(V)
   # min regret*2 such that r >= a - mean(qg)
   pr=linprog(np.r_[np.zeros(N),1],A_ub=np.c_[-V/N,-np.ones(J)],b_ub=-a,bounds=[(-1,1)]*N+[(0,None)],method='highs')
   # max expectation of a - mean abs of mean g
   du=linprog(np.r_[-a,np.ones(N)/N],A_ub=np.block([[V.T,-np.eye(N)],[-V.T,-np.eye(N)]]),
     b_ub=np.zeros(2*N),A_eq=np.r_[np.ones(J),np.zeros(N)][None,:],b_eq=[1],bounds=(0,None),method='highs')
   check(pr.success and du.success);e=abs(pr.fun+du.fun);maxerr=max(maxerr,e);check(e<2e-8)
   signok=not np.any((V.min(0)<-1e-8)&(V.max(0)>1e-8))
   check(signok == (abs(pr.fun)<1e-8))
   if j==0:check(abs(pr.fun-1)<1e-8)
print('Exact response-policy regret, Jensen-gap dual and sign criterion:',count-start,'max LP gap',maxerr)
# Adaptive transcript: ask some context bits, choose action, query outcome, adaptively query remaining atoms.
start=count;maxerr=0.
for n in range(1,7):
 X=cube(n)
 for rep in range(28):
  rho=[.2,.5,.8][rep%3];maps=[];clip=rng.integers(0,n+2);after=int(rng.integers(0,n+1))
  for theta in [-1,1]:
   table={}
   for x in X:
    pre=tuple(x[:after]);a=int(np.prod(pre)) if pre else 1
    for y in [-1,1]:
     # action a depends only on revealed prefix. Last queries depend on y.
     order=list(range(int(after),n));order=order if y==1 else order[::-1]
     # stop with data-dependent number (or expose all).
     take=min(len(order),max(0,int(clip)-after-1+(1 if y==1 else 0)))
     subset=tuple(order[:take]);tr=(pre,a,y,subset,tuple(x[list(subset)]))
     mass=(1+y*a*theta*rho*np.prod(x))/2**(n+1)
     table[tr]=table.get(tr,0)+mass
   maps.append(table)
  q,p=maps;check(q.keys()==p.keys());kl=sum(w*log(w/q[k]) for k,w in p.items())
  kexp=sum(w for k,w in p.items() if len(k[0])+len(k[3])==n)
  dkl=rho*log((1+rho)/(1-rho));e=abs(kl-dkl*kexp);maxerr=max(maxerr,e);check(e<1e-11)
  if kexp==0:check(max(abs(p[k]-q[k]) for k in p)<1e-12)
print('Adaptive transcript KL versus complete exposure count:',count-start,'max error',maxerr)
# Exact binomial mixture vs exhaustive experiment classification, bounds.
start=count;maxerr=0.
for N in range(0,8):
 for p in [.03,.2,.7,1.]:
  for rho in [.2,.7,1.]:
   e=0.
   for j in range(N+1):
    tail=binom.cdf((j-1)//2,j,(1+rho)/2)
    if j%2==0:tail+=.5*binom.pmf(j//2,j,(1+rho)/2)
    e+=binom.pmf(j,N,p)*tail
   pp=np.array([p*(1-rho)/2,1-p,p*(1+rho)/2]);qq=pp[::-1]
   direct=.5*sum(min(np.prod([pp[i] for i in z]),np.prod([qq[i] for i in z])) for z in product(range(3),repeat=N))
   err=abs(e-direct);maxerr=max(maxerr,err);check(err<1e-11)
   if rho==1:check(abs(e-(1-p)**N/2)<1e-11)
   else:
    aff=1-p+p*sqrt(1-rho*rho);check(.25*aff**(2*N)-1e-12<=e<=.5*aff**N+1e-12)
print('Exact erasure/noise minimax and affinity bounds:',count-start,'max error',maxerr)
# Mask design LP across hard cap and expectation budget.
start=count;maxerr=0.
for n in range(2,8):
 masks=subs(n);s=np.array([len(S) for S in masks]);setmask=list(map(set,masks))
 for r in range(1,n+1):
  I=list(combinations(range(n),r));B=np.array([[set(i)<=S for S in setmask] for i in I],float)
  for m in range(1,n):
   obj=np.r_[np.zeros(len(s)),-1.]
   eq=np.r_[np.ones(len(s)),0][None,:]
   con=np.c_[-B,np.ones(len(I))]
   full=linprog(obj,A_ub=np.vstack([con,np.r_[s,0][None,:]]),b_ub=np.r_[np.zeros(len(I)),m],A_eq=eq,b_eq=[1],bounds=[(0,None)]*len(s)+[(0,1)],method='highs')
   hard=linprog(obj,A_ub=con,b_ub=np.zeros(len(I)),A_eq=eq,b_eq=[1],bounds=[(0,0) if z>m else (0,None) for z in s]+[(0,1)],method='highs')
   check(full.success and hard.success)
   err=max(abs(-full.fun-m/n),abs(-hard.fun-(comb(m,r)/comb(n,r) if r<=m else 0)));maxerr=max(maxerr,err);check(err<1e-8)
print('Hard-cap and mean-budget minimax coverage LPs:',count-start,'max error',maxerr)
# Figures with analytic exact results.
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':140})
fig,ax=plt.subplots(1,2,figsize=(10,3.8),layout='constrained')
n=10; orders=np.arange(1,n+2)
ax[0].step(orders,[.5]*n+[0],where='post',color='#b95b35',lw=2.2);ax[0].scatter(orders,[.5]*n+[0],color='#b95b35',s=20,zorder=3)
ax[0].axhline(0,color='#567f9f',alpha=.4);ax[0].set(xlabel='Jointly accessible raw atoms',ylabel='Worst-case zero-shot regret',title='A. Exact order threshold',ylim=(-.04,.59));ax[0].set_xticks([1,3,5,7,9,10,11]);ax[0].grid(alpha=.16);ax[0].annotate('All proper marginals equal',xy=(4,.5),xytext=(2,.3),arrowprops={'arrowstyle':'->','color':'#555'})
nn=np.arange(2,41)
rows=[]
for q,color in [(.5,'#2f6d9c'),(.75,'#63936a')]:
 p=q**nn;N=np.ceil(np.log(1/.1)/(-np.log1p(-p)));ax[1].semilogy(nn,N,color=color,label=f'Independent retention {q:g}')
 for v,z in zip(nn,N):rows.append((int(v),q,float(z)))
N=np.ceil(np.log(1/.1)/(-np.log1p(-.5)));ax[1].axhline(N,ls='--',color='#b95b35',label='Full/empty, mean coverage 1/2')
ax[1].set(xlabel='Parity order n',ylabel='Fresh groups for 5% testing error',title='B. Exact noiseless sample complexity');ax[1].legend(fontsize=8,frameon=False);ax[1].grid(alpha=.16)
fig.savefig(ROOT/'order_boundary.pdf',bbox_inches='tight');fig.savefig(ROOT/'order_boundary.png',dpi=240,bbox_inches='tight')
with (ROOT/'mask_sample_complexity.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['n','independent_context_retention','noiseless_groups_for_5pct_testing_error']);w.writerows(rows)
print('TOTAL',count,'assertions passed; NumPy',np.__version__,'SciPy',__import__('scipy').__version__)
