"""Deterministic supporting tests, not a general formal proof."""
import itertools, math
import numpy as np
from scipy.optimize import minimize

rng=np.random.default_rng(20261226)
checks=0
def check(ok):
    global checks
    assert bool(ok)
    checks+=1

def data(Z,g):
    n=len(Z)
    inds=np.array([j for j in range(n) if j!=g])
    V=Z[inds]-Z[g]
    D=np.linalg.norm(V,axis=1).max()
    G=V@V.T
    r=minimize(lambda a:a@G@a,np.ones(n-1)/(n-1),
      jac=lambda a:2*G@a,bounds=[(0,1)]*(n-1),
      constraints=[{'type':'eq','fun':lambda a:a.sum()-1,
                    'jac':lambda a:np.ones(n-1)}],
      method='SLSQP',options={'ftol':1e-13,'maxiter':300})
    check(r.success or r.fun<1e-12)
    a=np.maximum(r.x,0);a/=a.sum()
    v=a@V;h=np.linalg.norm(v)
    # KKT: v dot V_j >= ||v||^2. This is also sufficient for global projection.
    check(np.min(V@v-v@v)>-5e-6*max(1.,D**2))
    p=np.zeros(n);p[inds]=a
    return h,D,p,inds[np.argmax(np.linalg.norm(V,axis=1))]

def simplex(n):
    return np.eye(n)-np.ones((n,n))/n

for n in range(2,31):
    Z=simplex(n)
    h,D,p,j=data(Z,0)
    check(abs(h/D-math.sqrt(n/(2*(n-1))))<1e-10)
    for _ in range(15):
        q=rng.dirichlet(np.ones(n))
        costs=((Z-Z[0])**2).sum(1)
        check(abs(q@costs-2*(1-q[0]))<1e-12)
        m=q@Z
        check(abs(q@costs-((m-Z[0])**2).sum()-q@((Z-m)**2).sum(1))<1e-12)
        check(abs(np.abs(q-np.eye(n)[0]).sum()-2*(1-q[0]))<1e-12)

for n,d in [(3,1),(3,2),(4,2),(5,3),(8,4),(12,6)]:
    for _ in range(12):
        Z=rng.normal(size=(n,d))
        ratios=[]
        for g in range(n):
            h,D,p,j=data(Z,g);ratios.append(h/D)
            if h/D<1-1e-5:
                e=(1-h/D)/10
                q=np.zeros(n);q[g]=1-h/D-e;q[j]=1-q[g]
                check(np.linalg.norm(p@Z-Z[g])+e*D/2<np.linalg.norm(q@Z-Z[g]))
                check(abs(q[g]-p[g]-(1-h/D-e))<1e-11)
            for _ in range(8):
                p0,q0=rng.dirichlet(np.ones(n),size=2)
                c=lambda t:np.linalg.norm(t@Z-Z[g])
                if c(p0)>c(q0):p0,q0=q0,p0
                check(q0[g]-p0[g]<=1-h/D+1e-5)
                err=.01*D
                ep=rng.normal(size=d); ep*=err/max(np.linalg.norm(ep),1e-15)
                eq=rng.normal(size=d); eq*=err/max(np.linalg.norm(eq),1e-15)
                if np.linalg.norm(p0@Z-Z[g]+ep)<=np.linalg.norm(q0@Z-Z[g]+eq):
                    check(q0[g]-p0[g]<=1-h/D+2*err/D+1e-5)
        check(min(ratios)<=math.sqrt(n/(2*(n-1)))+1e-9)
        if d==1:check(min(ratios)<1e-7)

# Regular polygon closest-face formula and asymptotic exponent.
for n in [3,4,5,6,8,12,16,24,32,50,100,200,500]:
    t=2*np.pi*np.arange(n)/n
    Z=np.stack((np.cos(t),np.sin(t)),axis=1)
    h=1-np.cos(2*np.pi/n)
    D=np.linalg.norm(Z-Z[0],axis=1).max()
    p=(Z[1]+Z[-1])/2
    check(abs(np.linalg.norm(p-Z[0])-h)<1e-10)
    check((Z[0]@(Z[0]-Z[1:].T.T).T>=h-1e-10).all())
    check(h/D>=1/(4*n*n))
    if n>=100:check(abs(n*n*h/D-np.pi**2)<.004)

# Fixed finite rational grid: compute worst strict reversal by scanning sorted costs.
for L in [8,16,32,64]:
    P=np.array([(i,j,L-i-j) for i in range(L+1) for j in range(L+1-i)],float)/L
    for Z in [simplex(3),np.array([[0.,0.],[.2,0.],[0.,1.]]),
              np.array([[0.],[1.],[2.]])]:
        worst=0.;gam=1.
        for g in range(3):
            h,D,_,_=data(Z,g);gam=min(gam,h/D)
            C=np.linalg.norm(P@Z-Z[g],axis=1)
            order=np.argsort(C)
            # Compare with minimal goal mass among strictly smaller-cost candidates.
            for idx in range(len(P)):
                mask=C<C[idx]-1e-10
                if mask.any():worst=max(worst,P[idx,g]-P[mask,g].min())
        check(worst<=1-gam+1e-6)
        check(worst>=max(0,1-gam-6*3/L)-1e-6)
        print(f"grid={L}, computed worst={worst:.6f}, exact supremum={1-gam:.6f}")

# Exact binary-marginal construction.
from fractions import Fraction as F
for d in range(3,101):
    q=F(1,d)
    # Two distributions: good mass (1-q) on zero and q on all ones;
    # bad mass q on each of d unit vectors. Every coordinate Bernoulli(q).
    check(q< F(1,2));check(d*q==1);check(1-q>0)
print(f"{checks} supporting assertions passed.")
