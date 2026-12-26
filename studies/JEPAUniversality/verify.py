#!/usr/bin/env python3
"""Deterministic supporting checks; not a proof or neural-training experiment."""
import os
os.environ.setdefault("MPLCONFIGDIR","/tmp/jepa-universality-mpl")
import numpy as np
import scipy
from scipy.special import logsumexp, roots_hermitenorm, gammaln
from scipy.stats import poisson, binom
from scipy.integrate import quad, cumulative_trapezoid, trapezoid
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
import math,csv
ROOT=Path(__file__).resolve().parent
rng=np.random.default_rng(73260)
# Exact normalized Charlier generating series: recurrence using N and theta.
def charlier(n,theta,k):
    n=np.asarray(n,float); c=[np.ones_like(n), n-theta]
    for j in range(1,k): c.append((n-theta-j)*c[-1]-theta*j*c[-2])
    return np.stack([v/math.sqrt(theta**j*math.factorial(j)) for j,v in enumerate(c[:k+1])],axis=1)
num=0; max_orth=0.; max_eig=0.; max_rev=0.
for theta in [.35,1.,2.,5.,12.]:
    n=np.arange(int(poisson.ppf(1-1e-15,theta))+30)
    p=poisson.pmf(n,theta); p/=p.sum(); C=charlier(n,theta,6)
    err=np.max(np.abs(C.T@(p[:,None]*C)-np.eye(7))); max_orth=max(max_orth,err)
    assert err<2e-9; num+=1
    for a in [.2,.55,.8,.95]:
        T=np.zeros((len(n),len(n)))
        for i in n:
            T[i,:]=np.convolve(binom.pmf(np.arange(i+1),i,a),poisson.pmf(n,theta*(1-a)))[:len(n)]
        err=np.max(np.sqrt(np.sum(p[:,None]*(T@C-C*a**np.arange(7))**2,axis=0)))
        rev=np.max(np.abs(p[:,None]*T-(p[:,None]*T).T))
        max_eig=max(max_eig,err);max_rev=max(max_rev,rev);num+=2
        assert err<2e-8 and rev<2e-12
print(f'Poisson Charlier orthogonality / thinning eigenvalues / reversibility: {num} checks; max errors {max_orth:.3e}, {max_eig:.3e}, {max_rev:.3e}')
# Uniformly curved non-Gaussian family: V(x)=x²/2+k*cos(x)+l*sin(x);
# standardization preserves bounds and gives mean zero, variance one.
stein_num=0; max_stein=0.; max_var_gap=0.
for k,l in [(0,0),(.3,0),(-.45,0),(.25,.35),(-.3,.4),(.1,-.6)]:
    V=lambda x:x*x/2+k*np.cos(x)+l*np.sin(x)
    Z=quad(lambda x:np.exp(-V(x)),-15,15,epsabs=1e-13)[0]
    mean=quad(lambda x:x*np.exp(-V(x))/Z,-15,15,epsabs=1e-13)[0]
    sd=math.sqrt(quad(lambda x:(x-mean)**2*np.exp(-V(x))/Z,-15,15,epsabs=1e-13)[0])
    p=lambda x:sd*np.exp(-V(sd*x+mean))/Z
    m=sd**2*(1-math.hypot(k,l)); M=sd**2*(1+math.hypot(k,l))
    def tau(x):
        if x>=0:return quad(lambda y:y*p(y),x,16,epsabs=1e-15)[0]/p(x)
        return -quad(lambda y:y*p(y),-16,x,epsabs=1e-15)[0]/p(x)
    tt=np.array([tau(x) for x in np.linspace(-4,4,81)])
    assert tt.min()>=1/M-1e-8 and tt.max()<=1/m+1e-8;stein_num+=81
    for freq in [.3,.8,1.5,2.7]:
        g=lambda x:np.sin(freq*x)
        gp=lambda x:freq*np.cos(freq*x)
        lhs=quad(lambda x:x*g(x)*p(x),-12,12,epsabs=1e-11)[0]
        rhs=quad(lambda x:tau(x)*gp(x)*p(x),-10,10,epsabs=1e-10)[0]
        err=abs(lhs-rhs); max_stein=max(max_stein,err); assert err<2e-8
        var=quad(lambda x:g(x)**2*p(x),-12,12)[0]-quad(lambda x:g(x)*p(x),-12,12)[0]**2
        en=quad(lambda x:tau(x)*gp(x)**2*p(x),-10,10,epsabs=1e-10)[0]
        assert en+2e-8>=var;max_var_gap=max(max_var_gap,var-en);stein_num+=2
print(f'Non-Gaussian Stein-kernel bounds, integration by parts and weighted Poincare: {stein_num}; maximum identity error {max_stein:.3e}')
# De Bruijn finite-interval identity and relative-Fisher estimates in non-Gaussian
# 1-D using deterministic convolution quadrature. We check exact score identity.
x=np.linspace(-9,9,1401); y=x; dx=x[1]-x[0]
ent_num=0; max_score=0.; max_heat=0.
for k in [-.4,.0,.4]:
    V=x*x/2+k*np.cos(x); p=np.exp(-V);p/=trapezoid(p,x)
    rho=-x+k*np.sin(x)
    for freq in [1.0,3.0,7.0]:
      for amp in [.015,.06]:
        u=amp*np.sin(freq*x); du=amp*freq*np.cos(freq*x)
        Au=trapezoid(p*u*u,x); Bu=trapezoid(p*du*du,x)
        def eval_s(s):
            Y=y[:,None]
            r=Y-x[None,:]-u[None,:]; r0=Y-x[None,:]
            H=np.exp(-r*r/(2*s))/math.sqrt(2*math.pi*s)*p[None,:]*dx
            H0=np.exp(-r0*r0/(2*s))/math.sqrt(2*math.pi*s)*p[None,:]*dx
            py=H.sum(axis=1); q=H0.sum(axis=1); good=(py>1e-18)&(q>1e-18)
            sc=(H*(-r/s)).sum(axis=1)[good]/py[good]
            stein=(H*(rho[None,:]+du[None,:]*r/s)).sum(axis=1)[good]/py[good]
            ref=(H0*(-r0/s)).sum(axis=1)[good]/q[good]
            er=np.sqrt(trapezoid(py[good]*(sc-stein)**2,y[good]));D=trapezoid(py[good]*(np.log(py[good])-np.log(q[good])),y[good])
            I=trapezoid(py[good]*(sc-ref)**2,y[good])
            return D,I,er
        for s in [.025,.09]:
            D,I,er=eval_s(s);d1=eval_s(s*1.002)[0];d0=eval_s(s*.998)[0]
            diff=abs((d1-d0)/(.004*s)+I/2);max_heat=max(max_heat,diff);max_score=max(max_score,er)
            assert er<5e-8 and diff<2e-5 and D<=Au/(2*s)+1e-8;ent_num+=3
print(f'Finite-time relative entropy, Stein score and heat derivative: {ent_num}; maximum score {max_score:.3e}, heat {max_heat:.3e}')
# Mixture differential entropy and posterior variance by Gauss-Hermite quadrature.
nodes,weights=roots_hermitenorm(96); weights=weights/math.sqrt(2*math.pi)
def mix_stats(theta,c,noise):
    n=np.arange(int(poisson.ppf(1-1e-15,theta))+16)
    p=poisson.pmf(n,theta)
    keep=p>1e-290;n=n[keep];p=p[keep];p/=p.sum();logp=np.log(p)
    X=(n-theta)/math.sqrt(theta)
    Y=c*X[:,None]+noise*nodes[None,:]
    logjoint=logp[None,None,:]-(Y[:,:,None]-c*X[None,None,:])**2/(2*noise**2)-math.log(noise*math.sqrt(2*math.pi))
    logden=logsumexp(logjoint,axis=2)
    post=np.exp(logjoint-logden[:,:,None]); mean=np.sum(post*X,axis=2)
    var=np.sum(post*(X[None,None,:]-mean[:,:,None])**2,axis=2)
    mass=p[:,None]*weights[None,:]
    return -np.sum(mass*logden),np.sum(mass*var)
a,b=.8,.6; curve=[]; num=0; max_short=0.
for theta in [.5,2.,7.]:
  for P in [.2,1.,3.]:
    for sigma in [.12,.07,.04,.02,.01,.005]:
        c=math.sqrt(1-P*sigma*sigma)
        hy,vw=mix_stats(theta,c,sigma*math.sqrt(1+P)); hc,_=mix_stats(theta,c,sigma)
        I=hy-hc; target=.5*math.log1p(P)
        _,vz=mix_stats(theta,c,sigma*math.sqrt(P))
        cleanprice=(a*a-b*b)*P+(a-b)**2*c*c*vz/sigma**2
        ap=(2*a*(a-b)*P-(a-b)**2*P*P*sigma*sigma)
        gaussian=.5*math.log1p(sigma*sigma*P/(c*c+sigma*sigma))
        assert -1e-6<=I<=target+1e-6;num+=1
        if sigma<=.01:
            assert abs(I-target)<1e-8
            assert abs(cleanprice-(a*a-b*b)*P)<1e-8
            assert abs(ap-2*a*(a-b)*P)<6e-5
            max_short=max(max_short,abs(I-target));num+=3
        curve.append((theta,P,sigma,I,target,gaussian,cleanprice,ap))
print(f'Poisson atomic versus Gaussian linear code: {num} checks; small-noise rate error {max_short:.3e}')
# Finite frame spectral inequalities for arbitrary positive spectral operators.
num=0; max_violation=0.
for j in range(400):
    d=rng.integers(2,9);n=4*d
    F,_=np.linalg.qr(rng.normal(size=(n,d)))
    ae=rng.uniform(.5,.95);be=rng.uniform(.1,ae-.02)
    eig=np.r_[np.full(d,ae),rng.uniform(0,ae,d),rng.uniform(0,be,2*d)]
    C=F.T@(eig[:,None]*F);EB=np.linalg.norm(F[2*d:])**2
    struct=ae*ae*d-np.linalg.norm(eig[:,None]*F)**2
    eps=.1*ae; ev,Q=np.linalg.eigh(C);Q=Q[:,ev>=ae-eps]
    EBg=np.linalg.norm(F[2*d:]@Q)**2
    lhs=ae*ae*d-np.linalg.norm(C)**2
    v=max((ae*ae-be*be)*EB-struct,(2*ae-eps)*(ae-be)*EBg-lhs)
    max_violation=max(max_violation,v);assert v<1e-10;num+=2
print(f'Atomic structural and good-space affine spectral bounds: {num} checks; max violation {max_violation:.3e}')
with (ROOT/'atomic_linear_curves.csv').open('w') as f:
    w=csv.writer(f);w.writerow(['poisson_mean','P','sigma','poisson_rate','capacity','gaussian_linear_rate','poisson_clean_price','poisson_affine_price']);w.writerows(curve)
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':130})
fig,ax=plt.subplots(1,2,figsize=(9.8,3.7),layout='constrained')
R=np.linspace(0,.7,181); p=np.expm1(2*R)
for label,coef,color,ls in [('Continuous, nonlinear clean',a*a,'#2f6b9c','-'),('Continuous, affine',2*a*a,'#2f6b9c','--'),('Atomic, nonlinear clean',a*a-b*b,'#ba6230','-'),('Atomic, affine',2*a*(a-b),'#ba6230','--')]:
    ax[0].plot(R,coef*p,color=color,linestyle=ls,label=label)
ax[0].set(xlabel='Information rate (nats/dimension)',ylabel='Excess loss / noise variance',title='A. Exact isospectral frontiers');ax[0].legend(fontsize=8,loc='upper left',frameon=False);ax[0].grid(alpha=.15)
rows=np.array([x for x in curve if x[0]==2. and x[1]==1.])
ax[1].semilogx(rows[:,2],rows[:,3],'o-',color='#ba6230',label='Poisson host, linear')
ax[1].semilogx(rows[:,2],rows[:,5],'s-',color='#2f6b9c',label='Gaussian host, linear')
ax[1].axhline(.5*math.log(2),color='gray',linestyle=':',label='Target capacity')
ax[1].invert_xaxis();ax[1].set(xlabel='Deployment noise (decreasing →)',ylabel='Information rate (nats/dimension)',title='B. Same nonexpansive encoder class');ax[1].legend(fontsize=8,frameon=False);ax[1].grid(alpha=.15)
fig.savefig(ROOT/'geometry_frontiers.pdf',bbox_inches='tight');fig.savefig(ROOT/'geometry_frontiers.png',dpi=220,bbox_inches='tight')
print('PASS: numerical checks, not formal verification; NumPy',np.__version__,'SciPy',scipy.__version__)
