"""Numerical checks of selected analytic inequalities and finite formulas.
The exact capacity theorem is proved analytically, not inferred from plots.
"""
import numpy as np
from scipy.special import ndtr
from itertools import product
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

rng=np.random.default_rng(20261226)
def fro2(x):return float(np.sum(x*x))
def contraction(n,norm):
    x=rng.normal(size=(n,n))
    return x*(norm/np.linalg.svd(x,compute_uv=False)[0])

# Nonnormal operators: the first block is pure background; two arbitrary
# independent nonsymmetric contractions model low and high residual degrees.
# Use frames both close to optimal and far from optimal.
nchecks=0;sel_count=0;noncomm=0;max_violation=0.
for d in [1,2,4,8,16]:
    for _ in range(120):
        n=5*d; ecount=3
        R=rng.normal(size=(4*d,d))*10**rng.uniform(-3,1)
        F=np.linalg.qr(np.vstack([np.eye(d),R]))[0]
        if _%3==0:F=np.linalg.qr(rng.normal(size=(n,d)))[0]
        m=int(rng.integers(1,6))
        E1=fro2(F[d:]); H=F[3*d:]; EH=fro2(H)
        Cs=[];bad=[];cache=[]
        for e in range(ecount):
            a=rng.uniform(.25,.95);rho=rng.uniform(0,a*.97);r=max(a*a,rho)
            highnorm=a**(m+1)
            # upper-bound high operator also by r
            T=np.zeros((n,n));T[:d,:d]=a*np.eye(d)
            T[d:3*d,d:3*d]=contraction(2*d,r)
            T[3*d:,3*d:]=contraction(2*d,min(r,highnorm))
            TF=T@F; C=F.T@TF
            U,s,V=np.linalg.svd(C)
            eps=a*rng.uniform(.01,.5)
            bad.append(U[:,s<a-eps]);Cs.append(C)
            pa=d*a*a-fro2(C);struct=d*a*a-fro2(TF);defect=fro2(TF-F@C)
            assert abs(pa-struct-defect)<1e-10
            assert struct+1e-10>=(a*a-r*r)*E1
            assert struct+1e-10>=(a*a-highnorm**2)*EH
            assert sum(s<a-eps)<=pa/(a*a-(a-eps)**2)+1e-8
            cache.append((a,r,eps,highnorm,pa,struct,defect,C))
            nchecks+=1
        joined=np.concatenate(bad,axis=1)
        U,s,V=np.linalg.svd(joined,full_matrices=True)
        rank=int(sum(s>1e-10));G=U[:,rank:]
        b=d-G.shape[1];Eg=fro2(H@G)
        assert b<=sum(x.shape[1] for x in bad)
        assert b<=sum(pa/(a*a-(a-eps)**2) for a,r,eps,h,pa,struct,defect,C in cache)+1e-8
        delta=rng.uniform(.05,.95)
        for a,r,eps,h,pa,struct,defect,C in cache:
            lower=(a*a-h*h+(1-delta)*(a-eps)**2)*Eg-h*h*E1/delta
            assert pa+1e-10>=lower
            max_violation=max(max_violation,lower-pa)
            sel_count+=1
        if d>=2 and fro2(Cs[0]@Cs[1]-Cs[1]@Cs[0])>1e-16:noncomm+=1
print('nonnormal multi-context compression checks',nchecks,'common-space bounds',sel_count,'noncommuting sample ensembles',noncomm,'max violation',max_violation)

# Matched-noise Gaussian entropy bound check: exact linear code model.
# H=Tf/a, tilde H=H+eta N. Information and conditional MMSE computed by
# Schur complements, and entropy lower bound tested with its exact KL.
count=0;gapmin=1e9
for d in [1,2,4,8,12]:
    for _ in range(100):
        a,b=.8,.55
        # row-orthonormal with a random singular mass on task subspace
        theta=rng.uniform(0,np.pi/2,size=d)
        Q=np.linalg.qr(rng.normal(size=(d,d)))[0]
        U=Q@np.diag(np.cos(theta));V=Q@np.diag(np.sin(theta))
        sigma=10**rng.uniform(-3,-.05);eta=sigma*sigma
        I=np.eye(d);AA=U@U.T;BB=V@V.T
        assert np.max(abs(AA+BB-I))<1e-10
        Wcov=(1+sigma*sigma)*I
        WG=AA+sigma*sigma*I
        rate=.5*(d*np.log1p(sigma*sigma)-np.linalg.slogdet(WG)[1])/d
        Hcov=AA+(b/a)**2*BB
        HC=AA+(b/a)*BB
        mmse=np.trace(Hcov-HC@HC.T/(1+sigma*sigma))/d
        HtildeB=AA+eta*eta*I
        HtildeBW=HtildeB-AA@np.linalg.solve(WG,AA)
        hHB=.5*(d*np.log(2*np.pi*np.e)+np.linalg.slogdet(HtildeB)[1])
        hHBW=.5*(d*np.log(2*np.pi*np.e)+np.linalg.slogdet(HtildeBW)[1])
        info=hHB-hHBW
        cap=.5*d*np.log1p(sigma**-2)-d*rate
        assert info<=cap+2e-6
        bound=np.exp(2*(hHB-cap)/d)/(2*np.pi*np.e)-eta**2
        assert mmse>=bound-2e-9,(d,sigma,mmse,bound)
        # Exact observation entropy identity and affine matched-noise price.
        C=a*AA+b*BB
        pa=a*a-fro2(C)/d
        pl=a*a-fro2(C)/d/(1+sigma*sigma)
        assert abs(pl-(pa+a*a*sigma*sigma)/(1+sigma*sigma))<1e-12
        gapmin=min(gapmin,mmse-bound);count+=1
print('matched-noise Gaussian conditional entropy/MMSE checks',count,'minimum converse slack',gapmin)

# Exact finite-width rigidity formula. Construct a symmetric contraction
# with prescribed eigenvalues and constant protected diagonal via Givens rotations.
def const_diagonal(eigs):
    S=np.diag(eigs.copy());d=len(eigs);target=sum(eigs)/d
    G=np.eye(d)
    for i in range(d-1):
        # find low and high in residual coordinates; permute low to row i
        p=i+int(np.argmin(np.diag(S)[i:]));q=i+int(np.argmax(np.diag(S)[i:]))
        if abs(S[p,p]-target)<1e-12 and abs(S[q,q]-target)<1e-12:break
        if p!=i:
            J=np.eye(d);J[[p,i]]=J[[i,p]];S=J@S@J.T;G=J@G
            if q==i:q=p
        if abs(S[i,i]-target)<1e-12:continue
        from scipy.optimize import brentq
        x,y,c=S[i,i],S[q,q],S[i,q]
        th=brentq(lambda th:x*np.cos(th)**2+y*np.sin(th)**2+2*c*np.cos(th)*np.sin(th)-target,0,np.pi/2,xtol=1e-14)
        J=np.eye(d);J[i,i]=J[q,q]=np.cos(th);J[i,q]=np.sin(th);J[q,i]=-np.sin(th)
        S=J@S@J.T;G=J@G
    return (S+S.T)/2
count=0;maxerr=0.
for d in [1,2,3,5,8,17,32]:
    for _ in range(50):
        w=rng.dirichlet(np.ones(4));a=rng.uniform(.3,.96,4);b=a*rng.uniform(.1,.99,4)
        sig=rng.uniform(.0,.5);noisy=np.array([0,0,1,1])
        coeff=w/(1+sig*sig)**noisy
        A=np.sum(coeff*2*a*(a-b));B=np.sum(coeff*(a-b)**2)
        k=int(rng.integers(1,d+1));s=rng.uniform(0,1)
        n=k*s;l=int(n);t=n-l
        eig=np.r_[np.ones(l),[t] if t>0 else [],np.zeros(k-l-(t>0))]
        S=const_diagonal(eig)
        maxerr=max(maxerr,np.max(abs(np.diag(S)-s)))
        assert np.max(abs(np.diag(S)-s))<1e-9
        Sfull=np.zeros((d,d));Sfull[:k,:k]=S
        ev,Q=np.linalg.eigh(Sfull);ev=np.clip(ev,0,1)
        V=Q@np.diag(np.sqrt(ev))@Q.T
        U=Q@np.diag(np.sqrt(1-ev))@Q.T
        assert fro2(U@U.T+V@V.T-np.eye(d))<1e-19
        actual=sum(coeff[e]*(d*a[e]**2-fro2(a[e]*U@U.T+b[e]*V@V.T))/d for e in range(4))
        formula=(l*(A-B)+A*t-B*t*t)/d
        assert abs(actual-formula)<1e-9
        # Every admissible eigenvalue vector with at least k*s mass has higher price.
        vals=rng.uniform(s,1,d)
        assert vals.sum()>=k*s-1e-12
        assert np.mean(A*vals-B*vals*vals)>=formula-1e-12
        count+=1
print('finite-width nonexpansive price attainability checks',count,'max diagonal error',maxerr)

# Universal info envelope and coefficient examples (theory only).
a=np.array([.8,.7,.5,.4]);b=np.array([.6,.5,.3,.2]);w=np.ones(4)/4
nu=np.array([0,0,1,1]);c=np.array([1,2,2,2])
Gamma=np.dot(w,c*a*a);N=np.dot(w,nu*a*a)
R=np.linspace(0,1.3,101);price=Gamma*np.expm1(2*R)
lams=np.linspace(0,2,101)
with open('capacity_curve.csv','w') as f:
    wr=csv.writer(f);wr.writerow(['rate_nats','required_scaled_excess','Gamma','noise_floor_coefficient'])
    wr.writerows((r,p,Gamma,N) for r,p in zip(R,price))
sigma=np.geomspace(.008,.5,90);ta=.1;beta=.6;d=256
s=(1+sigma*sigma)*np.sin(np.pi*ta)**2/(beta**2)
# R(D) for Gaussian future sign task, independent quadrature formula
from scipy.special import roots_hermitenorm
from scipy.optimize import brentq
z,ww=roots_hermitenorm(384);ww/=np.sqrt(2*np.pi)
m=2*ndtr(beta*z/np.sqrt(1-beta*beta))-1
theta=brentq(lambda x:np.dot(ww,m*np.tanh(x*m))-2*ta,0,100)
rate=2*ta*theta-np.dot(ww,np.logaddexp(theta*m,-theta*m)-np.log(2))
general=Gamma*np.expm1(2*rate)*sigma*sigma
rigid=[]
for st,sg in zip(s,sigma):
    coeff=w/(1+sg*sg)**nu
    A=np.sum(2*coeff*a*(a-b));B=np.sum(coeff*(a-b)**2)
    l=int(d*st);t=d*st-l
    rigid.append((l*(A-B)+A*t-B*t*t)/d)
rigid=np.array(rigid)
with open('rigidity_curve.csv','w') as f:
    wr=csv.writer(f);wr.writerow(['sigma','scaled_limit_expression_unrestricted','exact_linear_rigid_price_d256'])
    wr.writerows(zip(sigma,general,rigid))
fig,axs=plt.subplots(1,2,figsize=(11,4.0))
g1=np.dot(w,a*a);g2=2*g1
for G,ll in [(g1,'all clean unrestricted'),(Gamma,'mixed head types'),(g2,'all affine or matched noisy')]:
    axs[0].plot(lams,.5*np.log1p(lams/G),label=ll,lw=2)
axs[0].set(xlabel='Allowed normalized excess $\\lambda$',ylabel='Information / task (nats)',title='Exact joint-limit capacity')
axs[0].grid(alpha=.25);axs[0].legend(fontsize=8)
axs[1].loglog(sigma,general,label='joint-limit price expression',lw=2)
axs[1].loglog(sigma,rigid,label='nonexpansive exact price, d=256',lw=2)
axs[1].set(xlabel='Deployment noise $\\sigma$',ylabel='Excess prediction loss',title='Architectural rigidity barrier')
axs[1].grid(alpha=.25,which='both');axs[1].legend(fontsize=8)
fig.tight_layout();fig.savefig('capacity_checks.pdf');fig.savefig('capacity_checks.png',dpi=180)
print('example Gamma',Gamma,'noise floor coefficient',N,'rate at tau=.1',rate)
print('All checks passed.')
