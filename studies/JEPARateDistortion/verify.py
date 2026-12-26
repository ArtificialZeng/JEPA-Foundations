"""Numerical consistency checks for the sharp rate-distortion theorem.
They corroborate sub-lemmas and a feasible scalar code, not the general proof.
No GPU or external data. All logarithms are natural.
"""
import csv
import numpy as np
from scipy.special import ndtr, roots_hermitenorm, xlogy
from scipy.integrate import quad
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

rng=np.random.default_rng(20261226)

# One-letter Gaussian decision rate. Independent adaptive quadrature and
# Gaussian-Hermite quadrature. Convex conjugate formula vs direct MI.
z,w=roots_hermitenorm(384)
w=w/np.sqrt(2*np.pi)
def stable_logcosh(x):
    return np.logaddexp(x,-x)-np.log(2)
def sign_rate(beta,tau,method='gh'):
    def m(x): return 2*ndtr(beta*x/np.sqrt(1-beta**2))-1
    if method=='gh':
        vals=m(z)
        expect=lambda f: np.dot(w,f(vals))
    else:
        expect=lambda f: quad(lambda x: np.exp(-x*x/2)/np.sqrt(2*np.pi)*f(m(x)),-12,12,epsabs=2e-12,epsrel=2e-12,limit=300)[0]
    target=2*tau
    f=lambda t:expect(lambda a:a*np.tanh(t*a))-target
    hi=1.
    while f(hi)<0:hi*=2
    theta=brentq(f,0,hi,xtol=1e-13)
    R=theta*target-expect(lambda a:stable_logcosh(theta*a))
    def info(a):
        p=(1+np.tanh(theta*a))/2
        return np.log(2)+xlogy(p,p)+xlogy(1-p,1-p)
    direct=expect(info)
    assert abs(direct-R)<5e-11
    return R,theta
maxq=0
for beta in [.15,.3,.5,.6,.75,.9]:
    for frac in [.05,.2,.4,.6,.75]:
        tau=frac*np.arcsin(beta)/np.pi
        r1,t1=sign_rate(beta,tau,'gh');r2,t2=sign_rate(beta,tau,'quad')
        err=abs(r1-r2);maxq=max(maxq,err)
        assert err<2e-5,(beta,frac,err)
        assert 0<r2<np.log(2)
print('Gaussian sign rate: 30 dual vs direct / two-quadrature checks; maximum rate discrepancy',maxq)

# Exact finite-alphabet rate-distortion special case: fair bit observed
# perfectly with Hamming loss. Binary symmetric channel achieves log2-h(D).
for D in [.001,.01,.05,.1,.2,.4,.499]:
    R=np.log(2)+xlogy(D,D)+xlogy(1-D,1-D)
    theta=.5*np.log((1-D)/D)
    Rdual=theta*(1-2*D)-stable_logcosh(theta)
    assert abs(R-Rdual)<1e-12
print('fair-bit rate-distortion specialization: 7 checks')

# Dimension-free smoothed-host entropy lemma for affine perturbations:
# exact KL of N(b, (I+M)(I+M)^T+tI) relative to N(0,(1+t)I).
maxratio=0.
count=0
for k in [1,2,5,12]:
    for _ in range(90):
        scale=10**rng.uniform(-3,.5)
        M=scale*rng.normal(size=(k,k))/np.sqrt(k)
        if _%9==0: M=-np.eye(k) # noninvertible host is allowed
        b=scale*rng.normal(size=k)
        t=10**rng.uniform(-7,1)
        C=(np.eye(k)+M)@(np.eye(k)+M).T+t*np.eye(k)
        vals=np.linalg.eigvalsh(C)/(1+t)
        kl=.5*(np.sum(vals-1-np.log(vals))+b@b/(1+t))
        energy=np.sum(M*M)+b@b
        derivative=np.sum(M*M)
        exact_bound=.5*(energy/(1+t)+derivative*(np.log1p(1/t)-1/(1+t)))
        bound=.5*(energy+derivative*np.log1p(1/t))
        assert -1e-12<=kl<=exact_bound+1e-8 and exact_bound<=bound+1e-10
        maxratio=max(maxratio,kl/bound)
        count+=1
print('Gaussian entropy lemma: exact Gaussian KL cases',count,'max ratio to stated bound',maxratio)

# Spectral inequalities for random finite frames with negative allowed task
# spectrum and a high background-degree subspace. This tests the algebra
# independently of a learned encoder.
nchecks=0
for d in [1,2,4,8,16]:
    for _ in range(150):
        alpha=rng.uniform(.25,.95)
        rho=rng.uniform(0,alpha*.99)
        r=max(alpha**2,rho);m=int(rng.integers(1,6))
        low=rng.uniform(-r,r,size=2*d)
        high=rng.uniform(-alpha**(m+1),alpha**(m+1),size=3*d)
        lam=np.r_[np.full(d,alpha),low,high]
        F=np.linalg.qr(rng.normal(size=(6*d,d)))[0]
        C=F.T@(lam[:,None]*F)
        q,O=np.linalg.eigh(C);F=F@O
        E1=np.sum(F[d:]**2);EH=np.sum(F[3*d:]**2)
        pa=d*alpha**2-np.sum(q*q)
        pn=d*alpha**2-np.sum((lam[:,None]*F)**2)
        cut=rng.uniform(0,alpha);good=q>=alpha-cut
        bad=np.sum(~good);EHg=np.sum(F[3*d:,good]**2)
        assert pa+1e-10>=(alpha-r)**2*E1
        assert pn+1e-10>=(alpha**2-r**2)*E1
        assert pa+1e-10>=(alpha-r)*cut*bad
        assert pa+1e-10>=(2*alpha-cut)*(alpha-alpha**(m+1))*EHg
        assert pn+1e-10>=(alpha**2-alpha**(2*(m+1)))*EH
        assert pa+1e-10>=pn
        nchecks+=1
print('finite Hermite-style compression inequality checks:',nchecks)

# Check exact modulo-lattice algebra with a finite scalar cell, gamma=P/(1+P),
# and use numerical quadrature for the additive torus achievable-rate bound.
def wrap(x,L): return (x+L/2)%L-L/2
for P in [.01,.1,1,5,10]:
    L=np.sqrt(12*P);gamma=P/(1+P)
    for sigma in [.3,.1,.01]:
        A,N=rng.normal(size=(2,1000));v=rng.uniform(-L/2,L/2,len(A))
        x=wrap(v-gamma*A/sigma,L)
        W=A+sigma*(x+N)
        e=wrap(wrap(gamma*W/sigma,L)-wrap(v+(gamma-1)*x+gamma*N,L),L)
        assert np.max(abs(e))<1e-10
print('host-side modulo identity checks: 15000 samples')

# Exact Fourier representation of scalar r=wrap(v-A/sigma,L) with
# v=sign(B)*L/4, fair bit B, AR Gaussian host. B stationary pair correlation
# kappa (B transition reversible). Fourier tails here negligible since
# sigma<=.65 and host correlation<=.8, verified by comparison of N=48,96.
def scalar_code(alpha,kappa,sigma,L,N=96):
    n=np.arange(1,N+1,dtype=float);k=2*np.pi*n/L
    coef=(-1.)**(n+1)*L/(np.pi*n)
    a=k/sigma
    cos=np.cos(n*np.pi/2);sin=np.sin(n*np.pi/2)
    er2=L**2/12+np.sum(((-1.)**n)*L**2/(np.pi**2*n*n)*cos*np.exp(-a*a/2))
    ear=-np.sum(coef*a*cos*np.exp(-a*a/2))
    def cross(corr,bitcorr):
        c0=np.outer(cos,cos);s0=np.outer(sin,sin)
        expo0=np.exp(-.5*(a[:,None]**2+a[None,:]**2-2*corr*np.outer(a,a)))
        expo1=np.exp(-.5*(a[:,None]**2+a[None,:]**2+2*corr*np.outer(a,a)))
        return .5*np.sum(np.outer(coef,coef)*((c0+bitcorr*s0)*expo0-(c0-bitcorr*s0)*expo1))
    v=1+2*sigma*ear+sigma*sigma*er2
    # Residual projection subtracts the A-linear component. Use stable
    # defect formulas rather than subtracting nearly equal risk constants.
    renergy=sigma*sigma*(er2-ear*ear)/v
    rtc=sigma*sigma*(cross(alpha,kappa)-alpha*ear*ear)/v
    rt2=sigma*sigma*(cross(alpha*alpha,kappa*kappa)-alpha*alpha*ear*ear)/v
    delta=alpha*renergy-rtc
    q=alpha-delta
    pa=(alpha+q)*delta
    pn=alpha*alpha*renergy-rt2 # full-state lower envelope; injective approx approaches
    # Nearest torus-message sign decoding, noise std sqrt(v) after undo whitening.
    # Error for v=L/4 is in alternating arcs of distances [L/4+jL,3L/4+jL]
    # from 0, plus symmetric intervals. Formula with both sides.
    sd=np.sqrt(v)
    err=sum(ndtr((3*L/4+j*L)/sd)-ndtr((L/4+j*L)/sd) for j in range(-10,11))
    return np.array([pa/sigma**2,pn/sigma**2,err,renergy/sigma**2,rtc/sigma**2,rt2/sigma**2])

alpha=.8;kappa=.5;L=8.
sigmas=np.array([.65,.5,.4,.35,.3,.25,.2,.15,.1,.075,.05,.025,.01])
rows=[]
for sig in sigmas:
    q1=scalar_code(alpha,kappa,sig,L,48);q2=scalar_code(alpha,kappa,sig,L,96)
    assert np.max(abs(q1-q2))<1e-10
    assert q2[0]>=q2[1]-1e-12>=-1e-12
    rows.append([sig,*q2])
rows=np.array(rows)
P=L*L/12
assert abs(rows[-1,1]-2*alpha*alpha*P)<.02
assert abs(rows[-1,2]-alpha*alpha*P)<.02
assert rows[-1,3]<.046
print('scalar Fourier feasible code: 13 noise values; smallest sigma row',rows[-1].tolist())
print('scalar displacement limits affine / full-state:',2*alpha*alpha*P,alpha*alpha*P)
print('For a fair-bit Hamming risk 0.05, optimal joint affine coefficient:',
      2*alpha*alpha*np.expm1(2*(np.log(2)+xlogy(.05,.05)+xlogy(.95,.95))))

# Plot conjecture's exact proposed constant at representative parameters.
alpha=.8;beta=.6;taus=np.linspace(.002,.97*np.arcsin(beta)/np.pi,90)
rate=np.array([sign_rate(beta,t,'quad')[0] for t in taus])
La=2*alpha*alpha*np.expm1(2*rate)
with open('gaussian_price.csv','w') as f:
    writer=csv.writer(f);writer.writerow(['alpha','beta','tau','rate_nats','affine_limit','nonlinear_limit'])
    writer.writerows((alpha,beta,t,r,l,l/2) for t,r,l in zip(taus,rate,La))
with open('scalar_modulo.csv','w') as f:
    writer=csv.writer(f);writer.writerow(['sigma','scaled_affine','scaled_full_state_envelope','decision_error','scaled_residual_energy','scaled_r_T_r','scaled_r_T2_r'])
    writer.writerows(rows)

fig,ax=plt.subplots(1,2,figsize=(10.5,4))
ax[0].plot(taus,La,label='affine head',lw=2)
ax[0].plot(taus,La/2,label='unrestricted clean head',lw=2)
ax[0].set(xlabel='Required gain over chance $\\tau$',ylabel='Limit price / $\\sigma^2$',title='Joint-price law (Gaussian sign task)')
ax[0].grid(alpha=.25);ax[0].legend(fontsize=8)
ax[1].semilogx(rows[:,0],rows[:,1],'o-',label='scalar modulo, affine')
ax[1].semilogx(rows[:,0],rows[:,2],'s-',label='scalar full-state envelope')
ax[1].axhline(2*alpha**2*P,ls='--',color='C0',alpha=.7)
ax[1].axhline(alpha**2*P,ls='--',color='C1',alpha=.7)
ax[1].set(xlabel='Deployment noise $\\sigma$',ylabel='Excess / $\\sigma^2$',title='Feasible scalar code (not optimal)')
ax[1].grid(alpha=.25);ax[1].legend(fontsize=8)
fig.tight_layout();fig.savefig('price_checks.pdf');fig.savefig('price_checks.png',dpi=180)
print('All checks passed.')
