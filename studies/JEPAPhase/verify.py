"""Reproduce the phase-boundary and gauge calculations in the manuscript.
Python 3; numpy, scipy, matplotlib. No training or external data.
"""
import numpy as np
from scipy.integrate import quad
from numpy.polynomial.hermite import hermgauss
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
import csv
D=Path(__file__).resolve().parent

def field(z):
    x,y=z[...,0],z[...,1]
    return np.stack((x*y,1-x*x),axis=-1)

def flow(z,t,steps=40):
    z=z.copy(); dt=t/steps
    for _ in range(steps):
        k1=field(z);k2=field(z+dt*k1/2);k3=field(z+dt*k2/2);k4=field(z+dt*k3)
        z+=dt*(k1+2*k2+2*k3+k4)/6
    return z

def grid(n):
    x,w=hermgauss(n);x=x*np.sqrt(2);w=w/np.sqrt(np.pi)
    z=np.stack(np.meshgrid(x,x,indexing='ij'),axis=-1).reshape(-1,2)
    w=(w[:,None]*w[None,:]).ravel()
    return z,w

def conditional(z,w,r,t):
    y=r*z[:,None,:]+np.sqrt(1-r*r)*z[None,:,:]
    hy=flow(y,t)
    return np.einsum('j,ijk->ik',w,hy)

def gain(n,t,r=.8):
    z,w=grid(n)
    plus=conditional(z,w,r,t);minus=conditional(z,w,-r,t)
    rows=[]
    for p in [.05,.10,.20,.5,.8,.9,.95,1.]:
        m=r*(2*p-1);q=r*r
        mean=p*plus+(1-p)*minus
        val=np.sum(w[:,None]*mean**2)-2*m*m
        rows.append((p,m,q,t,n,val,3*(q*q-m*m)*t*t))
    return rows

def gauge_coeff(k):
    # gamma(shape=2,scale=1) weighted radial distribution
    def phase(t): return 2*np.pi*k*(1-(1+t)*np.exp(-t))
    re=quad(lambda t:t*np.exp(-t)*np.cos(phase(t)),0,np.inf,epsabs=1e-10,limit=500)[0]
    im=quad(lambda t:t*np.exp(-t)*np.sin(phase(t)),0,np.inf,epsabs=1e-10,limit=500)[0]
    return re+1j*im

rows=[]
for n in [16,24]:
    for t in [.015,.035,.07]:
        rows.extend(gain(n,t))
with open(D/'phase_checks.csv','w',newline='') as f:
    wr=csv.writer(f);wr.writerow(['p','mu1','mu2','flow_time','quadrature_order','prediction_gain','quadratic_asymptotic']);wr.writerows(rows)

small=[r for r in rows if r[3]==.015 and r[4]==24 and abs(r[-1])>1e-12]
max_relative=max(abs(r[-2]/r[-1]-1) for r in small)
convergence=max(abs(a[-2]-b[-2]) for a,b in zip(rows[:24],rows[24:]))
print('Maximum relative discrepancy from leading term at t=.015:',max_relative)
print('Max 16 vs 24-node gain discrepancy:',convergence)
assert max_relative<0.015
assert convergence<1e-6
for p,m,q,t,n,v,asym in rows:
    if abs(m)<q-1e-8: assert v>0
    if abs(m)>q+1e-8: assert v<0
    if abs(abs(m)-q)<1e-8: assert v<=1e-8
z,w=grid(24)
for t in [.015,.035,.07]:
    hz=flow(z,t)
    mean=(w[:,None]*hz).sum(0)
    cov=(hz*w[:,None]).T@hz
    print('flow t=',t,'max mean abs=',max(abs(mean)),'cov max deviation=',max(abs(cov-np.eye(2)).ravel()))
    assert np.max(abs(mean))<1e-7 and np.max(abs(cov-np.eye(2)))<1e-7
N=10
M=np.array([[abs(gauge_coeff(i-j))**2 for j in range(N)] for i in range(N)])
print('Gauge normalized linear R2 off-diagonal maximum:',np.max(M-np.diag(np.diag(M))))
assert np.max(abs(M-np.eye(N)))<1e-14
np.savetxt(D/'gauge_R2.csv',M,delimiter=',',fmt='%.12g')
p=np.linspace(0,1,1000);r=.8
fig,ax=plt.subplots(1,3,figsize=(11.5,3.55),layout='constrained')
margin=(r*(2*p-1))**2-r**4
ax[0].plot(p,margin,color='#144b82',lw=2)
ax[0].fill_between(p,margin,0,where=margin>=0,color='#16805c',alpha=.15)
ax[0].fill_between(p,margin,0,where=margin<0,color='#c14535',alpha=.16)
ax[0].axhline(0,color='k',lw=.8);ax[0].set(xlabel='P(R=+0.8)',ylabel='Spectral margin',title='a. Exact phase boundary')
for t,c in zip([.015,.035,.07],['#144b82','#548c64','#bf4e30']):
    rr=[x for x in rows if x[3]==t and x[4]==24]
    ax[1].plot([x[0] for x in rr],[x[-2]/t**2 for x in rr],'o-',label=f't={t:g}',c=c,ms=3)
ax[1].plot(p,3*(r**4-(r*(2*p-1))**2),'k--',lw=1,label='leading term')
ax[1].axhline(0,color='gray',lw=.8);ax[1].set(xlabel='P(R=+0.8)',ylabel='Prediction gain / t²',title='b. Gaussian-preserving flow');ax[1].legend(fontsize=7)
im=ax[2].imshow(M,vmin=0,vmax=1,cmap='viridis')
ax[2].set(xlabel='True gauge index',ylabel='Learned gauge index',title='c. Pairwise linear $R^2$')
fig.colorbar(im,ax=ax[2],shrink=.8);fig.savefig(D/'phase_gauge.pdf');fig.savefig(D/'phase_gauge.png',dpi=200)
print('PASS: phase signs, quadrature agreement, Gaussian moment checks, gauge orthogonality.')
