"""Numerical checks of explicit examples and anchor bound in the extension.
No training, external data, or model weights. All quadrature is deterministic.
"""
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.special import ndtri
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import csv
D=Path(__file__).parent

def anchor_formula(L,n):
    if L==0:return 0.
    if L<=np.pi*n:
        return .5-n*np.sin(L/n)/(2*L)
    return 1-n*np.pi/(2*L)

def anchor_bound(s,L):
    s=np.sort(np.asarray(s)); mids=(s[:-1]+s[1:])/2
    halves=np.r_[s[0],np.diff(s)/2,np.diff(s)/2,1-s[-1]]
    return sum(quad(lambda t:np.sin(min(L*t,np.pi/2))**2,0,x,epsabs=1e-12)[0] for x in halves)

rng=np.random.default_rng(42)
rows=[]
for L in [0.2,2,7,20,50]:
    for n in [1,2,4,8,16]:
        s=(np.arange(n)+.5)/n; exact=anchor_formula(L,n)
        actual=anchor_bound(s,L)
        assert abs(actual-exact)<2e-8, (L,n,actual,exact)
        irregular=[anchor_bound(rng.uniform(0,1,n),L) for _ in range(50)]
        assert min(irregular)>=exact-2e-8
        rows.append((L,n,exact,actual,min(irregular)))
with open(D/'anchor_checks.csv','w',newline='') as f:
    w=csv.writer(f);w.writerow(['L','n','formula','quadrature','random_best_of_50']);w.writerows(rows)

# Smooth radial kernel: psi = 2 exp(-u)-1. u Exp(1), so V=1-exp(-u) uniform.
psi_mean=quad(lambda u:(2*np.exp(-u)-1)*np.exp(-u),0,np.inf)[0]
psi_var=quad(lambda u:(2*np.exp(-u)-1)**2*np.exp(-u),0,np.inf)[0]
corr=quad(lambda z:(1-2*z)*ndtri(z),0,1,epsabs=1e-11)[0]
assert abs(psi_mean)<1e-12 and abs(psi_var-1/3)<1e-12
assert abs(corr+1/np.sqrt(np.pi))<1e-9
alpha=.8;gain=alpha**2*corr**2*psi_var
assert abs(gain-alpha**2/(3*np.pi))<1e-9
print('Smooth kernel: psi mean',psi_mean,'variance',psi_var,'Gaussianized radius correlation',corr,'gain at action .8',gain)

# Action algebra example: two coordinate-selection Gaussian AR operators.
# Hermite basis degrees 1..8. P1 acts on x1-only, P2 on x2-only.
r=.7
exps=[(i,j) for i in range(9) for j in range(9-i) if i+j>0]
diag1=np.array([r**i if j==0 else 0 for i,j in exps])
diag2=np.array([r**j if i==0 else 0 for i,j in exps])
C=(diag1+diag2)/r
assert np.sum(np.isclose(C,1))==2
gap=np.min(np.abs(1-C[~np.isclose(C,1)]))
assert abs(gap-(1-r))<1e-12
hs_sq=2/(1-r*r)
print('Two singular heads: dimension Fix(C)=2, gamma=',gap,'HS squared exact=',hs_sq)

# Vector-only certificate: M1, M2 both have second row zero, yet G=r^2 I.
M1=r*np.array([[1.,0.],[0.,0.]])
M2=r*np.array([[0.,1.],[0.,0.]])
G=M1.T@M1+M2.T@M2
L1=np.linalg.solve(G,M1.T); L2=np.linalg.solve(G,M2.T)
assert np.allclose(L1@M1+L2@M2,np.eye(2))
P1=np.diag(diag1)
P2=np.zeros_like(P1)
for k in range(1,9):
    P2[exps.index((0,k)),exps.index((k,0))]=r**k
Cvec=np.kron(L1,P1)+np.kron(L2,P2)
S=np.linalg.svd(np.eye(Cvec.shape[0])-Cvec,compute_uv=False)
assert np.sum(S<1e-10)==1
expect=np.zeros(Cvec.shape[0]); expect[exps.index((1,0))]=1;expect[len(exps)+exps.index((0,1))]=1
assert np.linalg.norm(Cvec@expect-expect)<1e-12
print('Vector-only certificate: G=',G.tolist(),'Fix(Cvec) dimension=1; recovered scalar dictionary dimension=2')

# Finite truncation of the essential-spectrum boundary construction.
# Alpha = .5, one strong eigenvector of .9, tail approaches .5 from below.
# For d=2, two weak directions and a tiny component in the strong direction.
alpha=.5; top=.9
Ns=[10,20,50,100,200,500,1000,2000]
tail=[]
for k in Ns:
    va=alpha-1/(k+3);vb=alpha-1/(k+4)
    t=(2*alpha-va-vb)/(top-va)
    energy=(t*top+(1-t)*va+vb)/2
    assert abs(energy-alpha)<1e-12 and 0<=t<=1
    tail.append((k,t/2,energy))
np.savetxt(D/'essential_boundary.csv',np.array(tail),delimiter=',',header='tail_index,linear_R2_in_strong_direction,average_energy',comments='')
print('Boundary example: linear R2 falls from',tail[0][1],'to',tail[-1][1],'while average energy remains .5')

fig,ax=plt.subplots(1,3,figsize=(11.2,3.55),layout='constrained')
n=np.arange(1,65)
for L in [2,7,20,50]:
    y=np.array([anchor_formula(L,k) for k in n])
    ax[0].loglog(n,y,label=f'L={L}')
ax[0].set(xlabel='Exact anchor queries n',ylabel='Minimax normalized MSE',title='a. Sharp supervision bound');ax[0].legend(fontsize=8);ax[0].grid(alpha=.2)
u=np.linspace(0,6,350);v=np.linspace(0,6,350)
psi=lambda u:2*np.exp(-u)-1
density=1+.8*psi(u[:,None])*psi(v[None,:])
im=ax[1].imshow(density,extent=[0,6,6,0],vmin=.2,vmax=1.8,cmap='coolwarm',aspect='auto')
ax[1].set(xlabel='Future half-radius',ylabel='Current half-radius',title='b. Nontrivial smooth kernel ratio')
fig.colorbar(im,ax=ax[1],shrink=.8)
ax[2].loglog([z[0] for z in tail],[z[1] for z in tail],'o-',label='linear readout $R^2$')
ax[2].axhline(.5,ls='--',c='gray',label='predictive energy')
ax[2].set(xlabel='Tail direction index',ylabel='Fraction',title='c. Essential-spectrum boundary');ax[2].legend(fontsize=7);ax[2].grid(alpha=.2)
fig.savefig(D/'extension_checks.pdf')
fig.savefig(D/'extension_checks.png',dpi=200)
print('PASS: closed forms vs quadrature, random anchor layout comparisons, radial kernel moments, joint action algebra, essential spectrum witness.')
