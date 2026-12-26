"""Deterministic checks supporting the analytic results; not a formal proof."""
from itertools import permutations
import numpy as np
from scipy.linalg import null_space
from scipy.special import ndtr, ndtri, roots_hermitenorm
from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT=Path(__file__).resolve().parent
RNG=np.random.default_rng(20261226)
TOL=1e-10
logs=[]
def log(s):
    logs.append(s); print(s)
def stiefel(X):
    return np.linalg.qr(X, mode='reduced')[0]
def top(B,d):
    vals,vecs=np.linalg.eigh((B+B.T)/2)
    return vals[-d:].sum(), vecs[:,-d:]
def parts(n):
    def rec(seq,k):
        if len(seq)==n: yield np.array(seq); return
        for a in range(k+1):
            yield from rec(seq+[a],max(k,a+1))
    yield from rec([0],1)
def partition_basis(pi,mu):
    Z=np.eye(max(pi)+1)[pi]*np.sqrt(mu)[:,None]
    return stiefel(Z) @ null_space((np.sqrt(mu)@stiefel(Z))[None,:])
def pair_partition(n,i,j):
    pi=np.arange(n); pi[j]=i
    return np.unique(pi,return_inverse=True)[1]
def stationary_random(mu):
    n=len(mu); Q=RNG.uniform(0,1,(n,n)); Q=(Q+Q.T)/2; np.fill_diagonal(Q,0)
    Q*=0.75*min(mu/Q.sum(axis=1))
    Q+=np.diag(mu-Q.sum(axis=1)); return Q/mu[:,None]
def weighted(P,mu):
    w=np.sqrt(mu); return w[:,None]*P/w[None,:]
def evidence():
    checked=0; thresholds=0; near=0.; strict=0.
    for n in range(3,6):
        for trial in range(8):
            mu=RNG.dirichlet(np.ones(n)+2)
            H=null_space(np.sqrt(mu)[None,:])
            Ps=[weighted(stationary_random(mu),mu) for _ in range(3)]
            B=sum(P.T@P for P in Ps)/len(Ps)
            for d in range(1,n):
                best,_=top(H.T@B@H,d)
                records=[]
                for pi in parts(n):
                    if max(pi)<d: continue
                    U=partition_basis(pi,mu); Q=U@U.T
                    M=sum((U.T@P@U).T@(U.T@P@U) for P in Ps)/len(Ps)
                    s,V=top(M,d); F=U@V
                    energy=sum(np.linalg.norm(Q@P@F)**2 for P in Ps)/len(Ps)
                    assert abs(energy-s)<TOL
                    assert s<=best+TOL
                    # Perturb into a frame that distinguishes all blocks.
                    R=stiefel(V+1e-6*RNG.normal(size=V.shape))
                    F2=U@R; code=F2/np.sqrt(mu)[:,None]
                    for i in range(n):
                        for j in range(i):
                            if pi[i]==pi[j]: assert np.linalg.norm(code[i]-code[j])<TOL
                            else: assert np.linalg.norm(code[i]-code[j])>1e-12
                    en2=sum(np.linalg.norm(Q@P@F2)**2 for P in Ps)/len(Ps)
                    near=max(near,abs(en2-s))
                    checked+=1; records.append((pi,s))
                if d<n-1:
                    for i in range(n):
                        for j in range(i):
                            pi=pair_partition(n,j,i); U=partition_basis(pi,mu); Q=U@U.T
                            sa,_=top(sum((U.T@P@U).T@(U.T@P@U) for P in Ps)/len(Ps),d)
                            sr,_=top(U.T@B@U,d)
                            coarse=max(s for p,s in records if p[i]==p[j])
                            assert abs(sa-coarse)<TOL
                            assert best+TOL>=sr>=sa-TOL
                            strict=max(strict,sr-sa); thresholds+=1
    log(f'PASS partition spectrum: {checked} partition-frame checks; {thresholds} pair constraints; max perturbation energy change {near:.3g}; maximum strict-vs-approach gap {strict:.6g}')

def rank_one():
    n=3; H=np.array([[1,1],[1,-1],[-2,0]],float)/np.array([np.sqrt(6),np.sqrt(2)])
    v,u=H.T
    P=np.ones((3,3))/3 + np.outer([1,-1,0],[1,1,-2])/8
    s2=3/16
    assert np.min(P)>0; np.testing.assert_allclose(P.sum(0),1); np.testing.assert_allclose(P.sum(1),1)
    np.testing.assert_allclose(H.T@P.T@P@H,[[s2,0],[0,0]],atol=TOL)
    pi=np.array([0,0,1]); Q=partition_basis(pi,np.ones(3)/3); Q=Q@Q.T
    assert np.linalg.norm(Q@P@v)<TOL
    theta=np.geomspace(1e-8,0.2,60)
    values=[]
    for t in theta:
        F=np.cos(t)*v+np.sin(t)*u
        assert np.min(np.abs(F[:,None]-F[None,:]+np.eye(3)*10))>0
        J=1-np.linalg.norm(P@F)**2
        np.testing.assert_allclose(J,1-s2*np.cos(t)**2,atol=TOL); values.append(J)
    log('PASS rank-one exact example: inf=13/16, no attained minimum; collision loss=1')
    return theta,np.array(values),s2

def perms_check():
    err=0.; checks=0
    for n in range(3,6):
        mu=np.ones(n)/n; H=null_space(np.sqrt(mu)[None,:]); P=[np.eye(n)[p,:] for p in map(list,permutations(range(n)))]
        for pi in parts(n):
            q=max(pi)
            if q==0: continue
            U=partition_basis(pi,mu); Q=U@U.T
            B=sum((U.T@p@U).T@(U.T@p@U) for p in P)/len(P)
            err=max(err,np.max(np.abs(B-(q/(n-1))*np.eye(q))))
            checks+=1
    assert err<TOL
    log(f'PASS full permutation theorem: {checks} partitions; max twirl error={err:.3g}')

def integer_group_bound(dims,d):
    from itertools import product
    return max(sum(r*r/m for r,m in zip(rs,dims)) for rs in product(*(range(m+1) for m in dims)) if sum(rs)==d)

def affine_group_checks():
    checks=0; maxerr=0.
    # Cyclic permutations on n states: real character decomposition, 1D sign if even, 2D rotations.
    # Orthogonal Fourier modes form a known irreducible real decomposition.
    for n in range(3,10):
        H=null_space(np.ones((1,n))/np.sqrt(n))
        P=[H.T@np.roll(np.eye(n),j,axis=1)@H for j in range(n)]
        k=np.arange(n)
        blocks=[]
        for l in range(1,(n+1)//2):
            V=np.c_[np.cos(2*np.pi*l*k/n),np.sin(2*np.pi*l*k/n)]*np.sqrt(2/n)
            blocks.append(H.T@V)
        if n%2==0: blocks.append(H.T@(((-1.)**k/np.sqrt(n))[:,None]))
        U=np.concatenate(blocks,axis=1)
        np.testing.assert_allclose(U.T@U,np.eye(n-1),atol=TOL)
        dims=[v.shape[1] for v in blocks]
        for d in range(1,n):
            expected=integer_group_bound(dims,d)
            from itertools import product
            alloc=max((rs for rs in product(*(range(m+1) for m in dims)) if sum(rs)==d),key=lambda rs:sum(r*r/m for r,m in zip(rs,dims)))
            V=np.concatenate([b[:,:r] for b,r in zip(blocks,alloc) if r],axis=1)
            score=sum(np.linalg.norm(V.T@g@V)**2 for g in P)/len(P)
            maxerr=max(maxerr,abs(score-expected))
            for _ in range(60):
                F=stiefel(RNG.normal(size=(n-1,d)))
                sc=sum(np.linalg.norm(F.T@g@F)**2 for g in P)/len(P)
                assert sc<=expected+TOL
                checks+=1
    assert maxerr<TOL
    log(f'PASS affine group capacity: {checks} random frame upper bounds for cyclic actions, optimal allocations match within {maxerr:.3g}')

def finite_noise(n=12,d=3,sigma=.12,ns=180000):
    mu=np.ones(n)/n; H=null_space(np.sqrt(mu)[None,:])
    # n-d states share a code in the limiting frame; d singleton cells.
    pi=np.r_[np.zeros(n-d,dtype=int),np.arange(1,d+1)]
    U=partition_basis(pi,mu)
    labels=RNG.integers(0,n,ns); noise=RNG.normal(size=(ns,d))*sigma
    perturb=H@RNG.normal(size=(n-1,d))
    rows=[]
    for delta in np.geomspace(1e-5,0.5,26):
        F=stiefel(U+delta*perturb)/np.sqrt(mu)[:,None]
        assert min(np.linalg.norm(F[i]-F[j]) for i in range(n) for j in range(i))>0
        Z=F[labels]+noise
        # nearest centroid is Bayes rule for equal priors and common Gaussian noise.
        pred=np.argmin(((Z[:,None,:]-F[None,:,:])**2).sum(2),axis=1)
        rows.append((delta,np.mean(pred==labels)))
    log(f'PASS finite noise: n={n}, d={d}; limiting cluster ceiling={(d+1)/n:.6f}; first simulated accuracy={rows[0][1]:.6f} (Monte Carlo only)')
    return np.array(rows),(d+1)/n

def post_var(mu,C,g):
    joint=mu[:,None]*C; masses=joint.sum(0); positive=masses>0
    q=joint[:,positive]/masses[positive]; means=q.T@g
    return (mu*np.linalg.norm(g,axis=1)**2).sum()-(masses[positive]*np.linalg.norm(means,axis=1)**2).sum()

def transfer_and_calibration():
    checks=0; ratio_err=0.; chan_err=0.; calibration_err=0.
    for n in range(3,8):
        for trial in range(16):
            mu=RNG.dirichlet(np.ones(n)+1); H=null_space(np.sqrt(mu)[None,:])
            d=int(RNG.integers(1,n)); F=H@stiefel(RNG.normal(size=(n-1,d)))/np.sqrt(mu)[:,None]
            Ps=[stationary_random(mu) for _ in range(3)]
            S=np.concatenate([P@F/np.sqrt(3) for P in Ps],axis=1)
            g=RNG.normal(size=(n,2))
            pairs=[(i,j) for i in range(n) for j in range(i)]
            Cstar=max(np.linalg.norm(g[i]-g[j])**2/np.linalg.norm(S[i]-S[j])**2 for i,j in pairs)
            for _ in range(3):
                C=RNG.dirichlet(np.ones(n),size=n)
                D=post_var(mu,C,S); R=post_var(mu,C,g)
                assert R<=Cstar*D+TOL
                J=d-sum((mu*np.linalg.norm(P@F,axis=1)**2).sum() for P in Ps)/3+D
                joint=mu[:,None]*C; masses=joint.sum(0); posterior=joint/masses
                Jdirect=d-(masses*np.linalg.norm(posterior.T@S,axis=1)**2).sum()
                chan_err=max(chan_err,abs(J-Jdirect))
                checks+=1
            for i,j in pairs:
                C=np.eye(n);C[j]=C[i]
                D=post_var(mu,C,S);R=post_var(mu,C,g)
                cf=mu[i]*mu[j]/(mu[i]+mu[j])
                ratio_err=max(ratio_err,abs(D-cf*np.linalg.norm(S[i]-S[j])**2),abs(R-cf*np.linalg.norm(g[i]-g[j])**2))
    for n in range(3,6):
        mu=np.ones(n)/n;H=null_space(np.sqrt(mu)[None,:])
        for d in range(1,n):
            F=H@stiefel(RNG.normal(size=(n-1,d)))*np.sqrt(n)
            aa=list(permutations(range(n))); S=np.concatenate([F[list(p)]/np.sqrt(len(aa)) for p in aa],axis=1)
            for _ in range(6):
                C=RNG.dirichlet(np.ones(n),size=n)
                J=post_var(mu,C,S)
                joint=mu[:,None]*C;mass=joint.sum(0);p=joint/mass
                rhs=d*n/(n-1)*(1-np.sum(mass*np.sum(p*p,axis=0)))
                accuracy=np.sum(np.max(joint,axis=0))
                calibration_err=max(calibration_err,abs(J-rhs))
                assert ((n-1)/(2*d*n))*J<=1-accuracy+TOL
                assert ((n-1)/(d*n))*J>=1-accuracy-TOL
                checks+=1
    assert max(ratio_err,chan_err,calibration_err)<TOL
    log(f'PASS transfer/controlled-signature checks: {checks} random channels; pair identity error {ratio_err:.3g}; permutation calibration error {calibration_err:.3g}')

def policy_subsets():
    q=np.array([[1,1,0],[0,1,1],[1,0,1]])
    n=3;mu=np.ones(3)/3
    assert all(np.any((q[i]==1)&(q[j]==1)) for i in range(3) for j in range(i))
    assert not np.any(np.all(q==1,axis=0))
    H=null_space(np.sqrt(mu)[None,:]);T=np.zeros((2,2))
    for i in range(3):
        for j in range(i):
            v=H.T@((np.eye(3)[i]-np.eye(3)[j])*np.sqrt(3))
            T+=np.outer(v,v)
            np.testing.assert_allclose(np.linalg.eigvalsh(np.outer(v,v))[0],0,atol=TOL)
    np.testing.assert_allclose(np.linalg.eigvalsh(T),[9,9],atol=TOL)
    # Check finite posterior regret bound using the diameter certificate rho=sqrt(3).
    rho=np.sqrt(3)
    for k in range(1000):
        F=(H@stiefel(RNG.normal(size=(2,1)))*np.sqrt(3))
        p=RNG.dirichlet(np.ones(3));mean=p@F
        var=(p*np.linalg.norm(F-mean,axis=1)**2).sum()
        regret=1-(p@q).max()
        assert regret <= (4*3/rho**2)*var+TOL
    log('PASS policy criterion: triple incompatibility despite all pair overlaps, mandatory signature trace=9; 1000 posterior bounds')

def noisy_training_gaussian():
    # Integrate class-permutation correlation by Gauss--Legendre in r.
    # Average over independent uniform classes in each stratum for full symmetric action law.
    from scipy.special import roots_legendre
    R,W=roots_legendre(1200); R=(R+1)/2; W=W/2
    K=4; sigma=.3; b=1/(1+sigma*sigma); irreducible=1-b
    rows=[]
    for N in [1,2,4,8,16,32,64,128,256]:
        u=(np.arange(N)[:,None,None]+(np.arange(K)[None,:,None]+R[None,None,:])/K)/N
        z=ndtri(u)
        corr=np.mean((z.mean(axis=1)**2)@W)
        risk=1+b-2*b*corr
        assert risk>=irreducible-1e-8
        rows.append((N,corr,risk,irreducible))
    a=np.asarray(rows)
    np.savetxt(OUT/'gaussian_noisy_training.csv',a,delimiter=',',header='strata,corr,linear_denoiser_risk,optimal_risk_bound',comments='')
    log(f'PASS noisy-training Gaussian witness: at {int(a[-1,0])} strata risk {a[-1,2]:.6g}, exact infimum {irreducible:.6g} (quadrature)')
    return a

def gaussian_accuracy(K,N,sigma,order):
    # v=Phi(z) has class j on the jth microinterval in each of N strata.
    # Given Y=Z+noise, Z|Y has normal mean Y/(1+sigma^2), sd sigma/sqrt(1+sigma^2).
    nodes,weights=roots_hermitenorm(order)
    means=nodes/np.sqrt(1+sigma*sigma); sd=sigma/np.sqrt(1+sigma*sigma)
    cuts=ndtri(np.linspace(0,1,K*N+1))
    p=(ndtr((cuts[None,1:]-means[:,None])/sd)-ndtr((cuts[None,:-1]-means[:,None])/sd)).reshape(order,N,K).sum(axis=1)
    assert np.max(np.abs(p.sum(1)-1))<TOL
    return (weights@p.max(1))/np.sqrt(2*np.pi)

def gaussian():
    rows=[]; err=0
    for sigma in [.15,.3,.75]:
        for N in [1,2,4,8,16,32,64,128,256]:
            a=gaussian_accuracy(4,N,sigma,720)
            b=gaussian_accuracy(4,N,sigma,1080)
            err=max(err,abs(a-b)); rows.append((sigma,N,b,abs(a-b)))
            assert .25-1e-10<=b<=1+1e-10
    log(f'PASS Gaussian posterior integration: {len(rows)} settings; max 720/1080-order difference={err:.4g} (not certified integration)')
    return np.array(rows)

if __name__=='__main__':
    evidence()
    theta,J,s2=rank_one()
    perms_check()
    affine_group_checks()
    transfer_and_calibration()
    policy_subsets()
    noisy_training_gaussian()
    finite,base=finite_noise()
    g=gaussian()
    with (OUT/'gaussian_noise.csv').open('w') as f:
        writer=csv.writer(f);writer.writerow(['sigma','strata','bayes_accuracy','quadrature_discrepancy']);writer.writerows(g)
    np.savetxt(OUT/'finite_noise.csv',finite,delimiter=',',header='perturbation,accuracy',comments='')
    np.savetxt(OUT/'nonattainment.csv',np.c_[theta,J],delimiter=',',header='theta,loss',comments='')
    fig,ax=plt.subplots(1,3,figsize=(11.2,3.35),constrained_layout=True)
    ax[0].semilogx(theta,J,label='injective encoders',lw=2,color='#226F8A')
    ax[0].axhline(1-s2,ls='--',color='#345C84',label='unattained infimum')
    ax[0].axhline(1,ls=':',color='#AD491F',label='collision at zero')
    ax[0].set(xlabel='Angle from colliding frame',ylabel='Population loss',title='a. Nonattainment'); ax[0].legend(fontsize=7)
    ax[1].semilogx(finite[:,0],finite[:,1],color='#226F8A',lw=2); ax[1].axhline(base,ls='--',color='#AD491F',label='cluster limit')
    ax[1].set(xlabel='Frame perturbation',ylabel='Noisy control success',title='b. Zero-loss finite control',ylim=(0,1.02)); ax[1].legend(fontsize=7)
    for sigma in np.unique(g[:,0]):
        x=g[g[:,0]==sigma]; ax[2].semilogx(x[:,1],x[:,2],marker='o',ms=3,label=rf'$\sigma={sigma:g}$')
    ax[2].axhline(.25,ls='--',color='#AD491F',label='chance')
    ax[2].set(xlabel='Interleaving strata',ylabel='Bayes accuracy',title='c. Exact Gaussian codes',ylim=(.2,1.02));ax[2].legend(fontsize=7)
    for a in ax: a.spines[['top','right']].set_visible(False); a.grid(alpha=.15)
    fig.savefig(OUT/'limits_checks.pdf',bbox_inches='tight'); fig.savefig(OUT/'limits_checks.png',dpi=180,bbox_inches='tight')
    (OUT/'verification.txt').write_text('\n'.join(logs)+'\nALL CHECKS PASSED\n')
