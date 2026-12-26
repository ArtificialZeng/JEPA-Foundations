"""Enumerations, rational certificates, and numerical topology checks; no learned model."""
from itertools import product, combinations_with_replacement, combinations
from collections import defaultdict
from fractions import Fraction as Q
from math import comb
import csv
import numpy as np
from scipy.special import ndtri
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

rng=np.random.default_rng(20261226)
signs=(-1,1)

# Binary codebook, penalty R=a+b*q^2, take a=0 (constant removed), b=1.
def costs(x,y,a,alpha):
    B=len(x)
    X=[a[k] for k in x]; Y=[a[k] for k in y]
    L=Q(sum((i-j)**2 for i,j in zip(X,Y)),B)
    R=Q(sum(X)**2+sum(Y)**2,2*B*B)
    return alpha*L+R

def grouped(edges,B,n):
    groups=defaultdict(list)
    for batch in product(edges, repeat=B):
        x,y=tuple(t[0] for t in batch),tuple(t[1] for t in batch)
        weight=np.prod([t[2] for t in batch],dtype=object)
        T=tuple(x.count(i)+y.count(i) for i in range(n))
        groups[T].append((x,y,weight))
    assert sum(sum(p for _,_,p in g) for g in groups.values())==1
    return groups

def opt_types(groups,n,alpha):
    opts={}
    for T,rows in groups.items():
        choices=[]
        for vals in product(signs, repeat=sum(v>0 for v in T)):
            a=dict(zip([i for i in range(n) if T[i]],vals))
            score=sum(p*costs(x,y,a,alpha) for x,y,p in rows)
            choices.append((score,a))
        best=min(c for c,_ in choices)
        opts[T]=(best,[a for c,a in choices if c==best],choices)
    return opts

# Full exact brute force over all pooled binary input lookup tables; independent
# of the asserted decomposition (enumerates all raw paired groups on each map).
groups=grouped([(0,0,Q(3,8)),(0,1,Q(1,8)),(1,0,Q(1,8)),(1,1,Q(3,8))],2,2)
for alpha in [Q(1,32),Q(1,4),Q(1),Q(4)]:
    opts=opt_types(groups,2,alpha)
    pred=sum(x[0] for x in opts.values()); pred_count=np.prod([len(x[1]) for x in opts.values()])
    all_rows=[(T,x,y,p) for T,rows in groups.items() for x,y,p in rows]
    outcomes=[]
    for assignments in product(*[[a for _,a in v[2]] for v in opts.values()]):
        table=dict(zip(opts,assignments))
        cost=sum(p*costs(x,y,table[T],alpha) for T,x,y,p in all_rows)
        hom=[next(iter(table[T].values())) for T in table if max(T)==4]
        outcomes.append((cost, len(set(hom))==1, table))
    best=min(a for a,_,_ in outcomes)
    count=sum(a==best for a,_,_ in outcomes)
    assert (pred,pred_count)==(best,count)
    hommin=min(a for a,h,_ in outcomes if h)
    # Independent exhaustive optimizer decision condition via Bayes law.
    optimal=[t for c,_,t in outcomes if c==best]
    def bayes(t):
        p=defaultdict(Q)
        for T,x,y,w in all_rows:
            for xi in x+y: p[xi,t[T][xi]]+=w/Q(4)
        return sum(max(p[x,z] for x in range(2)) for z in signs)
    actual=all(bayes(t)==1 for t in optimal)
    collision=False
    for T,(_,assigns,_) in opts.items():
        for a in assigns:
            collision |= len(set(a.values())) < len(a)
            for T2,(_,assigns2,_) in opts.items():
                if T!=T2:
                    for b in assigns2:
                        collision |= any(x!=y and z==w for x,z in a.items() for y,w in b.items())
    assert actual == (not collision)
    print(f'pooled exact alpha={alpha} tables={len(outcomes)} best={best} optimizers={count} one-BN best={hommin} Bayes bounds=[{min(map(bayes,optimal))},{max(map(bayes,optimal))}]')

# Exact typewise graph and zero-alignment frontier checks.
n=3; B=3
groups3=grouped([(0,0,Q(1,4)),(0,1,Q(1,4)),(1,1,Q(1,4)),(2,2,Q(1,4))],B,n)
checks=0
for T,rows in groups3.items():
    edges={(x,y) for xs,ys,p in rows for x,y in zip(xs,ys) if p>0}
    supp=[i for i in range(n) if T[i]]
    for vals in product(signs,repeat=len(supp)):
        a=dict(zip(supp,vals))
        graph_ok=all(a[x]==a[y] for x,y in edges)
        direct=all(all(a[x]==a[y] for x,y in zip(xs,ys)) for xs,ys,_ in rows)
        assert graph_ok==direct
        checks+=1
print('zero alignment assignments checked:',checks)

# One-BN identification of all nonhomogeneous (x,T) signatures.
cnt=0
for n in [2,3,4,5]:
    for B in [2,3,4]:
        seen={}
        for seq in combinations_with_replacement(range(n),2*B):
            T=tuple(seq.count(i) for i in range(n))
            for x in set(seq):
                p=np.array(T)/(2*B); h=np.eye(n)[x]
                v=(h-p)/np.sqrt(p*(1-p)+1e-5)
                z=tuple(np.round(np.maximum(np.r_[v,-v],0),12))
                if max(T)==2*B: assert not any(z)
                else:
                    assert any(z) and z not in seen
                    seen[z]=(x,T); cnt+=1
print('one-BN distinct finite signatures:',cnt)

# Exact common-factor bound in finite two-component world, checked with
# random independent equivariant tables. P(X,Y|C) has rho=1/2.
B=2; n=4; edges=[]
for c in [0,1]:
    for x,y in product(range(2*c,2*c+2),repeat=2):
        edges.append((x,y,Q(3 if x==y else 1,16)))
pairs=[]
for seq in product(edges,repeat=B):
    x=tuple(t[0] for t in seq); y=tuple(t[1] for t in seq)
    w=seq[0][2]*seq[1][2]
    pairs.append((x,y,float(w)))
types=list(combinations_with_replacement(range(n),B))
r0=Q(1,2) # equal component occupancy with prob 1/2 can balance, otherwise q^2=1
for _ in range(2000):
    F={t:{x:int(rng.choice(signs)) for x in set(t)} for t in types}
    G={t:{x:int(rng.choice(signs)) for x in set(t)} for t in types}
    L=R=0.
    for x,y,w in pairs:
        X=np.array([F[tuple(sorted(x))][i] for i in x])
        Y=np.array([G[tuple(sorted(y))][i] for i in y])
        L+=w*np.mean((X-Y)**2); R+=w*(X.mean()**2+Y.mean()**2)/2
    assert R+8*L>=float(r0)-1e-12
print('common-factor stability random table pairs: 2000')

# Prouhet exact integer moment tests and exact hypergeometric vs continuous
# rank moments. Rational polynomial integration via expanded Bernstein terms.
num=0
for K in [2,3,4]:
    for m in [2,3,4,5]:
        H=K**m
        def label(j):
            s=0
            for _ in range(m): s+=j%K; j//=K
            return s%K
        vals=[[j for j in range(H) if label(j)==g] for g in range(K)]
        assert all(len(v)==H//K for v in vals)
        for k in range(m):
            assert len({sum(j**k for j in v) for v in vals})==1
        for B in range(2,m+1):
            for r in range(1,B+1):
                def ncr(n,k):return comb(n,k) if 0<=k<=n else 0
                nums=[sum(ncr(j,r-1)*ncr(H-1-j,B-r) for j in v) for v in vals]
                assert len(set(nums))==1
                assert sum(nums)==comb(H-1,B-1)*H//B
                integrals=[]
                for v in vals:
                    total=Q(0)
                    for j in v:
                        for k in range(B-r+1):
                            powr=r+k
                            total+=Q(comb(B-1,r-1)*(-1)**k*comb(B-r,k)*((j+1)**powr-j**powr),powr*H**powr)
                    integrals.append(total)
                assert all(i==Q(1,K*B) for i in integrals)
                num+=1
print('exact rational independent rank certificates:',num)

# Realized topology with TWO BN layers, using actual affine offsets + ReLUs.
def bn(X,eps=1e-5):
    return (X-X.mean(axis=0))/np.sqrt(X.var(axis=0)+eps)
def two_bn(keys,H,B,codebook):
    # two views flattened. Binary features: exact on the chosen good event.
    u=np.repeat(keys,2)
    h=(u[:,None]<np.arange(1,H)[None,:]/H).astype(float)
    v=bn(h)
    # BN first-layer ReLU features duplicated for triangular hinges.
    values=np.array([(1-k/B)/np.sqrt((k/B)*(1-k/B)+1e-5) for k in range(1,B)])
    valset=np.r_[0,values]
    S=[]
    for k,target in enumerate(values):
        radius=min(abs(target-q) for q in valset if q!=target)*.4
        bump=(np.maximum(v-(target-radius),0)-2*np.maximum(v-target,0)+np.maximum(v-(target+radius),0))/radius
        S.append(bump.sum(axis=1))
    Y=bn(np.array(S).T)
    p=np.arange(1,B)/B
    c=(1-p)/np.sqrt(p*(1-p)+1e-5)
    cumulative=(np.maximum(Y,0)-np.maximum(Y-c,0))/c
    return codebook[-1]+cumulative@(codebook[:-1]-codebook[1:])
count=0; maxerr=0.
for B in [2,3,4,8,16,32]:
    H=4*B
    for _ in range(80):
        j=rng.choice(H,B,replace=False); key=(j+.5)/H
        book=rng.normal(size=(B,3))
        out=two_bn(key,H,B,book)
        rank=np.argsort(np.argsort(key))
        err=np.max(abs(out-np.repeat(book[rank],2,axis=0)))
        maxerr=max(maxerr,err)
        assert err<1e-8, (B,err)
        count+=1
print('two-BN affine/ReLU forward constructions:',count,'max abs error',maxerr)

# End-to-end finite shuffled dataset: all 1,820 batches, two-BN topology;
# four distinct projected codes, balanced label counts within every code.
H=16; B=4; book=np.arange(B,dtype=float)[:,None]
joint=np.zeros((2,B),dtype=int)
for idx in combinations(range(H),B):
    idx=np.array(idx); keys=(idx+.5)/H
    out=two_bn(keys,H,B,book)[::2,0]
    assert np.max(abs(out-np.arange(B)))<1e-8
    for j,z in zip(idx,np.rint(out).astype(int)):
        joint[int(j).bit_count()%2,z]+=1
assert np.all(joint[0]==joint[1])
print('all finite shuffled batches enumerated:',comb(H,B),'label-code counts:',joint.tolist())

# Independent companion rank diagnostic exact for B even sign-rank encoders:
# p(u)=sum_{r=0}^{B/2-1} C(B-1,r) u^r(1-u)^{B-1-r}.
for B in [2,4,8,16]:
    p=[0]*B
    for r in range(B//2):
        for k in range(B-r):
            p[r+k]+=comb(B-1,r)*(-1)**k*comb(B-1-r,k)
    mean=sum(Q(v,k+1) for k,v in enumerate(p))
    sq=sum(Q(v*w,k+j+1) for k,v in enumerate(p) for j,w in enumerate(p))
    loss=8*(mean-sq)
    assert 0<loss<=2
    print(f'companion alignment B={B} exact loss={loss} ({float(loss):.8f})')

# Exact independent-view binary threshold by enumerating random means
# supported on two grid points with rational mixture weights.
phase_checks=0
for B in range(2,13):
    grid=[Q(2*i-B,B) for i in range(B+1)]
    for lam in [Q(1,2),Q(2),Q(3)]:
        opt=2+min((lam-2)*q*q for q in grid)
        for q,s in product(grid,repeat=2):
            for p in [Q(0),Q(1,5),Q(1,2),Q(1)]:
                mean=p*q+(1-p)*s
                sq=p*q*q+(1-p)*s*s
                J=2*(1-mean*mean)+lam*sq
                assert J>=opt
                phase_checks+=1
print('binary phase mixture checks:',phase_checks)

# Official-style scalar quadrature; Gaussian pointwise law (upper bound and
# exact asymptotic floor constant), deterministic feasible midpoint codebooks.
t=np.linspace(0,3,17); dt=t[1]-t[0]
weights=np.full(17,2*dt); weights[[0,-1]]=dt
tau=np.exp(-t*t/2); weights*=tau
a=float(np.dot(weights,(np.cos(t)-tau)**2)); b=float(np.dot(weights,np.sin(t)**2))
floor=float(np.dot(weights,1-tau*tau))
Bs=np.array([2,4,8,16,32,64,128,256,512,1024,2048,4096])
rows=[]
for B in Bs:
    samples=ndtri((np.arange(B)+.5)/B)
    phi=np.exp(1j*samples[:,None]*t).mean(axis=0)
    cost=B*np.dot(weights,abs(phi-tau)**2)
    rows.append((B,floor,float(cost)))
with open('gaussian_gap.csv','w') as f:
    w=csv.writer(f);w.writerow(['batch_size','iid_gaussian_scaled_penalty','quantile_codebook_scaled_penalty']);w.writerows(rows)
print('Gaussian upper bound / asymptotic pointwise floor:',floor)
print('quantile codebook scaled penalty B=4096:',rows[-1][-1])
print('binary constants a,b:',a,b)
fig,ax=plt.subplots(1,2,figsize=(10,3.8))
ax[0].loglog(Bs,[r[1] for r in rows],label='i.i.d. Gaussian (limit floor)',lw=2)
ax[0].loglog(Bs,[r[2] for r in rows],'.-',label='batch quantile codebook',lw=2)
ax[0].set(xlabel='Batch size $B$',ylabel='$B R_B$',title='Scaled Gaussian discrepancy');ax[0].legend(fontsize=8);ax[0].grid(alpha=.25)
x=np.linspace(0,4,200)
ax[1].plot(x,np.minimum(x,2),label='independent-view min (even $B$)',lw=2)
ax[1].plot(x,np.zeros_like(x),label='shared-key rank min (even $B$)',lw=2)
ax[1].axvline(2,color='gray',ls='--',label='exact threshold')
ax[1].set(xlabel=r'$\lambda b/\alpha$',ylabel=r'$(J-\lambda a)/\alpha$',title='Binary phase boundary');ax[1].legend(fontsize=8);ax[1].grid(alpha=.25)
fig.tight_layout();fig.savefig('batch_checks.pdf');fig.savefig('batch_checks.png',dpi=180)
print('All checks passed.')
