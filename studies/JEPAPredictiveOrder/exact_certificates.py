#!/usr/bin/env python3
"""Independent exact-integer/rational certificates for selected finite witnesses."""
from itertools import product,combinations
from fractions import Fraction as F
from math import comb
import numpy as np
count=0
for n in range(1,11):
    X=np.array(list(product([-1,1],repeat=n+1)),dtype=np.int64)
    par=np.prod(X,axis=1)
    for r in range(n+1):
        for I in combinations(range(n+1),r):
            idx=((X[:,I]+1)//2)@(2**np.arange(r,dtype=np.int64)) if r else np.zeros(len(X),dtype=np.int64)
            # P± have exact integer weights 3±2*parity, total 3*2^(n+1).
            p=np.zeros(2**r,dtype=np.int64); q=p.copy()
            np.add.at(p,idx,3+2*par); np.add.at(q,idx,3-2*par)
            assert np.array_equal(p,q) and np.all(p==3*2**(n+1-r))
            count+=1
    assert sum(par*(3+2*par))==2*len(par);count+=1
print('Exact proper-marginal integer certificates:',count)
checks=0
for N in range(8):
 for p in (F(1,5),F(2,3),F(1)):
  for rho in (F(1,3),F(2,3),F(1)):
   probs=[p*(1-rho)/2,1-p,p*(1+rho)/2]
   e=F(0)
   for nminus in range(N+1):
    for nplus in range(N-nminus+1):
     nzero=N-nminus-nplus
     a=probs[0]**nminus*probs[1]**nzero*probs[2]**nplus
     b=probs[2]**nminus*probs[1]**nzero*probs[0]**nplus
     e+=F(comb(N,nminus)*comb(N-nminus,nplus),2)*min(a,b)
   z=F(0);w=(1+rho)/2
   for j in range(N+1):
    c=F(0)
    for k in range(j+1):
     if 2*k<=j:
      c+=comb(j,k)*w**k*(1-w)**(j-k)*(F(1,2) if 2*k==j else 1)
    z+=comb(N,j)*p**j*(1-p)**(N-j)*c
   assert e==z;checks+=1
   if rho==1:assert e==(1-p)**N/2;checks+=1
print('Exact rational Bayes/majority/erasure certificates:',checks)
print('TOTAL exact certificates:',count+checks)
