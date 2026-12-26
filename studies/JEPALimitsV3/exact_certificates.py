"""Small exact rational symbolic checks, separate from numerical validation."""
import sympy as s
from itertools import permutations
R=s.Rational
# Positive rational stationary rank-one example.
n=3; one=s.ones(n,1);u=s.Matrix([1,-1,0]);v=s.Matrix([1,1,-2]);P=one*one.T/3+u*v.T/8;C=s.eye(n)-one*one.T/3
assert P*one==one and P.T*one==one and all(x>0 for x in P)
assert C*P.T*P*C == v*v.T/32
assert C*P.T*P*C*v == R(3,16)*v
assert C*P.T*P*C*u == s.zeros(3,1)
Q=v*v.T/(v.dot(v))
assert Q*P*v==s.zeros(3,1)
# Group projector average and exact rank collision objective.
count=0
for n in range(3,6):
 one=s.ones(n,1); I=s.eye(n); H=I-one*one.T/n
 for k in range(2,n+1):
  pi=[0]*(n-k+1)+list(range(1,k)); E=s.Matrix(n,k,lambda i,j:int(pi[i]==j)); Q=E*(E.T*E).inv()*E.T-one*one.T/n
  acc=s.zeros(n)
  for t in permutations(range(n)):
   A=s.Matrix(n,n,lambda i,j:int(t[i]==j))
   acc+=A.T*Q*A
  assert acc/s.factorial(n)==R(k-1,n-1)*H
  count+=1
# Triple incompatibility on identity training action.
d13=s.Matrix([1,0,-1])*s.sqrt(3);d12=s.Matrix([1,-1,0])*s.sqrt(3);d23=s.Matrix([0,1,-1])*s.sqrt(3)
assert sum((x*x.T for x in [d13,d12,d23]),s.zeros(3))==9*(s.eye(3)-s.ones(3)/3)
assert set.intersection({0,1},{1,2}) and set.intersection({0,1},{0,2}) and set.intersection({1,2},{0,2})
assert not set.intersection({0,1},{1,2},{0,2})
print('PASS exact positive rational rank-one transition, top eigenvalue 3/16, collision projection zero')
print(f'PASS exact group-twirl matrices: {count} finite partitions')
print('PASS exact triple incompatibility and signature trace 9')
print('ALL EXACT ALGEBRA CERTIFICATES PASSED (not a proof assistant)')
