"""Brute-force validation of enumerate_candidates.py: compare the exact grid enumerator with exhaustive search over all (a,b,c,d) on random small cases."""
import sys, math, random, itertools
sys.path.insert(0, '.')
from enumerate_candidates import candidates, n_of
import gmpy2
from gmpy2 import mpfr
def brute(theta, eps, k):
    s = math.sqrt(2**(k+1)); R = int(2**(k/2))+2
    z = (math.cos(-theta/2), math.sin(-theta/2)); t = 1-eps**2/2
    out=set()
    for a,b,c,d in itertools.product(range(-R,R+1), repeat=4):
        if (a-c)%2==0 and (b-d)%2==0: continue
        X=( (b-d), a); Y=((b+d), c)
        Xr=X[0]+X[1]*math.sqrt(2); Yr=Y[0]+Y[1]*math.sqrt(2)
        Xb=X[0]-X[1]*math.sqrt(2); Yb=Y[0]-Y[1]*math.sqrt(2)
        if Xr*Xr+Yr*Yr>2**(k+1)+1e-9 or Xb*Xb+Yb*Yb>2**(k+1)+1e-9: continue
        if z[0]*Xr+z[1]*Yr < t*s-1e-9: continue
        out.add((X,Y))
    return out
rng=random.Random(1); bad=0; tot=0
for trial in range(12):
    th=rng.uniform(0,2*math.pi); k=rng.randint(4,8); eps=rng.choice([0.3,0.6,1.0])
    A={(X,Y) for X,Y,P,Q in candidates(th,eps,k)}
    B=brute(th,eps,k); tot+=len(B)
    ns=[n_of(k,P,Q) for X,Y,P,Q in candidates(th,eps,k)]
    ok = A==B and all(n==0 or n%8==1 for n in ns)
    bad+= not ok
    print(f"th={th:.3f} k={k} eps={eps}: enum={len(A)} brute={len(B)} {'OK' if ok else 'MISMATCH'}")
print("mismatches:",bad,"total pts",tot)
