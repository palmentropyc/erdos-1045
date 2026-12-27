"""Numerical exploration (NOT a proof): best value for every pivot word."""
import numpy as np, itertools, sys
from scipy.optimize import minimize
def pts(w,a):
    th=np.concatenate([[0],np.cumsum(a)]); b=0j; t=2*np.exp(1j*th[0]); P=[b,t]
    for c,x in zip(w,th[1:]):
        if c=='B': t=b+2*np.exp(1j*x); P.append(t)
        else: b=t-2*np.exp(1j*x); P.append(b)
    return np.array(P)
def d2(w,a):
    P=pts(w,a); i,j=np.triu_indices(len(P),1); return abs(P[i]-P[j])**2
def words(m):
    seen=set()
    for w in itertools.product('BT',repeat=m):
        w=''.join(w); s=w.translate(str.maketrans('BT','TB'))
        if min(w,w[::-1],s,s[::-1]) not in seen: seen.add(min(w,w[::-1],s,s[::-1]))
    return sorted(seen)
rng=np.random.default_rng(1)
for n in map(int,sys.argv[1:]):
    res=[]
    for w in words(n-2):
        L=set()
        for _ in range(60):
            a0=rng.uniform(.05,1.0,n-2)
            r=minimize(lambda a:-np.sum(np.log(np.maximum(d2(w,a),1e-12))),a0,method='SLSQP',bounds=[(1e-3,np.pi/3)]*(n-2),
              constraints={'type':'ineq','fun':lambda a:4-d2(w,a)},options={'maxiter':400,'ftol':1e-13})
            if r.success and d2(w,r.x).max()<4+1e-7: L.add((round(-r.fun,6),tuple(np.round(np.sort(r.x),3))))
        top=sorted({v for v,_ in L},reverse=True)[:4]; res.append((top[0] if top else -9,w,top))
    res.sort(reverse=True); reg=None
    if n%2: reg=n*np.log(n)-n*(n-1)*np.log(np.cos(np.pi/2/n))
    print('n',n,'regular',reg,'nwords',len(res))
    for r in res: print('  ',r[1],r[2], 'ratio to n^n',round(np.exp(r[0]-n*np.log(n)),6))
