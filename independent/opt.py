import numpy as np, sys, itertools, math
from scipy.optimize import minimize
from multiprocessing import Pool
V={5:5**5/math.cos(math.pi/10)**20,6:2**24*(3**.5-1)**18,7:7**7/math.cos(math.pi/14)**42}
def mats(W):
    # points as signed sums of u_j=e^{i theta_j}, j=0..n-2 (times 2)
    m=len(W)+1; b=np.zeros(m); t=np.zeros(m); t[0]=1; P=[b,t]
    for j,w in enumerate(W,1):
        e=np.zeros(m); e[j]=1
        if w=='B': t=b+e; P.append(t)
        else: b=t-e; P.append(b)
    P=np.array(P); I,J=np.triu_indices(len(P),1)
    return P[I]-P[J]
def fg(a,D):
    th=np.concatenate([[0],np.cumsum(a)]); c,s=np.cos(th),np.sin(th)
    x=2*D@c; y=2*D@s; d=x*x+y*y
    dth=2*x[:,None]*(-2*D*s)+2*y[:,None]*(2*D*c)   # d/dtheta_j
    G=np.cumsum(dth[:,::-1],1)[:,::-1][:,1:]        # d/dalpha_i = sum_{j>=i}
    return d,G
def runword(arg):
    W,starts,seed=arg; n=len(W)+2; D=mats(W); rng=np.random.default_rng(seed)
    free=[k for k in range(len(D)) if np.abs(D[k]).sum()!=1]
    best=(-1e9,None); vals=[]
    for s in range(starts):
        mode=s%3
        if mode==0: a=rng.uniform(0,math.pi/3,n-2)
        elif mode==1:
            a=rng.uniform(0,math.pi/3,n-2); a*=np.where(rng.random(n-2)<.5,10**rng.uniform(-4,-1,n-2),1)
        else: a=np.pi/n*np.ones(n-2)*(1+rng.normal(0,.5,n-2)); a=np.clip(a,1e-4,math.pi/3)
        F=lambda a:(lambda d,G:(-np.log(d+1e-300).sum(),-(G/(d+1e-300)[:,None]).sum(0)))(*fg(a,D))
        try: r=minimize(F,a,jac=True,method='SLSQP',bounds=[(0,math.pi/3)]*(n-2),
            constraints=[dict(type='ineq',fun=lambda a:4-fg(a,D)[0][free],jac=lambda a:-fg(a,D)[1][free])],options=dict(maxiter=300,ftol=1e-13))
        except Exception: continue
        if not np.all(np.isfinite(r.x)): continue
        x=np.clip(r.x,0,math.pi/3)
        d,_=fg(x,D)
        if d.max()>4+1e-9: continue
        v=np.exp(np.log(d+1e-300).sum()); vals.append(v)
        if v>best[0]: best=(v,x)
    vals=np.array(vals); 
    loc=[]
    for v in sorted(vals,reverse=True):
        if not loc or v<loc[-1]*(1-1e-5): loc.append(v)
    return W,best,len(vals),loc[:4]
if __name__=='__main__':
    n=int(sys.argv[1]); st=int(sys.argv[2])
    ws=[''.join(w) for w in itertools.product('BT',repeat=n-2)]
    with Pool(6) as p: R=p.map(runword,[(w,st,i) for i,w in enumerate(ws)],chunksize=1)
    print('target',V[n])
    for W,b,k,loc in R: print(W,'%.10g'%b[0],'ratio %.12f'%(b[0]/V[n]),k,np.round(b[1]/(math.pi/n) if b[1] is not None else 0,5),['%.6f'%(v/V[n]) for v in loc])
