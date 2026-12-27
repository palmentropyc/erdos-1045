"""Interval certificate of strict concavity of the modified Lagrangian
      M(alpha) = sum_{a<b} log|z_a-z_b|^2 + lam*u - kap*u^2,   u = 4 - |z_p-z_q|^2,
on the neighbourhood N = {|alpha_k - alpha*| <= rho*pi/3}.  (p,q) is the diameter of the candidate that is not a tree edge.
Also checks kap*u <= lam on N and that the threshold T used by bnb is below the product at alpha*.
Together with grad M(alpha*) = 0 (proved by symmetry, re-checked here in intervals) this shows that
alpha* is the unique maximiser of the product among feasible points of N."""
import sys, os, itertools
from mpmath import iv, mp
iv.dps=30
def setup(w):
    """points as integer combinations of 2*exp(i theta_j)"""
    m=len(w)+1; O=[0]*m; t=O[:]; t[0]=1; P=[O[:],t]; b,t=O[:],t
    for j,c in enumerate(w,1):
        if c=='B': t=b[:]; t[j]+=1; P.append(t)
        else: b=t[:]; b[j]-=1; P.append(b)
    return P
def jets(P,al):
    """interval gradient/Hessian (w.r.t. alpha) and value of every squared distance"""
    m=len(al)+1; th=[iv.mpf(0)]
    for a in al: th.append(th[-1]+a)
    C=[2*iv.cos(x) for x in th]; S=[2*iv.sin(x) for x in th]; out={}
    for a,b in itertools.combinations(range(len(P)),2):
        c=[P[b][j]-P[a][j] for j in range(m)]; J=[j for j in range(m) if c[j]]
        X=sum(c[j]*C[j] for j in J); Y=sum(c[j]*S[j] for j in J)
        # partial wrt alpha_k = sum over theta_j, j>k
        Xk=[-sum((c[j]*S[j] for j in J if j>k),iv.mpf(0)) for k in range(m-1)]
        Yk=[ sum((c[j]*C[j] for j in J if j>k),iv.mpf(0)) for k in range(m-1)]
        g=[2*(X*Xk[k]+Y*Yk[k]) for k in range(m-1)]
        H=[[None]*(m-1) for _ in range(m-1)]
        for k in range(m-1):
            for l in range(k,m-1): # d2X/dk dl = -sum_{j>max(k,l)} c_j C_j = -Yk[l]
                H[k][l]=H[l][k]=2*(Xk[k]*Xk[l]+Yk[k]*Yk[l]-X*Yk[l]+Y*Xk[l])
        out[a,b]=(X*X+Y*Y,g,H)
    return out
def modified(P,al,lam,kap,pq):
    """gradient and Hessian of M = F + lam*u - kap*u^2,  F = sum log d^2,  u = 4 - d_pq^2"""
    J=jets(P,al); r=len(al); G=[iv.mpf(0)]*r; H=[[iv.mpf(0)]*r for _ in range(r)]
    for e,(d,g,h) in J.items():
        if not d.a>0: return None
        for k in range(r):
            G[k]+=g[k]/d
            for l in range(r): H[k][l]+=h[k][l]/d-g[k]*g[l]/(d*d)
    d,g,h=J[pq]; u=4-d
    for k in range(r):
        G[k]+=-lam*g[k]+2*kap*u*g[k]
        for l in range(r): H[k][l]+=-lam*h[k][l]-2*kap*g[k]*g[l]+2*kap*u*h[k][l]
    return G,H,J
def negdef(H):
    """interval LDL^T of -H: all pivots > 0 proves -H positive definite for every matrix in the box"""
    r=len(H); A=[[-H[i][j] for j in range(r)] for i in range(r)]
    for k in range(r):
        if not A[k][k].a>0: return False
        for i in range(k+1,r):
            for j in range(i,r): A[i][j]=A[j][i]=A[i][j]-A[k][i]*A[k][j]/A[k][k]
    return True
THRESHOLD={int(l.split()[0]):float(l.split()[2]) for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'thresholds.txt'))}
def certify(n,w,den,lam,kap,pq,rho):
    P=setup(w); r=len(w); s=iv.pi/den; G,H,J=modified(P,[s]*r,lam,kap,pq)
    val=iv.mpf(1)
    for v in J.values(): val*=v[0]
    print('n=%d word %s alpha*=pi/%d closing pair %s lambda=%s kappa=%s'%(n,w,den,pq,lam.mid,kap.mid))
    T=THRESHOLD[n]; assert iv.mpf(T).b<val.a, 'threshold too large'  # float(T): the same double that atof gives bnb
    print('  product at alpha* in',val); print('  threshold T = %r < product at alpha*: OK'%T)
    print('  |grad M(alpha*)| <=',max(abs(g).b for g in G),'(consistency check; exact vanishing is proved by symmetry)')
    print('  d^2 >= 4 possible only for pairs',[e for e,v in J.items() if v[0].b>=4],'max d^2 <=',max(v[0].b for v in J.values()))
    assert lam.a>0 and all(g.a<=0<=g.b for g in G)
    R=iv.pi/3*rho; stack=[[(iv.mpf(-1),iv.mpf(1))]*r]; cnt=0
    while stack:
        B=stack.pop(); cnt+=1
        al=[s+R*iv.mpf([lo.a,hi.b]) for lo,hi in B]
        X=modified(P,al,lam,kap,pq)
        if X and negdef(X[1]) and (kap*(4-X[2][pq][0])-lam).b<=0: continue
        k=max(range(r),key=lambda k:(B[k][1]-B[k][0]).b); lo,hi=B[k]; mid=(lo+hi)/2
        if (hi-lo).b<0.05: print('  FAILED at',[(float(a.mid),float(b.mid)) for a,b in B]); return False
        for q in ((lo,mid),(mid,hi)): C=B[:]; C[k]=q; stack.append(C)
    print('  M strictly concave and kappa*u <= lambda on N (rho=%s): CERTIFIED, %d boxes'%(float(rho.mid),cnt)); return True
if __name__=='__main__':
    ns=[int(x) for x in sys.argv[1].split(',')]; rho=iv.mpf(1)/int(sys.argv[2]); ok=True; s3=iv.sqrt(3)
    for n in ns:
        if n==6:
            r1=2/s3; r2=2-r1; q=r1**3+r2**3
            lam=((2/r1+6*r1**2/q)-(2/r2+6*r2**2/q))/(4*s3)
            ok&=certify(6,'BTTB',6,lam,iv.mpf(1)/20,(0,4),rho)
        else: ok&=certify(n,('BT'*n)[:n-2],n,iv.mpf(n-1)/8,iv.mpf(1)/50,(1,n-1),rho)
    print('ALL CERTIFIED' if ok else 'PROBLEM'); sys.exit(not ok)
