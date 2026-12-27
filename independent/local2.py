# Local certificate: L = log Delta + sum lam_k (4-d_k^2), exact KKT at alpha*=(pi/n,...), Hessian of L negative definite on cube
import sys, itertools, math
from fractions import Fraction as F
import numpy as np, sympy as sp
from mpmath import iv, mp
sys.path.insert(0,'.')
from opt import mats
iv.dps=30
def field(N):
    x=sp.symbols('x'); return x, sp.Poly(sp.cyclotomic_poly(N,x),x,domain='QQ')
def exact(W):
    n=len(W)+2; N=4*n if n%2 else 2*n  # zeta_N ; e^{i pi/n}=zeta^(N/(2n)), i=zeta^(N/4)
    x,Ph=field(N); P=lambda e:sp.Poly(x**(e%N),x,domain='QQ').rem(Ph); u=N//(2*n); q=N//4
    zero=sp.Poly(0,x,domain='QQ'); c=lambda e:sp.Poly(e,x,domain='QQ')
    cos=lambda k:((P(k*u)+P(-k*u))*c(sp.Rational(1,2))).rem(Ph)
    sin=lambda k:((P(k*u)-P(-k*u))*c(sp.Rational(1,2))*P(-q)).rem(Ph)
    D=mats(W).astype(int); m=n-1; d=[];G=[]
    for s in D:
        v=c(4*int((s*s).sum())); g=[zero]*(n-2)
        for i in range(m):
            for j in range(i+1,m):
                k=8*int(s[i]*s[j])
                if k:
                    v=v+c(k)*cos(j-i)
                    for l in range(i,j): g[l]=g[l]-c(k)*sin(j-i)
        d.append(v.rem(Ph)); G.append([t.rem(Ph) for t in g])
    inv=[sp.invert(v,Ph) for v in d]
    gf=[sum((G[k][l]*inv[k] for k in range(len(D))),zero).rem(Ph) for l in range(n-2)]
    act=[k for k in range(len(D)) if (d[k]-c(4)).is_zero and np.abs(D[k]).sum()!=1]
    pr=c(1)
    for v in d: pr=(pr*v).rem(Ph)
    if n%2: # pr * cos(pi/2n)^{n(n-1)} == n^n ; e^{i pi/(2n)}=zeta_{4n}
        cc=((P(1)+P(-1))*c(sp.Rational(1,2))).rem(Ph); t=pr
        for _ in range(n*(n-1)): t=(t*cc).rem(Ph)
        ok=(t-c(n**n)).is_zero
    else:
        s3=(P(1)+P(-1)).rem(Ph); t=c(2**24)
        for _ in range(18): t=(t*(s3-c(1))).rem(Ph)
        ok=(t-pr).is_zero
    return n,D,act,gf,G,Ph,x,ok
def numeric(p,N): 
    z=sp.exp(2*sp.pi*sp.I/N); return complex(sp.N(p.as_expr().subs(list(p.gens)[0],z),30))
def ivhess(D,lamk,box,kk,mu):
    n2=len(box); m=n2+1
    A=[[iv.mpf(0)]*n2 for _ in range(n2)]
    ph={(i,j):sum(box[i:j],iv.mpf(0)) for i in range(m) for j in range(i+1,m)}
    C={e:iv.cos(p) for e,p in ph.items()}; S={e:iv.sin(p) for e,p in ph.items()}
    for k,s in enumerate(D):
        v=iv.mpf(4*int((s*s).sum())); g=[iv.mpf(0)]*n2; H=[[iv.mpf(0)]*n2 for _ in range(n2)]
        for (i,j) in ph:
            q=8*int(s[i]*s[j])
            if q:
                v+=q*C[i,j]
                for a in range(i,j):
                    g[a]-=q*S[i,j]
                    for b in range(i,j): H[a][b]-=q*C[i,j]
        if k==kk:  # L also contains -mu*(4-v)^2 ; Hessian: -2mu g g^T + 2mu (4-v) H
            ivhess.s=4-v
            for a in range(n2):
                for b in range(n2): A[a][b]+=-2*mu*g[a]*g[b]+2*mu*(4-v)*H[a][b]
        for a in range(n2):
            for b in range(n2): A[a][b]+=H[a][b]*(1/v-lamk[k])-g[a]*g[b]/(v*v)
    return A
def negdef(A):  # A<0 iff Q^T A Q<0 ; Gershgorin on the preconditioned interval matrix
    n=len(A); M=np.array([[float(mp.mpf(t.mid)) for t in r] for r in A]); _,Q=np.linalg.eigh((M+M.T)/2)
    q=[[iv.mpf(float(Q[i,j])) for j in range(n)] for i in range(n)]
    AQ=[[sum((A[i][k]*q[k][j] for k in range(n)),iv.mpf(0)) for j in range(n)] for i in range(n)]
    B=[[sum((q[k][i]*AQ[k][j] for k in range(n)),iv.mpf(0)) for j in range(n)] for i in range(n)]
    ub=[B[i][i]+sum((abs(B[i][j]) for j in range(n) if j!=i),iv.mpf(0)) for i in range(n)]
    m=max(float(mp.mpf(u.b)) for u in ub); return all(u.b<0 for u in ub),[-m]
for W in sys.argv[2:]:
    rho=float(sys.argv[1])
    MU=dict(BTTB=.25,TBBT=.25,BTBTB=.25,TBTBT=.25).get(W,0.0)
    n,D,act,gf,G,Ph,x,ok=exact(W); N=4*n if n%2 else 2*n
    print(W,'active free constraints',[tuple(D[k]) for k in act],'exact value identity:',ok)
    assert len(act)==1; k=act[0]; g=G[k]
    par=all((gf[i]*g[j]-gf[j]*g[i]).rem(Ph).is_zero for i in range(n-2) for j in range(n-2)); print(' grad f parallel to grad(d^2) exactly:',par)
    i0=next(i for i in range(n-2) if not g[i].is_zero); l0=(gf[i0]*sp.invert(g[i0],Ph)).rem(Ph)
    # interval enclosure of lambda from the real cyclotomic expression
    co=[sp.Rational(z) for z in reversed(l0.all_coeffs())]
    lam=sum((iv.mpf(z.p)/z.q*iv.cos(2*iv.pi*e/N) for e,z in enumerate(co)),iv.mpf(0)); print(' lambda in',lam)
    lk=[iv.mpf(0)]*len(D); lk[k]=lam
    c=iv.pi/n
    A=ivhess(D,lk,[c]*(n-2),k,iv.mpf(MU)); M=np.array([[float(mp.mpf(t.mid)) for t in r] for r in A]); print(' eig Hess L at alpha*:',np.linalg.eigvalsh(M))
    ivhess(D,lk,[c+iv.mpf([-rho,rho])]*(n-2),k,iv.mpf(MU)); smax=ivhess.s.b
    print(' mu',MU,'slack max on cube',mp.nstr(mp.mpf(smax),8),'need lambda-mu*smax>=0:',(lam-MU*iv.mpf(smax)).a>=0)
    # adaptive subdivision of the cube
    st=[tuple((-rho,rho) for _ in range(n-2))]; cnt=0; minp=9; bad=0
    while st:
        b=st.pop(); cnt+=1
        r,p=negdef(ivhess(D,lk,[c+iv.mpf([u,v]) for u,v in b],k,iv.mpf(MU)))
        if r: minp=min(minp,min(p)); continue
        w=max(v-u for u,v in b)
        if w<rho/64 or cnt>4000: bad+=1; break
        i=max(range(n-2),key=lambda i:b[i][1]-b[i][0]); u,v=b[i]; mid=(u+v)/2
        st.append(b[:i]+((u,mid),)+b[i+1:]); st.append(b[:i]+((mid,v),)+b[i+1:])
    print(' rho',rho,'cells',cnt,'NEGATIVE DEFINITE on cube' if not bad else 'FAILED','min pivot',minp)
