// Rigorous branch and bound for Erdos problem 1045, small n.
// Usage: bnb n WORD T rho_num rho_den astar_den mindepth_bits threads
//   Proves: every alpha in [0,pi/3]^(n-2) such that all pairwise distances of the
//   configuration Z(WORD,alpha) are <= 2 satisfies  prod_{a<b} |z_a-z_b|^2 < T,
//   except possibly for alpha in N = { |alpha_k - pi/astar_den| <= (pi/3)*rho_num/rho_den for all k }
//   (astar_den = 0 means: no exceptional neighbourhood).
// Arithmetic: outward rounded intervals on IEEE doubles (round to nearest, then widened by >= 1 ulp).
// Compile with -ffp-contract=off and WITHOUT -ffast-math.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <cstdint>
#include <vector>
#include <string>
#include <thread>
#include <mutex>
#include <atomic>
#include <algorithm>
using namespace std;
static inline double dn(double x){ return x - (fabs(x)*0x1p-52 + 0x1p-1000); }
static inline double up(double x){ return x + (fabs(x)*0x1p-52 + 0x1p-1000); }
struct I{ double l,h; };
static inline I operator+(I a,I b){ return {dn(a.l+b.l),up(a.h+b.h)}; }
static inline I operator-(I a,I b){ return {dn(a.l-b.h),up(a.h-b.l)}; }
static inline I operator*(I a,I b){
  double p=a.l*b.l,q=a.l*b.h,r=a.h*b.l,s=a.h*b.h;
  return {dn(min(min(p,q),min(r,s))),up(max(max(p,q),max(r,s)))}; }
static inline I operator*(double c,I a){ return I{c,c}*a; }
static inline I sq(I a){ double x=a.l*a.l,y=a.h*a.h; if(a.l<=0&&a.h>=0) return {0,up(max(x,y))}; return {max(0.0,dn(min(x,y))),up(max(x,y))}; }
static inline double mag(I a){ return max(fabs(a.l),fabs(a.h)); }
static inline I inv(I a){ return {dn(1/a.h),up(1/a.l)}; } // needs a.l>0
static const I PI={0x1.921fb54442d18p+1,0x1.921fb54442d19p+1};
static I PI3;            // pi/3
static const int D=20;   // angles are integer multiples of (pi/3)/2^D
static void sincosSmall(I x,I&s,I&c){ // 0<=x<=1.06, Taylor with remainder x^k/k!
  I x2=x*x, t={1,1}; c={1,1}; s=x; I u=x;
  for(int k=1;k<=12;k++){
    t=t*x2; t=t*inv(I{(double)((2*k-1)*(2*k)),(double)((2*k-1)*(2*k))}); if(k&1) c=c-t; else c=c+t;
    u=u*x2; u=u*inv(I{(double)((2*k)*(2*k+1)),(double)((2*k)*(2*k+1))}); if(k&1) s=s-u; else s=s+u; }
  // alternating series with decreasing terms: |remainder| < last term (< 1e-22)
  c.l=dn(c.l-1e-20); c.h=up(c.h+1e-20); s.l=dn(s.l-1e-20); s.h=up(s.h+1e-20);
}
static I R32; // sqrt(3)/2
static void sincosIdx(int64_t k,I&s,I&c){ // angle k*(pi/3)/2^D, k>=0
  int64_t q=k>>D, r=k&((1LL<<D)-1); I x=((double)r*0x1p-20)*PI3; I s0,c0; sincosSmall(x,s0,c0);
  static const int cn[6]={2,1,-1,-2,-1,1}; static const int sn[6]={0,1,1,0,-1,-1};
  int m=q%6; I C={cn[m]*0.5,cn[m]*0.5}, S = sn[m]==0? I{0,0} : (sn[m]>0? R32 : I{-R32.h,-R32.l});
  c=C*c0-S*s0; s=S*c0+C*s0;
}
static int n; static string W; static double T; static int64_t Nlo=1,Nhi=0; static int MINBITS;
struct Box{ int32_t c[7]; int8_t b[7]; }; // centre index c, half width 2^b (units (pi/3)/2^D)
static atomic<long long> cnt[6]; static atomic<long long> unresolved; static mutex mu;
enum{A_INF,A_PROD,A_GRAD,A_LAG,A_NBH,A_SPLIT};
static int test(const Box&B,int&split){
  int m=n-2;
  bool in=Nlo<=Nhi; for(int k=0;k<m&&in;k++){ int64_t w=1LL<<B.b[k]; if(B.c[k]-w<Nlo||B.c[k]+w>Nhi) in=false; }
  if(in) return A_NBH;
  double r[7]; for(int k=0;k<m;k++) r[k]=up((double)(1LL<<B.b[k])*0x1p-20*PI3.h);
  // unit vectors, centre (xc,yc) and box (xb,yb)
  I xc[8],yc[8],xb[8],yb[8]; int64_t th=0; double R=0; xc[0]=xb[0]={1,1}; yc[0]=yb[0]={0,0};
  for(int j=1;j<=m;j++){ th+=B.c[j-1]; R=up(R+r[j-1]); sincosIdx(th,yc[j],xc[j]);
    double e=up(up(mag(yc[j])*R)+up(R*R*0.5)), f=up(up(mag(xc[j])*R)+up(R*R*0.5));
    xb[j]={max(-1.0,dn(xc[j].l-e)),min(1.0,up(xc[j].h+e))}; yb[j]={max(-1.0,dn(yc[j].l-f)),min(1.0,up(yc[j].h+f))}; }
  // points: index 0 = first bottom, 1 = first top, point j+1 introduced by edge j; pivot piv[j] of edge j
  I PXc[9],PYc[9],PXb[9],PYb[9]; int piv[8]; int bot=0,top=1;
  PXc[0]=PYc[0]=PXb[0]=PYb[0]={0,0}; PXc[1]=PXb[1]={2,2}; PYc[1]=PYb[1]={0,0};
  for(int j=1;j<=m;j++){ int p; double s; if(W[j-1]=='B'){p=bot;s=2;top=j+1;} else {p=top;s=-2;bot=j+1;} piv[j]=p;
    PXc[j+1]=PXc[p]+s*xc[j]; PYc[j+1]=PYc[p]+s*yc[j]; PXb[j+1]=PXb[p]+s*xb[j]; PYb[j+1]=PYb[p]+s*yb[j]; }
  I G[7]; for(int k=0;k<m;k++) G[k]={0,0};
  static thread_local I Dk[36][7]; double gc_lo[36],gc_hi[36]; double Pbox=1; I Pc={1,1}; bool gradok=true; int e=0; double hiS[36];
  for(int b=1;b<n;b++) for(int a=0;a<b;a++,e++){
    I dc=sq(PXc[a]-PXc[b])+sq(PYc[a]-PYc[b]); I db=sq(PXb[a]-PXb[b])+sq(PYb[a]-PYb[b]);
    double s=0;
    for(int k=0;k<m;k++){ int j=k+1; // rotation alpha_k moves points of index >= j+1 about piv[j]
      if(b>=j+1&&a<j+1&&a!=piv[j]){ int p=piv[j];
        I c=(PXb[a]-PXb[p])*(PYb[b]-PYb[p])-(PYb[a]-PYb[p])*(PXb[b]-PXb[p]); Dk[e][k]=2.0*c; s=up(s+up(mag(Dk[e][k])*r[k])); }
      else Dk[e][k]={0,0}; }
    double lo=max(db.l,dn(dc.l-s)), hi=min(db.h,up(dc.h+s)); hiS[e]=hi;
    if(lo>4.0) return A_INF;
    Pbox=up(Pbox*min(hi,4.0)); Pc=Pc*dc; gc_lo[e]=dc.l; gc_hi[e]=dc.h;
    if(lo<=1e-9) gradok=false;
    if(gradok){ I iv=inv(I{lo,hi}); for(int k=0;k<m;k++) if(Dk[e][k].l!=0||Dk[e][k].h!=0) G[k]=G[k]+Dk[e][k]*iv; }
  }
  if(Pbox<T) return A_PROD;
  // log P(alpha) <= log P(c) - sum lam (g(c)-4) + sum_k |G_k - sum lam D_k| r_k  on the feasible set, lam>=0
  auto bound=[&](int ne,const int*es,const double*lam)->bool{
    double S=0; I H;
    for(int k=0;k<m;k++){ H=G[k]; for(int i=0;i<ne;i++) H=H-lam[i]*Dk[es[i]][k]; S=up(S+up(mag(H)*r[k])); }
    for(int i=0;i<ne;i++) S=up(S-dn(lam[i]*dn(gc_lo[es[i]]-4.0)) );
    // e^S <= 1+S+S^2 for S<=1 ; repeated squaring otherwise
    if(S>8) return false; double q=S*0.0625; q=up(q); double E = q>=0? up(up(1+q)+up(q*q)) : up(up(1+q)+up(q*q));
    if(q<-1) E=0.5; for(int i=0;i<4;i++) E=up(E*E);
    return up(Pc.h*E)<T; };
  if(gradok){
    if(bound(0,nullptr,nullptr)) return A_GRAD;
    // heuristically chosen multipliers for the (up to 3) largest centre distances that involve a moving pair
    int es[36],ne=0; for(int i=0;i<e;i++) if(hiS[i]>4.0+1e-9){ bool mv=false; for(int k=0;k<m;k++) if(Dk[i][k].l!=0||Dk[i][k].h!=0) mv=true; if(mv) es[ne++]=i; }
    sort(es,es+ne,[&](int x,int y){return gc_hi[x]>gc_hi[y];}); if(ne>4) ne=4;
    auto mid=[](I a){return 0.5*(a.l+a.h);};
    for(int i=0;i<ne;i++){ double u=0,v=0; for(int k=0;k<m;k++){ double d=mid(Dk[es[i]][k]); u+=mid(G[k])*d*r[k]*r[k]; v+=d*d*r[k]*r[k]; }
      double l=v>0?u/v:0; if(l>0){ if(bound(1,&es[i],&l)) return A_LAG; double l2=2*l; if(bound(1,&es[i],&l2)) return A_LAG; } }
    if(ne>=2){ // non-negative least squares on all selected constraints by coordinate descent
      double l[4]={0,0,0,0}; for(int it=0;it<30;it++) for(int i=0;i<ne;i++){ double u=0,v=0;
        for(int k=0;k<m;k++){ double d=mid(Dk[es[i]][k]),h=mid(G[k]); for(int q=0;q<ne;q++) if(q!=i) h-=l[q]*mid(Dk[es[q]][k]); u+=h*d*r[k]*r[k]; v+=d*d*r[k]*r[k]; }
        l[i]=v>0?max(0.0,u/v):0; }
      if(bound(ne,es,l)) return A_LAG; }
  }
  // split the coordinate with the largest effect (heuristic only)
  double best=-1; split=0; for(int k=0;k<m;k++){ double v=0; for(int i=0;i<e;i++) v+=mag(Dk[i][k])/max(0.05,gc_lo[i]); v=(v+1)*r[k]; if(B.b[k]>0&&v>best){best=v;split=k;} }
  return A_SPLIT;
}
static void run(vector<Box> st){
  long long c[6]={0},un=0;
  while(!st.empty()){ Box B=st.back(); st.pop_back(); int s=0; int t=test(B,s); c[t]++;
    if(t==A_SPLIT){ if(B.b[s]<=MINBITS){ un++; if(un<=2){ lock_guard<mutex> g(mu); printf("  UNRESOLVED centre:"); for(int k=0;k<n-2;k++) printf(" %.5f",B.c[k]*0x1p-20*M_PI/3); printf("\n"); } if(un>50) break; continue; }
      B.b[s]--; int h=1<<B.b[s]; Box X=B,Y=B; X.c[s]-=h; Y.c[s]+=h; st.push_back(X); st.push_back(Y); } }
  for(int i=0;i<6;i++) cnt[i]+=c[i]; unresolved+=un;
}
int main(int argc,char**argv){
  if(argc<9){ fprintf(stderr,"args\n"); return 2; }
  n=atoi(argv[1]); W=argv[2]; T=atof(argv[3]); double rn=atof(argv[4]),rd=atof(argv[5]); int ad=atoi(argv[6]); MINBITS=atoi(argv[7]); int nt=atoi(argv[8]);
  if(n<3||n>9||(int)W.size()!=n-2||W.find_first_not_of("BT")!=string::npos||MINBITS<0||MINBITS>=D||nt<1||!(T>0)||!(rn>0)||!(rd>0)){ fprintf(stderr,"bad arguments\n"); return 2; }
  PI3=PI*inv(I{3,3}); { double s=sqrt(3.0); R32={dn(s)*0.5,up(s)*0.5}; }
  if(ad>0){ // N in units (pi/3)/2^D: centre 3*2^D/ad, radius 2^D*rn/rd ; rounded inwards
    double u=(double)(1<<D); Nlo=(int64_t)ceil(3*u/ad-u*rn/rd)+1; Nhi=(int64_t)floor(3*u/ad+u*rn/rd)-1; }
  Box B0; for(int k=0;k<n-2;k++){ B0.c[k]=1<<(D-1); B0.b[k]=D-1; }
  // breadth-first presplit for load balancing
  vector<Box> q={B0}; int s; size_t head=0; long long pre[6]={0};
  while(head<q.size()&&q.size()-head<4000){ Box B=q[head++]; int t=test(B,s); pre[t]++; if(t==A_SPLIT){ if(B.b[s]<=MINBITS){ unresolved++; continue; } B.b[s]--; int h=1<<B.b[s]; Box X=B,Y=B; X.c[s]-=h; Y.c[s]+=h; q.push_back(X); q.push_back(Y);} }
  for(int i=0;i<6;i++) cnt[i]+=pre[i];
  atomic<size_t> nx(head); vector<thread> th; for(int i=0;i<nt;i++) th.emplace_back([&]{ size_t j; while((j=nx++)<q.size()) run({q[j]}); }); for(auto&t:th) t.join();
  long long tot=0; for(int i=0;i<6;i++) tot+=cnt[i];
  printf("n=%d word=%s T=%.17g N=[%lld,%lld] boxes=%lld infeasible=%lld product=%lld gradient=%lld lagrange=%lld inN=%lld split=%lld UNRESOLVED=%lld %s\n",n,W.c_str(),T,(long long)Nlo,(long long)Nhi,tot,(long long)cnt[0],(long long)cnt[1],(long long)cnt[2],(long long)cnt[3],(long long)cnt[4],(long long)cnt[5],(long long)unresolved, unresolved==0?"PROVED":"FAILED");
  return unresolved!=0;
}
