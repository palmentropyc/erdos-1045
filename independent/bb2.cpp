// Exhaustive check: Delta <= T on all feasible alpha in [0,pi/3]^(n-2), word by word.
// d_k^2 = M_k0 + sum_e M_ke cos(phi_e), e=(i,j), phi_e = theta_j-theta_i = sum of alphas.
// For any m_k>0, lambda_k>=0 and feasible alpha:
//   log Delta <= sum_k [log m_k -1 + d_k^2/m_k] + sum_k lambda_k (4-d_k^2) = K + sum_e C_e cos(phi_e)
// bounded on a box by Taylor at the centre with second-order remainder.
#include <cstdio>
#include <cmath>
#include <vector>
#include <string>
#include <thread>
#include <atomic>
#include <mutex>
#include <algorithm>
#include <random>
#include <cstdlib>
#include <cstring>
using namespace std;
const double PI3=1.0471975511965979; // > pi/3 (pi/3=1.04719755119659774615)
struct Word{ int n,m,K,E; string W; int s[21][6]; double M0[21],M[21][15]; int ei[15],ej[15]; bool fr[21];
 void init(const string&w){W=w;n=w.size()+2;m=n-1;vector<vector<int>>P;vector<int>b(m,0),t(m,0);t[0]=1;P.push_back(b);P.push_back(t);
  for(int j=1;j<m;j++){ if(w[j-1]=='B'){t=b;t[j]+=1;P.push_back(t);} else {b=t;b[j]-=1;P.push_back(b);} }
  E=0;for(int i=0;i<m;i++)for(int j=i+1;j<m;j++){ei[E]=i;ej[E]=j;E++;}
  K=0;for(int p=0;p<n;p++)for(int q=p+1;q<n;q++){int nz=0,c=0;for(int i=0;i<m;i++){s[K][i]=P[p][i]-P[q][i];c+=s[K][i]*s[K][i];nz+=s[K][i]!=0;}
   M0[K]=4*c;for(int e=0;e<E;e++)M[K][e]=8*s[K][ei[e]]*s[K][ej[e]];fr[K]=!(nz==1);K++;}
 }};
struct Box{double lo[5],hi[5];};
struct Ev{double ub;bool infeas;double g[5];int ik;double mk[21],lam[21];};
#include "iv.h"

// returns upper bound for log Delta over feasible part of the box (or infeas)
static void evalBox(const Word&w,const Box&b,double thr,Ev&o,int sweeps=6){
 int m=w.m,D=m-1,E=w.E,K=w.K; double c[5],r[5],th[6],ct[6],st[6];
 th[0]=0;ct[0]=1;st[0]=0;
 for(int i=0;i<D;i++){c[i]=0.5*(b.lo[i]+b.hi[i]);r[i]=max(b.hi[i]-c[i],c[i]-b.lo[i])*(1+1e-15)+1e-15;th[i+1]=th[i]+c[i];ct[i+1]=cos(th[i+1]);st[i+1]=sin(th[i+1]);}
 double C[15],S[15],R[15],hp[15],hm[15]; // hp: remainder factor for coefficient +1, hm for -1
 for(int e=0;e<E;e++){int i=w.ei[e],j=w.ej[e];C[e]=ct[i]*ct[j]+st[i]*st[j];S[e]=st[j]*ct[i]-ct[j]*st[i];double q=0;for(int l=i;l<j;l++)q+=r[l];R[e]=q;
  double sl=fabs(S[e])*q+0.5*q*q+1e-14;double mn=max(-1.0,C[e]-sl),mx=min(1.0,C[e]+sl);
  hp[e]=0.5*q*q*max(0.0,-mn);hm[e]=0.5*q*q*max(0.0,mx);}
 double d[21],a[21][5],qk[21],ub[21],mk[21],wk[21],lam[21];
 double cst=0,mag=0;
 o.infeas=false;
 for(int k=0;k<K;k++){lam[k]=0;double v=w.M0[k];double g[6]={0,0,0,0,0,0};double rp=0,rm=0;
  for(int e=0;e<E;e++){double M=w.M[k][e];if(M==0)continue;v+=M*C[e];double t=-M*S[e];
    for(int l=w.ei[e];l<w.ej[e];l++)g[l]+=t;
    if(M>0){rp+=M*hp[e];rm+=M*hm[e];}else{rp-=M*hm[e];rm-=M*hp[e];}}
  double lin=0;for(int l=0;l<D;l++){a[k][l]=g[l];lin+=fabs(g[l])*r[l];}
  d[k]=v;qk[k]=rm;ub[k]=min(4.0,v+lin+rp+1e-11);double lb=v-lin-rm-1e-11;
  if(lb>4){o.infeas=true;o.ik=k;return;}
  if(ub[k]<=1e-10)ub[k]=1e-10; // still a valid (positive) tangency point
  mk[k]=max(v,ub[k]/3);if(mk[k]>4)mk[k]=4;
 }
 // choose lambda heuristically: coordinate descent on convex dual
 double P0=0,G[5]={0,0,0,0,0};
 for(int k=0;k<K;k++){P0+=log(mk[k])-1+d[k]/mk[k];for(int l=0;l<D;l++)G[l]+=a[k][l]/mk[k];}
 double h0=0;for(int e=0;e<E;e++){double ce=0;for(int k=0;k<K;k++)ce+=w.M[k][e]/mk[k];h0+=ce>0?ce*hp[e]:-ce*hm[e];}
 auto obj=[&](){double v=P0+h0;for(int k=0;k<K;k++)v+=lam[k]*(4-d[k]+qk[k]);for(int l=0;l<D;l++)v+=r[l]*fabs(G[l]);return v;};
 double cur=obj();
 if(cur>thr-1e-9)for(int sw=0;sw<sweeps;sw++){
  double before=cur;
  for(int k=0;k<K;k++){if(!w.fr[k])continue;
   // min over x>=0 of x*s + sum r_l |H_l - x a_l|, H=G+lam a
   double s=4-d[k]+qk[k],H[5];for(int l=0;l<D;l++)H[l]=G[l]+lam[k]*a[k][l];
   pair<double,double>bp[5];int nb=0;double slope=s;
   for(int l=0;l<D;l++){double al=a[k][l];if(al==0)continue;double x=H[l]/al,wt=r[l]*fabs(al);
     if(x>0){slope-=wt;bp[nb++]={x,2*wt};}else slope+=wt;}
   double x=0;if(slope<0){sort(bp,bp+nb);for(int q=0;q<nb;q++){x=bp[q].first;slope+=bp[q].second;if(slope>=0)break;}
     if(slope<0){x=nb?bp[nb-1].first:0; x=min(x*4+1,1e4);} }
   lam[k]=x;for(int l=0;l<D;l++)G[l]=H[l]-x*a[k][l];
  }
  cur=obj();if(cur<thr-1e-9||before-cur<1e-4*max(1e-3,cur-thr))break;
 }
 for(int k=0;k<K;k++){o.mk[k]=mk[k];o.lam[k]=lam[k];}
 // evaluation with the chosen multipliers
 double Cc[15];for(int e=0;e<E;e++)Cc[e]=0;cst=0;
 for(int k=0;k<K;k++){double iv=1/mk[k];double wt=iv-lam[k];double lg=log(mk[k]);
  cst+=lg-1+wt*w.M0[k]+4*lam[k];mag+=fabs(lg)+1+(iv+lam[k])*(w.M0[k]+4);
  for(int e=0;e<E;e++){Cc[e]+=wt*w.M[k][e];mag+=(iv+lam[k])*fabs(w.M[k][e]);}}
 double v=cst;for(int l=0;l<D;l++)o.g[l]=0;
 for(int e=0;e<E;e++){v+=Cc[e]*C[e]+(Cc[e]>0?Cc[e]*hp[e]:-Cc[e]*hm[e]);double t=-Cc[e]*S[e];for(int l=w.ei[e];l<w.ej[e];l++)o.g[l]+=t;}
 for(int l=0;l<D;l++)v+=fabs(o.g[l])*r[l];
 o.ub=v+1e-12*mag;
 // split score
 for(int l=0;l<D;l++){double q=0;for(int e=0;e<E;e++)if(w.ei[e]<=l&&l<w.ej[e])q+=(Cc[e]>0?Cc[e]*hp[e]:-Cc[e]*hm[e])/(R[e]+1e-300);o.g[l]=(fabs(o.g[l])+q)*r[l];}
}
static double exactLog(const Word&w,const double*al,double&mx){double th[6]={0};for(int i=0;i<w.m-1;i++)th[i+1]=th[i]+al[i];double f=0;mx=0;
 for(int k=0;k<w.K;k++){double x=0,y=0;for(int i=0;i<w.m;i++){x+=2*w.s[k][i]*cos(th[i]);y+=2*w.s[k][i]*sin(th[i]);}double d=x*x+y*y;mx=max(mx,d);f+=log(d);}return f;}
I targetI(int n){I p=PIv();if(n==5)return I(5)*ilog(I(5))-I(20)*ilog(icos(p/I(10)));if(n==6)return I(24)*ilog(I(2))+I(18)*ilog(isqrt(I(3))-I(1));return I(7)*ilog(I(7))-I(42)*ilog(icos(p/I(14)));}
double target(int n){double p=acos(-1.0);return n==5?log(pow(5,5))-20*log(cos(p/10)):n==6?24*log(2.0)+18*log(sqrt(3.0)-1):7*log(7.0)-42*log(cos(p/14));}
int main(int c,char**v){
 // bb n factor minwidth [word=thrfactor-specific | all] [threads]
 int n=atoi(v[1]);double fac=atof(v[2]),minw=atof(v[3]);string only=c>4?v[4]:"all";int T=c>5?atoi(v[5]):6;int D=n-2;double rho=getenv("RHO")?atof(getenv("RHO")):0;const double thrLo=(targetI(n)+ilog(I(fac))).lo;atomic<long>vfail(0),nbh(0);double pn=acos(-1.0)/n;string mw=n==5?"BTB":n==6?"BTTB":"BTBTB",mw2=mw;for(char&ch:mw2)ch=ch=='B'?'T':'B';double thr=target(n)+log(fac)-1e-11;
 vector<Word>ws;for(int x=0;x<(1<<D);x++){string s;for(int i=0;i<D;i++)s+=(x>>(D-1-i)&1)?'T':'B';if(only!="all"&&only!="test"&&only!=s)continue;Word w;w.init(s);ws.push_back(w);}
 if(only=="test"){ // soundness: random boxes, random feasible points inside
  mt19937_64 g(5);uniform_real_distribution<double>U(0,1);long tot=0,bad=0,inf=0;double worst=1e9;
  for(long it=0;it<(long)(minw);it++){Word&w=ws[g()%ws.size()];Box b;double h=pow(10,-4*U(g));for(int i=0;i<D;i++){double q=PI3*(U(g)<.3?U(g)*.05:U(g)),z=h*U(g)*PI3/2;b.lo[i]=max(0.0,q-z);b.hi[i]=min(PI3,q+z);}
   Ev o;evalBox(w,b,U(g)<.5?-1e9:thr,o);
   for(int j=0;j<20;j++){double al[5],mx;for(int i=0;i<D;i++){double u=U(g);if(j<8)u=u<.5?0:1;al[i]=b.lo[i]+u*(b.hi[i]-b.lo[i]);}double f=exactLog(w,al,mx);if(mx>4)continue;tot++;if(o.infeas){inf++;bad++;continue;}double gap=o.ub-f;worst=min(worst,gap);if(gap<0)bad++;}}
  printf("soundness: feasible samples %ld violations %ld (in 'infeasible' boxes %ld) min gap %.3e\n",tot,bad,inf,worst);return 0;}
 int pre=n>=7?3:2; long per=1;for(int i=0;i<D;i++)per<<=pre; long total=per*ws.size();
 atomic<long>next(0);mutex mu;struct St{long boxes=0,inf=0,und=0;double lo[5],hi[5];double wmax=0;};vector<St>S(ws.size());for(auto&s:S)for(int i=0;i<5;i++){s.lo[i]=9;s.hi[i]=-9;}
 auto work=[&](){vector<Box>st;vector<St>L=S;
  for(;;){long id=next++;if(id>=total)break;int wi=id/per;long q=id%per;const Word&w=ws[wi];Box b;
   for(int i=0;i<D;i++){int k=q&((1<<pre)-1);q>>=pre;b.lo[i]=PI3*k/(1<<pre);b.hi[i]=k+1==(1<<pre)?PI3:PI3*(k+1)/(1<<pre);}
   st.push_back(b);St&s=L[wi];
   while(!st.empty()){b=st.back();st.pop_back();s.boxes++;
    if(rho>0&&(w.W==mw||w.W==mw2)){bool in=true;for(int i=0;i<D;i++)if(b.lo[i]<pn-rho||b.hi[i]>pn+rho)in=false;if(in){nbh++;continue;}}
    Ev o;evalBox(w,b,thr,o);
    if(o.infeas){if(!verifyInf(w.W,b.lo,b.hi,o.ik))vfail++;s.inf++;continue;}
    if(o.ub<thr){if(!verifyUB(w.W,b.lo,b.hi,o.mk,o.lam,thrLo))vfail++;continue;}
    double wd=0;for(int i=0;i<D;i++)wd=max(wd,b.hi[i]-b.lo[i]);
    if(wd<minw){s.und++;for(int i=0;i<D;i++){s.lo[i]=min(s.lo[i],b.lo[i]);s.hi[i]=max(s.hi[i],b.hi[i]);}continue;}
    int bi=0;double bs=-1;for(int i=0;i<D;i++){double z=b.hi[i]-b.lo[i];if(z<0.3*wd)continue;if(o.g[i]>bs){bs=o.g[i];bi=i;}}
    double mid=0.5*(b.lo[bi]+b.hi[bi]);Box e=b;e.hi[bi]=mid;b.lo[bi]=mid;st.push_back(b);st.push_back(e);}
  }
  lock_guard<mutex>g(mu);for(size_t i=0;i<ws.size();i++){S[i].boxes+=L[i].boxes;S[i].inf+=L[i].inf;S[i].und+=L[i].und;for(int j=0;j<5;j++){S[i].lo[j]=min(S[i].lo[j],L[i].lo[j]);S[i].hi[j]=max(S[i].hi[j],L[i].hi[j]);}}
 };
 vector<thread>t;for(int i=0;i<T;i++)t.emplace_back(work);for(auto&x:t)x.join();
 long B=0,Un=0;double p=acos(-1.0)/n;for(size_t i=0;i<ws.size();i++){B+=S[i].boxes;Un+=S[i].und;if(S[i].und||only=="all"&&c>6||only!="all"){printf("%s boxes %ld infeas %ld undecided %ld",ws[i].W.c_str(),S[i].boxes,S[i].inf,S[i].und);if(S[i].und){printf(" hull/(pi/n):");for(int j=0;j<D;j++)printf(" [%.5f,%.5f]",S[i].lo[j]/p,S[i].hi[j]/p);}puts("");}}
 if(rho>0)printf("skipped boxes inside |alpha-pi/n|<=%g: %ld\n",rho,nbh.load());printf("interval re-verification failures: %ld\n",vfail.load());printf("n=%d words=%zu factor=%.8g boxes=%ld undecided=%ld -> %s\n",n,ws.size(),fac,B,Un,Un?"UNDECIDED BOXES":"ALL EXCLUDED: Delta < factor*target");
}
