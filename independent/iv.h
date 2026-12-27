// Independent leaf verifier: outward rounded intervals (nextafter), own geometry from the word.
// Assumes IEEE double + - * / sqrt correctly rounded; libm sin/cos/log within 4 ulp.
struct I{double lo,hi;I(double a=0):lo(a),hi(a){}I(double a,double b):lo(a),hi(b){}};
inline double dn(double x){return nextafter(x,-INFINITY);} inline double up(double x){return nextafter(x,INFINITY);}
inline I operator+(I a,I b){return I(dn(a.lo+b.lo),up(a.hi+b.hi));}
inline I operator-(I a,I b){return I(dn(a.lo-b.hi),up(a.hi-b.lo));}
inline I operator*(I a,I b){double p=a.lo*b.lo,q=a.lo*b.hi,r=a.hi*b.lo,s=a.hi*b.hi;return I(dn(min(min(p,q),min(r,s))),up(max(max(p,q),max(r,s))));}
inline I operator/(I a,I b){if(b.lo<=0)abort();double p=a.lo/b.lo,q=a.lo/b.hi,r=a.hi/b.lo,s=a.hi/b.hi;return I(dn(min(min(p,q),min(r,s))),up(max(max(p,q),max(r,s))));}
inline double dn4(double x){return dn(dn(dn(dn(x))));} inline double up4(double x){return up(up(up(up(x))));}
inline I PIv(){return I(3.141592653589793,3.1415926535897936);} // pi=3.14159265358979323846 ; doubles 3.141592653589793116 , next
inline I ilog(I a){return I(dn4(log(a.lo)),up4(log(a.hi)));}
inline I isqrt(I a){return I(dn(sqrt(a.lo)),up(sqrt(a.hi)));}
// sin/cos of a tiny interval (or point): value at lo, widened by width (|derivative|<=1)
inline I icos(I a){double c=cos(a.lo),w=up(a.hi-a.lo);return I(max(-1.0,dn(dn4(c)-w)),min(1.0,up(up4(c)+w)));}
inline I isin(I a){double c=sin(a.lo),w=up(a.hi-a.lo);return I(max(-1.0,dn(dn4(c)-w)),min(1.0,up(up4(c)+w)));}
inline double iabs(I a){return max(fabs(a.lo),fabs(a.hi));}
struct Geo{int n,m,K;int s[21][6];};
// points by simulating the word: coordinates as integer combos of 2e^{i theta_j}
static Geo geo(const string&W){Geo g;g.n=W.size()+2;g.m=g.n-1;g.K=0;int pt[7][6]={{0}};int bi=0,ti=1;pt[1][0]=1;
 for(int j=1;j<g.m;j++){int np=j+1;if(W[j-1]=='B'){for(int l=0;l<6;l++)pt[np][l]=pt[bi][l];pt[np][j]++;ti=np;}else{for(int l=0;l<6;l++)pt[np][l]=pt[ti][l];pt[np][j]--;bi=np;}}
 for(int p=0;p<g.n;p++)for(int q=p+1;q<g.n;q++){for(int l=0;l<6;l++)g.s[g.K][l]=pt[p][l]-pt[q][l];g.K++;}return g;}
// upper bound of A0 + sum_{i<j} Co_ij cos(theta_j-theta_i) over the box
static double ubTrig(int m,I A0,I Co[6][6],const double*lo,const double*hi){
 I c[5],x[5];for(int i=0;i<m-1;i++){double z=0.5*(lo[i]+hi[i]);c[i]=I(z);x[i]=I(lo[i],hi[i])-I(z);}
 I val=A0;I gr[5];double rem=0;
 for(int i=0;i<m;i++){I ph(0),dl(0);for(int j=i+1;j<m;j++){ph=ph+c[j-1];dl=dl+x[j-1];I q=Co[i][j];if(q.lo==0&&q.hi==0)continue;
   val=val+q*icos(ph);I t=I(0)-q*isin(ph);for(int l=i;l<j;l++)gr[l]=gr[l]+t;
   // remainder -q cos(xi) dl^2/2 , xi in ph+dl
   double w=iabs(dl);I cr=icos(ph);double sl=up(up(iabs(isin(ph))*w)+up(0.5*up(w*w)));I cx(max(-1.0,dn(cr.lo-sl)),min(1.0,up(cr.hi+sl)));
   I rr=(I(0)-q)*cx;double rh=max(0.0,rr.hi);rem=up(rem+up(rh*up(0.5*up(w*w))));}}
 double v=up(val.hi+rem);for(int l=0;l<m-1;l++)v=up(v+(gr[l]*x[l]).hi);return v;}
static bool verifyInf(const string&W,const double*lo,const double*hi,int k){Geo g=geo(W);I Co[6][6];I A0(0);
 for(int i=0;i<g.m;i++){A0=A0-I(4*g.s[k][i]*g.s[k][i]);for(int j=i+1;j<g.m;j++)Co[i][j]=I(-8*g.s[k][i]*g.s[k][j]);}
 return ubTrig(g.m,A0,Co,lo,hi)<-4;}
static bool verifyUB(const string&W,const double*lo,const double*hi,const double*mk,const double*lam,double thr){Geo g=geo(W);I Co[6][6];I A0(0);
 for(int k=0;k<g.K;k++){if(!(mk[k]>0)||!(lam[k]>=0))return false;I w=I(1)/I(mk[k])-I(lam[k]);A0=A0+ilog(I(mk[k]))-I(1)+I(4)*I(lam[k]);
  for(int i=0;i<g.m;i++){if(!g.s[k][i])continue;A0=A0+w*I(4);for(int j=i+1;j<g.m;j++)if(g.s[k][j])Co[i][j]=Co[i][j]+w*I(8*g.s[k][i]*g.s[k][j]);}}
 return ubTrig(g.m,A0,Co,lo,hi)<thr;}
