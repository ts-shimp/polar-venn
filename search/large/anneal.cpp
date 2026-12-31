// Polar + rotationally symmetric monotone simple n-Venn search on a linked wiring diagram: every move is O(1).
// Nodes 2k and 2k+1 are images of each other under the half-turn. Ports: 0 in-low 1 in-high 2 out-low 3 out-high.
// Port p of v corresponds to port 3-p of v^1; up/down mirroring is p^1. sh: label(neighbour)=label(me)+sh mod n.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <ctime>
#include <vector>
#include <string>
using namespace std;typedef unsigned U;typedef unsigned long long UL;
struct Node{int nb[4];signed char sh[4];U L;unsigned char lo,hi;};
int n,m,NC,N;U ALL;static Node g[80000];int*cls;static int cnt[40000];int lev[40];int M,D;double wt[40];
static UL s0,s1;static inline UL rn(){UL a=s0,b=s1;s0=b;a^=a<<23;s1=a^b^(a>>17)^(b>>26);return s1+b;}
static inline double rf(){return (rn()>>11)*0x1p-53;}static inline U ri(U k){return (U)(((rn()>>32)*(UL)k)>>32);}
static inline int md(int x){x%=n;return x<0?x+n:x;}
static inline int ad(int a,int b){a+=b;return a>=n?a-n:a;} // both in [0,n)
static inline int ng(int a){return a?n-a:0;}
static inline U rot(U s,int d){return d?((s<<d)|(s>>(n-d)))&ALL:s;}
static inline U neg(U s){U r=s&1;for(int i=1;i<n;i++)if(s>>i&1)r|=1u<<(n-i);return r;}
static inline int str(int v,int p){return p==0||p==3?g[v].lo:g[v].hi;}
static inline void lk(int a,int b,int s){g[a>>2].nb[a&3]=b;g[a>>2].sh[a&3]=s;g[b>>2].nb[b&3]=a;g[b>>2].sh[b&3]=ng(s);}
static void gauge(int v,int d){if(!d)return;Node&x=g[v];x.lo=ad(x.lo,d);x.hi=ad(x.hi,d);x.L=rot(x.L,d);int e=ng(d);
 for(int p=0;p<4;p++){x.sh[p]=ad(x.sh[p],e);int b=x.nb[p];g[b>>2].sh[b&3]=ad(g[b>>2].sh[b&3],d);}}
struct Tri{int c2,c3;};
static inline bool tri(int c1,int t,Tri&r){const Node&a=g[c1];int x=a.nb[3^t],y=a.nb[2^t];if((x&3)!=(0^t)||(y&3)!=(0^t))return false;int c2=x>>2,c3=y>>2;
 if(c2==c3||c3==c1||g[c2].nb[2^t]!=(c3<<2|(1^t)))return false;if(ad(a.sh[3^t],g[c2].sh[2^t])!=a.sh[2^t])return false;r.c2=c2;r.c3=c3;return true;}
static inline void sync(int v){v&=~1;gauge(v+1,md(-g[v].lo-g[v+1].lo));}
static void flip(int c1,int t,int ref3=0){int c2=g[c1].nb[3^t]>>2,c3=g[c1].nb[2^t]>>2;if(ref3){gauge(c1,g[c1].sh[2^t]);gauge(c2,g[c2].sh[2^t]);}else{gauge(c2,ng(g[c1].sh[3^t]));gauge(c3,ng(g[c1].sh[2^t]));}
 int os[6]={c1<<2|(0^t),c1<<2|(1^t),c2<<2|(1^t),c3<<2|(2^t),c3<<2|(3^t),c2<<2|(3^t)};
 int ns[6]={c2<<2|(0^t),c3<<2|(0^t),c3<<2|(1^t),c2<<2|(2^t),c1<<2|(2^t),c1<<2|(3^t)};
 int e[6],s[6];for(int i=0;i<6;i++){e[i]=g[os[i]>>2].nb[os[i]&3];s[i]=g[os[i]>>2].sh[os[i]&3];int w=e[i]>>2;if(w==c1||w==c2||w==c3)for(int k=0;k<6;k++)if(e[i]==os[k]){e[i]=ns[k];break;}}
 int x=str(c1,0^t),y=str(c1,1^t),z=str(c2,1^t);U L=g[c1].L;
 for(int i=0;i<6;i++)lk(ns[i],e[i],s[i]);
 lk(c3<<2|(2^t),c2<<2|(1^t),0);lk(c2<<2|(3^t),c1<<2|(0^t),0);lk(c3<<2|(3^t),c1<<2|(1^t),0);
 g[c3].L=L^1u<<y;g[c2].L=L;g[c1].L=L^1u<<z;
 int A[3]={c3,c2,c1},lo[3]={y,x,x},hi[3]={z,z,y};for(int i=0;i<3;i++){g[A[i]].lo=t?hi[i]:lo[i];g[A[i]].hi=t?lo[i]:hi[i];}
 int l=__builtin_popcount(L);if(t){lev[l]--;lev[l-1]++;}else{lev[l]--;lev[l+1]++;}}
// insert crossing pair k1,k2 between low edge leaving slot a and high edge leaving slot b; label(slot node)=label(face)+da/db
static void insp(int a,int da,int b,int db,int k1,int k2,U F,int la,int lb){
 g[k1].lo=la;g[k1].hi=lb;g[k1].L=F;g[k2].lo=lb;g[k2].hi=la;g[k2].L=F^1u<<la^1u<<lb;
 int w=g[a>>2].nb[a&3],s=g[a>>2].sh[a&3];lk(a,k1<<2|0,ng(da));lk(k2<<2|2,w,ad(da,s));
 w=g[b>>2].nb[b&3];s=g[b>>2].sh[b&3];lk(b,k1<<2|1,ng(db));lk(k2<<2|3,w,ad(db,s));
 lk(k1<<2|2,k2<<2|0,0);lk(k1<<2|3,k2<<2|1,0);lev[__builtin_popcount(F)]+=2;}
static void rmp(int c1,int c2){int s=g[c1].sh[3],a=g[c1].nb[0],sa=ng(g[c1].sh[0]),b=g[c2].nb[2],sb=g[c2].sh[2];lev[__builtin_popcount(g[c1].L)]-=2;
 lk(a,b,ad(ad(sa,s),sb));a=g[c1].nb[1];sa=ng(g[c1].sh[1]);b=g[c2].nb[3];sb=g[c2].sh[3];lk(a,b,ad(ad(sa,s),sb));}
static void freepair(int v){v&=~1;int l=N-2;if(v!=l)for(int k=0;k<2;k++){Node x=g[l+k];g[v+k]=x;}
 if(v!=l)for(int k=0;k<2;k++)for(int p=0;p<4;p++){int b=g[v+k].nb[p];if((b>>2&~1)==l){b-=(l-v)<<2;g[v+k].nb[p]=b;}g[b>>2].nb[b&3]=(v+k)<<2|p;}
 N-=2;}
static double E0,lam,T;static double dE;
static unsigned char rkc[40000];static double wmr[40],wdr[40];
static inline void add(int c){int x=cnt[c]++;if(x==0){M--;dE-=wmr[rkc[c]];}else{D++;dE+=wdr[rkc[c]];}}
static inline void rem(int c){int x=--cnt[c];if(x==0){M++;dE+=wmr[rkc[c]];}else{D--;dE-=wdr[rkc[c]];}}
static inline bool acc(){return dE<=0||rf()<exp(-dE/T);}
static int fr=0; static inline bool frz(U s){int k=__builtin_popcount(s);return k<=fr||k>=n-fr;}
static void compound(int a,int t,int k1,int k2){ // edge a.3^t -> b.0^t ; result k1 b a k2
 int b=g[a].nb[3^t]>>2,s=g[a].sh[3^t],q=1^t;int y=ad(str(b,q),ng(s)),o=str(a,q),x=str(a,0^t);
 int ea=g[a].nb[q],sa=g[a].sh[q],eb=g[b].nb[q],sb=ad(s,g[b].sh[q]);U L=g[a].L; // face frame=a frame; label(src)=label(a)+sh
 if(!t)insp(ea,sa,eb,sb,k1,k2,L^1u<<o,o,y);else insp(eb,sb,ea,sa,k1,k2,L^1u<<o,y,o);
 flip(k2,t^1);(void)x;}
static void uncompound(int b,int t){ // k1 b a k2 -> a b
 int k1=g[b].nb[1^t]>>2,k2=g[b].nb[2^t]>>2;flip(b,t);rmp(k1,k2);}
static UL st[8];
static inline void step(double pi,double pc){int v=ri(N);double r=rf();int m0=M,d0=D;dE=0;
 if(r<pi){
  if(r<pi*pc){int t=rn()>>40&1;int e=g[v].nb[3^t];if((e&3)!=(0^t))return;int b=e>>2;int y=ad(str(b,1^t),ng(g[v].sh[3^t])),x=str(v,0^t);U L=g[v].L;
   U r1=L^1u<<x^1u<<y,r2=L^1u<<y;if(fr&&(frz(r1)||frz(r2)))return;
   bool ax=b==(v^1);int c1=cls[r1],c2=cls[r2];add(c1);if(!ax)add(c2);
   if(!acc()){cnt[c1]--;if(!ax)cnt[c2]--;M=m0;D=d0;return;}
   if(ax){int k=N;N+=2;compound(v,t,k,k+1);sync(k);sync(v);}else{int k=N;N+=4;compound(v,t,k,k+2);compound(b^1,t,k+3,k+1);sync(k);sync(k+2);sync(v);sync(b);}st[0]++;return;}
  // plain insertion in the right face of v
  int el[64],dl[64],eu[64],du[64],a=0,c=0;int e=v<<2|2,d=0;for(;;){if(a==64)return;el[a]=e;dl[a++]=d;int w=g[e>>2].nb[e&3];d=ad(d,g[e>>2].sh[e&3]);if((w&3)==0)break;e=(w&~3)|3;}
  e=v<<2|3;d=0;for(;;){if(c==64)return;eu[c]=e;du[c++]=d;int w=g[e>>2].nb[e&3];d=ad(d,g[e>>2].sh[e&3]);if((w&3)==1)break;e=(w&~3)|2;}
  int i=ri(a),j=ri(c);int A=ad(str(el[i]>>2,el[i]&3),ng(dl[i])),B=ad(str(eu[j]>>2,eu[j]&3),ng(du[j]));U F=g[v].L^1u<<g[v].lo^1u<<g[v].hi,G=F^1u<<A^1u<<B;
  if(fr&&frz(F))return;int c1=cls[F],c2=cls[G];add(c1);add(c2);if(!acc()){cnt[c1]--;cnt[c2]--;M=m0;D=d0;return;}
  int a1=el[i],b1=eu[j],da=dl[i],db=du[j];int wa=g[a1>>2].nb[a1&3],sa=ad(da,g[a1>>2].sh[a1&3]),wb=g[b1>>2].nb[b1&3],sb=ad(db,g[b1>>2].sh[b1&3]);
  int k1=N,k2=N+2;N+=4;insp(a1,da,b1,db,k1,k2,F,A,B);
  // mirror: low' = image of high edge, sources are images of old targets
  int la=(wb^4)^3,lda=ng(sb),hb=(wa^4)^3,hdb=ng(sa);
  if(rn()>>40&1){ if(la==b1){la=k2<<2|3;lda=ng(ad(ad(db,db),ad(sb,ng(db))));} if(hb==a1){hb=k2<<2|2;hdb=ng(ad(ad(da,da),ad(sa,ng(da))));} }
  insp(la,lda,hb,hdb,k2^1,k1^1,~neg(F)&ALL,ng(B),ng(A));st[1]++;return;}
 Node&x=g[v];int p=x.nb[2],q=x.nb[3];
 if(p>>2==q>>2){if((p&3)!=0||(q&3)!=1||x.sh[2]!=x.sh[3])return;U F=x.L,G=F^1u<<x.lo^1u<<x.hi;int l=__builtin_popcount(F);if(lev[l]<4)return;if(fr&&frz(F))return;
  int c1=cls[F],c2=cls[G];rem(c1);rem(c2);if(!acc()){cnt[c1]++;cnt[c2]++;M=m0;D=d0;return;}
  int w=p>>2;rmp(v,w);rmp(w^1,v^1);int a=v|1,b=w|1;if(a<b)swap(a,b);freepair(a);freepair(b);st[2]++;return;}
 Tri R;int t;if(tri(v,0,R))t=0;else if(tri(v,1,R))t=1;else return;
 if(R.c3==(R.c2^1))return;U F=x.L^1u<<x.lo^1u<<x.hi;bool ax=R.c2==(v^1);
 int k1=x.nb[1^t]>>2;bool un=(x.nb[1^t]&3)==(2^t)&&g[R.c2].nb[1^t]==(k1<<2|(3^t))&&k1!=R.c3&&ad(ng(x.sh[1^t]),x.sh[3^t])==ng(g[R.c2].sh[1^t]);
 if(ax&&!un)return;
 if(ax||(un&&(rn()>>40&1))){U G=g[R.c2].L;if(fr&&(frz(F)||frz(G)))return;int c1=cls[F],c2=cls[G];if(!ax&&((k1^1)==R.c3||(k1^1)==v))return;rem(c1);if(!ax)rem(c2);
  if(!acc()){cnt[c1]++;if(!ax)cnt[c2]++;M=m0;D=d0;return;}
  int b=v,a=R.c2,k2=R.c3;if(ax){uncompound(b,t);sync(b);freepair(k1);}else{uncompound(b,t);uncompound(a^1,t);sync(a);sync(b);int i=k1|1,j=k2|1;if(i<j)swap(i,j);freepair(i);freepair(j);}st[3]++;return;}
 int z=ad(str(R.c2,1^t),ng(x.sh[3^t]));U G=F^1u<<x.lo^1u<<x.hi^1u<<z;if(fr&&(frz(F)||frz(G)))return;
 int c1=cls[F],c2=cls[G];rem(c1);add(c2);if(!acc()){cnt[c2]--;cnt[c1]++;M=m0;D=d0;return;}
 int f=R.c3^1;flip(v,t);flip(f,t^1,1);st[4]++;}
static void recount(){memset(cnt,0,sizeof cnt);for(int v=0;v<N;v++)cnt[cls[g[v].L]]++;for(int c=0;c<NC;c++)cnt[c]/=2;M=D=0;for(int c=0;c<NC;c++){if(!cnt[c])M++;else D+=cnt[c]-1;}
 memset(lev,0,sizeof lev);for(int v=0;v<N;v++)lev[__builtin_popcount(g[v].L)]++;}
static bool check(){for(int v=0;v<N;v++){Node&x=g[v],&y=g[v^1];if(md(-x.lo)!=y.lo||md(-x.hi)!=y.hi)return puts("lab"),0;if((~neg(x.L^1u<<x.lo^1u<<x.hi)&ALL)!=y.L)return puts("mask"),0;
  if(!(x.L>>x.lo&1)||x.L>>x.hi&1)return puts("L"),0;
  for(int p=0;p<4;p++){int b=x.nb[p];if(b>>2>=N||g[b>>2].nb[b&3]!=(v<<2|p))return puts("link"),0;if(y.nb[3-p]!=((b^4)^3))return puts("mlink"),0;if(y.sh[3-p]!=ng(x.sh[p]))return puts("msh"),0;
   if(str(b>>2,b&3)!=ad(str(v,p),x.sh[p]))return puts("strand"),0;}
  int b=x.nb[2],w=b>>2;U R=rot(x.L^1u<<x.lo^1u<<x.hi,x.sh[2]);if((b&3)==0&&g[w].L!=R)return puts("face"),0;if((b&3)==1&&(g[w].L|1u<<g[w].hi)!=R)return puts("face2"),0;}
 int a=M,d=D,l[40];memcpy(l,lev,sizeof l);recount();if(a!=M||d!=D||memcmp(l,lev,sizeof l)){printf("count M %d %d D %d %d\n",a,M,d,D);for(int i=0;i<=n;i++)printf("%d/%d ",l[i],lev[i]);puts("");return 0;}return 1;}
static void build(const vector<int>&u){int L=u.size();N=2*L;vector<int>w(u);for(int i=L-1;i>=0;i--)w.push_back(n-u[i]);
 vector<int>o(n);{int p[40];for(int i=0;i<n;i++)p[i]=i;for(int j:w)swap(p[j-1],p[j]);int s=m;for(int l=0;l<n;l++){o[s]=l;s=p[s];}}
 // start labels so that the sector acts as a rotation and the axis pairs i with -i
 vector<int>a(o),f(n,-1),la(n,-1),id(2*L);for(int i=0;i<L;i++)id[i]=2*i,id[2*L-1-i]=2*i+1;
 vector<int>fs(n);U cur;for(int i=0;i<2*L;i++){int j=w[i],v=id[i];cur=0;for(int k=0;k<j;k++)cur|=1u<<a[k];g[v].L=cur;g[v].lo=a[j-1];g[v].hi=a[j];
  for(int k=0;k<2;k++){int pos=j-1+k;if(f[pos]<0)la[pos]=v<<2|k;else lk(f[pos],v<<2|k,0);}f[j-1]=v<<2|2;f[j]=v<<2|3;swap(a[j-1],a[j]);}
 int sh=md(o[0]-a[0]);for(int i=0;i<n;i++){if(md(o[i]-a[i])!=sh){puts("not rot");exit(1);}lk(f[i],la[i],sh);}
 for(int i=0;i<N;i+=2)gauge(i+1,md(-g[i].lo-g[i+1].lo));recount();}
static vector<int> word(){int ax=-1;for(int v=0;v<N&&ax<0;v++)for(int p=2;p<4;p++)if(g[v].nb[p]>>2==(v^1)){ax=v<<2|p;}
 vector<int>f(n);f[m]=ax;for(int i=m+1;i<n;i++){int e=f[i-1];while((e&3)==3)e=g[e>>2].nb[1];f[i]=e^1;}
 for(int i=m-1;i>=0;i--){int e=f[i+1];while((e&3)==2)e=g[e>>2].nb[0];f[i]=e^1;}
 vector<char>dn(N,0);vector<int>o;bool go=true;while(go){go=false;for(int j=1;j<n;j++){int a=g[f[j-1]>>2].nb[f[j-1]&3],b=g[f[j]>>2].nb[f[j]&3];if(a>>2==b>>2&&(a&3)==0&&(b&3)==1&&!dn[a>>2]){int v=a>>2;dn[v]=1;f[j-1]=v<<2|2;f[j]=v<<2|3;o.push_back(j);go=true;}}}
 if((int)o.size()!=N)fprintf(stderr,"word %d of %d\n",(int)o.size(),N);return o;}
static void save(const char*f){string t=string(f)+".tmp";FILE*h=fopen(t.c_str(),"wb");if(!h)return;fwrite(&n,4,1,h);fwrite(&N,4,1,h);fwrite(g,sizeof(Node),N,h);fclose(h);rename(t.c_str(),f);}
static bool load(const char*f){FILE*h=fopen(f,"rb");if(!h)return 0;int q;bool ok=fread(&q,4,1,h)==1&&q==n&&fread(&N,4,1,h)==1&&fread(g,sizeof(Node),N,h)==(size_t)N;fclose(h);if(ok)recount();return ok;}
static void ranks(FILE*h){static vector<int>rk;if(rk.empty()){rk.assign(NC,0);for(U s=1;s<ALL;s++){int k=__builtin_popcount(s);rk[cls[s]]=k<n-k?k:n-k;}}int a[40]={0},b[40]={0};for(int c=0;c<NC;c++){if(!cnt[c])a[rk[c]]++;else b[rk[c]]+=cnt[c]-1;}for(int k=1;k<=m;k++)fprintf(h," %d/%d",a[k],b[k]);fputs("\n",h);}
static int score(){int r=M+D;for(int c=0;c<NC;c++)if(rkc[c]<4&&cnt[c]!=1)r+=3*(cnt[c]?cnt[c]-1:1);return r;}
static double now(){timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+t.tv_nsec*1e-9;}
#ifndef NOMAIN
int main(int c,char**v){n=17;UL seed=1;double T0=.2,T1=.13,l0=.5,l1=.5,steps=1e8,secs=60,pi=.1,pc=.5;int want=1,dbg=0,rep=0;const char*in=0,*out=0,*sol="/dev/stdout";int one=0,ck=0;double Th=0,Tr=0;double wa=0,wk=5,wl=0;
 for(int i=1;i+1<c;i+=2){string k=v[i];const char*x=v[i+1];if(k=="n")n=atoi(x);else if(k=="seed")seed=atoll(x);else if(k=="T0")T0=atof(x);else if(k=="T1")T1=atof(x);else if(k=="l0")l0=atof(x);else if(k=="l1")l1=atof(x);
  else if(k=="steps")steps=atof(x);else if(k=="secs")secs=atof(x);else if(k=="pi")pi=atof(x);else if(k=="pc")pc=atof(x);else if(k=="want")want=atoi(x);else if(k=="dbg")dbg=atoi(x);else if(k=="in")in=x;else if(k=="out")out=x;else if(k=="sol")sol=x;else if(k=="rep")rep=atoi(x);else if(k=="ck")ck=atoi(x);else if(k=="one")one=atoi(x);else if(k=="Th")Th=atof(x);else if(k=="Tr")Tr=atof(x);else if(k=="wa")wa=atof(x);else if(k=="wk")wk=atof(x);else if(k=="wl")wl=atof(x);else if(k=="fr")fr=atoi(x);else{fprintf(stderr,"? %s\n",v[i]);return 1;}}
 s0=seed*0x9E3779B97F4A7C15ull^0x1234567;s1=seed*0xD1B54A32D192ED03ull+99;for(int i=0;i<20;i++)rn();m=(n-1)/2;ALL=(1u<<n)-1;cls=(int*)malloc(4ull<<n);for(U s=0;s<=ALL;s++)cls[s]=-1;
 for(U s=1;s<ALL;s++)if(cls[s]<0){U f=~neg(s)&ALL;for(int z=0;z<2;z++){U x=z?f:s;for(int i=0;i<n;i++){cls[x]=NC;x=rot(x,1);}}NC++;}
 for(U s=1;s<ALL;s++){int k=__builtin_popcount(s);rkc[cls[s]]=k<n-k?k:n-k;}
 double t0=now();UL tot=0;int gb=1<<30,bN=0;vector<Node>bg;int found=0,run=0;double tl=t0;
 while(now()-t0<secs){run++;if(Th>0)T0=Tr+(Th-Tr)*rf();if(Th>0&&run>1){memcpy(g,bg.data(),bN*sizeof(Node));N=bN;recount();}else if(!(in&&load(in))){vector<int>u;for(int i=1;i<=m;i++)u.push_back(i);build(u);}
  if(dbg&&!check())return 1;if(Th>0&&run==1){gb=score();bg.assign(g,g+N);bN=N;}int bm=1<<30;bool cut=false;
  double sb=0;if(ck&&run==1&&out){string q=string(out)+".prog";FILE*h=fopen(q.c_str(),"r");if(h){if(fscanf(h,"%lf",&sb)==1&&load(out)){sb=floor(sb/16777216)*16777216;fprintf(stderr,"resume %.3f\n",sb/steps);}else sb=0;fclose(h);}}double tk=now();
  for(double s=sb;s<steps;s++){if(((UL)s&4095)==0){double f=s/steps;T=T0*pow(T1/T0,f);lam=l0+(l1-l0)*f;for(int k=1;k<=m;k++){double z=k>=wk?0:double(wk-k)/(wk-1);wmr[k]=1+wa*z;wdr[k]=wmr[k]*(lam+(1-lam)*(z>0?wl:0));}if(((UL)s&0xffffff)==0){double w=now();if(ck&&out&&w-tk>ck){tk=w;save(out);string q=string(out)+".prog";FILE*h=fopen(q.c_str(),"w");if(h){fprintf(h,"%.0f\n",s);fclose(h);}}if(w-t0>secs){cut=true;break;}if(rep&&w-tl>rep){tl=w;fprintf(stderr,"  %.3f T %.4f lam %.3f miss %d dup %d N %d |",f,T,lam,M,D,N/2);ranks(stderr);}}}
   step(pi,pc);tot++;if(N>79000){fprintf(stderr,"overflow\n");break;}static UL ps[8];static int pN;if(dbg&&(UL)s%dbg==0&&!check()){for(int q=0;q<5;q++)if(ps[q]!=st[q])printf("move %d N %d->%d\n",q,pN,N);printf("fail at %.0f st %llu %llu %llu %llu %llu\n",s,st[0],st[1],st[2],st[3],st[4]);return 1;}
   if(dbg){memcpy(ps,st,sizeof ps);pN=N;}if(M+D<bm){bm=M+D;if(!bm)break;}}
  if(!check())return 2;fprintf(stderr,"run %d%s best %d end miss %d dup %d (%.1fs)\n",run,cut?" cut":"",bm,M,D,now()-t0);ranks(stderr);
  if(Th>0){fprintf(stderr,"   Th %.3f kept %d\n",T0,gb);if(score()<=gb){gb=score();bg.assign(g,g+N);bN=N;if(out)save(out);}}else if(out)save(out);
  if(!M&&!D){FILE*h=fopen(sol,"a");for(int j:word())fprintf(h,"%d ",j);fputs("\n",h);fclose(h);if(++found>=want)break;}if(one)break;}
 fprintf(stderr,"steps %.3e/s found %d in %.1fs | cins %llu ins %llu rem %llu crem %llu flip %llu\n",tot/(now()-t0),found,now()-t0,st[0],st[1],st[2],st[3],st[4]);}
#endif
