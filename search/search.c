/* monotone simple n-Venn, rotation + polar built in. sector = u . flip(reverse(u)); anneal on u */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define MX 4000
typedef unsigned long long U;static U sd;static inline U rn(){sd^=sd<<13;sd^=sd>>7;sd^=sd<<17;return sd;}
static inline double rf(){return (rn()>>11)*0x1p-53;}
int n,m,NC;int*cls;static int cnt[70000];double lam;
typedef struct{int L;unsigned char o[32];unsigned char u[MX];}W;
static double en(const W*w,int*mis,int*dup){memset(cnt,0,4*NC);unsigned pre[33];unsigned char a[32];pre[0]=0;
 for(int i=0;i<n;i++){a[i]=w->o[i];pre[i+1]=pre[i]|1u<<a[i];}
 for(int k=1;k<=m;k++)cnt[cls[pre[k]]]++;
 for(int i=0;i<w->L;i++){int j=w->u[i];unsigned char t=a[j-1];a[j-1]=a[j];a[j]=t;pre[j]=pre[j-1]|1u<<a[j-1];cnt[cls[pre[j]]]++;}
 for(int k=1;k<=m;k++)cnt[cls[pre[k]]]--;
 int M=0,D=0;for(int c=0;c<NC;c++){int x=cnt[c];M+=x==0;D+=x>1?x-1:0;}*mis=M;*dup=D;return M+lam*D;}
static inline void sw(W*w,int j){unsigned char t=w->o[j-1];w->o[j-1]=w->o[j];w->o[j]=t;}
static void del(W*w,int i){memmove(w->u+i,w->u+i+1,w->L-i-1);w->L--;}
static void ins(W*w,int i,int j){memmove(w->u+i+1,w->u+i,w->L-i);w->u[i]=j;w->L++;}
static int mn(W*w,int i,int skip){int j=w->u[i];for(int k=0;k<i;k++)if(k!=skip&&abs(w->u[k]-j)<2)return 0;return 1;}
static int mxx(W*w,int i,int skip){int j=w->u[i];for(int k=i+1;k<w->L;k++)if(k!=skip&&abs(w->u[k]-j)<2)return 0;return 1;}
static int axis(W*w){double r=0.90+0.10*rf();int L=w->L,a=m,b=m+1;if(!L)return 0;int i=rn()%L,j=w->u[i];
 if(r<0.95){/* start axis */ if(rn()&1)i=rn()%(L<12?L:12),j=w->u[i];
  if(!mn(w,i,-1))return 0;
  if(j!=a&&j!=b){del(w,i);ins(w,0,n-j);sw(w,j);sw(w,n-j);return 1;}
  int q=n-j;
  if(rn()&1){del(w,i);ins(w,0,q);ins(w,0,j);}
  else{int k;for(k=i+1;k<L&&w->u[k]!=q;k++)if(w->u[k]==j)return 0;if(k==L||!mn(w,k,i))return 0;del(w,k);}
  sw(w,q);sw(w,j);sw(w,q);return 1;}
 if(rn()&1)i=L-1-rn()%(L<12?L:12),j=w->u[i];
 if(!mxx(w,i,-1))return 0;
 if(j!=a&&j!=b){del(w,i);ins(w,w->L,n-j);return 1;}
 int q=n-j;if(rn()&1){del(w,i);ins(w,w->L,q);ins(w,w->L,j);}
 else{int k;for(k=i-1;k>=0&&w->u[k]!=q;k--)if(w->u[k]==j)return 0;if(k<0||!mxx(w,k,i))return 0;del(w,k);}
 return 1;}

static W w;static int M,D;static unsigned char od[32];
static inline void scan(int from,int to,int skip){(void)from;memcpy(od,w.o,32);for(int i=0;i<to;i++)if(i!=skip){int j=w.u[i];unsigned char t=od[j-1];od[j-1]=od[j];od[j]=t;}}
static inline unsigned st(int k){unsigned s=0;for(int i=0;i<k;i++)s|=1u<<od[i];return s;}
static inline void add(int c){int x=cnt[c]++;if(x==0)M--;else if(x>0)D++;}
static inline void rem(int c){int x=--cnt[c];if(x==0)M++;else if(x>0)D--;}
static double T;static double e;
static int ok(int m0,int d0){double e2=M+lam*D;if(e2<=e||rf()<exp((e-e2)/T)){e=e2;return 1;}M=m0;D=d0;return 0;}
static void step(void){double r=rf();int L=w.L,m0=M,d0=D;
 if(r<0.10){if(L+4>=MX)return;int i=rn()%(L+1),j=1+rn()%(n-1);scan(0,i,-1);unsigned B=st(j-1);int x=cls[B|1u<<od[j-1]],y=cls[B|1u<<od[j]];add(x);add(y);
  if(ok(m0,d0)){ins(&w,i,j);ins(&w,i,j);}else{int mm=M,dd=D;cnt[x]--;cnt[y]--;M=mm;D=dd;}return;}
 if(r<0.97){int i=rn()%L,j=w.u[i],c=-1,k;for(k=i+1;k<L;k++){int d=w.u[k]-j;if(d==0)break;if(d==1||d==-1){if(c>=0)return;c=k;}}
  if(k==L)return;
  if(c<0){scan(0,i,-1);unsigned B=st(j-1);int x=cls[B|1u<<od[j-1]],y=cls[B|1u<<od[j]];rem(x);rem(y);
   if(ok(m0,d0)){del(&w,k);del(&w,i);}else{cnt[x]++;cnt[y]++;}return;}
  int q=w.u[c],lo=j<q?j:q;scan(0,c,i);unsigned B=st(lo-1);int y=cls[B|1u<<od[lo]],xz=cls[B|1u<<od[lo-1]|1u<<od[lo+1]];
  int R=j==lo?y:xz,Q=j==lo?xz:y;rem(R);add(Q);
  if(ok(m0,d0)){for(int t=i;t<c-1;t++)w.u[t]=w.u[t+1];w.u[c-1]=q;w.u[c]=j;for(int t=k;t>c+1;t--)w.u[t]=w.u[t-1];w.u[c+1]=q;}else{cnt[R]++;cnt[Q]--;}return;}
 static W x;x.L=L;memcpy(x.o,w.o,32);memcpy(x.u,w.u,L);double keep=rf();(void)keep;
 int g=0;for(int t=0;t<20&&!g;t++){ x.L=L;memcpy(x.o,w.o,32);memcpy(x.u,w.u,L);g=axis(&x);}if(!g)return;
 int a1,b1;double e2=en(&x,&a1,&b1);if(e2<=e||rf()<exp((e-e2)/T)){w.L=x.L;memcpy(w.o,x.o,32);memcpy(w.u,x.u,x.L);e=e2;M=a1;D=b1;}else{en(&w,&M,&D);}}
int main(int c,char**v){n=atoi(v[1]);sd=atoll(v[2])*0x9E3779B97F4A7C15ull|1;for(int i=0;i<9;i++)rn();double secs=atof(v[3]),T0=atof(v[4]),T1=atof(v[5]);double steps=atof(v[6]);lam=atof(v[7]);int want=c>8?atoi(v[8]):1;
 m=(n-1)/2;unsigned A=(1u<<n)-1;cls=malloc(4ull<<n);for(unsigned s=0;s<=A;s++)cls[s]=-1;
 for(unsigned s=1;s<A;s++)if(cls[s]<0){unsigned f=0;for(int i=0;i<n;i++)if(!(s>>i&1))f|=1u<<((n-i)%n);
  for(int z=0;z<2;z++){unsigned x=z?f:s;for(int i=0;i<n;i++){cls[x]=NC;x=((x<<1)|(x>>(n-1)))&A;}}NC++;}
 memset(&w,0,sizeof w);w.L=m;for(int i=0;i<m;i++)w.u[i]=i+1;
 {int p[32],o[32];for(int i=0;i<n;i++)p[i]=i;for(int i=1;i<n;i++){int t=p[i-1];p[i-1]=p[i];p[i]=t;}
  int s=m;for(int l=0;l<n;l++){o[s]=l;s=p[s];}for(int i=0;i<n;i++){w.o[i]=o[i];} for(int i=0;i<n;i++)if((o[i]+o[n-1-i])%n)fprintf(stderr,"axis label!\n");}
 W w0=w;double t0=clock();int run=0,found=0,gb=1<<30;U tot=0;
 while((clock()-t0)/CLOCKS_PER_SEC<secs){w=w0;e=en(&w,&M,&D);int bm=1<<30;run++;
  for(double s=0;s<steps;s++){if(((U)s&1023)==0)T=T0*pow(T1/T0,s/steps);step();tot++;if(M+D<bm){bm=M+D;if(!bm)break;}}
  int M2,D2;if(fabs(en(&w,&M2,&D2)-e)>1e-6)fprintf(stderr,"BUG\n");
  if(bm<gb)gb=bm;fprintf(stderr,"run %d best %d end miss %d dup %d L %d (%.0fs)\n",run,bm,M,D,w.L,(clock()-t0)/CLOCKS_PER_SEC);
  if(!bm){for(int i=0;i<w.L;i++)printf("%d ",w.u[i]);for(int i=w.L-1;i>=0;i--)printf("%d ",n-w.u[i]);puts("");fflush(stdout);if(++found>=want)break;}}
 fprintf(stderr,"steps %.2e/s best %d found %d\n",tot/((clock()-t0)/CLOCKS_PER_SEC),gb,found);}
