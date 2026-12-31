// Rejection-free closing stage: enumerates only the moves that touch a missing or duplicated region; the rest are sampled through a bound.
#define NOMAIN
#include "anneal.cpp"
#include <algorithm>
static char Wn[40000];
static int hT[40000],hO[40000];static int nx[80000*6],pv_[80000*6],key[80000*6]; // slot 0 flip target,1-4 compound targets,5 right face
static int ms[40000],mp[40000],mn_,ds[40000],dp[40000],dn;static vector<int>axl;
static double KA=1,PA=.2,KI=.03,KP=2e-4,WB=.03,WC=1;
static inline void unl(int e){int k=key[e];if(k<0)return;int*h=e%6==5?hO:hT;int a=pv_[e],b=nx[e];if(a>=0)nx[a]=b;else h[k]=b;if(b>=0)pv_[b]=a;key[e]=-1;}
static inline void lnk(int e,int k){if(key[e]==k)return;unl(e);if(k<0)return;int*h=e%6==5?hO:hT;pv_[e]=-1;nx[e]=h[k];if(h[k]>=0)pv_[h[k]]=e;h[k]=e;key[e]=k;}
static void unnode(int v){for(int i=0;i<6;i++)unl(v*6+i);for(size_t i=0;i<axl.size();i++)if(axl[i]==v){axl.erase(axl.begin()+i);break;}}
static inline U rface(int v){return g[v].L^1u<<g[v].lo^1u<<g[v].hi;}
static inline int ftarget(int v,int t,const Tri&R){int z=ad(str(R.c2,1^t),ng(g[v].sh[3^t]));return cls[rface(v)^1u<<g[v].lo^1u<<g[v].hi^1u<<z];}
static inline bool ctarget(int v,int t,int&c1,int&c2){int e=g[v].nb[3^t];if((e&3)!=(0^t))return 0;int b=e>>2;int y=ad(str(b,1^t),ng(g[v].sh[3^t])),x=str(v,0^t);U L=g[v].L;c1=cls[L^1u<<x^1u<<y];c2=cls[L^1u<<y];return 1;}
static void refresh(int v){int e=v*6;Tri R;int k=-1;if(tri(v,0,R)){if(R.c3!=(R.c2^1)&&R.c2!=(v^1))k=ftarget(v,0,R);}else if(tri(v,1,R)){if(R.c3!=(R.c2^1)&&R.c2!=(v^1))k=ftarget(v,1,R);}
 lnk(e,k);for(int t=0;t<2;t++){int a=-1,b=-1;if(!ctarget(v,t,a,b))a=b=-1;lnk(e+1+2*t,a);lnk(e+2+2*t,b);}lnk(e+5,cls[rface(v)]);
 bool ax=(g[v].nb[2]>>2)==(v^1)||(g[v].nb[3]>>2)==(v^1);size_t i=0;for(;i<axl.size();i++)if(axl[i]==v)break;if(ax&&i==axl.size())axl.push_back(v);else if(!ax&&i<axl.size())axl.erase(axl.begin()+i);}
static inline void lsa(int*a,int*p,int&k,int c){p[c]=k;a[k++]=c;}static inline void lsr(int*a,int*p,int&k,int c){int q=a[--k];a[p[c]]=q;p[q]=p[c];}
static inline void Add(int c){int x=cnt[c]++;if(x==0){M--;lsr(ms,mp,mn_,c);}else{D++;if(x==1)lsa(ds,dp,dn,c);}}
static inline void Rem(int c){int x=--cnt[c];if(x==0){M++;lsa(ms,mp,mn_,c);}else{D--;if(x==1)lsr(ds,dp,dn,c);}}
static float pg[40000];static inline double ca(int c){return cnt[c]?wdr[rkc[c]]+pg[c]:-wmr[rkc[c]]-pg[c];}static inline double cr(int c){return cnt[c]>1?-wdr[rkc[c]]-pg[c]:wmr[rkc[c]]+pg[c];}
static int Z[512],zn;static inline void zp(int v){for(int i=0;i<zn;i++)if(Z[i]==v)return;Z[zn++]=v;}
static void zfin(){int k=zn;for(int i=0;i<k;i++){int v=Z[i];zp(g[v].nb[0]>>2);zp(g[v].nb[1]>>2);}for(int i=0;i<zn;i++)refresh(Z[i]);}
static void znb(int v){zp(v);for(int p=0;p<4;p++)zp(g[v].nb[p]>>2);}
static void zfree(int v){v&=~1;int l=N-2;for(int k=0;k<2;k++){unnode(v+k);if(l!=v)unnode(l+k);}int j=0;for(int i=0;i<zn;i++)if((Z[i]&~1)!=v)Z[j++]=Z[i];zn=j;
 freepair(v);if(l!=v){for(int i=0;i<zn;i++)if((Z[i]&~1)==l)Z[i]+=v-l;zp(v);zp(v+1);}}
static void doflip(int v,int t){Tri R;tri(v,t,R);int c1=cls[rface(v)],c2=ftarget(v,t,R);Rem(c1);Add(c2);int f=R.c3^1;zn=0;int A[6]={v,R.c2,R.c3,v^1,R.c2^1,R.c3^1};flip(v,t);flip(f,t^1,1);
 for(int i=0;i<6;i++)zp(A[i]);for(int i=0;i<6;i++){zp(g[A[i]].nb[0]>>2);zp(g[A[i]].nb[1]>>2);}zfin();}
static void docins(int v,int t){int c1,c2;ctarget(v,t,c1,c2);int b=g[v].nb[3^t]>>2;bool ax=b==(v^1);Add(c1);if(!ax)Add(c2);int k=N;if(ax){N+=2;compound(v,t,k,k+1);sync(k);sync(v);}else{N+=4;compound(v,t,k,k+2);compound(b^1,t,k+3,k+1);sync(k);sync(k+2);sync(v);sync(b);}
 for(int i=k;i<N;i++)for(int s=0;s<6;s++)key[i*6+s]=-1;zn=0;for(int i=k;i<N;i++)znb(i);znb(v);znb(b);znb(v^1);znb(b^1);zfin();}
static inline bool isun(int v,int t,const Tri&R,int&k1){const Node&x=g[v];k1=x.nb[1^t]>>2;return (x.nb[1^t]&3)==(2^t)&&g[R.c2].nb[1^t]==(k1<<2|(3^t))&&k1!=R.c3&&ad(ng(x.sh[1^t]),x.sh[3^t])==ng(g[R.c2].sh[1^t])&&R.c3!=(R.c2^1)&&(R.c2==(v^1)||((k1^1)!=R.c3&&(k1^1)!=v));}
static void docrem(int v,int t){Tri R;tri(v,t,R);int k1;isun(v,t,R,k1);bool ax=R.c2==(v^1);Rem(cls[rface(v)]);if(!ax)Rem(cls[g[R.c2].L]);int b=v,a=R.c2,k2=R.c3;zn=0;znb(a);znb(b);znb(k1);znb(k2);znb(a^1);znb(b^1);znb(k1^1);znb(k2^1);
 uncompound(b,t);if(ax){sync(b);zfree(k1);}else{uncompound(a^1,t);sync(a);sync(b);int i=k1|1,j=k2|1;if(i<j)swap(i,j);zfree(i);zfree(j);}zfin();}
static bool dobrem(int v){int w=g[v].nb[2]>>2;U F=g[v].L;if(lev[__builtin_popcount(F)]<4)return 0;Rem(cls[F]);Rem(cls[rface(v)]);zn=0;znb(v);znb(w);znb(v^1);znb(w^1);rmp(v,w);rmp(w^1,v^1);int a=v|1,b=w|1;if(a<b)swap(a,b);zfree(a);zfree(b);zfin();return 1;}
static bool tryp(int v,double bound,bool act){ // plain insertion
  int el[64],dl[64],eu[64],du[64],a=0,c=0;int e=v<<2|2,d=0;for(;;){if(a==64)return 0;el[a]=e;dl[a++]=d;int w=g[e>>2].nb[e&3];d=ad(d,g[e>>2].sh[e&3]);if((w&3)==0)break;e=(w&~3)|3;}
  e=v<<2|3;d=0;for(;;){if(c==64)return 0;eu[c]=e;du[c++]=d;int w=g[e>>2].nb[e&3];d=ad(d,g[e>>2].sh[e&3]);if((w&3)==1)break;e=(w&~3)|2;}
  int i=ri(a),j=ri(c);int A=ad(str(el[i]>>2,el[i]&3),ng(dl[i])),B=ad(str(eu[j]>>2,eu[j]&3),ng(du[j]));U F=rface(v),G=F^1u<<A^1u<<B;int c1=cls[F],c2=cls[G];if(!Wn[c1])return 0;
  if((cnt[c2]==0)!=act)return 0;double dd=ca(c1)+ca(c2);if(rf()>=exp(-dd/T)/bound)return 0;Add(c1);Add(c2);
  int a1=el[i],b1=eu[j],da=dl[i],db=du[j];int wa=g[a1>>2].nb[a1&3],sa=ad(da,g[a1>>2].sh[a1&3]),wb=g[b1>>2].nb[b1&3],sb=ad(db,g[b1>>2].sh[b1&3]);
  int k1=N,k2=N+2;N+=4;insp(a1,da,b1,db,k1,k2,F,A,B);int la=(wb^4)^3,lda=ng(sb),hb=(wa^4)^3,hdb=ng(sa);
  if(rn()>>40&1){if(la==b1){la=k2<<2|3;lda=ng(ad(ad(db,db),ad(sb,ng(db))));}if(hb==a1){hb=k2<<2|2;hdb=ng(ad(ad(da,da),ad(sa,ng(da))));}}
  insp(la,lda,hb,hdb,k2^1,k1^1,~neg(F)&ALL,ng(B),ng(A));for(int q=k1;q<N;q++)for(int s=0;s<6;s++)key[q*6+s]=-1;zn=0;for(int q=k1;q<N;q++)znb(q);zfin();return 1;}
static vector<U>rep;static double gp=0;
static void window(double f){if(f>=1){memset(Wn,1,sizeof Wn);return;}if(rep.empty()){rep.assign(NC,0);for(U x=1;x<ALL;x++)rep[cls[x]]=x;}
 int tot=mn_+dn;int c=tot&&rf()<.85?(ri(tot)):-1;c=c<0?(int)ri(NC):c<mn_?ms[c]:ds[c-mn_];if(rf()<(((M+D)&1)?2*PA:PA)&&axl.size())c=key[axl[ri(axl.size())]*6+5];if(gp>0&&rf()<.4){double b=0;for(int i=0;i<tot;i++){int k=i<mn_?ms[i]:ds[i-mn_];if(pg[k]>b)b=pg[k],c=k;}}U im[80];U a=rep[c],b=~neg(a)&ALL;for(int i=0;i<n;i++){im[i]=rot(a,i);im[n+i]=rot(b,i);}
 vector<int>h(40,0),d(NC);for(int k=0;k<NC;k++){int q=99;for(int i=0;i<2*n;i++)q=min(q,__builtin_popcount(im[i]^rep[k]));d[k]=q;h[q]++;}int want=f*NC,q=0,s=0;while(q<39&&s+h[q]<want)s+=h[q++];double pr=h[q]?double(want-s)/h[q]:0;for(int k=0;k<NC;k++)Wn[k]=d[k]<q||(d[k]==q&&rf()<pr);}
struct Mv{double r;int k,v,t;};static Mv mv[20000];static int nmv;static double RA;
static inline void pm(double w,double d,int k,int v,int t){if(nmv>=19999)return;double r=d<=0?w:w*exp(-d/T);RA+=r;mv[nmv++]={r,k,v,t};}
static void enumr(){nmv=0;RA=0;for(int i=0;i<mn_;i++)for(int e=hT[ms[i]];e>=0;e=nx[e]){int v=e/6,s=e%6;
   if(s==0){Tri R;int t=tri(v,0,R)?0:1;(void)R;pm(1,cr(key[v*6+5])+ca(ms[i]),0,v,t);}
   else{int t=(s-1)>>1,c1=key[v*6+1+2*t],c2=key[v*6+2+2*t];bool ax=(g[v].nb[3^t]>>2)==(v^1);if(!(s&1)&&(cnt[c1]==0))continue;double d=ca(c1);if(!ax)d+=c1==c2?wdr[rkc[c1]]:ca(c2);pm(ax?KA:KI,d,1,v,t);}}
 for(int i=0;i<dn;i++)for(int e=hO[ds[i]];e>=0;e=nx[e]){int v=e/6,c=ds[i];Tri R;int t;
   int a=g[v].nb[0],b=g[v].nb[1];if((a&3)==2&&(b&3)==3&&a>>2==b>>2&&g[v].sh[0]==g[v].sh[1]){int p=a>>2;pm(WB,cr(c)+cr(key[p*6+5]),3,p,0);}
   if(tri(v,0,R))t=0;else if(tri(v,1,R))t=1;else continue;int f=key[v*6];if(f>=0&&cnt[f]){pm(1,f==c?0:cr(c)+ca(f),0,v,t);}
   int k1;if(isun(v,t,R,k1)){bool ax=R.c2==(v^1);int q=cls[g[R.c2].L];pm(WC,cr(c)+(ax?0:q==c?wmr[rkc[c]]:cr(q)),2,v,t);}
   Tri Q;if(tri(R.c2,t^1,Q)&&Q.c2==R.c3&&isun(R.c2,t^1,Q,k1)&&k1==v){int q=key[R.c2*6+5];if(cnt[q]<2)pm(WC,cr(c)+cr(q),2,R.c2,t^1);}}
 for(int v:axl)for(int t=0;t<2;t++)if(g[v].nb[3^t]>>2==(v^1)){int c1=key[v*6+1+2*t];if(c1>=0&&cnt[c1])pm(KA,ca(c1),1,v,t);Tri R;int k1;if(cnt[key[v*6+5]]==1&&tri(v,t,R)&&R.c2==(v^1)&&isun(v,t,R,k1))pm(WC,cr(key[v*6+5]),2,v,t);}}
static void reindex(){memset(hT,-1,sizeof hT);memset(hO,-1,sizeof hO);memset(key,-1,sizeof key);axl.clear();mn_=dn=0;for(int c=0;c<NC;c++){if(!cnt[c])lsa(ms,mp,mn_,c);else if(cnt[c]>1)lsa(ds,dp,dn,c);}for(int v=0;v<N;v++)refresh(v);}
static bool icheck(){if(!check())return 0;vector<int>k(key,key+N*6);int a=mn_,b=dn;size_t x=axl.size();sort(ds,ds+dn);vector<int>dd(ds,ds+dn);double r=RA;enumr();r=RA;reindex();enumr();for(int i=0;i<N*6;i++)if(k[i]!=key[i])return printf("key v%d s%d %d %d\n",i/6,i%6,k[i],key[i]),0;
 if(a!=mn_||b!=dn||x!=axl.size()||vector<int>(ds,ds+dn)!=dd||fabs(r-RA)>1e-6*(1+r))return printf("lists %d %d %d %d ax %d R %g %g\n",a,mn_,b,dn,(int)x,r,RA),0;return 1;}
int main(int c,char**v){n=17;UL seed=1;double mt=0,w0=0,w1=0,vb=0;double T0=.17,T1=.12,Tr=0,l0=.6,l1=.7,time=2000,secs=60,wa=3,wk=4,wl=1;int dbg=0;const char*in=0,*out=0,*sol="/dev/stdout";
 for(int i=1;i+1<c;i+=2){string k=v[i];const char*x=v[i+1];if(k=="n")n=atoi(x);else if(k=="seed")seed=atoll(x);else if(k=="Th")T0=atof(x);else if(k=="Tr")Tr=atof(x);else if(k=="T1")T1=atof(x);else if(k=="l0")l0=atof(x);else if(k=="l1")l1=atof(x);else if(k=="time")time=atof(x);else if(k=="secs")secs=atof(x);
  else if(k=="wa")wa=atof(x);else if(k=="wk")wk=atof(x);else if(k=="wl")wl=atof(x);else if(k=="KI")KI=atof(x);else if(k=="KP")KP=atof(x);else if(k=="WB")WB=atof(x);else if(k=="KA")KA=atof(x);else if(k=="PA")PA=atof(x);else if(k=="gp")gp=atof(x);else if(k=="mt")mt=atof(x);else if(k=="w0")w0=atof(x);else if(k=="w1")w1=atof(x);else if(k=="vb")vb=atof(x);else if(k=="dbg")dbg=atoi(x);else if(k=="in")in=x;else if(k=="out")out=x;else if(k=="sol")sol=x;else return 1;}
 s0=seed*0x9E3779B97F4A7C15ull^0x1234567;s1=seed*0xD1B54A32D192ED03ull+99;for(int i=0;i<20;i++)rn();m=(n-1)/2;ALL=(1u<<n)-1;cls=(int*)malloc(4ull<<n);for(U s=0;s<=ALL;s++)cls[s]=-1;
 for(U s=1;s<ALL;s++)if(cls[s]<0){U f=~neg(s)&ALL;for(int z=0;z<2;z++){U x=z?f:s;for(int i=0;i<n;i++){cls[x]=NC;x=rot(x,1);}}NC++;}for(U s=1;s<ALL;s++){int k=__builtin_popcount(s);rkc[cls[s]]=k<n-k?k:n-k;}
 if(!in||!load(in)){vector<int>u;for(int i=1;i<=m;i++)u.push_back(i);build(u);}
 double t0=now();UL ev=0,qs=0;vector<Node>bg(g,g+N);int gb=M+D;double cur=gb;static int Zc[40000];int H[30]={0};vector<Node>best(bg);double Ts=T0;
 for(int cyc=1;now()-t0<secs;cyc++){N=bg.size();memcpy(g,bg.data(),N*sizeof(Node));recount();reindex();double wf=w1>0?w0*pow(w1/w0,rf()):1;window(wf);T0=Tr>0?Tr+(Ts-Tr)*rf():Ts;int bm=M+D;double tm=0;UL it=0;bool done=false;double sM=0,sD=0;
  while(tm<time&&!done){if((it++&255)==0){double f=tm/time;T=T0*pow(T1/T0,f);lam=l0+(l1-l0)*f;for(int k=1;k<=m;k++){double z=k>=wk?0:double(wk-k)/(wk-1);wmr[k]=1+wa*z;wdr[k]=wmr[k]*(lam+(1-lam)*(z>0?wl:0));}if((it&0xffff)==1&&now()-t0>secs)break;}
   enumr();double q1=2*N*exp(-(1+lam)/T),ei=exp(-2*lam/T),q2=2*N*KI*ei,q3=N*KP*4,q4=N*KP*4*ei;(void)q4;double Rt=RA+q1+q2+q3+q4;double w=-log(1-rf());
   for(;;){tm+=w/Rt;double r=rf()*Rt;bool ch=true;ev++;
    if(r<RA){int i=0;while(i<nmv-1&&r>=mv[i].r)r-=mv[i++].r;Mv&a=mv[i];if(a.k==0)doflip(a.v,a.t);else if(a.k==1)docins(a.v,a.t);else if(a.k==2)docrem(a.v,a.t);else ch=dobrem(a.v);}
    else{qs++;ch=false;r-=RA;int x=ri(N);if(r<q1){Tri R;int t;if(tri(x,0,R))t=0;else if(tri(x,1,R))t=1;else t=-1;if(t>=0&&cnt[key[x*6+5]]==1&&Wn[key[x*6+5]]){double B=exp(-(1+lam)/T);
        if(rn()>>40&1){int f=key[x*6];if(f>=0&&cnt[f]&&f!=key[x*6+5]&&rf()<exp(-(cr(key[x*6+5])+ca(f))/T)/B){doflip(x,t);ch=true;}}
        else{int k1;if(R.c2!=(x^1)&&isun(x,t,R,k1)){int q=cls[g[R.c2].L];if(cnt[q]==1&&q!=key[x*6+5]&&rf()<exp(-(cr(key[x*6+5])+cr(q))/T)/B){docrem(x,t);ch=true;}}}}}
      else if((r-=q1)<q2){int t=rn()>>40&1;int a=key[x*6+1+2*t],b=key[x*6+2+2*t];if(a>=0&&cnt[a]&&cnt[b]&&Wn[a]&&(g[x].nb[3^t]>>2)!=(x^1)&&rf()<exp(-(ca(a)+ca(b))/T)/ei){docins(x,t);ch=true;}}
      else if((r-=q2)<q3)ch=tryp(x,exp(-(lam-1)/T)>1?exp(-(lam-1)/T):1,true);else ch=tryp(x,ei,false);}
    if(ch)break;w=-log(1-rf());}
   if(N>79000)return 9;if(dbg&&it%dbg==0&&!icheck()){printf("bad at %llu\n",it);return 1;}
   if(M+D<bm){bm=M+D;if(!bm)done=true;}sM+=M;sD+=D;}
  if(!check())return 2;double sc=score()+((M+D)&1?2:0);for(int k=0;k<NC;k++)if(pg[k]>0&&cnt[k]!=1)sc+=pg[k];int rs=M+D;bool imp;if(rs<30)H[rs]++;imp=rs<gb;if(rs<=gb){gb=rs;best.assign(g,g+N);if(out)save(out);}
  if(sc<=cur||(mt>0&&rf()<exp(-(sc-cur)/mt))){cur=sc;bg.assign(g,g+N);}
  if(gp>0){memset(Zc,0,sizeof Zc);for(Node&q:bg)Zc[cls[q.L]]++;for(int k=0;k<NC;k++){if(Zc[k]!=2){if(pg[k]<4)pg[k]+=gp,cur+=gp;}else if(pg[k]>0)pg[k]=max(0.,pg[k]-gp*.05);}}
  else if(cur>gb+3||(cur>gb&&rf()<.03)){cur=gb;bg=best;}
  if(vb==0||imp||cyc%(int)vb==0)fprintf(stderr,"cyc %d Th %.3f best %d end miss %d dup %d kept %d (%.0fs, ev %.2e q %.1e w %.2f)",cyc,T0,bm,M,D,gb,now()-t0,(double)ev,(double)qs,wf),ranks(stderr);
  if(done){FILE*h=fopen(sol,"a");for(int j:word())fprintf(h,"%d ",j);fputs("\n",h);fclose(h);if(out)save(out);return 0;}}
 fprintf(stderr,"hist");for(int i=0;i<30;i++)fprintf(stderr," %d",H[i]);fprintf(stderr,"\n");
}
