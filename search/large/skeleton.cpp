// for each class: number of distinct (outer-k set, inner-k set) angular positions compatible with it
#define NOMAIN
#include "anneal.cpp"
#include <set>
#include <algorithm>
int main(int c,char**v){n=atoi(v[1]);m=(n-1)/2;ALL=(1u<<n)-1;cls=(int*)malloc(4ull<<n);for(U s=0;s<=ALL;s++)cls[s]=-1;vector<U>rep;
 for(U s=1;s<ALL;s++)if(cls[s]<0){U f=~neg(s)&ALL;for(int z=0;z<2;z++){U x=z?f:s;for(int i=0;i<n;i++){cls[x]=NC;x=rot(x,1);}}rep.push_back(s);NC++;}
 for(int i=2;i<c;i++){if(!load(v[i])){printf("no %s\n",v[i]);continue;}vector<int>w=word();printf("%s M%d D%d\n",v[i],M,D);
  // sector permutation -> rotation labels
  vector<int>p(n),o(n);for(int k=0;k<n;k++)p[k]=k;for(int j:w)swap(p[j-1],p[j]);int s=0;for(int l=0;l<n;l++){o[s]=l;s=p[s];}
  for(int k=2;k<=6;k++){vector<int>a(o);set<pair<U,U>>q;auto put=[&]{U A=0,B=0;for(int t=0;t<k;t++)A|=1u<<a[t],B|=1u<<a[n-1-t];q.insert({A,B});};put();for(int j:w){swap(a[j-1],a[j]);if(j==k||j==n-k)put();}
   vector<pair<U,U>>Q(q.begin(),q.end());vector<int>h(6,0);vector<int>z;for(int C=0;C<NC;C++){U S=rep[C];if(__builtin_popcount(S)<k||__builtin_popcount(S)>n-k)continue;int g0=0;for(int r=0;r<n&&g0<5;r++){U R=rot(S,r);for(auto&e:Q)if((e.first&~R)==0&&(e.second&R)==0&&++g0>=5)break;}h[g0]++;if(!g0)z.push_back(C);}
   printf("  k%d pairs %zu  classes with 0,1,2,3,4,5+ places: %d %d %d %d %d %d |",k,Q.size(),h[0],h[1],h[2],h[3],h[4],h[5]);for(size_t t=0;t<z.size()&&t<8;t++)printf(" c%d%s",z[t],cnt[z[t]]?"":"*");puts("");}}}
