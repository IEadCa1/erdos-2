// Exploratory optimiser only; outcomes must be verified from zero in fixed point.
#include <cassert>
#include <cmath>
#include <iomanip>
#include <unordered_map>
#include <utility>
#define main tower_legacy
#include "high.cpp"
#undef main
using F=double;
namespace tune {
// This graph is deliberately approximate. Each state tracks a divisor
// count and only the small divisibility tests used by later exclusions.
// High multiplicities are pooled in the final transition category.
const int NT=4; int top=401;
struct Node{int out[NT]; int h; short cnt,c2; unsigned short lowmask; bool full;};
struct StageData {
 int p,k; F c,d0; vector<Node> xs; vector<F> vals; vector<F> mix; // B
 array<F,10> adj,extra;
 F correction=0;
};
vector<StageData> st;
double trans[250000][NT];
F maskw[1<<OLD_COUNT],baseMass[B+1],dens=1;
U powerId[B+1],need[B+1],prefix[B+1];
struct Key{
 U mask;int h;
 bool operator==(const Key&v) const{return mask==v.mask && h==v.h;}
};
struct Hash{size_t operator()(const Key&k)const{U x=k.mask^(U(k.h)*0x9e3779b97f4a7c15ULL);x^=x>>20;return x*0xbf58476d1ce4e5b9ULL;}};
const int stop=1<<20;
int tr(int h){if(h<2048)return h;int s=31-__builtin_clz(h)-10;return min(stop,((h+(1<<(s-1)))>>s)<<s);}
struct Set{
 unordered_map<Key,int,Hash> id;
 vector<Key> v;
 int k;
 Set(int k=0):k(k){}
 int get(int h,U m){
  h=tr(h);
  Key b={m&prefix[min(k,critical[min(h,H)])],h};
  auto [it,ok]=id.emplace(b,v.size());
  if(ok)v.push_back(b);
  return it->second;
 }
};
Set start;
vector<F> freqs;
long long LIMIT=100000000000LL;
void roots(int next,long long n,U m,int h,int supp){
 int idx=start.get(h,m);
 if(idx>=(int)freqs.size())freqs.resize(idx+1);
 double w=dens*maskw[supp]/n;
 freqs[idx]+=w;
 for(int i=1;i<=st[0].k;i++)if((m&need[i])==need[i])baseMass[i]+=w;
 for(int i=next;i>=0;i--){
  long long z=n;U v=m;int p=prime[i],u=1;
  for(int j=1;z<=LIMIT/p;j++){
    z*=p;
    if(u<=B/p){u*=p;v|=bits[p][j];}
    roots(i-1,z,v,h*(j+1),supp|(1<<i));
  }
 }
}
// The moving interval for each control is contained in the interval
// used for building the graph of admissible small-divisor tests.
void initcut(){
 int p=st.back().p;
 for(int h=1;h<=H;h++){
  int big=0;
  for(auto [q,k,a,b]:listp){
   if(!k)break;
   int d=h<=400?maximum(0,h,k):k;
   int r=h<=400?maximum(0,h,k/q):k/q;
   F delta=(q<=p?min(.499999,a/1e6+.06):a/1e6);
   if(F(h)/(q-1)-F(d)/q-F(r)/(q*q)<delta+1e-10){big=k;break;}
  }
  critical[h]=big;
 }
 assert(critical[H]==0);
 for(int h=H;h>1;h--)critical[h-1]=max(critical[h-1],critical[h]);
}
void initGraph(){
 int count=0;
 for(auto r:listp)if(r.p<=top){
  st.push_back({r.p,r.k,1e6/r.den,r.a/1e6});
  int p=r.p;
  F sum=0;
  for(int j=1;j<NT;j++){trans[p][j]=(1.-1./p)/pow(p,j-1);sum+=trans[p][j];}
  trans[p][NT-1]+=1-sum;
 }
 for(int p:prime){
  int j=0;
  for(int v=p;v<=B;v*=p)powerId[v]=bits[p][++j];
  if(p<=LAST_OLD)dens*=1.-1./p;
 }
 for(int i=1;i<=B;i++){
  prefix[i]=prefix[i-1]|powerId[i];
  int u=i;
  for(int p:prime)if(u%p==0){int v=1; do{u/=p;v*=p;}while(u%p==0);need[i]|=powerId[v];}
  if(u>1)need[i]|=1ULL<<63;
 }
 cutoffs();
 // boundary from exact original at the first frozen prime
 int nb=st.size();int kb=listp[nb].k;
 for(int j=(int)listp.size()-1;j>=nb;j--){
  auto q=listp[j];
  if(q.p<K){if(blocks[1].values.empty())for(int h=1;h<=H;h++)blocks[h].values.push_back(M.val(h));step(q);}
  M.prepend(q);
 }
 if(blocks[1].values.empty()){
   for(int h=1;h<=H;h++)blocks[h].values.push_back(M.val(h));
 }
 cerr<<"Frozen tail, next exclusion cutoff "<<kb<<endl;
 initcut();
 ifstream fin("W.txt");
 for(auto&x:maskw)if(!(fin>>x) || !(x>0 && x<=1))throw runtime_error("weights");
 start.k=st[0].k;
 roots(OLD_COUNT-1,1,0,1,0);
 Set a=move(start);
 cerr<<"roots "<<a.v.size()<<endl;
 for(int i=0;i<nb;i++){
  auto&row=st[i];
  int p=row.p,k=row.k;
  Set b(i+1<nb?st[i+1].k:kb);
  row.xs.reserve(a.v.size());
  for(auto z:a.v){
   Node x{};x.h=z.h;x.full=k>critical[min(x.h,H)];
   if(!x.full){
    for(int d=1;d<=k;d++)if((need[d]&z.mask)==need[d]){
      x.cnt++;
      if(d<=k/p)x.c2++;
      if(d<=k/37)x.lowmask|=1<<(d-1);
    }
   }
   for(int v=0;v<NT;v++){
     U m=z.mask;
     if(v&&p<=113)m|=bits[p][1];
     x.out[v]=b.get(z.h*(v+1),m);
   }
   row.xs.push_back(x);
  }
  row.vals.resize(a.v.size());row.mix.resize(a.v.size());
  count+=a.v.size();
  if(i<20 || i%50==0)cerr<<p<<" "<<a.v.size()<<" -> "<<b.v.size()<<" total "<<count<<endl;
  if(count>90000000)throw runtime_error("big");
  a=move(b);
 }
 st.emplace_back();auto&end=st.back();
 for(auto z:a.v)end.vals.push_back(F(z.h<=H?blocks[z.h].at(z.mask):M.val(z.h))/U0);
 cerr<<"total cells "<<count<<endl;
}
F price(){
 double cost=0;
 for(auto &x:st){x.adj.fill(0);x.extra.fill(0);x.correction=0;}
 for(int i=0;i+1<(int)st.size();i++){
  auto&r=st[i];int p=r.p;
  for(int u=1;u<=r.k;u++){
   F v=baseMass[u]/p;
   if(u<=r.k/p)v+=baseMass[u]/(p*p);
   cost+=v*r.c;r.correction+=v;
  }
  for(int j=i+1;listp[j].p<=r.k;j++){
   assert(j+1<(int)st.size());auto&s=st[j];
   for(int u=1;u<=r.k/s.p;u++){
    F v=baseMass[u]/(p*s.p);
    r.adj[u]+=s.c/(p*s.p);
    cost+=v*r.c*s.c;r.correction+=v*s.c;s.correction+=v*r.c;
   }
  }
 }
 return cost;
}
inline F excl(Node x,int p){return ((F)x.cnt+F(x.c2)/p)/p;}
inline F adj(Node x,StageData&r){
 F a=0;for(int t=x.lowmask;t;t&=t-1)a+=r.adj[__builtin_ctz(t)+1];return a;
}
F back(){
 F cost=price();
 for(int j=int(st.size())-2;j>=0;j--){
  auto&r=st[j];auto&v=st[j+1].vals;int p=r.p;
  F c=r.c;
  for(int i=0;i<(int)r.xs.size();i++){
   auto x=r.xs[i];F y=v[x.out[0]],b=0;
   for(int k=1;k<NT;k++)b+=v[x.out[k]]*trans[p][k];
   b=(b-y)/p;
   F h=(F)x.h/(p-1),u=h+b;
   F mx=1+c*(u-1);r.mix[i]=u;
   if(!x.full){
    F C=excl(x,p),z=h-C;
    if(z<1.-1./c){
     F d=adj(x,r);
     mx=max(mx,c*(C+d)+(b-d)/(1-z));
    }
   }
   r.vals[i]=y+mx;
  }
 }
 return inner_product(freqs.begin(),freqs.end(),st[0].vals.begin(),-cost);
}
// Hold the backward prices fixed for one forward pass. Each coordinate
// objective has a piecewise-constant slope, with upward jumps stored in
// breaks. Move toward a zero crossing, then round to millionths.
void optimize(F damp,int pass){
 F val=back();
 vector<double> s=freqs;
 F saving=0;
 for(int j=0;j+1<(int)st.size();j++){
  auto&r=st[j];int p=r.p;
  vector<double> nx(st[j+1].vals.size());
  vector<pair<F,F>> breaks;
  F slope=-r.correction;
  F c=r.c;
  for(int i=0;i<(int)s.size();i++){
   F w=s[i]; if(!w)continue;
   auto x=r.xs[i];F u=r.mix[i],rate=c;
   slope+=w*(u-1);
   if(!x.full){
    F z=(F)x.h/(p-1)-excl(x,p);
    F gain=1-u+excl(x,p)+adj(x,r);
    if(gain>0&&z<.50){
     breaks.emplace_back(1/(1-z),w*gain);
     if(c>1/(1-z)){
      rate=1/(1-z);
      for(int t=x.lowmask;t;t&=t-1)r.extra[__builtin_ctz(t)+1]+=w*(c-rate);
     }
    }
   }
   nx[x.out[0]]+=w*(1-rate/p);
   for(int d=1;d<NT;d++)nx[x.out[d]]+=w*trans[p][d]*(rate/p);
  }
  s=move(nx);
  for(int l=j+1;listp[l].p<=r.k;l++)for(int d=1;d<=r.k/listp[l].p;d++){
   st[l].correction-=r.extra[d]/(p*listp[l].p);
  }
  sort(breaks.begin(),breaks.end());
  F target=1;
  for(auto [x,y]:breaks){if(slope>=0)break;target=x;slope+=y;}
  target=clamp(target,1./(1.-max(1.e-6,r.d0-.05)),1./(1.-min(.49999,r.d0+.05)));
  // A progress indicator, excluding changes in other layers.
  F sv=0;
  for(auto [x,y]:breaks)if(x>min(c,target)&&x<max(c,target))sv+=abs(x-c)*y;
  if(pass==0&&(j<45||sv>.000001))cerr<<"p "<<p<<" c "<<1-1/c<<" next "<<1-1/target<<" save "<<sv<<"\n";
  saving+=sv;
  r.c=1/(1.-round(1e6*(1-1/(c+damp*(target-c))))/1e6);
 }
 cout<<setprecision(14)<<"Unverified cost "<<val<<" step indicator "<<saving<<"\n"<<flush;
}
void save(const string&name){
 ofstream out(name);
 for(int j=0;j<(int)listp.size();j++)out<<(j+1<(int)st.size()?llround(1e6*(1.-1/st[j].c)):listp[j].a)<<'\n';
}
}
int main(int argc,char**argv){
 if(argc!=5)return 1;
 K=atoi(argv[1]);tune::top=atoi(argv[2]);int n=atoi(argv[3]);
 tune::LIMIT=atoll(argv[4]);
 if(K<10001 || K>13000 || tune::top<360 || tune::top>=K || n<1 || n>100)return 2;
 setup();tune::initGraph();
 for(int i=0;i<n;i++){tune::optimize(i==0?.8:.55,i);tune::save("proposed.txt");}
}
