// Lower bound on the histories accepting cofactor charges. All scales and
// rounding directions are described in FLOW.md. No individual choice of
// original modulus or original residue is an input to the program.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
using namespace std;
using L=int64_t;
using I=__int128_t;
const L LIM=1000000000000LL;
const int MAXT=8192,TOP=30000,MAXL=9;
const L M=1<<24,T=1LL<<60,D=1000000;
const int P[]={2,3,5,7,11,13,17,19,23,29,31};
void check(bool b){if(!b)throw runtime_error("density bound: invalid data");}
struct Shape{
    int t;
    vector<int> vals;
    L weight=0;
    L full=0;
    L large=0;
    int counts[271]={};
};
struct Entry{
    int id;
    L w;
    vector<pair<int,int>> small;
};
vector<Shape> shapes;
map<vector<int>,int> ids;
vector<Entry> entries;
L W[2048],choose[MAXL+1][MAXL+1];
int es[11];
int roots=0;
void visit(int j,L n,int mask,int t){
 if(j<11){
    for(int e=0;;e++){
       es[j]=e;visit(j+1,n,mask,t*(e+1));
       if(n>LIM/P[j])break;
       n*=P[j];mask|=1<<j;
    }
    return;
 }
 ++roots;
 check(t<=MAXT);
 vector<int>key(es,es+11);sort(key.begin(),key.end());
 if(!ids.count(key)){
     ids.emplace(key,int(shapes.size()));
     Shape pat{t,{1}};
     for(int a:key){
        int h=int(pat.vals.size());
        for(int f=1;f<=a;f++)for(int i=0;i<h;i++)
            pat.vals.push_back(pat.vals[i]*(1+f));
     }
     sort(pat.vals.begin(),pat.vals.end());
     check(int(pat.vals.size())==t);
     // Small-divisor ceiling by moving exponents to the smallest primes.
     vector<int>ds{1};
     for(int i=0;i<11;i++){
         int old=int(ds.size());
         for(int h=1,z=1;h<=key[10-i]&&z<=270/P[i];h++){
             z*=P[i];
             for(int k=0;k<old;k++)if(z*ds[k]<=270)ds.push_back(z*ds[k]);
         }
     }
     for(int d:ds)pat.counts[d]++;
     for(int i=1;i<=270;i++)pat.counts[i]+=pat.counts[i-1];
     shapes.push_back(move(pat));
 }
 int id=ids.at(key);
 L w=W[mask]/n;
 shapes[id].weight+=w;
 if(n>100000000){
     shapes[id].large+=w;
     return;
 }
 Entry item{id,w,{{1,t}}};
 for(int i=0;i<11;i++){
   int h=int(item.small.size());
   int power=1;
   for(int e=1;e<=es[i] && power<=270/P[i];e++){
     power*=P[i];
     for(int l=0;l<h;l++){
       auto [d,v]=item.small[l];if(d*power<=270)
           item.small.emplace_back(d*power,v/(es[i]+1)*(es[i]+1-e));
     }
   }
 }
 sort(item.small.begin(),item.small.end());
 entries.push_back(move(item));
}
struct Cut{
 int q; L z;
 L at(int h)const{return q==999999999||h<q?0:(h==q?z:M);}
};
int main(){
 ifstream f("prices.txt");
 int K,B,L0,H;L M0,T0;
 check(bool(f>>K>>B>>L0>>H>>M0>>T0));
 check(K==10001&&B==TOP&&L0==MAXL&&M0==M&&T0==T&&H==512);
 for(auto&w:W){check(bool(f>>w)&&w>0&&w<T);}
 visit(0,1,0,1);
 for(int i=0;i<=MAXL;i++){
    choose[i][0]=choose[i][i]=1;
    for(int j=1;j<i;j++)choose[i][j]=choose[i-1][j-1]+choose[i-1][j];
 }
 check(roots==2309712&&entries.size()==118599&&shapes.size()==4357);
 cout<<"Smooth roots "<<roots<<", explicit small divisors on "<<entries.size()
     <<", exponent profiles "<<shapes.size()<<endl;
 L mass=0;for(auto&sh:shapes)mass+=sh.weight;
 check(mass>0&&mass<T);
 auto ceildiv=[](L x,L y){return (x+y-1)/y;};
 L total=0;

 int bands;
 check(bool(f>>bands)&&0<bands&&bands<350);
 int prev=31;
 while(bands--){
  int p,q;
  L a;
  check(bool(f>>p>>q>>a)&&p>prev&&p<=q&&q<=TOP&&a>0&&2*a<D);prev=q;
  int k=10000/p;
  L price=ceildiv(q*a*M,D);
  L cnt[MAXL+1][MAXL+1];Cut cuts[MAXL+1][MAXL+1];
  for(int l=0;l<=MAXL;l++)for(int i=0;i<=l;i++){
      auto &v=cnt[l-i][i];
      check(bool(f>>v)&&v>=0&&v<=T);
  }
  for(int l=0;l<=MAXL;l++)for(int i=0;i<=l;i++){
      auto &b=cuts[l-i][i];check(bool(f>>b.q>>b.z)&&b.q>0&&b.q<=999999999&&b.z>=0&&b.z<=M);
  }
  L bandWeight=0;
  for(int l=0;l<=MAXL;l++)for(int i=0;i<=l;i++)bandWeight+=cnt[l-i][i];
  check(0<bandWeight&&bandWeight<T);
  I rebate=0;
  for(int l=0;l<=MAXL;l++)for(int hi=0;hi<=l;hi++){
    int lo=l-hi;
    if(!cnt[lo][hi])continue;
    int mul=1<<l;
    I agg=0;
    // Unrestricted sum on all divisors of the clamped history. A smooth
    // complement has one of the sorted divisor counts sh.vals, and each
    // unused rough exponent doubles that count.
    for(auto&sh:shapes){
        L gross=L(sh.t)*mul*M;
        L slack=gross+gross/(q-1)-price;
        if(slack<=0){sh.full=0;continue;}
        L all=0;
        for(int i=0;i<=lo;i++)for(int j=0;j<=hi;j++){
            int factor=1<<(l-i-j);
            auto b=cuts[i][j];
            if(b.q==999999999)continue;
            int v=b.q/factor;
            const auto&u=sh.vals;
            auto right=upper_bound(u.begin(),u.end(),v);
            L term=(u.end()-right)*M;
            if(v*factor==b.q&&b.z)
               term+=(right-lower_bound(u.begin(),right,v))*b.z;
            all+=choose[lo][i]*choose[hi][j]*term;
        }
        sh.full=all;
        if(k==0)agg+=I(sh.weight)*min(all,slack);
        else if(k==1)agg+=I(sh.weight)*max(L(0),min(all-cuts[0][0].at(sh.t*mul),slack-M));
        else {
            L lose=M*(sh.counts[k]+l*sh.counts[k/37]);
            agg+=I(sh.large)*max(L(0),min(all-lose,slack-lose-sh.counts[k/p]*ceildiv(M,p)));
        }
    }
    // The exclusions inside the first power of p are handled here by
    // explicit divisors. Treat every earlier hit as small as 37.
    if(k>1)for(const auto& n:entries){
        const auto& sh=shapes[n.id];
        if(!sh.full)continue;
        L gross=L(sh.t)*mul*M;
        L slack=gross+gross/(q-1)-price;
        L amount=sh.full;
        for(auto [d,v]:n.small){
           if(d>k)break;
           slack-=M;amount-=cuts[0][0].at(v*mul);
           if(d<=k/p)slack-=ceildiv(M,p);
           if(l&&d<=k/37){
              slack-=M*l;
              amount-=lo*cuts[1][0].at(v*(mul/2))+hi*cuts[0][1].at(v*(mul/2));
           }
        }
        check(amount>=0);
        if(slack>0)agg+=I(n.w)*min(slack,amount);
    }
    rebate+=(agg/T)*cnt[lo][hi];
  }
  I result=rebate/M;
  check(result>=0&&result<T&&total<T-result);total+=L(result);
  if(bands%40==0)
    cout<<"discount through "<<q<<" x 10^12 "<<L(I(total)*1000000000000LL/T)<<endl;
 }
 string trailing;check(!(f>>trailing));
 cout<<"density refund units "<<total<<" / "<<T<<endl;
}
