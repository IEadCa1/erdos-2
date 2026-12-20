/* Residual form of the Bellman recursion. Upper rounded integer tables. */
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <memory>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
using L=int64_t; using U=uint64_t; using I=__int128_t;
constexpr int H=12000, R=239999, PD=50000,D=7, MAXP=113;
constexpr int B=360;
constexpr L S=L(1)<<43, D0=1000000, XMAX=S*1024;
constexpr L NMAX=1000000000000LL;
int K; vector<int> ps,small;
#define test(x) do{if(!(x))throw runtime_error(to_string(__LINE__));}while(0)
inline L narrow(I x){
    test(x>=numeric_limits<L>::min()&&x<=numeric_limits<L>::max()); return L(x);
}
inline L low(I a,L b){test(b>0);return narrow(a>=0?a/b:-1-((-1-a)/b));}
inline L high(I a,L b){return -low(-a,b);}
inline L pos(L a){return max(a,L(0));}
struct Prime{
    int p,k;
    L a,den,den2;
    Prime(int p,int a):p(p),k((K-1)/p),a(a),den(D0-a),den2(L(p)*p*(p-1)){}
};
vector<Prime>P;
int relevant[H+1];
U mask_req[B+1],prefix[B+1],lower_prime[B+1],bit[B+1];
vector<pair<int,U>> powers;
// A bit for every relevant prime power. A high bit always means impossible.
void init(){
    ifstream f("deltas.txt");
    int v;
    for(int p=2;p<=R;p++){
        bool prime=true;
        for(int d=2;d*d<=p;d++)if(p%d==0){prime=false;break;}
        if(!prime)continue;
        if(p<=MAXP)ps.push_back(p);
        if(p<37){small.push_back(p);continue;}
        test(bool(f>>v)&&v>0&&v<500000);
        P.emplace_back(p,v);
    }
    test(P.size()==21210 && (K-1)/37<=B && MAXP==113);
    for(int p:ps)for(int j=p;j<=B;j*=p)powers.push_back({j,U(p)});
    sort(powers.begin(),powers.end());
    test(powers.size()<63);
    for(int k=0;k<=B;k++){
      prefix[k]=lower_prime[k]=0;
      for(int j=0;j<int(powers.size());j++){
        int pe=powers[j].first;
        if(pe<=k)prefix[k]|=U(1)<<j;
        if(int(powers[j].second)<k)lower_prime[k]|=U(1)<<j;
        if(pe==k)bit[k]=U(1)<<j;
      }
      if(!k)continue;
      int t=k; U req=0;
      for(int p:ps){int x=1;while(t%p==0)t/=p,x*=p;if(x>1)req|=bit[x];}
      if(t>1)req=U(1)<<63;
      mask_req[k]=req;
    }
}
// For a fixed divisor count, move larger exponents to smaller primes.
// This can only increase every small-divisor count.
void partition_max(int i,int h,int ceiling, const vector<int>&divs,array<int,B+1>&mx){
    if(h==1){
        int a[B+1]={};
        for(int d:divs)++a[d];
        for(int d=1;d<=B;d++){a[d]+=a[d-1];mx[d]=max(mx[d],a[d]);}
        return;
    }
    for(int e=2;e<=min(h,ceiling);e++)if(h%e==0){
        vector<int> temp;
        int c=1;
        for(int j=0;j<e&&c<=B;j++,c*=ps[i])
            for(int d:divs)if(d*c<=B)temp.push_back(d*c);
        partition_max(i+1,h/e,e,temp,mx);
    }
}
// If k > relevant[h], only the affine update is possible. The mask
// loses bits (never gains old bits) along every future history.
void cutoffs(){
    for(int h=H;h>=1;h--){
        array<int,B+1> mx;
        if(h<=400){mx.fill(0);partition_max(0,h,h,{1},mx);}
        else for(int d=0;d<=B;d++)mx[d]=d;
        int m=h==H?1:relevant[h+1];
        for(auto&prime:P){
           int p=prime.p,k=prime.k;
           if(!k)break;
           if(k<=m&&h!=H)break;
           I z=I(h)*p*p-I(p-1)*(mx[k]*p+mx[k/p]);
           if(z*D0<I(prime.a)*prime.den2){
             test(h<H);
             m=k;break;
           }
        }
        relevant[h]=m;
    }
}
// A lower table for M(h+1)-M(h), where M ignores all exclusions.
// Only monotonicity of the first differences is used for rounding.
struct Grid {
    vector<int> vals; vector<L> u,tmp;vector<array<int,15>> next;
    int at[7*H+10]={};
    vector<L> F;
    Grid(){
      int step=1;for(int h=0;h<160000;h+=step){
         vals.push_back(h);if(h>=512*step)step*=2;
      }
      int l=0;
      for(int h=0;h<=7*H+9;h++){while(vals[l+1]<=h)l++;at[h]=l;}
      int n=vals.size();
      next.resize(n);u.resize(n);tmp.resize(n);F.resize(7*H+10);
      for(int j=0;j<n;j++){
          int k=0;
          for(int d=1;d<=5;d++)for(int a=0;a<d;a++)
            next[j][k++]=int(upper_bound(vals.begin(),vals.end(),d*vals[j]+a)-vals.begin())-1;
      }
    }
    void prefix_sums(int hmax){
        for(int i=0;i<hmax;i++)F[i+1]=F[i]+u[at[i]];
    }
    L shadow(int p,int h)const{
        int d=p<200?5:(p<2000?3:2);
        L t=0;
        for(int i=d;i>=1;i--)t=(F[(i+1)*h]-F[i*h]+t)/p;
        return t;
    }
    void step(const Prime &q) {
        int p=q.p;
        for(int i=0;i<int(u.size());i++){
            const auto&idx=next[i];
            L z[6]={};int k=1;
            for(int d=2;d<=5;d++)for(int j=0;j<d;j++)z[d]+=u[idx[k++]];
            for(int d=4;d>=2;d--){test(z[d+1]>=z[d]);z[d]+=(z[d+1]-z[d])/p;}
            L local=clamp((vals[i]+1)*D0-q.a*(p-1),L(0),D0);
            tmp[i]=u[i]+low(I(z[2]-u[i])*D0,L(p)*q.den)
                        +low(I(S)*local,(p-1)*q.den);
            if(i)test(tmp[i]>=tmp[i-1]);
        }
        u.swap(tmp);
    }
};
// Large h: enumerate all bit masks compatible with the order of
// powers. Small h: generate only combinations whose unclipped
// exponent factors divide h. Hash collisions are resolved by full keys.
struct Dict {
    U mask=0;vector<U> words;
    vector<int> ids;size_t mod=0;
    size_t hash(U x)const{
        x^=x>>29;x*=0x9e3779b97f4a7c15ULL;
        x^=x>>34;x*=0xd6e8feb86659fd93ULL;
        return (x^(x>>31))&mod;
    }
    int index(U word)const{
        U x=word&mask;
        if(!x)return 0;
        size_t i=hash(x);
        while(true){
            int t=ids[i];test(t>=0);
            if(words[t]==x)return t;
            i=(i+1)&mod;
        }
    }
    vector<vector<U>> choices;
    void dense(int i,U x) {
        if(i==int(choices.size())){words.push_back(x);return;}
        for(U z:choices[i])dense(i+1,x|z);
    }
    void sparse(int i,int left,U x){
        words.push_back(x);
        for(int j=i;j<int(choices.size());j++){
            auto&v=choices[j];
            for(int d=2;d<=left;d++)if((left%d)==0){
                U n=v[min(d,int(v.size()))-1];
                sparse(j+1,left/d,x|n);
            }
        }
    }
    Dict(int h,U mask):mask(mask){
        for(int p:ps){
            if(!(bit[p]&mask))continue;
            vector<U>v{0};
            for(int x=p;x<=B&&(bit[x]&mask);x*=p)v.push_back(v.back()|bit[x]);
            choices.emplace_back(move(v));
        }
        if(h>=140){
            size_t n=1;for(auto&r:choices)n*=r.size();
            test(n<=50000);words.reserve(n);
            dense(0,0);
        }else{
            sparse(0,h,0);sort(words.begin(),words.end());
            words.erase(unique(words.begin(),words.end()),words.end());
        }
        test(words.front()==0);
        size_t n=2;
        while(n<words.size()*2)n*=2;
        mod=n-1;ids.assign(n,-1);
        for(int j=0;j<int(words.size());j++){
            auto i=hash(words[j]);while(ids[i]>=0)i=(i+1)&mod;ids[i]=j;
        }
    }
};
struct Level {
    shared_ptr<Dict> dict; vector<L> val{0};
    inline L get(U m)const{return !dict?val[0]:val[dict->index(m)];}
};
Level layer[H+1];
map<U,shared_ptr<Dict>> denseMap;

long long states=0;
L crossAt[B+1];

// Upper recurrence for X = V - M + E. The large linear exclusion
// E cancels from both branches except for a short cross-prime sum.
struct Calculator {
    int h,k,p; L discount,bm=0;
    const Prime &q;
    bool must_affine;
    Calculator(int h,const Prime&q,const Grid&g):h(h),k(q.k),p(q.p),q(q) {
        must_affine=k>relevant[h] || I(h)*D0>=I(q.a)*(p-1)+I(k+k/p)*D0;
        discount=low(I(S)*pos(q.a*(p-1)-h*D0),D0*(p-1));
        if(!must_affine)bm=g.shadow(p,h);

    }
    inline L eval(U m)const{
        L x0=layer[h].get(m),u=XMAX;
        // For d=D,...,2 unroll the conditional geometric law on a hit.
        for(int d=D;d>=2;--d){
           L z=d*h>H?0:layer[d*h].get(m|(p<=MAXP?bit[p]:0));
           u=z+high(I(u)-z,p);
        }
        L A=high(I(u)-x0,p);
        L affine=x0+high(I(A-discount)*D0,q.den);
        if(must_affine)return affine;
        int count=0,count2=0;
        if(k==1)count=1;
        else for(int d=1;d<=k;d++)if((m&mask_req[d])==mask_req[d]){
            count++;if(d<=k/p)count2++;
        }
        if(count>h||count2>h)return XMAX; // Unreachable auxiliary masks.
        L excluded=L(count)*p+count2;
        L numer=L(h)*p*p-(p-1)*excluded;
        if(I(numer)*D0>=I(q.a)*q.den2)return affine;
        L be=0;
        for(int b=1;b<=k/37;b++)if((m&mask_req[b])==mask_req[b])be+=crossAt[b];
        L L0=bm-be;
        L term=high(I(S)*excluded,L(p)*p);
        term=min(term,L(S)); // a second upper bound on the local correction
        L numpart=low(I(numer)*S,q.den2);
        term=min(term,high(I(q.a)*S,D0)-numpart);
        L result=x0+high(I(D0)*(term-L0),q.den)
                      +high(I(q.den2)*(A+L0),q.den2-numer);
        return max(result,affine);
    }
};

void backward(const Prime&q,const Grid&g){
    int p=q.p,k=q.k;
    fill(begin(crossAt),end(crossAt),0);
    if(k>=37)for(auto &r:P) {
        if(r.p<=p)continue;
        if(r.p>k)break;
        for(int d=1;d<=k/r.p;d++)crossAt[d]+=high(I(D0)*S,L(p)*r.p*r.den);
    }
    for(int h=1;h<=H;h++){
        int a=min(k,relevant[h]);
        U mask=prefix[a]&lower_prime[min(p,B)];
        auto& st=layer[h];
        Calculator f(h,q,g);
        if(mask==0){test(!st.dict);st.val[0]=f.eval(0);states++;continue;}
        shared_ptr<Dict> dict;
        if(st.dict&&st.dict->mask==mask)dict=st.dict;
        else if(h>=140){
           auto&ptr=denseMap[mask];if(!ptr)ptr=make_shared<Dict>(h,mask);
           dict=ptr;
        }else dict=make_shared<Dict>(h,mask);
        int len=dict->words.size();
        vector<L> v(len);
        for(int i=0;i<len;i++)v[i]=f.eval(dict->words[i]);
        states+=len;
        st.dict=move(dict);
        st.val.swap(v);
    }
}
L initial[2048],coeff[B+1];
I saving=0;

long long nodes=0;
void visit(int j,L n,int h,int signature,U mask,const vector<int>&divs){
    if(j==11){
       L ex=0;
       for(int d:divs)ex+=coeff[d];
       L corr=h>H?0:layer[h].get(mask);
       L w=initial[signature]/n;
       test(ex>=0&&ex<XMAX);
       saving+=I(w)*pos(ex-corr);
       nodes++;return;
    }
    visit(j+1,n,h,signature,mask,divs);
    int p=small[j],v=1;
    auto curr=divs;
    for(int d=2;n<=NMAX/p;d++){
       n*=p;
       if(v<=B/p){
          v*=p;
          mask|=bit[v];
          for(int z:divs)if(z*v<=B)curr.push_back(z*v);
       }
       visit(j+1,n,h*d,signature|(1<<j),mask,curr);
    }
}
void finish(){
    ifstream f("mass"+to_string(K)+".txt");for(auto&v:initial)test(bool(f>>v)&&v>0&&v<(L(1)<<60));
    // Exact average of the linear exclusions at each initial smooth n.
    for(int d=1;d<=B;d++)
       for(auto &q:P){
          if(d*q.p>=K)break;
          coeff[d]+=low(I(D0)*S,q.den*q.p);
          if(L(d)*q.p*q.p<K)coeff[d]+=low(I(D0)*S,q.den*q.p*q.p);
          for(auto&r:P){
            if(r.p>=q.p||L(d)*r.p*q.p>=K)break;
            coeff[d]+=low(I(D0)*D0*S,r.den*q.den*q.p*r.p);
          }
       }
    visit(0,1,1,0,0,{1});
    cout<<"initial smooth terms "<<nodes<<"\n";
    test(nodes==2309712&&saving>0);
    cout<<"DP states "<<states<<"\n";
    cout<<"saving scaled "<<narrow(saving>>43)<<" of "<<(1LL<<60)<<"\n";
}

int main(int argc,char**argv){
    test(argc==2);K=atoi(argv[1]);test(K==10001||K==13000);
    init();cutoffs();
    Grid g;
    for(int i=int(P.size())-1;i>=0;i--){
       auto &q=P[i];
       if(q.p<=PD){
          g.prefix_sums((q.p<200?6:(q.p<2000?4:3))*H);
          backward(q,g);
       }
       g.step(q);
    }
    finish();
}

