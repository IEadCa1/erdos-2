// Bidirectional enclosures of the finite joint continuation and its
// 2-adic increments. Previous finite-stage implementation by T. Zhou.
// Compile with -DLOWER for the lower recursion and without it for the upper.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using L=int64_t;
using U=uint64_t;
using I=__int128_t;
int K;
constexpr int H=12000,B=351,BOUND=239999;
constexpr L U0=100000000000LL, W=1000000, LIM=1000000000000000LL;
constexpr L price_scale=1LL<<60;
#define ok(x) do{if(!(x))throw runtime_error("tower enclosure at "+to_string(__LINE__));}while(0)
L narrow(I x){ok(x>-(I(1)<<63)&&x<(I(1)<<63));return L(x);}
L ceilq(I n,L d){ok(d>0);return narrow(n>0?1+(n-1)/d:n/d);}
L floorq(I n,L d){return -ceilq(-n,d);}
#ifdef LOWER
constexpr bool lo=true;
#else
constexpr bool lo=false;
#endif
L rq(I n,L d){return lo?floorq(n,d):ceilq(n,d);}
L add_checked(L x,L y){return narrow(I(x)+y);}
L times(L a,L b){return narrow(I(a)*b);}
struct Layer{int p,k;L a,den;};
vector<Layer> listp;
vector<int> prime;
U bits[114][10];
int levels[114];
void setup(){
    ifstream in("deltas.txt");
    vector<bool> sieve(BOUND+1);
    int nr=0;
    for(int i=2;i<=BOUND;i++)if(!sieve[i]){
        for(int j=2*i;j<=BOUND;j+=i)sieve[j]=true;
        if(i<=113){
            prime.push_back(i);
            for(int n=i;n<=B;n*=i)bits[i][++levels[i]]=U(1)<<nr++;
        }
        if(i>=37){
            L a;ok(bool(in>>a)&&0<a&&2*a<W);
            listp.push_back({i,(K-1)/i,a,W-a});
        }
    }
    ok(nr<64&&listp.size()==21210);
}
// Independent relaxed recurrence for maximal small-divisor counts.
int cache[12][401][B+1];
int maximum(int i,int t,int m){
    if(!m)return 0;
    if(t==1||prime[i]>m)return 1;
    int &res=cache[i][t][m];if(res)return res;
    for(int d=2;d<=t;d++)if(t%d==0){
        int v=0;
        for(int a=0,u=m;a<d&&u;a++,u/=prime[i])v+=maximum(i+1,t/d,u);
        res=max(res,v);
    }
    return res;
}
int critical[H+1];
void cutoffs(){
    for(int t=1;t<=H;t++){
        int big=0;
        for(auto [p,k,a,b]:listp){
            if(!k)break;
            int d=t<=400?maximum(0,t,k):k;
            int r=t<=400?maximum(0,t,k/p):k/p;
            if(I(W)*(I(t)*p*p-(I(d)*p+r)*(p-1))<I(a)*p*p*(p-1)){
                big=max(big,k);break;
            }
        }
        critical[t]=big;
    }
    ok(!critical[H]);
    for(int t=H;t>1;t--)critical[t-1]=max(critical[t-1],critical[t]);
}
struct Scalar {
    vector<int>x;
    vector<L> m,tmp;
    L slope=0,offset=0;
    Scalar(){
        for(int i=0;i<1024;i++)x.push_back(i);
        for(int gap=1;gap<=128;gap*=2)for(int i=1024;i<2048;i++)x.push_back(i*gap);
        m.resize(x.size());tmp.resize(x.size());
    }
    L bound(L t)const{return times(slope,t);}
    L val(int t)const{
        if(t>=262144)return bound(t)-offset;
        if(t<2048)return lo?m[t]:min(bound(t),m[t]);
        int a=31-__builtin_clz(t)-10;
        int d=1<<a,g=(t>>a)+a*1024,r=t%d;
        L s=m[g],z=(g+1==int(x.size())?bound(262144)-offset:m[g+1]);
        if(lo)return floorq(I(s)*t,t-r);
        return min(bound(t),s+ceilq(I(z-s)*r,d));
    }
    L next(int h,int p)const{
        // d >= 7 contributes at most the conditional linear mean.
        L y=lo?0:ceilq(I(slope)*h*(7*p-6),p-1);
        for(int d=6;d>=2;d--)y=rq(I(p-1)*val(d*h)+y,p);
        return y;
    }
    void prepend(Layer r){
        auto [p,k,a,b]=r;
        for(int j=0;j<int(x.size());j++){
            int h=x[j];
            L s=val(h);
            L diff=next(h,p)-s;
            L boost=rq(I(W)*diff,L(p)*b);
            L local=rq(I(U0)*(h*W-a*(p-1)),b*(p-1));
#ifdef SCALAR
            L q=add_checked(boost,max(L(0),local));
#else
            L q=add_checked(boost,local);
            if(h*W<a*(p-1))q=max(q,rq(I(p-1)*diff,L(p)*(p-1-h)));
#endif
            tmp[j]=max(L(0),add_checked(s,q));
        }
        slope+=rq(I(slope+U0)*W,b*(p-1));
        offset+=lo?ceilq(I(U0)*a,b):floorq(I(U0)*a,b);
        m.swap(tmp);
    }
} M;
struct Signature{
    U keep;
    vector<pair<U,U>> a;
    vector<int> primes;
    vector<int> mx;
    void generate(int j,int t,U key,U n,bool dense){
        if(j==int(primes.size())||(!dense&&t==1)){a.emplace_back(key,n);return;}
        int p=primes[j];
        U w=key,v=n;
        for(int e=0;e<=(dense?mx[j]:t-1);e++){
            if(e&&e<=mx[j]){
                ok(v<=UINT64_MAX/p);
                v*=p;w|=bits[p][e];
            }
            if(dense||t%(e+1)==0)generate(j+1,dense?t:t/(e+1),w,v,dense);
        }
    }
    Signature(U mask,int t):keep(mask){
        for(int j=int(prime.size())-1;j>=0;j--){
            int p=prime[j],b=0;
            while(b<levels[p]&&(bits[p][b+1]&keep))++b;
            if(b)primes.push_back(p),mx.push_back(b);
        }
        generate(0,t,0,1,t>=140);
        sort(a.begin(),a.end());
        a.erase(unique(a.begin(),a.end()),a.end());
        ok(!a.empty()&&a.size()<10000000);
    }
    int find(U v)const{
        v&=keep;
        if(!v)return 0;
        auto it=lower_bound(a.begin(),a.end(),v,[](const auto &x,U y){return x.first<y;});
        ok(it!=a.end()&&it->first==v);
        return int(it-a.begin());
    }
};
struct Block{
    shared_ptr<Signature> keys;
    vector<L> values;
    L at(U mask)const{return keys?values[keys->find(mask)]:values[0];}
};
array<Block,H+1> blocks;
map<U,shared_ptr<Signature>> shared_tables;
L adjustment[10];
L count_small(U n,int k){
    L ans=0;
    for(int i=1;i<=k;i++)if(n%i==0)ans++;
    return ans;
}
L update(const Layer &r,int h,U mask,U n){
    auto [p,k,a,b]=r;
    L miss=blocks[h].at(mask);
    L hit=lo?0:rq(I(M.slope)*h*(9*p-8),p-1)+U0*1024;
    U shifted=mask|(p<=113?bits[p][1]:U(0));
    for(int d=8;d>=2;d--){
        L val=d*h>H?M.val(h*d):blocks[h*d].at(shifted);
        hit=rq(I(p-1)*val+hit,p);
    }
    L z=rq((I(W)*h-a*(p-1))*U0,L(p-1)*b);
    L lin=add_checked(add_checked(miss,z),rq(I(W)*(hit-miss),L(p)*b));
    if(k>critical[h])return lin;
    L m=count_small(n,k)*p+count_small(n,k/p);
    L den=L(p)*p*(p-1),x=L(h)*p*p-m*(p-1);
    if(x<0)return lo?0:M.bound(h)+U0*1024; // only extraneous signatures
    if(I(x)*W>=I(a)*den)return lin;
#ifdef SCALAR
    L bonus=rq(I(W)*m*U0,L(p)*p*b);
    return add_checked(add_checked(miss,bonus),rq(I(W)*(hit-miss),L(p)*b));
#else
    L v=0;
    for(int i=1;i<=k/37;i++)if(n%i==0)v+=adjustment[i];
    L bonus=rq(I(W)*(I(m)*U0+I(v)*p*p),L(p)*p*b);
    L alt=add_checked(add_checked(miss,bonus),rq(I(den)*(rq(hit-miss,p)-v),den-x));
    return max(lin,alt);
#endif
}
void step(const Layer &r){
    int p=r.p;
    fill(adjustment,adjustment+10,0);
    for(auto [q,k,a,b]:listp){
        if(q>r.k)break;
        if(p>=q)continue;
        for(int d=1;d<=r.k/q;d++)adjustment[d]+=rq(I(W)*U0,L(q)*b*p);
    }
    U keep[B+1]={};
    for(int q:prime)if(q<p){
        int j=1;
        for(int v=q;v<=r.k;v*=q)keep[v]=bits[q][j++];
    }
    for(int i=1;i<=r.k;i++)keep[i]|=keep[i-1];
    for(int h=1;h<=H;h++){
        auto& old=blocks[h];
        U mask=keep[min(critical[h],r.k)];
        if(mask==0){
            L v=update(r,h,0,1);
            old.keys.reset();old.values.assign(1,v);continue;
        }
        Block fresh;
        if(old.keys && mask==old.keys->keep)fresh.keys=old.keys;
        else if(h>=140){
           auto& e=shared_tables[mask];
           if(!e)e=make_shared<Signature>(mask,h);
           fresh.keys=e;
        }else fresh.keys=make_shared<Signature>(mask,h);
        fresh.values.reserve(fresh.keys->a.size());
        for(auto [key,n]:fresh.keys->a)
            fresh.values.push_back(update(r,h,key,n));
        old=move(fresh);
    }
}
constexpr int E=28;
L price[B+1];
I sums[E+1][1024],pay[E+1][1024];
L density;
int visited=0;
void odd(int start,L n,int t,int supp,U word,const vector<int>&divs){
    visited++;
    L m=density/n;
    I aux=0;U binary=word;
    for(int e=0;e<=E;e++){
        if(e&&e<=levels[2])binary|=bits[2][e];
        if((1<<e)<=B)for(int d:divs)if(d<=B>>e)aux+=price[d<<e];
        int h=(1+e)*t;
        L y=h<=H?blocks[h].at(binary):M.val(h);
        I value=max(I(0),I(y)-aux);
        sums[e][supp]+=m*value;
        if(!lo)pay[e][supp]+=m*max(I(0),I(M.slope)*h-value);
    }
    for(int i=start;i>=1;i--){
        int p=prime[i];
        L nextn=n;U v=word;
        vector<int> y=divs;int pow=1;
        for(int e=1;nextn<=LIM/p;e++){
            nextn*=p;
            if(pow<=B/p){
                v|=bits[p][e];pow*=p;
                for(int k:divs)if(k*pow<=B)y.push_back(k*pow);
            }
            odd(i-1,nextn,t*(e+1),supp|(1<<(i-1)),v,y);
        }
    }
}
int main(int argc,char**argv){
    ok(argc==2);K=stoi(argv[1]);ok(10001<=K&&K<=13000);
    setup();cutoffs();
    for(int i=int(listp.size())-1;i>=0;i--){
        auto q=listp[i];
        if(q.p<K){
            if(blocks[1].values.empty())for(int j=1;j<=H;j++)blocks[j].values.push_back(M.val(j));
            step(q);
        }
        M.prepend(q);
    }
    for(int z=1;z<=B;z++){
        for(auto [p,k,a,b]:listp){
            if(p*z>=K)break;
            price[z]+=lo?ceilq(I(U0)*W,b*p):floorq(I(U0)*W,b*p);
            if(p*p*z<K)price[z]+=lo?ceilq(I(U0)*W,b*p*p):floorq(I(U0)*W,b*p*p);
            for(auto [q,k2,a2,b2]:listp){
                if(q>=p||L(q)*p*z>=K)break;
                price[z]+=lo?ceilq(I(U0)*W*W,b*b2*p*q):floorq(I(U0)*W*W,b*b2*p*q);
            }
        }
    }
    density=price_scale;
    for(int p:prime)if(p>=3&&p<=31)density=floorq(I(density)*(p-1),p);
    odd(10,1,1,0,0,{1});
    cout<<visited<<" "<<U0<<" "<<M.slope<<" "<<E<<" "<<(lo?1:0)<<"\n";
    for(int m=0;m<1024;m++){
       for(int j=0;j<=E;j++)cout<<rq(sums[j][m],price_scale)<<' ';
       if(!lo)for(int j=0;j<=E;j++)cout<<floorq(pay[j][m],price_scale)<<' ';
       cout<<"\n";
    }
}
