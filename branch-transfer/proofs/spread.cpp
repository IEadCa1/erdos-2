// Test real label dispersion by deleting one family of multiples.
#include <algorithm>
#include <array>
#include <map>
#include <vector>
#include <cstdint>
#include <iostream>
#include <cstdlib>
#include <string>
#include <fstream>
#include <stdexcept>
using namespace std;
using Z=int64_t;
using I=__int128_t;
constexpr int H=14, L=6,Q=5000, MAXT=500;
constexpr Z top=1000000000000LL, explicit_cut=1000000;
constexpr Z D=1000000,A=Z(1)<<60, S=Z(1)<<48, M=Z(1)<<36;
constexpr int prime[]={2,3,5,7,11,13,17,19,23,29,31};
#define need(b) do{if(!(b))throw runtime_error("spread at line "+to_string(__LINE__));}while(0)
Z small(I x){need(x>=0 && x<INT64_MAX);return Z(x);}
struct Hinge{
    Z knot;
    Z mass;
    I first;
    Z extra;
};
struct Group{
    int k;
    array<vector<Hinge>,H+1> data;
    Z more(int l,Z v) const{
        const auto& row=data[l];
        if(!v || row.empty() || row.front().knot>=v*D)return 0;
        if(v*D>row.back().knot)return row.back().extra;
        auto it=lower_bound(row.begin(),row.end(),v*D,[](const Hinge& h,Z x){return h.knot<x;});
        return (it-1)->extra;
    }
    I pos(int l,Z v) const{
        const auto& row=data[l];
        if(!v || row.empty() || row.front().knot>=v*D)return I(0);
        if(v*D>=row.back().knot)return I(v*D)*row.back().mass-row.back().first;
        auto it=lower_bound(row.begin(),row.end(),v*D,[](const Hinge& h,Z x){return h.knot<x;});
        --it;
        return I(v*D)*it->mass-it->first;
    }
};
struct Prime{
    Z p,a;
    array<Z,L+1> reach;
};
vector<Prime> early;
vector<Group> groups;
Z w[2048],award[MAXT+1];
void stages(){
    ifstream in("spread.txt");
    int total; need(bool(in>>total)&&total==114144);
    for(auto& x:w)need(bool(in>>x)&&0<x && x<A);
    array<Z,H+1> excess{},laws{}; laws[0]=A;
    array<Z,L+1> pre{}; pre[0]=S;
    Z p0=31;
    for(int i=0;i<total;i++){
        Z p,a;
        need(bool(in>>p>>a)&&p0<p&&p<=1500000&&0<a&&2*a<D);
        p0=p;
        int k=10000/p;
        if(groups.empty()||groups.back().k!=k)groups.push_back({k,{}});
        Z den=p*(D-a);
        for(int l=H;l>=0;l--){
            // Count all terminal powers of an eligible first power.
            // For a fixed hit count the first-power exclusions do not
            // change when earlier positive exponents are increased.
            Z price=(p-1)*(D-a);
            const Z take=small(I(laws[l])*D/price);
            const Z bonus=small(I(excess[l])*D/price);
            if(take||bonus)groups.back().data[l].push_back({(p-1)*a,take,0,bonus});
            I add=l?I(D)*(I(excess[l-1])*(2*p-1)+I(laws[l-1])*(1<<(l-1))):0;
            excess[l]=small((I(excess[l])*(den-D)*(p-1)+add)/(I(den)*(p-1)));
            laws[l]=small((I(laws[l])*(den-D)+(l?I(laws[l-1])*D:0))/den);
        }
        if(p<=Q){
            early.push_back({p,a,pre});
            for(int l=L;l>=0;l--)pre[l]=small(I(pre[l])*(den-D)/den+(l?I(pre[l-1])*(p-1)/(p*p):0));
        }
    }
    for(auto &g:groups)for(auto &row:g.data){
        sort(row.begin(),row.end(),[](const Hinge&a,const Hinge&b){return a.knot<b.knot;});
        Z m=0,other=0; I f=0;
        for(auto& item:row){
            m+=item.mass;f+=I(item.mass)*item.knot;
            other+=item.extra;item.extra=other;item.first=f;item.mass=m;
        }
    }
    need(early.size()==658 && groups.size()==77&&p0==1499977);
    cout<<"primes "<<total<<" early "<<early.size()<<" groups "<<groups.size()<<" through "<<p0<<endl;
}
void savings(){
    for(int t=1;t<=MAXT;t++){
        Z future[L+2]{};
        for(auto it=early.rbegin();it!=early.rend();++it){
            Z p=it->p,a=it->a,den=p*(D-a), k=10000/p;
            for(int l=0;l<=L;l++){
                Z h=Z(t)<<l;
                Z num=p*p*(p-1),high=h*p*p-((k>0?p:0)+(k>=p))*(p-1);
                if(high*D<num*a){
                    Z m=min(future[l]/p,small(I(S)*(num-high)/num));
                    Z gain=small(I(m)*(num*a-D*high)/((D-a)*(num-high)));
                    award[t]+=small(I(it->reach[l])*gain/S);
                }
                // Distinct divisors up to k imply at most k missing first powers.
                Z delta=max(Z(0),h-k/37);
                Z current=max(Z(0),2*h-k);
                I rise=max(I(0),min(I(delta)*D,I(current)*D-I(a)*p));
                I now=rise*S/den;
                I after=(I(den-D)*future[l]+I(D)*future[l+1])/den;
                future[l]=small(min(I(4096)*S,now+after));
            }
        }
    }
}
struct Root{
    Z n,weight;
    int t;
    array<int,11> exps;
};
vector<Root> roots;
void visit(int j,Z n,int t,int mask,array<int,11>&r){
    if(j==11){
        roots.push_back({n,w[mask]/n,t,r});
        return;
    }
    for(int e=0;;e++){
        r[j]=e;
        visit(j+1,n,t*(e+1),mask,r);
        if(n>top/prime[j])break;
        mask|=1<<j;n*=prime[j];
    }
}
void test(int code){
    // A positive parameter deletes multiples of b. A negative one
    // deletes multiples of ANY maximal prime power of |b|.
    need((1<code&&code<=1000)||(-1000<=code&&code<-1));
    const bool separate=code<0;
    const int b=separate?-code:code;
    int v=b;
    array<int,11> degree{};
    for(int i=0;i<11;i++)while(v%prime[i]==0){v/=prime[i];++degree[i];}
    need(v==1&&b>1);
    int removed[271]{};
    auto chosen=[&](int d){
        if(!separate)return d%b==0;
        for(int i=0;i<11;i++)if(degree[i]){
            int a=1;
            for(int j=0;j<degree[i];j++)a*=prime[i];
            if(d%a==0)return true;
        }
        return false;
    };
    for(int j=1;j<=270;j++)removed[j]=removed[j-1]+int(chosen(j));
    I sums=0,bonus=0;
    int live=0;
    map<pair<int,int>,Z> pending;
    auto apply=[&](int t,int u,Z weight,Z n){
        need(0<u&&u<=t&&t<=8192);
        int all[271]{},covered[271]{};
        if(n)for(int d=1;d<=270;d++){
            all[d]=all[d-1]+(n%d==0);
            covered[d]=covered[d-1]+(removed[d]>removed[d-1]&&n%d==0);
        }
        I amount=0;
        for(const auto& g:groups){
            int k=g.k;
            int d=n?all[k]:min(t,k), h=n?all[k/37]:min(t,k/37);
            int m=n?covered[k]:min(u,removed[k]), z=n?covered[k/37]:min(u,removed[k/37]);
            for(int l=0;l<=H;l++){
                Z gross=(Z(t)<<l)-d-l*h;
                Z choose=(Z(u)<<l)-m-l*z;
                need(gross>=0&&choose>=0);
                if(!gross)continue;
                amount+=I(g.more(l,gross))*u*D;
                if(!choose)continue;
                amount+=g.pos(l,gross)-g.pos(l,max(Z(0),gross-choose));
            }
        }
        need(amount>=0);
        sums+=I(weight)*small(amount/(I(D)*(A/M)));
    };
    for(auto&r:roots){
        int t=r.t;Z n=r.n;
        int u=0;
        if(separate){
            int other=1;
            for(int i=0;i<11;i++)
                other*=degree[i]?min(1+r.exps[i],degree[i]):1+r.exps[i];
            u=t-other;
        }else if(n%b==0){
            u=1;
            for(int i=0;i<11;i++)u*=1+r.exps[i]-degree[i];
        }
        need(0<=u&&u<t);
        if(u){
            ++live;
            if(n<=explicit_cut)apply(t,u,r.weight,n);
            else pending[{t,u}]+=r.weight;
        }
        if(t-u<=MAXT)bonus+=I(r.weight)*award[t-u];
    }
    for(auto const& z:pending)apply(z.first.first,z.first.second,z.second,0);
    cout<<code<<" "<<live<<" "<<pending.size()<<" "<<small(sums/M)<<" "<<small(bonus/S)<<endl;
}
int main(int argc,char**argv){
    stages();savings();
    array<int,11> r{};
    roots.reserve(2309712);
    visit(0,1,1,0,r);
    need(roots.size()==2309712);
    cout<<"roots "<<roots.size()<<endl;
    for(int i=1;i<argc;i++)test(stoi(argv[i]));
}
