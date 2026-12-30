// Backward lower comparison after charging the marked columns.
// This program reads the same generated threshold table as density.cpp.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {
using namespace std;
using Z = int64_t;
using I = __int128_t;
constexpr int H = 8, nstate = (H + 1) * (H + 2) / 2, top = 10000000;
constexpr int prime[] = {2,3,5,7,11,13,17,19,23,29,31};
constexpr Z D = 1000000, unit = Z(1)<<24, S = Z(1)<<60;
constexpr int shift = 36;
constexpr Z Q = Z(1)<<shift, cap = 4096*Q;
#define test(x) do{if(!(x))throw runtime_error("joint bound at "+to_string(__LINE__));}while(0)
constexpr int index_of(int l,int i){return l*(l+1)/2+i;}
Z down(I x){test(0<=x && x<=(I(cap)<<shift)*4);return Z(x>>shift);}
Z up(I x,Z den){return Z((x+den-1)/den);}
using Shape = array<int,11>;
using Row = array<Z,nstate>;
struct Cut {
    int rank;
    Z atom;
    Z residual(int x) const {return x<rank?unit:(x==rank?unit-atom:0);}
    Z offered(const vector<int>& hist,int factor) const {
        int t=int(hist.size())-1;
        int k=rank/factor;
        if(k>t)return 0;
        Z payment=(t-hist[k])*unit;
        if(k*factor==rank)payment+=(hist[k]-hist[k-1])*atom;
        return payment;
    }
};
struct Layer {
    int p, k;
    Z a, low, high, dlo, dhi, rate, miss, hit, b;
    array<Cut,nstate> cut;
    void init(int r,int d) {
        p=r;k=10000/p;a=d;
        Z m=16*(5*D-11*a);
        test(0<=m && m<=69*D && 0<a && 2*a<D);
        low=m*Q/(69*D);
        high=(69*D-m)*Q/(69*D);
        dlo=Q*a/D;dhi=up(I(Q)*a,D);
        rate=Q*D/(D-a);
        miss=Q-up(I(Q)*D,(D-a)*p);
        hit=Z(I(Q)*D*(p-1)/((D-a)*p*p));
        b=Q*(p-1)/p/p;
        test(miss>0 && hit>0 && miss+hit<=Q);
    }
    Z mix(Z x,Z y) const {return down(I(low)*x+I(high)*y);}
    Z apply(Z x,Z y) const {return down(I(miss)*x+I(hit)*y);}
    // Use both endpoints of the possible low-branch multiplier.
    Z low_branch(Z x,Z here,Z next,Z diff) const {
        test(x<dhi && x>=0);
        Z r=Z(I(Q)*Q/(Q-x));
        Z miss0=Q-up(r+1,p), hit0=r*(p-1)/p/p;
        Z extra=max(Z(0),rate-r-1);
        return down(I(miss0)*here+I(hit0)*next+I(extra)*diff);
    }
};
struct Term {int cell, ways, factor;};
vector<Term> terms[nstate];
vector<Layer> stages;
int split_at=0, roots=0;
Z old[2048], credit=0;

struct State {
    Row gain{}, low{}, high{};
    void back(const Layer& z,const vector<int>& hist,
              const vector<pair<int,int>>& small) {
        Z p=z.p;
        int t=int(hist.size())-1;
        Row lower,upper;
        for(int l=0;l<=H;l++){
            Z h=t<<l;
            if(h*D<z.a*(p-1)){
                // The entire load, even before exclusions, is subcritical.
                Z hi=up(h*Q,p-1);
                for(int j=0;j<=l;++j){
                    lower[index_of(l,j)]=0;
                    upper[index_of(l,j)]=hi;
                }
                continue;
            }
            Z ordinary=0, second=0, second_raw=0, ex0=0, ex1=0;
            for(auto [d,r]:small){
                if(d>z.k)break;
                Z missed=z.cut[0].residual(r<<l);
                ordinary+=missed;
                if(d<=z.k/p){second+=missed;second_raw+=unit;}
                if(l && d<=z.k/37){
                    ex0+=z.cut[1].residual(r<<(l-1));
                    ex1+=z.cut[2].residual(r<<(l-1));
                }
            }
            I den=I(unit)*p*p*(p-1);
            for(int j=0;j<=l;j++){
                int s=index_of(l,j);
                Z net=h*unit;
                for(auto a:terms[s])
                    net-=a.ways*z.cut[a.cell].offered(hist,a.factor);
                test(0<=net && net<=h*unit);
                Z error=(l-j)*ex0+j*ex1;
                I lo=I(net)*p*p-I((ordinary+error)*p+second)*(p-1);
                I hi=I(net-ordinary)*p*(p-1)+I(h*unit)*p-I(second_raw)*(p-1);
                test(hi>=0 && lo<=hi);
                lower[s]=Z(max(I(0),lo)*Q/den);
                upper[s]=Z((hi*Q+den-1)/den);
            }
        }
        // Larger l still contains the values at the next prime.
        for(int l=0;l<=H;l++)for(int j=0;j<=l;j++){
            int s=index_of(l,j), u=index_of(l+1,j), v=u+1;
            auto next=[&](const Row& a){return l<H?z.mix(a[u],a[v]):0;};
            Z ordinary=z.apply(gain[s],next(gain));
            if(lower[s]>=z.dhi){
                gain[s]=ordinary;
            }else{
                Z diff=down(I(z.b)*z.mix(low[s],high[s]));
                Z affine=ordinary+down(I(z.rate)*max(Z(0),z.dlo-upper[s]));
                Z a=next(gain);
                // If the upper load reaches the true threshold, use
                // exactly the full kernel, never a rate just above c.
                Z high_end=upper[s]>=z.dhi?ordinary:z.low_branch(upper[s],gain[s],a,diff);
                gain[s]=min({affine,z.low_branch(lower[s],gain[s],a,diff),high_end,cap});
            }
            if(l<H){
                Z base=max(z.dhi,upper[s]);
                auto step=[&](const Row& a,Z x){
                    Z immediate=down(I(z.rate)*max(Z(0),x-base));
                    return min(cap,immediate+z.apply(a[s],next(a)));
                };
                low[s]=step(low,lower[u]);
                high[s]=step(high,lower[v]);
            }
        }
    }
};

// For p>1000 every possibly excluded smooth divisor is at most 9.
// Thus the exponent list up to 7 and the multiset above 7 suffice.
map<Shape,State> cache;
void root(int n,int mask,int t,const Shape& a){
    ++roots;
    test(n>0 && n<=top && t<=500);
    vector<int> hist(t+1);
    vector<pair<int,int>> small{{1,t}};
    vector<int> spectrum{1};
    for(int j=0;j<11;j++){
        int size=int(small.size()),m=int(spectrum.size()),q=1;
        for(int i=1;i<=a[j];i++){
            q*=prime[j];
            for(int r=0;r<m;r++)spectrum.push_back(spectrum[r]*(i+1));
            for(int r=0;r<size;r++){
                auto [d,y]=small[r];
                if(q<=270/d)small.emplace_back(d*q,y/(a[j]+1)*(a[j]+1-i));
            }
        }
    }
    test(int(spectrum.size())==t);
    for(int i:spectrum)hist[i]++;
    for(int i=1;i<=t;i++)hist[i]+=hist[i-1];
    sort(small.begin(),small.end());
    auto key=a;
    sort(key.begin()+4,key.end());
    auto [it,fresh]=cache.try_emplace(key);
    if(fresh)for(int k=int(stages.size())-1;k>=split_at;k--)
        it->second.back(stages[k],hist,small);
    State value=it->second;
    for(int k=split_at-1;k>=0;k--)value.back(stages[k],hist,small);
    I pay=I(old[mask]/n)*value.gain[0]/Q;
    test(pay>=0 && credit+pay<=S);
    credit+=Z(pay);
}
void generate(int j,int n,int mask,int t,Shape& a){
    if(j<0){root(n,mask,t,a);return;}
    for(int e=0;;e++){
        a[j]=e;
        generate(j-1,n,mask,t*(e+1),a);
        if(n>top/prime[j])break;
        n*=prime[j];mask|=1<<j;
    }
    a[j]=0;
}
void read(){
    int C[H+1][H+1]{};
    for(int i=0;i<=H;i++){
        C[i][0]=C[i][i]=1;
        for(int j=1;j<i;j++)C[i][j]=C[i-1][j]+C[i-1][j-1];
    }
    for(int l=0;l<=H;l++)for(int j=0;j<=l;j++)
        for(int a=0;a<=l-j;a++)for(int b=0;b<=j;b++)
            terms[index_of(l,j)].push_back({index_of(a+b,b),C[l-j][a]*C[j][b],1<<(l-a-b)});
    ifstream f("tagged.txt"), g("joint-primes.txt");
    int k0,pmax,h,nb,p,a,n;
    Z m,unit0;
    test(bool(f>>k0>>pmax>>h>>m>>unit0>>nb));
    test(k0==10001 && pmax==1500000 && h==11 && m==unit && unit0==S && nb==5346);
    for(Z& w:old)test(bool(f>>w) && w>0 && w<=S);
    test(bool(g>>n) && n==1209);
    int last=0;
    Layer row{};
    for(int v=0;v<n;v++){
        test(bool(g>>p>>a) && p>=37 && p<=9887);
        if(p>last){
            int first,x;
            test(bool(f>>first>>last>>x) && first==p && p<=last);
            for(int l=0;l<=11;l++)for(int j=0;j<=l;j++){
                Z x0,x1,x2; Cut c{};
                test(bool(f>>x0>>x1>>x2>>c.rank>>c.atom));
                test(0<c.rank && c.rank<=1000000000 && 0<=c.atom && c.atom<=unit);
                if(l<=H)row.cut[index_of(l,j)]=c;
            }
        }
        row.init(p,a);
        stages.push_back(row);
        if(p<=1000)split_at++;
    }
    test(stages.back().p==9887 && split_at==157);
}
} // namespace
int main(){
    read();
    Shape a{};
    generate(10,1,0,1,a);
    test(roots==48366 && credit>0);
    cout<<"Joint price on "<<roots<<" smooth roots and "<<stages.size()
        <<" primes, suffix classes "<<cache.size()<<'\n';
    cout<<"saving "<<credit<<" "<<S<<'\n';
}
