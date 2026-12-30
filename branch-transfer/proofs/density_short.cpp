// Integer sums with the two leading exclusions and first-repeat correction.
// See POWER_DENSITY.md. The per-modulus rates of DENSITY.md remain fixed.
// Uses Zhou's smooth-exponent grouping from upper/cofactor.cpp. The tag
// law, conditional caps, repetition credits and two totals are specific
// to this comparison. The Python caller constructs all input tables.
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
using I=__int128_t;
using Z=int64_t;
constexpr int hits=11,scale=1000000,cutoff=10001,top=1500000;
constexpr int primes[]={2,3,5,7,11,13,17,19,23,29,31};
constexpr int bound=10000/37;
constexpr Z S=Z(1)<<60, M=Z(1)<<24;
constexpr Z maximum=1000000000000LL, explicit_limit=100000000;
constexpr int none=1000000000;
#define check(x) do{if(!(x))throw runtime_error("density check at "+to_string(__LINE__));}while(0)
Z up(Z a,Z b){check(a>=0&&b>0);return (a+b-1)/b;}
Z narrow(I z){check(0<=z&&z<=S);return Z(z);}
struct Cut{
    int rank;
    Z atom;
    Z value(int rank0)const{
        return rank0<rank?0:(rank0==rank?atom:M);
    }
};
struct Count{
    Z mass,a,b;
    Cut cut;
};
Count state[hits+1][hits+1];
Z choose0[hits+1][hits+1];
Z old[2048];
int roots=0;

struct Pattern{
    int tau;
    // cdf[u] counts smooth divisors d with tau(n/d) at most u.
    vector<uint16_t> cdf;
    array<int,bound+1> small{};
    Z all=0,large=0;
    Z offers=0,part_a=0,part_b=0;
    Pattern(const array<int,11>&shape,int t):tau(t),cdf(t+1){
        vector<int> spectrum{1},cheap{1};
        for(int i=0;i<11;i++){
            int a=shape[i],n=int(spectrum.size());
            for(int j=1;j<=a;j++)for(int l=0;l<n;l++)
                spectrum.push_back(spectrum[l]*(1+j));
            // Larger exponents at smaller primes maximize the count
            // of divisors below each threshold, for a fixed shape.
            int p=primes[i],m=int(cheap.size()),power=1;
            for(int j=0;j<a&&power<=bound/p;j++){
                power*=p;
                for(int l=0;l<m;l++)if(cheap[l]<=bound/power)
                    cheap.push_back(cheap[l]*power);
            }
        }
        check(int(spectrum.size())==tau);
        for(int x:spectrum){check(0<x&&x<=tau);cdf[x]++;}
        for(int i=1;i<=tau;i++)cdf[i]+=cdf[i-1];
        for(int x:cheap)small[x]++;
        for(int i=1;i<=bound;i++)small[i]+=small[i-1];
    }
    Z offered(Cut cut,int factor) const{
        const int d=cut.rank/factor;
        if(d>tau)return 0;
        Z sum=(tau-cdf[d])*M;
        if(d*factor==cut.rank)sum+=(cdf[d]-cdf[d-1])*cut.atom;
        return sum;
    }
};
struct History{
    int key;
    Z mass;
    vector<pair<int,int>> small;
};
vector<Pattern> patterns;
vector<History> explicit_rows;
map<array<int,11>,int> indices;

void smooth(int j,Z n,int mask,int t,array<int,11>&powers){
    if(j<11){
        for(int a=0;;a++){
            powers[j]=a;
            smooth(j+1,n,mask,t*(a+1),powers);
            if(n>maximum/primes[j])break;
            mask|=1<<j;
            n*=primes[j];
        }
        return;
    }
    roots++;
    check(1<=t&&t<=8192);
    auto shape=powers;
    sort(shape.begin(),shape.end(),greater<int>());
    auto [it,added]=indices.emplace(shape,int(patterns.size()));
    if(added)patterns.emplace_back(shape,t);
    auto& g=patterns[it->second];
    Z weight=old[mask]/n;
    g.all+=weight;
    if(n>explicit_limit){
        g.large+=weight;
        return;
    }
    History row{it->second,weight,{{1,t}}};
    for(int i=0;i<11;i++){
        int size=int(row.small.size()),p=primes[i],power=1;
        for(int a=1;a<=powers[i]&&power<=bound/p;a++){
            power*=p;
            for(int l=0;l<size;l++){
                auto [v,b]=row.small[l];
                if(v*power<=bound)row.small.emplace_back(v*power,b/(powers[i]+1)*(powers[i]+1-a));
            }
        }
    }
    sort(row.small.begin(),row.small.end());
    explicit_rows.push_back(std::move(row));
}

// If exactly one marked hit has a repeated power, it also increases
// the available hinge room on existing first powers. Compute a separate
// bonus after reserving all the offers counted by the earlier proof.
struct Deposit{
    int low,high;
    Z separate;
    I add_a=0,add_b=0;
    Deposit(int lo,int hi):low(lo),high(hi),separate(S){
        constexpr int first[]={37,41,43,47,53,59,61,67,71,73,79};
        for(int i=0;i<lo+hi;i++)separate=narrow(I(separate)*(first[i]-1)/first[i]);
    }
    I single=0,full=0,extra_a=0,extra_b=0;
    void add(const Pattern&g,Z weight,Z room,Z lost,Z second,int end){
        if(!weight || !g.offers)return;
        const Z first=max(Z(0),g.offers-lost);
        const Z higher=max(Z(0),g.offers/(end-1)-second);
        if(low+high){
            const Z increase=Z(g.tau)*(1<<(low+high-1))*M;
            auto bonus=[&](Z part,int count){
                if(!count)return Z(0);
                check(part%count==0);
                const Z a=part/count;
                check(a<=increase);
                if(room<=0)return min(first+a,max(Z(0),room+increase));
                return min(max(Z(0),first-room),increase-a);
            };
            add_a+=I(weight)*bonus(g.part_a,low);
            add_b+=I(weight)*bonus(g.part_b,high);
        }
        if(room<=0)return;
        single+=I(weight)*min(first,room);
        full+=I(weight)*min(first+higher,room);
        // A selected earlier power can be replaced by a higher power
        // in just one position, independently of the small exclusions.
        extra_a+=I(weight)*g.part_a;
        extra_b+=I(weight)*g.part_b;
    }
    I premium(Count law)const{
        return (add_a/S)*narrow(I(separate)*law.a/S)+(add_b/S)*narrow(I(separate)*law.b/S);
    }
    I repeated(Count law,int lo,int hi)const{
        I ea=lo?(extra_a/S/lo)*law.a:0;
        I eb=hi?(extra_b/S/hi)*law.b:0;
        return ea+eb;
    }
};

struct Query {int factor, i,j; Z ways; Cut cut;};
void solve(){
    ifstream in("tagged.txt"),split("short.txt");
    int k0,pmax,e0,numbands;Z m0,s0;
    check(bool(in>>k0>>pmax>>e0>>m0>>s0>>numbands));
    check(k0==cutoff&&pmax==top&&e0==hits&&m0==M&&s0==S&&0<numbands&&numbands<15000);
    for(auto&x:old)check(bool(in>>x)&&0<x&&x<S);
    array<int,11> powers{};
    smooth(0,1,0,1,powers);
    check(roots==2309712 && patterns.size()==4357 && explicit_rows.size()==118599);
    Z smooth_total=0;
    for(const auto&g:patterns)smooth_total+=g.all;
    check(0<smooth_total&&smooth_total<S);
    cout<<"Smooth histories "<<roots<<" patterns "<<patterns.size()
        <<" explicit histories "<<explicit_rows.size()<<endl;
    for(int k=0;k<=hits;k++){
        choose0[k][0]=choose0[k][k]=1;
        for(int i=1;i<k;i++)choose0[k][i]=choose0[k-1][i]+choose0[k-1][i-1];
    }
    int prev=31;
    I restricted=0,global=0,extras=0,reserve=0;
    for(int band=0;band<numbands;band++){
        int p,q;Z delta;
        check(bool(in>>p>>q>>delta)&&prev<p&&p<=q&&q<=top&&0<delta&&2*delta<scale);
        check((p<=30000)==(q<=30000));
        prev=q;
        Z band_weight=0;
        for(int l=0;l<=hits;l++)for(int j=0;j<=l;j++){
            Count&v=state[l-j][j];
            check(bool(in>>v.mass>>v.a>>v.b>>v.cut.rank>>v.cut.atom));
            check(0<=v.mass&&v.mass<=S&&0<=v.a&&v.a<=S&&0<=v.b&&v.b<=S);
            check(1<=v.cut.rank&&v.cut.rank<=none&&0<=v.cut.atom&&v.cut.atom<=M);
            band_weight+=v.mass;
        }
        check(0<band_weight&&band_weight<S);
        const int k=10000/p;
        const Z price=narrow((I(q)*delta*M+scale-1)/scale);
        I one=0,more=0,bonus=0,premium=0;
        int buckets=1;
        if(p<=270){
            int oldp;
            check(bool(split>>oldp>>buckets)&&oldp==p&&q==p&&buckets>0&&buckets<30);
        }
        for(int b0=0;b0<buckets;b0++){
        int e1=0,e2=0;
        if(p<=270){
            check(bool(split>>e1>>e2)&&0<=e2&&e2<=e1&&e1<=k/37);
            for(int level=0;level<=hits;level++)for(int hi=0;hi<=level;hi++){
               auto& entry=state[level-hi][hi];
               check(bool(split>>entry.mass>>entry.a>>entry.b));
               check(entry.mass>=0&&entry.a>=0&&entry.b>=0);
            }
        }
        for(int level=0;level<=hits;level++)for(int hi=0;hi<=level;hi++){
            const int lo=level-hi,mul=1<<level;
            Count law=state[lo][hi];
            if(!law.mass)continue;
            vector<Query> terms;
            for(int i=0;i<=lo;i++)for(int j=0;j<=hi;j++){
                auto cut=state[i][j].cut;
                if(cut.rank<none)terms.push_back({1<<(level-i-j),i,j,choose0[lo][i]*choose0[hi][j],cut});
            }
            Deposit d(lo,hi);
            for(auto&g:patterns){
                const Z gross=Z(g.tau)*mul*M;
                const Z room=gross+gross/(q-1)-price;
                g.offers=g.part_a=g.part_b=0;
                if(room+gross/2<=0)continue;
                for(const auto&term:terms){
                    Z w=term.ways*g.offered(term.cut,term.factor);
                    g.offers+=w;
                    g.part_a+=w*term.i;
                    g.part_b+=w*term.j;
                }
                check(g.offers<=gross&&g.part_a<=lo*g.offers&&g.part_b<=hi*g.offers);
                if(k<=1){
                    Z lost=k?state[0][0].cut.value(g.tau*mul):0;
                    d.add(g,g.all,room-k*M,lost,0,q);
                }else{
                    const Z loss=M*(g.small[k]+(level?g.small[e1]+(level-1)*g.small[e2]:0));
                    const Z second=g.small[k/p]*up(M,p);
                    d.add(g,g.large,room-loss-second,loss,second,q);
                }
            }
            if(k>1)for(const auto&row:explicit_rows){
                const auto&g=patterns[row.key];
                if(!g.offers)continue;
                Z gross=Z(g.tau)*mul*M;
                Z room=gross+gross/(q-1)-price;
                Z lost=0,second=0;
                for(auto [u,v]:row.small){
                    if(u>k)break;
                    room-=M;
                    lost+=state[0][0].cut.value(v*mul);
                    if(u<=k/p)second+=up(M,p);
                    // Charge the largest permitted number of single
                    // hits and put the larger low-mark cuts first.
                    if(level&&u<=e1){
                        const int possible=(u<=e2?level:1);
                        room-=M*possible;
                        const int low_count=min(possible,lo);
                        check(state[1][0].cut.value(v*(mul/2))>=state[0][1].cut.value(v*(mul/2)));
                        lost+=low_count*state[1][0].cut.value(v*(mul/2))+(possible-low_count)*state[0][1].cut.value(v*(mul/2));
                    }
                }
                check(lost<=g.offers);
                d.add(g,row.mass,room-second,lost,second,q);
            }
            one+=(d.single/S)*law.mass;
            more+=(d.full/S)*law.mass;
            bonus+=d.repeated(law,lo,hi);premium+=d.premium(law);
        }
        }
        reserve+=premium/M;bonus+=premium;
        if(q<=30000)restricted+=(one+bonus)/M;
        global+=(more+bonus)/M;
        extras+=bonus/M;
        check(restricted>=0&&restricted<=global&&global<S);
    }
    int marker;check(bool(split>>marker)&&marker==-1);
    string trailing;check(!(in>>trailing)&&in.eof());
    cout<<"Last prime "<<prev<<" repeat contribution units "<<narrow(extras)<<endl;
    cout<<"One-axis recovery units "<<narrow(reserve)<<endl;
    cout<<"totals "<<narrow(restricted)<<" "<<narrow(global)<<" "<<S<<endl;
}
}
int main(){solve();}
