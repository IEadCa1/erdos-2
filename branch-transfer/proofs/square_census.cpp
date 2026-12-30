// Directed-integer verifier for divisor counts and the prices of individual
// moduli. The first channel uses squarefree rough parts. The second
// keeps exactly one squared nonterminal prime and no other repetition.
// See ONE_SQUARE.md for the two consecutive local allocations.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
constexpr int Depth=4;
using L = int64_t;
using I = __int128_t;
constexpr int H = 18, U = 54, V = 1408, R = 128, C = 32;
constexpr int TYPES=4, INDEX=TYPES*(U+1), HEIGHT=4*28000;
static_assert(R == 128 && C == 32);
constexpr int E = 6528, B = E, MAXH = 28000, D = 1000000;
static_assert(2*E==102*R);
constexpr L A = L(1)<<60, LIM = 10000000000000LL;
constexpr int P[]={2,3,5,7,11,13,17,19,23,29,31};
#define check(x) do{if(!(x))throw runtime_error("census arithmetic or input at "+to_string(__LINE__));}while(0)
inline L small(I n){check(n >= 0 && n <= INT64_MAX);return L(n);}
inline L prod(L x,L y){return small((I(x)*y)>>60);}
inline L ceildiv(L a,L b){return a/b + (a%b!=0);}
L den, wm[(Depth+1)*1024], scale[C+1], expgrid[R+1], log_factor;
int ceiling_u[U+1], ratebin[MAXH+1];
L fresh[TYPES][HEIGHT+1], mass_tail[TYPES][HEIGHT+2], reciprocal_tail[TYPES][HEIGHT+2];
L rows=0;
int WIDTH=0;
int place[INDEX][V+1];
vector<int> columns[INDEX];
int offset0[INDEX];
struct Table{
    vector<L> a;
    Table():a(WIDTH){}
};
vector<Table> mass,inv_mass;
int index_t[MAXH+1];
vector<int> counts;

// Binary search among outward-rounded powers; d <= 10^13, so the
// normalization d * 2^(60-floor(log2(d))) is an exact integer.
int size_class(L d){
    int z=63-__builtin_clzll(d);
    L m=d<<(60-z);
    int a=0,b=C;
    while(b-a>1){
        int k=(a+b)/2;
        if(scale[k]<=m)a=k;else b=k;
    }
    return C*z+a;
}
// Every divisor of a smooth root occurs among the smooth roots.
void inventory(int top,L n,int t){
    check(1<=t&&t<=MAXH);
    const int type=int(n%2==0)+2*int(n%3==0);
    const int id=type*(U+1)+ratebin[t];
    const int v=size_class(n);
    check(id>=0&&id<INDEX&&v>=0&&v<=V);
    place[id][v]=1;
    for(int j=top;j>=0;--j){
        L a=n;
        for(int e=1;a<=LIM/P[j];e++){
            a*=P[j];
            inventory(j-1,a,t*(e+1));
        }
    }
}
struct Factor{L d; int t,v;};
void smooth(int next,L n,int t,int mask,const vector<Factor>& factors){
    ++rows;
    check(0<t && t<=MAXH && int(factors.size())==t);
    // If d is already divisible by p in {2,3}, adding b more
    // p-digits multiplies tau(d) by at most (b+2)/2. Store the
    // numerators here and move the denominator into unused().
    const int b2=__builtin_ctzll(n);
    int b3=0;
    for(L v=n;v%3==0;v/=3)++b3;
    for(int id=0;id<TYPES;++id){
        int value=t;
        if(id&1){check(value%(1+b2)==0);value=value/(1+b2)*(2+b2);}
        if(id&2){check(value%(1+b3)==0);value=value/(1+b3)*(2+b3);}
        check(0<value&&value<=HEIGHT);
        fresh[id][value]+=den/n;
    }
    const L w=wm[(mask>>1)+1024*min(Depth,b2)]/n;
    if(!index_t[t]){
        index_t[t]=int(mass.size());
        mass.emplace_back();
        counts.push_back(t);
    }
    auto& arr=mass[index_t[t]].a;
    for(const auto& f:factors){
        const int type=int(f.d%2==0) + 2*int(f.d%3==0);
        const int idx=type*(U+1)+ratebin[f.t];
        const int z=place[idx][f.v]-1;
        check(z>=0&&z<WIDTH);
        arr[z]+=w;
    }
    for(int i=next;i>=0;--i){
        int p=P[i];L power=1;
        vector<Factor> tmp=factors;
        for(int e=1;power<=LIM/n/p;++e){
            power*=p;
            for(auto f:factors){
                L d=f.d*power;
                int v=size_class(d);
                check(v>=0 && v<=V && f.t*(e+1)<=MAXH);
                tmp.push_back({d,f.t*(e+1),v});
            }
            smooth(i-1,n*power,t*(e+1),mask|(1<<i),tmp);
        }
    }
}
int binom[H+1][H+1], pref[H+1][H+1];
void initialize(){
    for(int t=1;t<=MAXH;++t){
        int u=0;
        while(u<U && ceiling_u[u]<t)++u;
        check(t<=ceiling_u[u]);
        ratebin[t]=u;
    }
    inventory(10,1,1);
    for(int i=0;i<INDEX;i++){
        offset0[i]=WIDTH;
        for(int v=0;v<=V;v++)if(place[i][v]){
            columns[i].push_back(v);
            place[i][v]=++WIDTH;
        }
    }
    check(WIDTH>0&&WIDTH<=INDEX*(V+1));
    mass.emplace_back(); // index 0 always means an empty suffix
    smooth(10,1,1,0,{{1,1,0}});
    sort(counts.begin(),counts.end());
    check(rows==4326835 && counts.size()==809);
    inv_mass.resize(mass.size());
    int after=0;
    for(int a=int(counts.size())-1;a>=0;--a){
        int t=counts[a],idx=index_t[t];
        for(int i=0;i<WIDTH;++i){
            L w=mass[idx].a[i];
            mass[idx].a[i]=mass[after].a[i]+w;
            inv_mass[idx].a[i]=inv_mass[after].a[i]+ceildiv(w,t);
        }
        after=idx;
    }
    for(int f=0;f<TYPES;f++){
        for(int i=HEIGHT;i>0;--i){
            mass_tail[f][i]=mass_tail[f][i+1]+fresh[f][i];
            reciprocal_tail[f][i]=reciprocal_tail[f][i+1]+fresh[f][i]/i;
        }
        check(0<mass_tail[f][1]&&mass_tail[f][1]<=A);
    }
    for(int l=0;l<=H;++l)for(int j=0;j<=l;++j){
        binom[l][j]=(!j||j==l)?1:binom[l-1][j]+binom[l-1][j-1];
        pref[l][j]=binom[l][j]+(j?pref[l][j-1]:0);
        check(1<=pref[l][j] && pref[l][j]<=(1<<H));
    }
    cout<<"Smooth roots "<<rows<<" divisor counts "<<counts.size()<<endl;
}

using Series=array<L,B+1>;
using Catalog=array<array<Series,H+1>,H+1>;
Catalog pr,single,twice,groups[2];
L rough[H+1];
int last_bin[H+1];
L fees[2][H+1], charges[INDEX][H+1];
int n_groups=0;
int min_index=2;

// theta(l,j,t) = clamp((pref[l][j] - X/(D*t))/binom[l][j],0,1).
// Lower sum for E(1-theta) using the conditional cofactor multiplier.
L unused(int l,int j,int u,L X,bool repeat){
    int c=binom[l][j],s=pref[l][j];
    if(repeat){ c=binom[l-1][j-1];s=(1<<l)+pref[l-1][j-1]; }
    const int type=u/(U+1);
    X*=1<<__builtin_popcount(unsigned(type));
    L den0=L(D)*ceiling_u[u%(U+1)];
    int lo=int(min<L>(HEIGHT+1,X/(den0*s)+1));
    int hi=int(min<L>(HEIGHT+1,X/(den0*(s-c))+1));
    L a=mass_tail[type][1]-mass_tail[type][lo];
    L b=mass_tail[type][lo]-mass_tail[type][hi];
    L h=reciprocal_tail[type][lo]-reciprocal_tail[type][hi];
    I x=I(X)*h-I(den0)*(s-c)*b;
    L ret=a+small(max(I(0),x)/(den0*c));
    check(ret<=A);
    return ret;
}
// All actual rough primes through the end of the band are allowed in the
// auxiliary law. Consuming a required prime a second time only raises theta.
void upper_sources(L X,bool repeat){
    for(int u=0;u<INDEX;++u)for(int j=min_index;j<=H;++j){
        L v=A;
        for(int r=0;r+j<=H;++r)v-=prod(rough[r],unused(r+j,j,u,X,repeat));
        check(0<=v && v<=A);
        charges[u][j]=max(L(1),v);
    }
}
int suffix(L threshold,int Y){
    auto it=upper_bound(counts.begin(),counts.end(),threshold/(L(D)*Y));
    return it==counts.end()?0:index_t[*it];
}
inline L available(int a,int b,int z,L X,L c,L s){
    L x=mass[a].a[z]-mass[b].a[z], y=inv_mass[a].a[z]-inv_mass[b].a[z];
    I part=I(x)*D*s-I(y)*X;
    return mass[b].a[z]+small(max(I(0),part)/(D*c));
}
// floor(A * 2^((b-E)/R)) for b<=E, using the supplied fractional powers.
L pyr(int b){
    check(0<=b && b<=E);
    int k=(E-b+R-1)/R;
    return expgrid[b-E+k*R]>>k;
}
void close_group(L low,L high,int start,bool repeat){
    auto& group=groups[int(repeat)];
    if(repeat && start<=270){for(auto& a:group)for(auto& b:a)b.fill(0);return;}
    upper_sources(low,repeat);
    array<int,INDEX> cut{};
    array<L,B+2> tail{},head{};
    for(int j=min_index;j<=H;++j){
        L cap=start<=270 ? A-(A>>(j-1)) : A;
        for(int u=0;u<INDEX;++u){
            if(start<=2000)charges[u][j]=max(charges[u][j],A/16);
            // The saturation threshold cap*charges/A must be an integer
            // for the partial geometric sum below. Raise the source
            // bound to the next multiple when cap is fractional.
            if(start<=270)charges[u][j]=ceildiv(charges[u][j],L(1)<<(j-1))<<(j-1);
            check(I(charges[u][j])*cap%A==0 && charges[u][j]<=A);
            int a=-1,b=E;
            while(b-a>1){
                int c=(a+b)/2;
                if(I(pyr(c))*A>=I(charges[u][j])*cap)b=c;else a=c;
            }
            cut[u]=b;
        }
        for(int l=j;l<=H;++l){
            auto& w=group[l][j];
            for(int b=B;b>=0;--b)tail[b]=tail[b+1]+w[b];
            if(!tail[0])continue;
            for(int b=0;b<=B;++b){
                head[b+1]=prod(log_factor,head[b]+w[b]);
                w[b]=0;
            }
            int c=binom[l][j],s=pref[l][j];
            if(repeat){ c=binom[l-1][j-1];s=(1<<l)+pref[l-1][j-1]; }
            int a=suffix(high,s),b=suffix(high,s-c);
            if(!a)continue;
            I value=0;
            for(int u=0;u<INDEX;++u){
                if(columns[u].empty())continue;
                // For all smooth bins v, k=cut[u]-(R/C)*v is the saturation
                // boundary for contributions from the rough log bin.
                L num=pyr(cut[u]);
                L div=charges[u][j];
                int pos=offset0[u];
                for(int v:columns[u]){
                    int z=pos++,k=max(0,cut[u]-(R/C)*v);
                    L y=available(a,b,z,high,c,s);
                    if(!y)continue;
                    L x=prod(tail[k],cap)+small(I(head[k])*num/div);
                    check(0<=x && x<=tail[0]);
                    value+=I(x)*y;
                }
            }
            fees[int(repeat)][j]+=small(value/A);
        }
    }
}
int topSq[H+1];
void step(int p,int a,int bin,int big){
    const L div=L(p)*(D-a);
    L take=small(I(A)*D/div), stay=A-take-1;
    L one=small(I(A)*D*(p-1)/(I(p)*div));
    L rep=small(I(A)*D/(I(p)*div));
    check(0<stay && 0<take && one+rep<=take&&one>0&&rep>0);
    check(5*R<=bin&&bin<E&&2*bin<=big&&big<E);
    for(int l=H;l>=0;l--){
        rough[l]=prod(rough[l],stay)+(l?prod(rough[l-1],take):0);
        for(int j=0;j<=l;j++){
            auto& w=pr[l][j];
            int left=min(B,j*5*R);
            for(int b=left;b<=last_bin[j];++b){
                L x=w[b],z=prod(x,take);
                if(j>=min_index)groups[0][l][j][min(B,bin+b)]+=z;
                w[b]=prod(x,stay)+(l>j?prod(pr[l-1][j][b],take):0);
            }
            if(j>0){
                // Omitted hits need not stay inside the maximum reachable
                // bin for j-1. Selection advances by exactly bin, up to B.
                const auto& prev=pr[l-1][j-1];
                for(int b=min(B,(j-1)*5*R);b<=last_bin[j-1];++b)
                    w[min(B,b+bin)]+=prod(prev[b],take);
            }
            // Only the second channel distinguishes exact first powers
            // from exponents of at least two in the prior history.
            if(j){
                int low=min(E,5*(j+1)*R);
                auto& t=twice[l][j];
                for(int b=low;b<=topSq[j];++b){
                    L x=t[b];
                    if(j>=2)groups[1][l][j][min(E,b+bin)]+=prod(x,take);
                    t[b]=prod(x,stay)+(l>j?prod(twice[l-1][j][b],one):0);
                }
                for(int b=min(E,5*j*R);b<=topSq[j-1];++b)
                    t[min(E,b+bin)]+=prod(twice[l-1][j-1][b],one);
                for(int b=min(E,5*(j-1)*R);b<=last_bin[j-1];++b)
                    t[min(E,b+big)]+=prod(single[l-1][j-1][b],rep);
            }
            auto& u=single[l][j];
            for(int b=min(E,5*j*R);b<=last_bin[j];++b)
                u[b]=prod(u[b],stay)+(l>j?prod(single[l-1][j][b],one):0);
            if(j)for(int b=min(E,5*(j-1)*R);b<=last_bin[j-1];++b)
                u[min(E,b+bin)]+=prod(single[l-1][j-1][b],one);
        }
    }
    for(int j=H;j>0;--j){
        topSq[j]=min(E,max({topSq[j],topSq[j-1]+bin,last_bin[j-1]+big}));
        last_bin[j]=min(E,max(last_bin[j],last_bin[j-1]+bin));
    }
}

int main(){
    ifstream in("repeats.txt");
    int length;
    check(bool(in>>length>>den>>log_factor) && length==60227 && 0<den && den<A && log_factor>0 && log_factor<A);
    for(auto& x:wm)check(bool(in>>x)&&x>0&&x<=den);
    for(auto& x:scale)check(bool(in>>x)&&x>=A&&x<=2*A);
    for(auto& x:expgrid)check(bool(in>>x)&&x>=A&&x<=2*A);
    for(auto& x:ceiling_u)check(bool(in>>x)&&x>0&&x<=40000);
    initialize();
    pr[0][0][0]=A;single[0][0][0]=A;rough[0]=A;
    int start=0,prev_p=0;
    L low=0,high=0;
    for(int i=0;i<length;++i){
        int p,a,g,big;
        check(bool(in>>p>>a>>g>>big)&&p>prev_p&&p>=37&&p<=750000&&0<a&&a<500000);
        L threshold=L(p)*a+L(D)*(10000/p+(p<=100?1:0));
        if(!start){start=p;low=high=threshold;}
        low=min(low,threshold);high=max(high,threshold);
        step(p,a,g,big);
        if(i+1==length || p*200>=start*201){
            ++n_groups;
            close_group(low,high,start,false);
            close_group(low,high,start,true);
            start=0;
        }
        prev_p=p;
    }
    cout<<"Layers "<<length<<" end "<<prev_p<<" bands "<<n_groups<<endl;
    L total=0;
    for(int j=H;j>=min_index;--j){
        total+=fees[0][j]+fees[1][j];
        cout<<j+1<<" "<<fees[0][j]<<" "<<fees[1][j]<<" "<<total<<'\n';
    }
}
