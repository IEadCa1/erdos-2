// Diagnostic calculation using long double, without the proof program's
// logarithm table, integer flow rounding, or interpolation shortcuts.
// This program is a cross-check only. Use joint.cpp for the rigorous bound.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <map>
#include <tuple>
#include <vector>
using namespace std;
using ld=long double;
using ll=long long;
constexpr int G=1024, H=270, I=51, N=79;
int small[]={2,3,5,7,11,13,17,19,23,29,31};
ld weights[2048],mass0=1;
vector<int> prime,star,cut;
void input(){
    ld q[2048]={1},w[2048]={};
    for(int m=1;m<2048;m++){
        ld s=1;
        for(int b=0;b<11;b++)if(m&(1<<b))s/=small[b]-1;
        w[m]=s;
    }
    for(int x=2;x<=10000;x++){
        int y=x,mask=0;
        for(int k=10;k>=0;k--)while(!(y%small[k])){y/=small[k];mask|=1<<k;}
        if(y==1)w[mask]-=1.L/x;
    }
    for(int m=1;m<2048;m++){
        int b=1;
        while(2*b<=m)b*=2;
        q[m]=q[m-b];
        for(int t=m-b;;t=(t-1)&(m-b)){
            q[m]-=w[b+t]*q[m-b-t];
            if(!t)break;
        }
    }
    for(int t=0;t<2048;t++){
        int a=2047-t;
        ld r=1;
        weights[t]=q[a];
        for(int k=0;k<11&&!(t&(1<<k));k++){
            r*=1-1.L/small[k];
            weights[t]-=(q[a-(1<<k)]-q[a])/(r*small[k]);
        }
    }
    for(int x:small)mass0*=1-1.L/x;
    int x[]={37,59,79,101,137,199,307,503,997,1999,4999,9973,30000};
    int y[]={65,114,161,198,238,274,307,341,365,388,408,417,431};
    vector<bool> composite(30001);
    for(int a=2;a<=30000;a++)if(!composite[a]){
        for(int m=2*a;m<=30000;m+=a)composite[m]=true;
        if(a>=37){
            int k=1;
            while(a>x[k])k++;
            prime.push_back(a);
            star.push_back(ll(G)*(ll(y[k-1])*(x[k]-a)+ll(y[k])*(a-x[k-1]))/((x[k]-x[k-1])*1000));
            cut.push_back(min(634,star.back()+276));
        }
    }
    printf("Q = %.14Lf, primes = %d\n",q[2047],int(prime.size()));
}
struct Group {
    map<int,ld> bins[H+1];
    int minT=999999,first=16,last=0;
    int miss[17][H+1],under[17][H+1]={};
    Group(){for(auto &r:miss)fill(r,r+H+1,999999);}
};
map<int,Group> all;
vector<int> horizons;
int group_id(int a){
    if(a<=16)return a;
    int limit=16,step=4,id=16;
    while(a>limit){
        if(limit<256){
            limit+=step;
            if(!(limit&(limit-1)))step*=2;
        }else limit+=limit/2;
        ++id;
    }
    return id;
}
void init_groups(){
    for(int p:prime){
        int k=10000/p;
        if(horizons.empty()||horizons.back()!=k)horizons.push_back(k);
    }
    auto visit=[&](auto&& self,int start,ll u,int t,int mk)->void{
        int b=group_id(t);
        for(int e=0;e<=16;e++){
            Group& g=all[2*b+(e>1)];
            g.first=min(g.first,e);g.last=max(g.last,e);
            g.minT=min(g.minT,t);
            ll n=u<<e;
            ld m=weights[mk+(e>0)]*mass0/n;
            int r=(e+1)*t;
            int bits=0,a[271]={};
            for(int i=1;i<=H;i++){
                a[i]=a[i-1]+(n%i==0);
                if(i<=7&&n%i==0)bits|=1<<(i-1);
            }
            for(int k:horizons){
                g.bins[k][(r*512+a[k])*128+(k<37?0:bits)]+=m;
                g.miss[e][k]=min(g.miss[e][k],r-a[k]);
                g.under[e][k]=max(g.under[e][k],a[k]);
            }
            for(int k=0;k<=7;k++)g.under[e][k]=max(g.under[e][k],a[k]);
        }
        for(int i=start;i>=1;i--){
            ll n=u;
            for(int a=2;n*small[i]<=1000000000;a++){
                n*=small[i];
                self(self,i-1,n,t*a,mk|(1<<i));
            }
        }
    };
    visit(visit,10,1,1,0);
}
struct State { int a=0,b=0,r=-1; };
State state[N];
int value[N];
void states(){
    for(int j=0;j<N;j++){
        if(j<I)state[j]={j%17,j/17,-1};
        else state[j]={int(j<65),int(j>=65),prime[(j-51)%14]};
        auto [a,b,r]=state[j];
        value[j]=(1<<a)*(b==0?1:b==1?3:9);
    }
}
int to(int j,int s,int z){
    auto [a,b,r]=state[s];
    if(!z&&r!=-1&&r*prime[j]<=10000)return s;
    if(z&&!a&&!b&&prime[j]<100)return 51+j+14*(z-1);
    a+=z==1;b+=z==2;
    return a>16||b>2?-1:a+17*b;
}
int count(int k,int bits){return __builtin_popcount(bits&((1<<k)-1));}
int correction(int p,int s,int bits){
    auto [a,b,r]=state[s];int t=0;
    if(r!=-1)return count(10000/(r*p),bits);
    if(a+b<=1)return 0;
    for(int k=0;k<a+b;k++)t+=count(10000/(prime[k]*p),bits);
    return t;
}
struct Law{ld low=0,mid=0,high=0;};
struct Value {ld raw=0,entropy=0;};
using Mass=array<Law,N>;
constexpr int TESTS=65;
vector<array<ld,TESTS>> totals;
vector<ld> reference;
ld fees[17],ew[17],freq[TESTS];
void solve(Group&g){
    int len=int(prime.size());
    ld w=0;
    for(int e=g.first;e<=g.last;++e)w+=ew[e]=(e+1.L)/(1<<e);
    auto prepare=[&](int p,int s){
        int k=10000/p;
        for(int e=g.first;e<=g.last;e++){
            int h=(1+e)*g.minT;
            auto x=__int128(h)*value[s]*p*p-ll(p-1)*(p*(h-g.miss[e][k]+correction(p,s,127))+g.under[e][k/p]);
            fees[e]=max(0,int(x<=0?0:x>=ll(p-1)*p*p?G:x*G/(ll(p-1)*p*p)));
            if(e>g.first)fees[e]=max(fees[e],fees[e-1]);
        }
    };
    auto rate=[&](int d){
        ld h=0;
        for(int e=g.first;e<=g.last;e++)h+=G*ew[e]/(G-min(ld(d),fees[e]));
        return h/w;
    };
    vector<Mass> m(len+1);
    m[0][0]={1,1,1};
    for(int j=0;j<len;j++){
        int p=prime[j];
        for(int s=0;s<N;s++){
            auto [l,r,u]=m[j][s]; if(r<1e-21L)continue;
            prepare(p,s);
            ld x=rate(star[j]),max_x=rate(cut[j]);
            for(int z=0;z<3;z++){
                int target=to(j,s,z);
                if(target<0)continue;
                auto &a=m[j+1][target];
                ld f=(z==1?p-1.L:1.L)/p/p;
                a.mid+=r*(z?x*f:1-x/p);
                a.low+=l*(z?f:1-max_x/p);
                a.high+=u*(z?max_x*f:1-1.L/p);
            }
        }
    }
    array<Value,N> f{};
    for(int j=len-1;j>=0;j--){
        auto child=f;
        int p=prime[j],k=10000/p;
        for(int s=0;s<N;s++){
            auto [l,r,u]=m[j][s];
            f[s]={};
            if(r<1e-21L)continue;
            prepare(p,s);
            ld x=rate(star[j]);
            Value v[3]{};
            for(int z=0;z<3;z++){int i=to(j,s,z);if(i>=0)v[z]=child[i];}
            ld l0=1-x/p;
            ld j1=(v[1].entropy*(p-1)+v[2].entropy)/p/p;
            ld j2=(v[1].raw*(p-1)+v[2].raw)/p/p;
            ld g0=0,t0=0,highcost=0,highmass=0;
            fill(freq,freq+TESTS,0);
            for(auto [key,mass]:g.bins[k]){
                int t=key/(128*512),a=key/128%512,bit=key%128;
                int e=count(k/p,bit)+p*(a+correction(p,s,bit));
                ll den=ll(p-1)*p*p;
                __int128 raw=__int128(t)*value[s]*p*p-ll(e)*(p-1);
                if(raw<=0)continue;
                if(raw>=den){
                    highcost+=mass*static_cast<ld>(raw-den)/den;highmass+=mass;
                }else{
                    int idx=int(G*raw/den);
                    g0+=mass*max(0,idx-star[j])/(G-star[j]);
                    t0+=mass*max(0,idx-star[j]/2)/(G-star[j]/2);
                    for(int y=0;y<TESTS&&16*y<idx;y++)freq[y]+=mass*(idx-16*y)/(G-16*y);
                }
            }
            g0+=highmass+G*highcost/(G-star[j]);
            t0+=highmass+G*highcost/(G-star[j]/2);
            f[s]={g0+l0*v[0].raw+x*j2,t0+l0*v[0].entropy+x*j1};
            reference[j]+=r*g0;
            for(int y=0;y<TESTS;y++){
                int d=y==64?G-1:16*y;
                ld c=rate(min(d,cut[j]));
                ld g1=freq[y]+highmass+G*highcost/(G-d);
                ld A=g1+t0-g0+(c-x)*(j2-j1-(v[0].raw-v[0].entropy)/p);
                ld B=(1-x/p)*v[0].entropy*log((p-c)/(p-x))+x*j1*log(c/x);
                ld wgt=A>0?max(l/r,min(u/r,t0/A)):u/r;
                totals[j][y]+=r*(g0-t0+A*wgt-t0*log(wgt)+B);
            }
        }
    }
}
int main(){
    input();states();init_groups();
    printf("groups %d\n",int(all.size()));fflush(stdout);
    totals.resize(prime.size());reference.resize(prime.size());
    for(auto& pair:all)solve(pair.second);
    ld score=0,refsum=0;
    for(size_t j=0;j<prime.size();j++){
        score+=*min_element(totals[j].begin(),totals[j].end());
        refsum+=reference[j];
    }
    printf("continuous arithmetic diagnostic at 65 samples per prime\n"
           "reference %.12Lf  sampled dual %.12Lf\n",refsum,score);
    if(!(score>0.821125L && score<0.830L))return 1;
}

