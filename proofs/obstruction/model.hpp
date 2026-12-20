/*
  A uniform lower bound for the 11-prime joint Bellman comparison.
  All rounding in the certificate uses integers. C++17, GCC or Clang with
  signed 128-bit integers. -fopenmp is optional. See the accompanying proof.
*/
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
namespace joint {
using namespace std;
using I=__int128_t;
using U=uint64_t;
using Z=int64_t;
constexpr int K=10001,H=11,ALL=(1<<H)-1,B=(K-1)/37;
constexpr int old[H]={2,3,5,7,11,13,17,19,23,29,31};
constexpr int TOP=30000, EX=16, I2=16, I3=2, ROW=1+I2, MAIN=ROW*(I3+1);
constexpr int EARLY=14, SIZE=MAIN+2*EARLY;
constexpr int ODD_MAX=1000000000;
constexpr int GRID=1024, END=GRID-1;
constexpr Z S=Z(1)<<60, RATE=Z(1)<<43, LOG=Z(1)<<48;
[[noreturn]] void fail(int line){
    throw runtime_error("certificate check failed at line "+to_string(line));
}
#define ENSURE(b) do {if(!(b)) fail(__LINE__);}while(0)
inline Z num(I v) {
    ENSURE(v>=numeric_limits<Z>::min() && v<=numeric_limits<Z>::max());
    return Z(v);
}
inline I floor_div(I v,I d) {
    ENSURE(d>0);
    return v<0? -1-((-1-v)/d) : v/d;
}
inline I up(I v,I d) {
    ENSURE(d>0&&v>=0);
    return v==0?0:1+(v-1)/d;
}
inline I mul(I x,I y){
    I z;
    ENSURE(!__builtin_mul_overflow(x,y,&z));
    return z;
}
inline I pos(I x){return max(I(0),x);}
struct Pair { Z lo=0,hi=0; };
Pair w[ALL+1],Q[ALL+1];
Z initial[ALL+1];
#ifdef ANY_ORDER
Z robust[ALL+1][21],hidden_weight[EX+1];
// Pay for all possible adjacent exchanges in an insertion sort.
void exchange(int t,Z lo) {
    if(!t){
        for(auto& x:robust[0])x=lo;
        return;
    }
    int b=__builtin_ctz(unsigned(t)), U=ALL^t;
    for(int e=1;e<=20;e++){
        vector<pair<Z,int>> list;
        for(int k=b+1;k<H;k++)if((U>>k)&1){
            int v=U^(1<<k);
            I d=I(Q[v].hi)-Q[U].lo;
            I c=pos(I(Q[v].lo)-Q[v|(1<<b)].hi);
            I sub=c*(old[k]-1)/(old[b]-1);
            for(int j=0;j<e;j++) sub=sub*old[b]/old[k];
            if(e==20)sub=0; // simultaneous bound at all depths >=20
            list.emplace_back(num(pos(d-sub)),old[k]);
        }
        sort(list.begin(),list.end());
        I a=1,bottom=1;
        for(int j=0;j<b;j++){
            a*=old[j];bottom*=old[j]-1;
        }
        I v=lo;
        for(auto [x,q]:list){
            v-=up(I(x)*a,bottom*(q-1));
            a*=q;bottom*=q-1;
        }
        ENSURE(v>0);
        robust[t][e]=num(v);
    }
}
void hidden_law(){
    constexpr Z M=Z(1)<<30;
    Z tail[EX+2]={};
    for(int e=2;e<=EX;e++)tail[e]=M;
    for(int t=1;t<=ALL;t+=2){
        for(int d=0;d<=20;d++)ENSURE(robust[t][1]>=robust[t-1][d]);
        I sum[EX+2]={};
        for(int e=EX;e>=2;e--)sum[e]=sum[e+1]+I((e+1)<<(EX-e))*robust[t][e];
        for(int e=2;e<=EX;e++)tail[e]=min(tail[e],num(sum[e]*M/sum[2]));
    }
    hidden_weight[0]=hidden_weight[1]=1;
    for(int e=2;e<=EX;e++){
        hidden_weight[e]=tail[e]-tail[e+1];
        ENSURE(hidden_weight[e]>=0);
    }
}
#endif
void init_shearer(){
    for(int m=1;m<=ALL;m++){
        Z den=1;
        for(int j=0;j<H;j++)if(m>>j&1)den*=old[j]-1;
        w[m]={S/den,num(up(S,den))};
    }
    for(int d=2;d<K;d++){
        int n=d,m=0;
        for(int j=0;j<H;j++)if(n%old[j]==0){
            m|=1<<j;
            while(n%old[j]==0)n/=old[j];
        }
        if(n==1){
            w[m].lo=num(pos(I(w[m].lo)-up(S,d)));
            w[m].hi-=S/d;
            ENSURE(w[m].lo<=w[m].hi);
        }
    }
    Q[0]={S,S};
    for(int m=1;m<=ALL;m++){
        I a=Q[m&(m-1)].lo,b=Q[m&(m-1)].hi;
        for(int t=m;t;t=(t-1)&m)if(t&(m&-m)){
            a-=up(I(w[t].hi)*Q[m^t].hi,S);
            b-=I(w[t].lo)*Q[m^t].lo/S;
        }
        ENSURE(0<a&&a<=b&&b<=S);
        Q[m]={num(a),num(b)};
    }
    Z density=S;
    for(int p:old)density=num(I(density)*(p-1)/p);
    for(int t=0;t<=ALL;t++){
        int m=ALL^t;
        I lo=Q[m].lo,a=1,b=1;
        for(int j=0;j<H && !(t&(1<<j));j++){
            a*=old[j];b*=old[j]-1;
            lo-=up((I(Q[m^(1<<j)].hi)-Q[m].lo)*a,b*old[j]);
        }
        ENSURE(lo>0&&lo<=S);
        initial[t]=num(lo*density/S);
#ifdef ANY_ORDER
        exchange(t,num(lo));
#endif
    }
#ifdef ANY_ORDER
    hidden_law();
    for(auto& row:robust)for(auto& x:row)x=num(I(x)*density/S);
#endif
}
// ln for the entropy inequalities. Logarithms have scale 2^48.
// The small table is a lower sum of 24 odd powers at scale 2^58.
constexpr int TABLE_BITS=16, T=1<<TABLE_BITS;
Z lt[T+1];
void build_logs(){
    constexpr Z L=Z(1)<<58;
    for(int i=0;i<=T;i++){
        Z y=num(I(i)*L/(2*T+i)), yy=num(I(y)*y/L),term=y;
        I sum=0;
        for(int k=1;k<48;k+=2){
            sum+=term/k;
            term=num(I(term)*yy/L);
        }
        lt[i]=num(2*sum/(L/LOG));
    }
}
// For 1<=n<2^63, ln(n) lies between lg(n)/LOG and (lg(n)+9000)/LOG.
inline Z lg(Z n){
    ENSURE(n>0);
    int e=63-__builtin_clzll(U(n));
    U m=U(n)<<(63-e);
    constexpr int shift=63-TABLE_BITS;
    int i=int(m>>shift)-T;
    U rem=m&((U(1)<<shift)-1);
    return e*lt[T]+lt[i]+Z((I(rem)*(lt[i+1]-lt[i]))>>shift);
}
constexpr int ERROR=9000;
inline Z loghi(Z n){return lg(n)+ERROR;}
struct Stage{int p,k,star,lim;};
vector<Stage> stages;
array<bool,B+1> used{};
int mult[SIZE],active[SIZE];
Z kappa[GRID];
int sig[32][8];
void setup(){
    // A fixed reference profile for the dual, independent of the unknown controls.
    constexpr int profile[][2]={{37,65},{59,114},{79,161},{101,198},
      {137,238},{199,274},{307,307},{503,341},{997,365},{1999,388},
      {4999,408},{9973,417},{30000,431}};
    int j=0;
    for(int p=37;p<=TOP;p++){
        bool prime=true;
        for(int i=2;i*i<=p;i++)if(p%i==0){prime=false;break;}
        if(!prime)continue;
        while(profile[j+1][0]<p)++j;
        auto [l,a]=profile[j];auto [r,b]=profile[j+1];
        int d=int((Z(GRID)*(Z(a)*(r-p)+Z(b)*(p-l)))/(1000*(r-l)));
        stages.push_back({p,(K-1)/p,d,min(GRID*62/100,d+GRID*27/100)});
        used[(K-1)/p]=true;
    }
    ENSURE(stages[EARLY-1].p==97 && stages[EARLY].p==101);
    for(int j3=0,h=1;j3<=I3;j3++,h*=3)for(int j2=0;j2<=I2;j2++){
        int s=j2+ROW*j3;
        mult[s]=h<<j2;active[s]=j2+j3;
    }
    for(int s=MAIN;s<SIZE;s++){mult[s]=s<MAIN+EARLY?2:3;active[s]=1;}
    for(int j1=0;j1<GRID;j1++)kappa[j1]=num(I(RATE)*GRID/(GRID-j1));
    for(int z=0;z<32;z++)for(int d=1;d<=7;d++){
        int need[8]={0,0,1,2,4,8,3,16};
        sig[z][d]=sig[z][d-1]+int((z&need[d])==need[d]);
    }
}
// State transitions. The first isolated hit is tracked when r<=97.
int dest(int j,int s,int d) {
    int t=s>=MAIN?(s<MAIN+EARLY?1:ROW):s;
    if(t==0 && d>1 && j<EARLY)return MAIN+j+(d==3?EARLY:0);
    if(s>=MAIN && d==1 && stages[j].k>=stages[(s-MAIN)%EARLY].p)return s;
    int a=t%ROW+(d==2),b=t/ROW+(d==3);
    return a>I2||b>I3 ? -1:a+ROW*b;
}
int span(int j){return stages[j].p<=300?SIZE:MAIN;}
// Upper bound for cross exclusions. k= floor((K-1)/p).
int cross(int s,int k,int z=31){
    if(k<37)return 0;
    if(s>=MAIN)return sig[z][k/stages[(s-MAIN)%EARLY].p];
    if(active[s]==1)return 0;
    int n=0;
    for(int j=0;j<active[s]&&stages[j].p<=k;j++)n+=sig[z][k/stages[j].p];
    return n;
}
struct Entry{int t,d,bits; Z mass;};
struct Group{
    int emin=EX,emax=0,umin=100000;
    int gap[EX+1][B+1],mx[EX+1][B+1]={};
    map<int,Z> raw[B+1];
    vector<Entry> items[B+1];
    Group(){for(auto&r:gap)fill(begin(r),end(r),1000000);}
    void save(){
        for(int k=0;k<=B;k++){
            for(auto [a,m]:raw[k])items[k].push_back({a/(512*32),a/32%512,a%32,m});
            raw[k].clear();
        }
    }
};
map<int,Group> groups;
int bucket(int u){
    if(u<=16)return u;
    if(u<=32)return 16+(u-16+3)/4;
    if(u<=64)return 20+(u-32+7)/8;
    if(u<=128)return 24+(u-64+15)/16;
    if(u<=256)return 28+(u-128+31)/32;
    int z=32;for(int i=256;u>i;i+=i/2)z++;
    return z;
}
int odd_count=0;
void odd(int i,Z n,int u,int mask,const vector<int>&ds) {
    if(i<H){
        odd(i+1,n,u,mask,ds);
        vector<int> tmp=ds;
        int v=1;
        for(int a=2;n<=ODD_MAX/old[i];a++){
            n*=old[i];
            if(v<=B/old[i]){
                v*=old[i];
                for(int x:ds)if(v*x<=B)tmp.push_back(v*x);
            }
            odd(i+1,n,u*a,mask|(1<<i),tmp);
        }
        return;
    }
    ++odd_count;
    // d[k] accumulates the divisor count for n*2^e up to k.
    int mark[B+1]={},d[B+1]={};
#ifdef ANY_ORDER
    int odd_depth=0;
    if(mask)for(Z temp=n;temp%old[__builtin_ctz(unsigned(mask))]==0;
               temp/=old[__builtin_ctz(unsigned(mask))])++odd_depth;
#endif
    for(int v:ds)mark[v]=1;
    for(int e=0;e<=EX;e++){
        auto&g=groups[2*bucket(u)+(e>=2)];
        g.emin=min(g.emin,e);g.emax=max(g.emax,e);g.umin=min(g.umin,u);
#ifdef ANY_ORDER
        Z m=robust[mask|int(e>0)][e?e:min(20,odd_depth)]/n/(1<<e);
#else
        Z m=initial[mask|int(e>0)]/n/(1<<e);
#endif
        int t=u*(1+e);
        ENSURE(t<100000);
        int z=(e>=1)+2*(n%3==0)+4*(e>=2)+8*(n%5==0)+16*(n%7==0);
        int acc=0;
        for(int k=0;k<=B;k++){
            if(k && !(k&((1<<e)-1)))acc+=mark[k>>e];
            d[k]+=acc;
            if(!used[k])continue;
            int code=(t*512+d[k])*32+(k<=1?0:z);
            if(m)g.raw[k][code]+=m;
            g.gap[e][k]=min(g.gap[e][k],t-d[k]);
            g.mx[e][k]=max(g.mx[e][k],d[k]);
        }
    }
}
// Project the hidden initial binary exponent. Each grid value is a
// certified lower rate. Between c knots we use linear interpolation.
struct Kernels {
    int count=0, knot[EX+1]={};
    Z beta[EX+1]={},weight=0;
    Kernels(const Group&g,const Stage&st,int s) {
        int p=st.p,k=st.k;
        I den=I(p)*p*(p-1);
        const int omitted=cross(s,k);
        int previous=0;
        for(int e=g.emin;e<=g.emax;e++){
            I t=I(g.umin)*(e+1);
            I safe=( (I(mult[s]-1)*t+g.gap[e][k]-omitted)*p -g.mx[e][k/p] )*(p-1)
                     +I(mult[s])*t*p;
            // safe = h*p^2 - (p-1)*(p*(D1+L)+D2), lower endpoint.
            // The actual load is nondecreasing in e.
            int z=int(min(I(st.lim),pos(safe)*GRID/den));
            previous=max(previous,z);
#ifdef ANY_ORDER
            Z b=hidden_weight[e];
#else
            Z b=Z(e+1)<<(EX-e);
#endif
            if(!count||previous!=knot[count-1]){
                knot[count]=previous;beta[count++]=0;
            }
            beta[count-1]+=b;weight+=b;
        }
    }
    Z operator()(int d)const{
        if(d<=knot[0])return kappa[d];
        I v=0;
        for(int i=0;i<count;i++)v+=I(beta[i])*kappa[min(d,knot[i])];
        return num(v/weight);
    }
};
struct Active {
    Z nom=0,lo=0,hi=0;
};
struct Node{
    Active mass;
    Z out[3]={};
};
using Layer=array<Node,SIZE>;
void forward(const Group&g,vector<Layer>&graph) {
    graph[0][0].mass={S,S,S};
    for(int j=0;j<int(stages.size());j++){
        for(int s=span(j);s<SIZE;s++)ENSURE(graph[j][s].mass.nom==0);
        auto& st=stages[j];
        int p=st.p;
        for(int i=0;i<span(j);i++){
            Node& node=graph[j][i];
            auto [v,l,u]=node.mass;
            if(!v)continue;
            Kernels r(g,st,i);
            Z x=r(st.star),hi=r(st.lim);
            for(int a=0;a<3;a++){
                int k=dest(j,i,a+1);if(k<0)continue;
                auto& n=graph[j+1][k].mass;
                I bot=a? I(RATE)*p*p : I(RATE)*p;
                Z scale=a==1?p-1:1;
                I f=a?I(x)*scale:bot-x;
                I left=a?I(RATE)*scale:bot-hi;
                I right=a?I(hi)*scale:bot-RATE;
                Z edge=num(I(v)*f/bot);
                node.out[a]=edge;
                n.nom=num(I(n.nom)+edge);
                n.lo=num(I(n.lo)+I(l)*left/bot);
                n.hi=num(min(I(S),I(n.hi)+up(I(u)*right,bot)));
                ENSURE(n.nom<=S && n.lo<=n.hi);
            }
        }
    }
}
} // namespace joint

