/*
  Reciprocal-potential lower bound after the full single-prime edge allowance.
  Adapted from Zhou's proofs/obstruction/model.hpp.
  All rounding in the certificate uses integers. C++17, GCC or Clang with
  signed 128-bit integers. -fopenmp is optional. See the accompanying proof.
*/
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <fstream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
namespace reciprocal {
using namespace std;
using I=__int128_t;
using U=uint64_t;
using Z=int64_t;
constexpr int K=10001;
#ifdef INCLUDE_43
constexpr int H=14,FIRST=47,TOP=180000,EARLY=11,SHIFT=8;
constexpr int STEPS=16328,ODDS=316341;
constexpr int old[H]={2,3,5,7,11,13,17,19,23,29,31,37,41,43};
#elif defined(INCLUDE_41)
constexpr int H=13,FIRST=43,TOP=180000,EARLY=12,SHIFT=8;
constexpr int STEPS=16329,ODDS=233977;
constexpr int old[H]={2,3,5,7,11,13,17,19,23,29,31,37,41};
#elif defined(INCLUDE_37)
constexpr int H=12,FIRST=41,TOP=65000,EARLY=13,SHIFT=8;
constexpr int STEPS=6481,ODDS=168525;
constexpr int old[H]={2,3,5,7,11,13,17,19,23,29,31,37};
#else
constexpr int H=11,FIRST=37,EARLY=14,ODDS=116780;
#ifdef LONG_31
constexpr int TOP=65000,SHIFT=8,STEPS=6482;
#else
constexpr int TOP=30000,SHIFT=5,STEPS=3234;
#endif
constexpr int old[H]={2,3,5,7,11,13,17,19,23,29,31};
#endif
constexpr int ALL=(1<<H)-1,B=(K-1)/FIRST;
constexpr int EX=18, I2=16, I3=2, ROW=1+I2, MAIN=ROW*(I3+1);
constexpr int SIZE=MAIN+2*EARLY;
constexpr Z ODD_MAX=10000000000LL;
constexpr int GRID=2048, END=GRID-1;
constexpr Z S=Z(1)<<60, RATE=Z(1)<<43;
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
Z initial[ALL+1];
void init_shearer(){
    ifstream f("barW.txt");
    for(auto&v:initial)ENSURE(bool(f>>v)&&0<v&&v<S);
}
struct Stage{int p,k,star,lim;};
vector<Stage> stages;
array<bool,B+1> used{};
int mult[SIZE],active[SIZE];
Z kappa[GRID];
int sig[32][8];
void setup(){
    // A fixed reference profile for the dual, independent of the unknown controls.
    ifstream schedule("reference.txt");
    for(int p=FIRST;p<=TOP;p++){
        bool prime=true;
        for(int i=2;i*i<=p;i++)if(p%i==0){prime=false;break;}
        if(!prime)continue;
        Z raw;
        ENSURE(bool(schedule>>raw) && raw>=0 && raw<=500000);
        int d=int(raw*GRID/1000000);
        stages.push_back({p,(K-1)/p,d,min(GRID*62/100,d+GRID*27/100)});
        used[(K-1)/p]=true;
    }
    Z safe_ratio=1LL<<50;
    for(auto& v:stages){
        ENSURE(v.star<=GRID/2 && v.lim*3<=2*GRID);
        safe_ratio=num(I(safe_ratio)*(v.p-3)/(v.p-1));
    }
    ENSURE(safe_ratio>=(1LL<<(50-SHIFT)));
    for(int k=0;k<=7;k++)ENSURE(used[k]);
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
    if(k<FIRST)return 0;
    if(s>=MAIN)return sig[z][k/stages[(s-MAIN)%EARLY].p];
    if(active[s]==1)return 0;
    int n=0;
    for(int j=0;j<active[s]&&stages[j].p<=k;j++)n+=sig[z][k/stages[j].p];
    return n;
}
struct Entry{int t,d,bits; Z mass;};
struct Group{
    int umin=120000;
    int gap[B+1],mx[B+1]={};
    map<int,Z> raw[B+1];
    vector<Entry> items[B+1];
    Group(){fill(begin(gap),end(gap),1000000);}
    void save(){
        for(int k=0;k<=B;k++){
            for(auto [a,m]:raw[k])items[k].push_back({a/(512*32),a/32%512,a%32,m});
            raw[k].clear();
        }
    }
};
map<int,Group> groups;
int bucket(int t,int k){
    int r=t<=32?t:32;
    if(t>32){int v=32;while(t>v){v+=v/9;++r;}}
    int d=t<=80?k/(2+(t/16)):0;
    return r*100+d;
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
    for(int v:ds)mark[v]=1;
    for(int e=0;e<=EX;e++){
        int q100=0;
        for(int x:ds)for(int r=0;r<=e&&x<=(100>>r);r++)q100++;
        auto&g=groups[bucket(u*(1+e),q100)];
        g.umin=min(g.umin,u*(1+e));
        Z m=initial[mask|int(e>0)]/n/(1<<e);
        int t=u*(1+e);
        ENSURE(t<120000);
        int z=(e>=1)+2*(n%3==0)+4*(e>=2)+8*(n%5==0)+16*(n%7==0);
        int acc=0;
        for(int k=0;k<=B;k++){
            if(k && !(k&((1<<e)-1)))acc+=mark[k>>e];
            d[k]+=acc;
            if(!used[k])continue;
            ENSURE(0<=d[k] && d[k]<=min(k,t));
            int code=(t*512+d[k])*32+(k<=1?0:z);
            if(m)g.raw[k][code]+=m;
            g.gap[k]=min(g.gap[k],t-d[k]);
            g.mx[k]=max(g.mx[k],d[k]);
        }
    }
}
// The floor rate is the minimum of a shared rate and a clipped value.
// The only non-trivial break in the kernel is included in the chord set.
struct Kernels {
    #ifdef INCLUDE_41
    int count=2,knot[2]={};
    Z maxrate=0;
    #else
    int count=1,knot[1]={};
    #endif
    Kernels(const Group&g,const Stage&st,int s) {
        int p=st.p,k=st.k;
        I den=I(p)*p*(p-1);
        I t=g.umin;
        I safe=((I(mult[s]-1)*t+g.gap[k]-cross(s,k))*p-g.mx[k/p])*(p-1)
                  +I(mult[s])*t*p;
        knot[0]=int(min(I(st.lim),pos(safe)*GRID/den));
        #ifdef INCLUDE_41
        // Keep both ends of the one interval containing the clipped rate.
        knot[1]=min(st.lim,knot[0]+1);
        maxrate=kappa[knot[1]];
        if(safe<den)
            maxrate=num(min(I(maxrate),I(RATE)*den/(den-pos(safe))));
        ENSURE(maxrate>=kappa[knot[0]]);
        #endif
    }
    #ifdef INCLUDE_41
    Z operator()(int d)const{return min(kappa[min(d,knot[1])],maxrate);}
    #else
    Z operator()(int d)const{return kappa[min(d,knot[0])];}
    #endif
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
            ENSURE(x>=RATE && x<=2*RATE && x<=hi && hi<=3*RATE);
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
} // namespace reciprocal
