// Independently accumulated subset prices, charging each rough part once.
// Counters use a truncated generating function in the odds x/(1-x).
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <cstdint>
using namespace std;
using I=__int128_t;
using Z=int64_t;
constexpr Z A=Z(1)<<60, B=Z(1)<<56, DEN=1000000;
constexpr int R=128, EXPO=38*R, MAXB=EXPO+3*R, H=18;
#define check(b) do{if(!(b))throw runtime_error("rough price error at " + to_string(__LINE__));}while(false)
Z narrow(I x){check(x>=0&&x<=INT64_MAX);return Z(x);}
inline Z down(Z x,Z y){return narrow(I(x)*y>>60);}
Z binom[H+1][H+1],sums[H+1][H+1];
using Arr=array<Z,MAXB+1>;
Arr odds[H+1][H+1]; // unselected, selected, b
Arr power;
Z miss=A,mean;
struct Root{Z t,m;};
vector<Root> roots;
I gross=0;
Z total[H+1];
int stages=0,used_bands=0;

// An exact sublaw tilted by the old divisor count. These masses are
// already multiplied by tau and the old support weight.
Z revenue(int i,int j,Z thresh){
    Z count=binom[i+j][j],k=sums[i+j][j];
    I score=0;
    for(auto [t,m]:roots){
        Z avail=k*t*DEN-thresh;
        if(avail>0){
            Z cap=count*t*DEN;
            score+=avail>=cap ? I(m) : I(m)*avail/cap;
        }
    }
    return narrow(score);
}

struct Layer{int p,bin;Z num;};
vector<Layer> steps;
int minbin(int j){return min(MAXB,5*R*j);}
void update(Z take,int b){
    // Contributions at the present prime are handled outside this
    // routine, before the current coordinate enters the previous set.
    for(int l=H;l>=1;--l){
        for(int j=0;j<=l;j++){
            int i=l-j;
            auto& loc=odds[i][j];
            if(i){
                const auto& src=odds[i-1][j];
                for(int t=minbin(j);t<=(j?MAXB:0);++t)
                    if(src[t])loc[t]+=down(src[t],take);
            }
            if(j){
                const auto& src=odds[i][j-1];
                for(int t=minbin(j-1);t<=(j>1?MAXB:0);++t)
                    if(src[t])loc[min(MAXB,b+t)]+=down(src[t],take);
            }
        }
    }
}

// At each stage p evaluate the previous-hit sublaw from the product of
// all earlier miss probabilities and the polynomial of positive odds.
// The full fresh-hit comparison for the source uses the end of the band.
Arr band[H+1][H+1];
void report(Z minimum,Z maximum,int start){
    used_bands++;
    for(int j=2;j<=H;j++){
        Z outstanding=mean;
        for(int i=0;i<=H-j;i++){
            Z mass=narrow(I(miss)*odds[i][0][0]/B);
            I unused=0;
            Z s=sums[i+j][j],k=binom[i+j][j];
            for(auto [t,m]:roots){
                Z v=minimum-(s-k)*t*DEN;
                if(v>0){
                    Z cap=k*t*DEN;
                    unused+= v>=cap ? I(m) : I(m)*v/cap;
                }
            }
            outstanding-=down(mass,narrow(unused));
        }
        check(outstanding>0 && outstanding<=7*A);
        if(start<=2000)outstanding=max(outstanding,A/2);
        Z cap=start<=270 ? A-(A>>(j-1)) : A;
        for(int i=0;i<=H-j;i++){
            auto& vol=band[i][j];
            I inc=0;
            for(int b=minbin(j+1);b<=MAXB;b++){
                Z x=vol[b];
                if(x)inc+=min(I(x)*cap/A,I(x)*power[b]/outstanding);
                vol[b]=0;
            }
            if(inc)total[j]+=narrow(inc*revenue(i,j,maximum)/A);
        }
    }
}
int main(){
    ifstream f("parts.txt");
    int n,l;
    check(bool(f>>n>>l>>mean) && n>0 && l>0 && mean>0 && mean<7*A);
    for(auto &v:power)check(bool(f>>v)&&v>0&&v<=7*A);
    for(int i=0;i<l;++i){
        Z t,x;check(bool(f>>t>>x)&&t>0&&t<=100000&&x>0);
        roots.push_back({t,x});gross+=x;
    }
    check(gross<=mean);
    odds[0][0][0]=B;
    for(int i=0;i<=H;i++)for(int j=0;j<=i;j++){
        binom[i][j]=(j==0||i==j)?1:binom[i-1][j-1]+binom[i-1][j];
        sums[i][j]=binom[i][j]+(j?sums[i][j-1]:0);
    }
    int start=0,old=0;Z left=0,right=0;
    for(int ix=0;ix<n;ix++){
        int p,b;Z a;
        check(bool(f>>p>>a>>b) && p>old && p>=37 && p<=2000000 && a>0&&2*a<DEN &&
              b>=5*R&&b<MAXB);
        old=p;
        Z price=Z(p)*a+DEN*(10000/p+(p<=100));
        if(!start){start=p;left=right=price;}
        left=min(left,price);right=max(right,price);
        Z den=p*(DEN-a);
        Z take=narrow(I(A)*DEN/den);
        Z odds_at=narrow(I(A)*DEN/(den-DEN));
        Z coef=down(take,miss);
        for(int j=2;j<=H;j++)for(int i=0;i+j<=H;i++){
            const auto& src=odds[i][j];
            auto& dst=band[i][j];
            for(int t=minbin(j);t<=MAXB;t++)
                if(src[t])dst[min(MAXB,t+b)]+=narrow(I(coef)*src[t]/B);
        }
        miss=down(miss,A-take-1);
        update(odds_at,b);
        stages++;
        if(p*400>=401*start || ix+1==n){report(left,right,start);start=0;}
    }
    Z accum=0;
    cout<<"Groups "<<used_bands<<" stages "<<stages<<" last "<<old<<endl;
    for(int j=H;j>=2;j--){
        accum+=total[j];
        cout<<j+1<<' '<<total[j]<<' '<<accum<<'\n';
    }
}
