// Lower bounds for the marginal costs of switching on the 2-adic tower.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
using L=int64_t;
using I=__int128_t;
constexpr int TOP=7000, MAX_N=9000000, DEPTH=12, LEVELS=16;
constexpr L S=1000000000000LL, V=10000000000000000LL, D=1000000;
constexpr int odd_primes[]={3,5,7,11,13,17,19,23,29,31};
int K;
L density=V,alpha[1024],pressure[1024];
vector<pair<L,L>> rows;
void check(bool b){if(!b)throw runtime_error("invalid data or arithmetic");}
L finite(I x){check(0<=x && x<(I(1)<<62));return L(x);}
int enumerated=0;
void account(int n,int t,int mask){
    ++enumerated;
    check(t<=400);
    int small[360]={};
    for(int i=1;i<360;i++)small[i]=small[i-1]+(n%i==0);
    I gain=0,first=0;
    array<L,LEVELS> mass{};
    mass[0]=S;
    for(auto [q,a]:rows){
        L den=q*q*(q-1);
        L excluded[DEPTH+1],cross[DEPTH+1];
        for(int j=0;j<=DEPTH;j++){
            int k=int(((K-1)>>j)/q);
            excluded[j]=(small[k]*q+small[k/q])*(q-1);
            cross[j]=small[k/37]*q*(q-1);
        }
        L carry=0;
        for(int l=0;l<LEVELS;l++){
            L weight=mass[l];
            if(!weight){mass[l]=carry;carry=0;continue;}
            L all=L(t)*(1<<l)*q*q;
            L base=max(L(0),all-excluded[0]-l*cross[0]);
            // Bernoulli thinning. Use a smaller rate, then round both
            // the hit mass and the stay mass down.
            L r=min(den*a/D,base),probden=(den-r)*q;
            I numer=I(weight)*den;
            mass[l]=finite(weight-(numer+probden-1)/probden+carry);
            carry=finite(numer/probden);
            L gap=max(L(0),(den*a+D-1)/D-base);
            I score=0;
            for(int j=1;j<=DEPTH;j++){
                L step=max(L(0),all-excluded[j]-l*cross[j]);
                L part=max(L(0),step-gap);
                gap=max(L(0),gap-step);
                if(j==1)first+=I(part)*weight*D/(den*(D-a));
                score=score*2+part;
            }
            gain+=score*weight*D/(den*(D-a))/(1<<DEPTH);
        }
    }
    alpha[mask]=finite(I(alpha[mask])+gain*density/n/V);
    pressure[mask]=finite(I(pressure[mask])+first*density/n/V);
}
void visit(int j,int n,int t,int mask){
    if(j==10){account(n,t,mask);return;}
    visit(j+1,n,t,mask);
    int p=odd_primes[j];
    for(int d=2;n<=MAX_N/p;d++){
        n*=p;
        visit(j+1,n,t*d,mask|(1<<j));
    }
}
int main(int argc,char**argv){
    check(argc==2);K=stoi(argv[1]);check(K==13000||K==10001);
    for(int p:odd_primes)density=density*(p-1)/p;
    ifstream schedule("deltas.txt");
    for(int p=37;p<=TOP;p++){
        bool prime=true;
        for(int i=2;i*i<=p;i++)if(p%i==0){prime=false;break;}
        if(!prime)continue;
        int a;check(bool(schedule>>a)&&a>0&&2*a<D);
        rows.emplace_back(p,a);
    }
    check(rows.size()<1000);
    visit(0,1,1,0);
    cerr<<"Binary marginal: "<<enumerated<<" odd roots, "<<rows.size()<<" primes\n";
    for(int m=0;m<1024;m++)cout<<alpha[m]<<' '<<pressure[m]<<'\n';
}
