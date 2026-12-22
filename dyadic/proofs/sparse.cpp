// Sparse proof by a bordered form. Only integer products and divisions are used.
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
using namespace std;
using L=int64_t;using I=__int128_t;
#define insist(ok) do{if(!(ok))throw runtime_error("incomplete matrix certificate at "+to_string(__LINE__));}while(0)
constexpr L S=L(1)<<60,H=L(1)<<49, B=1<<14;
static_assert((-3LL>>1)==-2);
int main(int argc,char**argv){
    insist(argc==2);
    ifstream in(argv[1]);
    int n,m,r;insist(bool(in>>n>>m>>r));
    insist(n>0&&n<=16384&&m>=0&&m<=n*n&&r>=0&&r<=16);
    vector<vector<L>> A(n+1);
    for(int i=0;i<=n;i++)A[i].resize(i+1);
    vector<int> perm(n),rank(n);
    iota(perm.begin(),perm.end(),0);
    auto pop=[](int i){return __builtin_popcount(unsigned(i)%1024);};
    sort(perm.begin(),perm.end(),[&](int i,int j){
        if(pop(i)!=pop(j))return pop(i)<pop(j);
        if(i%1024!=j%1024)return (i%1024)<(j%1024);
        return i<j;
    });
    for(int i=0;i<n;i++)rank[perm[i]]=i+1;
    for(int i=0;i<n;i++){
        L d;insist(bool(in>>d)&&0<d&&d<H);
        A[rank[i]][rank[i]]=d-(n+1);
    }
    for(int i=0;i<n;i++){
        L u;insist(bool(in>>u)&&0<=u&&u<S);
        A[rank[i]][0]=u/B;
    }
    A[0][0]=-(L(1)<<(32+r))-(n+1);
    for(int k=0;k<m;++k){
        int i,j;L x;insist(bool(in>>i>>j>>x));
        insist(0<=i&&i<j&&j<n&&-H<x&&x!=0&&x<H);
        i=rank[i];j=rank[j];if(i>j)swap(i,j);
        insist(A[j][i]==0);A[j][i]=x;
    }
    // A is below the exact bordered form. Its (0,0) entry is negative.
    vector<L> mult(n+1),v(n+1);
    vector<int> active(n+1);
    L smallest=S,entries=0;
    int first=0,cut=0;
    for(int k=n;k>=1;k--){
        L p=A[k][k];
        if(!first&&(p<=H/10000000||k<=128||A[0][0]<-H/1024)){
            // A negative pivot. A lower bound for the remaining form suffices.
            L q=-A[0][0];insist(q>0);
            for(int i=1;i<=k;i++)for(int j=1;j<=i;j++){
                I a=I(A[i][0])*A[j][0]/q+A[i][j];
                insist(-H<a&&a<H);
                A[i][j]=L(a)-(i==j?k:0);
            }
            first=1;cut=k;p=A[k][k];
        }
        if(p<=0)cerr<<"failed pivot "<<k<<" value "<<p<<'\n';
        insist(p>0);smallest=min(p,smallest);
        int l=0;
        for(int i=first;i<k;++i){
            if(!A[k][i])continue;
            v[i]=A[k][i];insist(-H<v[i]&&v[i]<H);
            I t=I(H)*v[i]/p;
            insist(-I(1LL<<62)<t&&t<I(1LL<<62));mult[i]=L(t);
            active[l++]=i;
        }
        entries+=L(l)*(l+1)/2;
        for(int a=0;a<l;a++){
            int i=active[a];L *row=A[i].data();L f=mult[i];
            for(int b=0;b<=a;b++){
                int j=active[b];
                L z=row[j]-L((I(f)*v[j])>>49);
                insist(-H<z&&z<H);
                row[j]=z;
            }
            row[i]-=2*l;
        }
    }
    insist(first==1);
    cout<<"positive integer lower pivots "<<n<<", smallest "<<smallest
        <<", border removed at "<<cut<<", entries "<<entries<<'\n';
}

