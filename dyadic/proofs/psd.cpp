// A fixed-point test for a symmetric nonnegative quadratic form.
// Input is the exact certificate, no numerical linear algebra dependencies.
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
using L=int64_t;
using I=__int128_t;
void insist(bool c){if(!c)throw runtime_error("invalid matrix or arithmetic");}
constexpr L S=L(1)<<60,H=L(1)<<49;
static_assert((-3LL>>1)==-2);
int main(int argc,char**argv){
    insist(argc==2);
    ifstream in(argv[1]);
    int n,m,r;insist(bool(in>>n>>m>>r));
    insist(n>0&&n<=16384&&m>=0&&m<=n*n&&r>=0&&r<=16);
    vector<vector<L>> A(n);
    for(int i=0;i<n;i++)A[i].resize(i+1);
    vector<L> u(n);
    for(int i=0;i<n;i++){
        L d;insist(bool(in>>d)&&0<d&&d<S);
        A[i][i]=d-n;
    }
    for(auto&v:u)insist(bool(in>>v)&&0<=v&&v<S);
    for(int k=0;k<m;++k){
        int i,j;L x;
        insist(bool(in>>i>>j>>x)&&0<=i&&i<j&&j<n&&-H<x&&x!=0&&x<H);
        insist(A[j][i]==0);
        A[j][i]=x;
    }
    // floor on each entry costs <1. n times the identity covers all errors.
    for(int i=0;i<n;i++)for(int j=0;j<=i;j++){
        A[i][j]+=L(I(u[i])*u[j]>>(60+r));
        insist(-H<A[i][j]&&A[i][j]<H);
    }
    vector<L> mult(n),v(n);
    L smallest=S;
    for(int k=n-1;k>=0;k--){
        L p=A[k][k];smallest=min(smallest,p);
        if(p<=0){
            cerr<<"pivot "<<k<<" value "<<p<<"\n";
            throw runtime_error("nonpositive lower pivot");
        }
        for(int i=0;i<k;++i){
            v[i]=A[k][i];
            I b=I(H)*v[i]/p;
            insist(-I(1LL<<62)<b&&b<I(1LL<<62));mult[i]=L(b);
        }
        // Exact Schur complement up to <2 units in each entry.
        for(int i=0;i<k;i++){
            L *row=A[i].data();
            L f=mult[i];
            for(int j=0;j<=i;j++){
                L delta=L((I(f)*v[j])>>49);
                L z=row[j]-delta;
                insist(-H<z&&z<H);
                row[j]=z;
            }
            row[i]-=2*k;
        }
    }
    cout<<"positive integer lower pivots "<<n<<", smallest "<<smallest<<"\n";
}
