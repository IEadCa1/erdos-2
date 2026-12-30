// Integer lower test with the full outer product and a diagonal congruence.
// Input is the same signed form as for the sparse bordered calculation.
// This translation unit does not include any upstream checker.
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using L = std::int64_t;
using I = __int128_t;
constexpr L UNIT=L(1)<<60;
constexpr L H=L(1)<<52;
static_assert((-3LL>>1)==-2);
#define check(v) do { if(!(v)) throw std::runtime_error("dense test at line "+std::to_string(__LINE__)); } while(0)

int main(int argc,char** argv){
    check(argc==2);
    std::ifstream in(argv[1]);
    int n,m,r;
    check(bool(in>>n>>m>>r));
    check(0<n && n<=20480 && 0<=m && m<=n*(n-1)/2 && 0<=r && r<=16);

    std::vector<std::vector<L>> a(n);
    std::vector<L> u(n),factor(n,1);
    for(int i=0;i<n;i++){
        a[i].resize(i+1);
        check(bool(in>>a[i][i]) && 0<a[i][i] && a[i][i]<H);
    }
    const I den=I(1)<<(60+r);
    for(int i=0;i<n;i++){
        check(bool(in>>u[i]) && 0<=u[i] && u[i]<UNIT);
        I d=a[i][i]+(I(u[i])*u[i]+den-1)/den;
        // Apply a positive diagonal congruence, scaling the entire form
        // including the rank-one part. The multiplier need not be optimal.
        while(d<=(H>>4) && factor[i]<(L(1)<<18) && u[i]<=UNIT){
            factor[i]*=2;
            u[i]*=2;
            d*=4;
        }
        check(d<H && u[i]<=2*UNIT);
    }
    for(int k=0;k<m;k++){
        int i,j;
        L x;
        check(bool(in>>i>>j>>x) && 0<=i && i<j && j<n && -H<x && x<H && x!=0);
        check(a[j][i]==0);
        a[j][i]=x;
    }
    std::string junk;
    check(!(in>>junk) && in.eof());
    for(int i=0;i<n;i++)for(int j=0;j<=i;j++){
        I z=I(a[i][j])*factor[i]*factor[j]+(I(u[i])*u[j])/den;
        if(i==j)z-=n;
        check(-H<z && z<H);
        a[i][j]=L(z);
    }

    // The original floor error is less than one per entry. At a pivot,
    // first truncate H*v_i/p, then floor its product with v_j divided
    // by H. The entry error is less than two since |v_j|<H. Subtract 2k
    // from each of k remaining diagonals, dominating the error by the
    // maximum absolute row sum. The whole test is in integer arithmetic.
    L smallest=H;
    for(int k=n-1;k>=0;k--){
        const auto& v=a[k];
        const L p=v[k];
        if(p<=0)std::cerr<<"failed dense pivot "<<k<<" value "<<p<<'\n';
        check(0<p && p<H);
        smallest=std::min(smallest,p);
        for(int i=0;i<k;i++){
            const I mult=I(H)*v[i]/p;
            check(-(I(1)<<62)<mult && mult<(I(1)<<62));
            L* row=a[i].data();
            if(mult!=0){
                const L f=L(mult);
                for(int j=0;j<=i;j++){
                    // |f| < 2^62 and |v[j]| < H. The shifted product
                    // fits in L and the subtraction cannot overflow.
                    const L z=row[j]-L((I(f)*v[j])>>52);
                    check(-H<z && z<H);
                    row[j]=z;
                }
            }
            row[i]-=2*k;
            check(-H<row[i]);
        }
    }
    std::cout<<"positive integer lower pivots "<<n<<", smallest "<<smallest
             <<", largest congruence factor "<<*std::max_element(factor.begin(),factor.end())<<'\n';
}
