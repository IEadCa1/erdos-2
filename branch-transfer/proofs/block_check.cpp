// A positive-pivot test using integer panels. See BLOCK_CHECK.md.
// No floating point instructions or external matrix library are needed.
// The portable and Arm panel updates evaluate identical integer products.
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#if defined(__aarch64__) && defined(__ARM_NEON) && !defined(C90_PORTABLE)
#include <arm_neon.h>
#define C90_ASIMD 1
#endif

namespace {
using L=std::int64_t;
using I=__int128_t;
using Small=std::int32_t;
using Matrix=std::vector<std::vector<L>>;
constexpr L S=L(1)<<60;
constexpr L Top=L(1)<<61;
constexpr int Tile=64;
constexpr L Rate=65536;
#define insist(ok) do {if(!(ok)) throw std::runtime_error("integer panel check at line "+std::to_string(__LINE__));}while(0)

L root(L q){
    insist(0<q && q<=Top);
    L a=0;
    for(int i=30;i>=0;--i){
        const L t=a+(L(1)<<i);
        if(t*t<=q)a=t;
    }
    return a;
}

L dot(const Small* x,const Small* y,int n){
    // Even the absolute sum is <= Top by the diagonal checks before
    // each use. Unsigned accumulation avoids trapping vectorization.
    std::uint64_t v=0;
    for(int i=0;i<n;++i)
        v+=std::uint64_t(L(x[i])*y[i]);
    if(v<=std::uint64_t(Top))return L(v);
    const auto a=std::uint64_t(0)-v;
    insist(a<=std::uint64_t(Top));
    return -L(a);
}

#ifdef C90_ASIMD
// For row i and columns j,...,j+7 update a 4-by-8 rectangle. All
// entries are below the diagonal. Lane k is row i+k in one panel.
static inline void rectangle(L* a0,L* a1,L* a2,L* a3,
        const Small* x, const Small* y,int stride){
    int64x2_t t[4][4];
    for(int i=0;i<4;++i)for(int j=0;j<4;++j)t[i][j]=vdupq_n_s64(0);
    for(int r=0;r<Tile;r++){
        const auto v=vld1q_s32(x+stride*r);
        const auto u=vld1q_s32(y+stride*r);
        const auto w=vld1q_s32(y+stride*r+4);
#define ROW(i) t[i][0]=vmlal_laneq_s32(t[i][0],vget_low_s32(u),v,i); \
               t[i][1]=vmlal_laneq_s32(t[i][1],vget_high_s32(u),v,i); \
               t[i][2]=vmlal_laneq_s32(t[i][2],vget_low_s32(w),v,i); \
               t[i][3]=vmlal_laneq_s32(t[i][3],vget_high_s32(w),v,i)
        ROW(0);
        ROW(1);
        ROW(2);
        ROW(3);
#undef ROW
    }
    L* out[]={a0,a1,a2,a3};
    for(int r=0;r<4;++r)for(int k=0;k<4;++k){
        L* p=out[r]+2*k;
        vst1q_s64(p,vsubq_s64(vld1q_s64(p),t[r][k]));
    }
}
#endif

void update(Matrix& a,int n,const Small* panel){
    int start=0;
#ifdef C90_ASIMD
    // Pad the stride to spread starts over different cache lines.
    const int stride=((n+31)/32)*32+16;
    std::vector<Small> packed(stride*Tile);
    for(int i=0;i<n;i++)for(int k=0;k<Tile;++k)packed[k*stride+i]=panel[i*Tile+k];
    for(;start+4<=n;start+=4){
        int j=0;
        for(;j+8<=start;j+=8){
            rectangle(a[start].data()+j,a[start+1].data()+j,
                      a[start+2].data()+j,a[start+3].data()+j,
                      packed.data()+start,packed.data()+j,stride);
        }
        for(int i=start;i<start+4;i++)for(int k=j;k<i;k++)
            a[i][k]-=dot(panel+i*Tile,panel+k*Tile,Tile);
    }
#endif
    for(int i=start;i<n;i++)for(int j=0;j<i;j++)
        a[i][j]-=dot(panel+i*Tile,panel+j*Tile,Tile);
}

L check(Matrix &a, std::uint64_t& sum){
    int n=int(a.size());
    std::vector<Small> p(n*Tile);
    L minimum=Top;
    for(int end=n;end>0;end-=Tile){
        int first=std::max(0,end-Tile);
        for(int k=end-1;k>=first;k--){
            const L diagonal=a[k][k];
            insist(0<diagonal && diagonal<=Top);
            minimum=std::min(minimum,diagonal);
            sum+=std::uint64_t(diagonal);
            if(!k)continue;
            const L pivot=root(L(I(diagonal)*Rate/(Rate+1)));
            insist(pivot>0 && I(pivot)*pivot*(Rate+1)<=I(diagonal)*Rate);
            const int index=end-1-k;
            // Each of the remaining k diagonal entries pays k*Rate/4.
            const L penalty=k*(Rate/4);
            for(int i=0;i<k;i++){
                L b=a[k][i]-dot(p.data()+k*Tile,p.data()+i*Tile,index);
                L t=((b<0?-b:b)+pivot/2)/pivot;
                insist(t>=0 && t<(L(1)<<31));
                if(b<0)t=-t;
                p[i*Tile+index]=Small(t);
                // This proves the dot-product bound even for rejected
                // inputs. A new entry cannot enter any dot before it pays.
                const L next=a[i][i]-t*t-penalty;
                if(next<=0)
                    throw std::runtime_error("nonpositive panel diagonal, index "
                          +std::to_string(i)+", pivot "+std::to_string(k));
                a[i][i]=next;
            }
        }
        if(first>0)update(a,first,p.data());
    }
    return minimum;
}
} // namespace

int run(int argc,char** argv){
    insist(argc==2);
    std::ifstream in(argv[1]);
    int n,m,r;
    insist(bool(in>>n>>m>>r));
    insist(n>0 && n<=20480 && m>=0 && m<=n*(n-1)/2 && r>=0 && r<=16);
    Matrix a(n);
    std::vector<L> u(n),factor(n,1);
    for(int i=0;i<n;i++){
        a[i].resize(i+1);
        insist(bool(in>>a[i][i]) && 0<a[i][i] && a[i][i]<(L(1)<<52));
    }
    const I den=I(S)<<r;
    for(int i=0;i<n;i++){
        L v;
        insist(bool(in>>v) && 0<=v && v<S);
        I d=a[i][i]+(I(v)*v+den-1)/den;
        while(d<=Top/4){
            d*=4;
            factor[i]*=2;
        }
        insist(d<=Top && factor[i]<=(L(1)<<30));
        const I y=I(v)*factor[i]>>(r/2);
        insist(y>=0 && y<=Top);
        u[i]=L(y);
    }
    for(int k=0;k<m;k++){
        int i,j;L x;
        insist(bool(in>>i>>j>>x) && 0<=i && i<j && j<n && x!=0);
        insist(-(L(1)<<52)<x && x<(L(1)<<52) && !a[j][i]);
        a[j][i]=x;
    }
    std::string junk;
    insist(!(in>>junk) && in.eof());
    for(int i=0;i<n;++i)for(int j=0;j<=i;++j){
        I x=I(a[i][j])*factor[i]*factor[j]+((I(u[i])*u[j])>>(60+r%2));
        if(i==j)x-=5*n;
        insist(-Top<=x && x<=Top);
        a[i][j]=L(x);
    }
    std::uint64_t sum=0;
    const auto minpivot=check(a,sum);
    std::cout<<"positive integer lower pivots "<<n<<", smallest "<<minpivot
        <<", panel width "<<Tile<<", largest congruence factor "
        <<*std::max_element(factor.begin(),factor.end())
        <<", pivot sum mod 2^64 "<<sum<<'\n';
    return 0;
}
int main(int argc,char** argv){
    try{return run(argc,argv);}
    catch(const std::exception& e){
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
