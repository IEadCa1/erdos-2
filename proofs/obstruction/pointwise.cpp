// Artificial pointwise benchmark. Its minimum is taken AFTER nesting.
// This is not a certificate of noncoverage. See TRANSFER.md.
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
constexpr L S=L(1)<<50,U=L(1)<<30,Z=L(1)<<60,MAXN=1000000000000LL,KEEP=10000000;
constexpr int LAST=239999,SPLIT=500,H=262144,I2=9,I3=2;
const int old[]={2,3,5,7,11,13,17,19,23,29,31};
#define guard(b) do{if(!(b))throw runtime_error("benchmark at "+to_string(__LINE__));}while(0)
L fit(I x){guard(0<=x&&x<(I(1)<<62));return L(x);}
I up(I x,I den){guard(x>=0&&den>0);return x==0?0:1+(x-1)/den;}
// Powers of two are cancelled before multiplication to avoid overflow.
static_assert(Z%U==0);
struct Majorant{
    L lin,quad;
    // If h is the old divisor count the cost still to come is bounded
    // by (lin*h+quad*h^2)/Z. Average over d>=r as a whole.
    I bound(L h)const{return up((I(lin)*h+I(quad)*h*h),Z/U);}
    I remainder(L h,L p,int r)const{
        L m=p-1;
        L mean=r*m+1,second=r*r*m*m+2*r*m+p+1;
        return up((I(lin)*h*mean*m+I(quad)*h*h*second),I(Z/U)*m*m);
    }
    void prepend(L p){
        lin+=fit(up(I(Z)+lin,p-1));
        quad+=fit(up(I(quad)*(3*p-1),I(p-1)*(p-1)));
        guard(lin>=0&&quad>=0&&lin<4*Z&&quad<Z/1000);
    }
};
Majorant start;
vector<int> grid,early;
vector<I> val;
I pick(L p,L num,L den,I miss,I hit){
    guard(num>=0&&den>0&&miss>=0&&hit>=0);
    I b=up(max(I(0),hit-miss),p);
    I uniform=up(I(num)*U,den)+b;
    // The pointwise minimum at c=1 and c=2. For a<1/2 the nonlinear
    // branch is chosen until a+B=1; thereafter the uniform line wins.
    I other=2*num<den?up(b*den,den-num):2*uniform-U;
    return miss+min(uniform,other);
}
int index_h(L h){
    if(h<2048)return int(h);
    int b=63-__builtin_clzll(h)-10;
    return int((h+(1<<b)-1)>>b)+b*1024;
}
I lookup(L h){return h>H?start.bound(h):val[index_h(h)];}
void build(){
    for(int h=0;h<1024;h++)grid.push_back(h);
    for(int s=1;s<=128;s*=2)for(int i=1024;i<2048;i++)grid.push_back(i*s);
    grid.push_back(H);
    for(int h=0;h<=H;h++){
        int k=index_h(h);
        guard(k>=0&&k<int(grid.size())&&h<=grid[k]&&(k==0||grid[k-1]<h));
    }
    // h is rounded upward in the future values, since the analytic
    // comparison with more divisors and fewer exclusions is increasing.
    for(int h:grid)val.push_back(start.bound(h));
    int n=0;
    for(L p=LAST;p>=37;p--){
        bool ok=true;
        for(int d=2;d*d<=p;d++)if(p%d==0)ok=false;
        if(!ok)continue;
        ++n;
        if(p<=SPLIT){early.push_back(int(p));continue;}
        for(int k=1;k<int(grid.size());k++){
            int h=grid[k];
            I hit=start.remainder(h,p,5);
            for(int d=4;d>=2;d--)hit=up((p-1)*lookup(d*h)+hit,p);
            val[k]=pick(p,h,p-1,val[k],hit);
        }
        start.prepend(p);
    }
    guard(n==21210&&early.size()==84);
}
// For the early primes keep only the initial small divisors in the
// subtraction. The ignored cross terms can only raise the load bound.
I cost(int t,int *ds){
    I y[I2+1][I3+1]={};
    for(int j=0;j<=I3;j++)for(int i=0;i<=I2;i++)y[i][j]=lookup(L(t)*(1<<i)*(j==2?9:j?3:1));
    Majorant rem=start;
    for(L p:early){
        int k=10000/p;
        L den=p*p*(p-1);
        L excluded=ds?(p*ds[k]+ds[k/p])*(p-1):0;
        for(int j=0;j<=I3;j++)for(int i=0;i<=I2;i++){
            L h=L(t)*(1<<i)*(j==2?9:j?3:1);
            I hit=rem.remainder(h,p,4);
            I third=j<I3?y[i][j+1]:rem.bound(3*h);
            I second=i<I2?y[i+1][j]:rem.bound(2*h);
            hit=up((p-1)*third+hit,p);
            hit=up((p-1)*second+hit,p);
            y[i][j]=pick(p,h*p*p-excluded,den,y[i][j],hit);
        }
        rem.prepend(p);
    }
    return y[0][0];
}
L W[2048],X[2048],weights[8193];
I mu1,mu2,small=0,compressed=0;
int roots=0,kept=0;
void visit(int j,L n,int t,int mask){
    if(j<11){
        for(int e=0;;e++){
            visit(j+1,n,t*(e+1),mask);
            if(n>MAXN/old[j])break;
            n*=old[j];mask|=1<<j;
        }
        return;
    }
    guard(t<=8192);roots++;
    L w=fit(up(X[mask],n)),v=W[mask]/n;
    mu1-=I(v)*t;mu2-=I(v)*t*t;
    if(n>KEEP){weights[t]+=w;return;}
    int ds[271]={};
    for(int i=1;i<=270;i++)ds[i]=ds[i-1]+(n%i==0);
    small+=w*cost(t,ds);kept++;
}
int main(){
    ifstream f("oracle.txt");
    L a,b,z;guard(bool(f>>a>>b>>z)&&a>0&&b>0&&z>0&&z<Z/10000);
    mu1=a;mu2=b;start={0,z};
    for(int i=0;i<2048;i++){
        guard(bool(f>>W[i]>>X[i])&&0<W[i]&&W[i]<=X[i]&&X[i]<S);
    }
    build();visit(0,1,1,0);
    guard(roots==2309712&&kept==48366&&mu1>=0&&mu2>=0);
    for(int h=1;h<=8192;h++)if(weights[h])compressed+=weights[h]*cost(h,nullptr);
    Majorant rem=start;
    for(int p:early)rem.prepend(p);
    I rest=up((rem.lin*mu1+rem.quad*mu2),Z/U);
    cout<<"Raw contributions x 2^50 (up) "<<fit(up(small,U))<<" "<<fit(up(compressed,U))<<" "<<fit(up(rest,U))<<endl;
    cout<<"Pointwise cost units "<<fit(up(small+compressed+rest,U))<<" / "<<S<<endl;
}

