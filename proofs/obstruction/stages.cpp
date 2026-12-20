/* Forward and backward estimates for a prime-stage perturbation budget.
   Costs are divided by the current divisor count h. Probabilities on the
   same paths are multiplied by h. This makes grid scaling exact. */
#include <array>
#include <algorithm>
#include <vector>
#include <map>
#include <fstream>
#include <iostream>
#include <string>
#include <stdexcept>
#include <cstdint>
using namespace std;
using L=int64_t;
using I=__int128_t;
constexpr L AUNIT=L(1)<<43,MUNIT=L(1)<<55,T=L(1)<<60,D=1000000;
constexpr L MAX_N=1000000000000LL, DIRECT=100000000;
constexpr int LAST=239999,SPLIT=500,H=131072,IMAX=11,JMAX=2;
const int old[]={2,3,5,7,11,13,17,19,23,29,31};
#define guard(b) do{if(!(b))throw runtime_error("stage check at "+to_string(__LINE__));}while(0)
inline L narrow(I x){
    guard(x>-(I(1)<<62)&&x<(I(1)<<62));
    return L(x);
}
inline L floorq(I x,I y){
    guard(y>0);
    return narrow(x<0?-1-((-1-x)/y):x/y);
}
inline L ceilq(I x,I y){return -floorq(-x,y);}
struct Stage{
    L p,d;
    I bound=0;
};
vector<Stage> early,late;
L W[2048],Y[2048];
struct Price{
    L lo=0,hi=0;
};
struct Ratio{
    L p,u,v;
    // rho = u/v. 'mass' is an upper bound in divisor-tilted units.
    void advance(L mass,L &miss,L *twice,L *triple)const{
        if(!mass)return;
        I num=I(mass)*u,den=I(v)*p;
        miss+=mass-floorq(num,den);
        if(twice)*twice+=ceilq(num*(p-1)*2,den*p);
        if(triple)*triple+=ceilq(num*3,den*p);
    }
};
struct Load{
    L x,z;
};
struct Step{
    Ratio k;
    L gminus,gplus,lost;
    // For an exceptional prime use X when X>=1, and zero below.
    // The baseline uses the usual hinge and its first-branch transition.
    Step(const Stage &s,int h,Load a):k{s.p,0,0}{
        L p=s.p,d=s.d;
        I over=I(a.x)*D-I(a.z)*d;
        if(over>=0){k.u=D;k.v=D-d;}
        else {k.u=a.z;k.v=a.z-a.x;}
        guard(0<=a.x&&a.z>0&&k.u>=k.v&&k.u<=2*k.v);
        I den=I(a.z)*(D-d)*h;
        gminus=floorq(I(AUNIT)*max(I(0),over),den);
        gplus=ceilq(I(AUNIT)*max(I(0),over),den);
        lost=gplus-(a.x>=a.z?floorq(I(AUNIT)*a.x,I(a.z)*h):0);
        guard(lost>=0&&p>=37);
    }
    // Backward prices bracket the reference value. In the difference
    // of the hit and miss terms use upper hits and the lower miss.
    Price apply(Price m,Price two,Price three,L& damage)const{
        L p=k.p;
        I vlow=I(2*(p-1))*two.lo+3*three.lo;
        I vhigh=I(2*(p-1))*two.hi+3*three.hi;
        I den=I(k.v)*p*p;
        L low=gminus+m.lo+floorq(k.u*(vlow-I(p)*m.lo),den);
        L high=gplus+m.hi+ceilq(k.u*(vhigh-I(p)*m.hi),den);
        damage=lost+ceilq(I(k.u-k.v)*max(I(0),vhigh-I(p)*m.lo),den);
        guard(0<=low&&low<=high&&high<=10*AUNIT&&damage>=0);
        return {low,high};
    }
};
vector<int> grid,tw,th;
vector<Price> future;
vector<L> loss;
vector<I> after;
I forward_upper=0;
int index_h(int h){
    return int(upper_bound(grid.begin(),grid.end(),h)-grid.begin())-1;
}
Load tail_load(L p,int h){
    return {L(h)*p-min(L(10000)/p,L(h))*(p-1),p*(p-1)};
}
void setup(){
    ifstream f("pressure.txt");
    for(int i=0;i<2048;i++){
        guard(bool(f>>W[i]>>Y[i]));
        guard(W[i]>0&&W[i]<=Y[i]&&Y[i]<=T);
    }
    for(int p=37;p<=LAST;p++){
        bool prime=true;
        for(int d=2;d*d<=p;d++)if(p%d==0)prime=false;
        if(!prime)continue;
        int a;
        guard(bool(f>>a)&&a>0&&2*a<D);
        (p<=SPLIT?early:late).push_back({p,a});
    }
    guard(early.size()==84&&early.size()+late.size()==21210);
    // The normalized value at a smaller grid point is a lower bound.
    for(int h=1,step=1;h<=H;h+=step){
        grid.push_back(h);
        if(h==512*step)step*=2;
    }
    guard(grid.back()==H);
    int n=int(grid.size());
    future.resize(n);after.resize(n);
    loss.resize(n*late.size());
    for(int h:grid){
        tw.push_back(index_h(2*h));
        th.push_back(index_h(3*h));
    }
    for(int j=int(late.size())-1;j>=0;j--){
        L p=late[j].p;
        for(int i=0;i<n;i++){
            int h=grid[i];
            Step op(late[j],h,tail_load(p,h));
            future[i]=op.apply(future[i],future[tw[i]],future[th[i]],loss[j*n+i]);
        }
    }
}
void forward_tail(){
    int n=int(grid.size());
    vector<L> x(n),y(n,0);
    for(int i=0;i<n;i++)x[i]=ceilq(after[i],T);
    for(int j=0;j<int(late.size());j++){
        fill(y.begin(),y.end(),0);
        L p=late[j].p;
        I amount=0,stage_pay=0;
        for(int i=0;i<n;i++)if(x[i]){
            int h=grid[i];
            Step op(late[j],h,tail_load(p,h));
            stage_pay+=I(x[i])*op.gplus;
            amount+=I(x[i])*loss[j*n+i];
            op.k.advance(x[i],y[i],&y[tw[i]],&y[th[i]]);
        }
        forward_upper+=I(ceilq(stage_pay,MUNIT))*T;
        late[j].bound=I(ceilq(amount,MUNIT))*T;
        x.swap(y);
    }
}
struct Branch{
    L damage,upperpay;
    Ratio k;
};
constexpr int cols=IMAX+1,states=cols*(JMAX+1);
vector<array<Branch,states>> trace;
I base=0;
long long roots=0,atoms=0;
// Prefix through 499. Conditional forward weights start at one, and
// later receive the initial atom mass multiplied by its divisor count.
void contribute(L n,int t,L masslow,L masshigh){
    atoms++;
    guard(0<masslow&&masslow<=masshigh&&masshigh<T&&t<=8192);
    int divs[271]={};
    for(int j=1;j<=270;j++)divs[j]=divs[j-1]+int(n%j==0);
    array<int,states> count,index;
    array<Price,states> y;
    for(int j=0;j<=JMAX;j++)for(int i=0;i<=IMAX;i++){
        int s=i+j*cols;
        count[s]=t*(1<<i)*(j==2?9:j?3:1);
        index[s]=index_h(count[s]);
        y[s]=future[index[s]];
    }
    for(int r=int(early.size())-1;r>=0;r--){
        L p=early[r].p;
        int k=int(10000/p);
        for(int s=0;s<states;s++){
            int i=s%cols,j=s/cols;
            L z=p*p*(p-1),small=min(k,divs[k]+(i+j)*divs[k/37]);
            L x=max(L(0),count[s]*p*p-(p-1)*(small*p+divs[k/p]));
            Step op(early[r],count[s],{x,z});
            auto &b=trace[r][s];
            b.k=op.k;
            b.upperpay=op.gplus;
            Price two=i<IMAX?y[s+1]:Price{},three=j<JMAX?y[s+cols]:Price{};
            y[s]=op.apply(y[s],two,three,b.damage);
        }
    }
    base+=I(masslow)*t*y[0].lo;
    array<L,states> a{},b{};
    a[0]=MUNIT;
    for(int r=0;r<int(early.size());r++){
        b.fill(0);
        I cost=0,pay=0;
        for(int s=0;s<states;s++)if(a[s]){
            auto &x=trace[r][s];
            cost+=I(a[s])*x.damage;
            pay+=I(a[s])*x.upperpay;
            x.k.advance(a[s],b[s],s%cols<IMAX?&b[s+1]:nullptr,s/cols<JMAX?&b[s+cols]:nullptr);
        }
        forward_upper+=I(ceilq(pay,MUNIT))*masshigh*t;
        early[r].bound+=I(ceilq(cost,MUNIT))*masshigh*t;
        a.swap(b);
    }
    for(int s=0;s<states;s++)after[index[s]]+=I(a[s])*masshigh*t;
}
int ex[11];
struct Mass{L lo=0,hi=0;};
map<array<int,11>,Mass> big;
void visit(int j,L n,int t,int mask){
    if(j<11){
        for(int e=0;;e++){
            ex[j]=e;
            visit(j+1,n,t*(e+1),mask);
            if(n>MAX_N/old[j])break;
            n*=old[j];mask|=1<<j;
        }
        return;
    }
    roots++;
    L a=W[mask]/n,b=ceilq(Y[mask],n);
    if(n<=DIRECT){contribute(n,t,a,b);return;}
    array<int,11> key;
    copy(begin(ex),end(ex),key.begin());
    sort(key.rbegin(),key.rend());
    auto &m=big[key];m.lo+=a;m.hi+=b;
}
int main(){
    setup();
    trace.resize(early.size());
    visit(0,1,1,0);
    // Largest small-divisor counts from the decreasing exponent list.
    for(const auto& entry:big){
        L h=1;int t=1;
        for(int j=0;j<11;j++){
            int e=entry.first[j];t*=e+1;
            while(e--){guard(h<=MAX_N/old[j]);h*=old[j];}
        }
        contribute(h,t,entry.second.lo,entry.second.hi);
    }
    guard(roots==2309712);
    forward_tail();
    cout<<"Smooth roots "<<roots<<", profiles used "<<atoms<<", late count grid "<<grid.size()<<endl;
    guard(base<=forward_upper);
    cout<<"Forward and backward gap units "<<ceilq(forward_upper-base,T)<<" / "<<AUNIT<<endl;
    cout<<"Unchanged price units "<<floorq(base,T)<<" / "<<AUNIT<<endl;
    ofstream f("charges.txt");
    for(const auto& list:{early,late})for(auto&s:list){
        L upper=ceilq(s.bound,T);
        guard(0<=upper&&upper<AUNIT);
        f<<s.p<<" "<<s.d<<" "<<upper<<'\n';
    }
}
