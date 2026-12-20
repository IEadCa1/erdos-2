/* Uniform obstruction to the scalar product comparison at K = 10001.
   Self-contained. C++17, GCC or Clang with 128-bit integers. */
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <vector>
using namespace std;
using U = uint64_t;
using I = __int128_t;
using U2 = __uint128_t;
constexpr int K=10001, B=(K-1)/37, H=11, ALL=(1<<H)-1;
constexpr int old[H]={2,3,5,7,11,13,17,19,23,29,31};
constexpr U S=U(1)<<62, N=10000000000ULL;
constexpr int top=20000, LOG_BITS=36, CHUNK_BITS=16;
constexpr int I2=17, I3=2, ROW=I2+1, STATES=(I3+1)*ROW;
constexpr int D=1024, END=7*D/8;    // mesh covers [0,7/8], followed by [7/8,1)
void check(bool ok){if(!ok)throw runtime_error("arithmetic or certificate check failed");}
U narrow(I x){check(x>=0 && x<=numeric_limits<U>::max());return U(x);}
I up(I x,I d){check(x>=0&&d>0);return x/d+(x%d!=0);}
I positive(I x){return max(I(0),x);}
int bits(U x){check(x!=0);return 64-__builtin_clzll(x);}
int bits2(I x){check(x>0);return U(x>>64)?64+bits(U(x>>64)):bits(U(x));}
// log2(x) times 2^36, lower endpoint, error < 2 units.
// Each squaring normalises and rounds down with 62 fractional bits.
int64_t lg(U x){
    int e=bits(x)-1;
    U y=(e<=62 ? x<<(62-e): x>>(e-62));
    int64_t a=e;
    for(int i=0;i<LOG_BITS;i++){
        U2 z=U2(y)*y;
        bool carry=(z>>125)!=0;
        a=a*2+carry;
        y=U(z>>(62+int(carry)));
    }
    return a;
}
constexpr int CHUNK=1<<CHUNK_BITS;
int64_t logs[CHUNK+1];
// Faster, coarser lower and upper logarithms of the reward numerators.
int64_t quick(I x,bool high){
    int e=bits2(x)-1-CHUNK_BITS;
    int i=int(e>=0? x>>e:x<<(-e))-CHUNK;
    check(0<=i && i<CHUNK);
    return int64_t(e)*(int64_t(1)<<LOG_BITS)+logs[i+int(high)]+2*int(high);
}
struct Pair { U lo=0, hi=0; };
Pair w[1<<H],Q[1<<H];
U initial[1<<H];
void init_shearer(){
    for(int mask=1;mask<=ALL;mask++){
        U den=1;
        for(int j=0;j<H;j++)if(mask>>j&1)den*=old[j]-1;
        w[mask]={S/den,narrow(up(S,den))};
    }
    for(int d=2;d<K;d++){
        int n=d,m=0;
        for(int j=0;j<H;j++)if(n%old[j]==0){
            m|=1<<j;
            while(n%old[j]==0)n/=old[j];
        }
        if(n==1){
            w[m].lo=narrow(positive(I(w[m].lo)-up(S,d)));
            w[m].hi=narrow(I(w[m].hi)-S/d);
        }
    }
    Q[0]={S,S};
    for(int m=1;m<=ALL;m++){
        I a=Q[m&(m-1)].lo,b=Q[m&(m-1)].hi;
        for(int u=m;u;u=(u-1)&m)if(u&(m&-m)){
            a-=up(I(w[u].hi)*Q[m^u].hi,S);
            b-=I(w[u].lo)*Q[m^u].lo/S;
        }
        check(0<a&&a<=b&&b<=S);
        Q[m]={narrow(a),narrow(b)};
    }
    U density=S;
    for(int p:old)density=narrow(I(density)*(p-1)/p);
    for(int t=0;t<=ALL;t++){
        int m=ALL^t;
        I lo=Q[m].lo,num=1,den=1;
        for(int j=0;j<H && (t&(1<<j))==0;j++){
            num*=old[j];den*=old[j]-1;
            lo-=up((I(Q[m^(1<<j)].hi)-Q[m].lo)*num,den*old[j]);
        }
        check(lo>0&&lo<=S);
        initial[t]=narrow(lo*density/S);
    }
}
struct Data { U mass=0;array<I,B+1> divisors{}; };
map<int,Data> hist;
int nodes=0;
void enumerate(int i,U n,int t,int mask,const vector<int>&small){
    if(i==H){
        U m=initial[mask]/n;
        Data& d=hist[t];
        d.mass=narrow(I(d.mass)+m);
        for(int v:small)d.divisors[v]+=m;
        ++nodes;
        return;
    }
    enumerate(i+1,n,t,mask,small);
    vector<int> extra=small;
    int x=1;
    for(int e=2;n<=N/old[i];e++){
        n*=old[i];
        if(x<=B/old[i]){
            x*=old[i];
            for(int a:small)if(a*x<=B)extra.push_back(a*x);
        }
        enumerate(i+1,n,t*e,mask|(1<<i),extra);
    }
}
using Line=array<U,STATES>;
using Flow=array<array<U,3>,STATES>;
struct Step {
    int p,j0;
    Line prior{};
    Flow edge{};
};
vector<Step> steps;
void forward(){
    Line cur{};cur[0]=S;
    for(int p=37;p<=top;p++){
        bool prime=true;
        for(int k=2;k*k<=p;k++)if(p%k==0){prime=false;break;}
        if(!prime)continue;
        int j0=p<100?D/8:(p<250?D/4:3*D/8);
        steps.emplace_back();
        Step& st=steps.back();
        st.p=p;st.j0=j0;st.prior=cur;
        Line next{};
        for(int i=0;i<STATES;i++){
            U v=cur[i];
            auto push=[&](int a,int jump,I num,I den){
                U f=narrow(I(v)*num/den);
                st.edge[i][a]=f;
                next[i+jump]=narrow(I(next[i+jump])+f);
            };
            I d=I(p)*(D-j0);
            push(0,0,d-D,d);
            if(i%ROW<I2)push(1,1,I(D)*(p-1),d*p);
            if(i/ROW<I3)push(2,ROW,D,d*p);
        }
        cur=next;
    }
}
struct Moment {I m,scale,offset;};
vector<Moment> table[1+I2+I3];
void moments(int p){
    int k=(K-1)/p;
    for(int h=0;h<=I2+I3;h++)table[h].clear();
    for(auto& [t,row]:hist){
        I v=row.divisors[k];
        for(int h=0;h<=I2+I3;h++){
            if(h>0)v+=row.divisors[k/steps.at(h-1).p];
            table[h].push_back({row.mass,I(row.mass)*t,up(v,p)+up(row.divisors[k/p],p*p)});
        }
    }
}
// Lower-bound a whole interval of delta values at once.
// A high-load observation (z>=1) is cheapest at the left endpoint.
// Every other observation is cheapest at the right endpoint.
U observe(int p,int j0,int i,U prior,array<I,END+1>& value){
    int x=i%ROW,y=i/ROW;
    int mult=(1<<x)*(y==2?9:(y==1?3:1));
    I high_m=0,high_z=0,mid=0;
    array<I,END+1> low_m{},low_z{};
    for(auto [m,t,offset]: table[x+y]){
        I z=positive(t*mult/(p-1)-offset);
        mid+=positive(D*z-j0*m);
        if(z>=m){high_m+=m;high_z+=z;}
        else if(z){
            int last=int((D*z-1)/m);
            if(last){
                int k=min(last-1,END-1);
                low_m[k]+=m;low_z[k]+=z;
            }
        }
    }
    if(!high_z)return 0;
    I anchor=mid/(D-j0);
    check(anchor>0 && bits2(anchor)+bits(prior)<=127);
    U price=narrow(I(prior)*anchor/S);
    if(!price)return 0;
    auto hi=quick(anchor,true);
    I m=0,z=0;
    for(int j=END;j>=0;j--){
        m+=low_m[j];z+=low_z[j];
        I cost=(D*high_z-j*high_m)/(D-j);
        if(j<END)cost+=(D*z-(j+1)*m)/(D-j-1);
        value[j]+=I(price)*(quick(cost,false)-hi);
    }
    return price;
}
I fee(const Pair& f,U x,U y){
    int64_t a=lg(x)-lg(y)-2;
    return I(a)*(a>=0?f.lo:f.hi);
}
void add(Pair &f, const Pair& g){
    f.lo=narrow(I(f.lo)+g.lo);
    f.hi=narrow(I(f.hi)+g.hi);
}
void backward(){
    array<Pair,STATES> after{};
    U total=0;
    I out=0;
    for(int k=int(steps.size())-1;k>=0;k--){
        auto &st=steps[k];
        int p=st.p,j0=st.j0;
        moments(p);
        array<I,END+1> value{};
        array<Pair,STATES> here{};
        Pair miss,hit;
        for(int i=0;i<STATES;i++){
            if(!st.prior[i])continue;
            if(k+1<int(steps.size()))for(int a=0;a<3;a++){
                U f=st.edge[i][a];if(!f)continue;
                int t=i+(a==0?0:(a==1?1:ROW));
                U den=steps[k+1].prior[t];check(den>=f);
                Pair share{narrow(I(after[t].lo)*f/den),narrow(up(I(after[t].hi)*f,den))};
                add(here[i],share);
                add(a?hit:miss,share);
            }
            U price=observe(p,j0,i,st.prior[i],value);
            add(here[i],{price,price});
            total=narrow(I(total)+price);
        }
        I least=I(1)<<125;
        for(int j=0;j<=END;j++){
            int r=min(END,j+1);
            I e=value[j]+fee(hit,D-j0,D-j)
                +fee(miss,(U(p)*(D-r)-D)*(D-j0),(U(p)*(D-j0)-D)*(D-r));
            least=min(least,e);
        }
        out+=least;
        after=here;
    }
    auto test=[&](U goal){
        // S*charge >= total * 2^(out/(total * 2^36))
        return out>I(total)*(lg(goal)-lg(total)+2);
    };
    cout<<"scale "<<S<<"\nQ upper numerator "<<Q[ALL].hi<<"\nreference mass numerator "<<total
        <<"\nnegative log2 penalty times 10^9 (rounded up) "<<narrow(up(-out*1000000000LL,I(total)<<LOG_BITS))<<" (magnitude)\n";
    U lower=0;
    for(int m=1;m<=1000000;m++){
        U v=narrow(up(I(S)*m,1000000));
        if(!test(v))break;
        lower=m;
    }
    cout<<"uniform scalar cost > "<<lower<<"/1000000\n";
    check(test(Q[ALL].hi));
    cout<<"PASS: scalar comparison cannot certify C90 <= 10000.\n";
}
int main(){
    init_shearer();enumerate(0,1,1,0,{1});
    check(nodes==581272);
    for(auto& [t,row]:hist)for(int i=1;i<=B;i++)row.divisors[i]+=row.divisors[i-1];
    for(int j=CHUNK;j<=2*CHUNK;j++)logs[j-CHUNK]=lg(j);
    forward();
    cout<<"smooth integers "<<nodes<<", primes "<<steps.size()<<"\n";
    backward();
}

