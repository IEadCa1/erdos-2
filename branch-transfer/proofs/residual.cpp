// Lower bound for the extra loss of the joint recursion compared with the
// scalar recursion after reserving all tickets for missing columns.
// See COUNTING.md. Uses a separate forward prefix and backward future sum.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using L = int64_t;
using I = __int128_t;
constexpr int K = 10001, H = 5, D = 1000000, LIMIT = 10000000;
constexpr L A = L(1)<<60, S = L(1)<<48, CEILING = 4096*S;
constexpr int OLD[]={2,3,5,7,11,13,17,19,23,29,31};
#define ensure(x) do{if(!(x))throw runtime_error("residual comparison at "+to_string(__LINE__));}while(0)
L narrow(I n){ensure(0<=n && n<=INT64_MAX);return L(n);}
L up(I n,L d){ensure(n>=0 && d>0);return narrow((n+d-1)/d);}

struct Stage {
    L p, rate, high;
    array<L,H+1> reach{};
    array<L,H+1> factors{};
};
vector<Stage> layers;
L old[2048], ticket;
bool parts;
L seen=0,award[H+1]{};

// Uniform upper bound on the average thinning fraction for one j-subset.
// The divisors sum to partial[k] for the k smallest divisors.
L fraction(L bound,int j,int p,const vector<int>& divisors,const vector<L>& partial){
    L vmax=p<=270?S-(S>>(j-1)):S;
    if(parts)return min(vmax,up(bound,A/S));
    if(bound>=A)return vmax;
    L k=upper_bound(divisors.begin(),divisors.end(),A/bound)-divisors.begin();
    L n=divisors.size();
    return min(vmax,up(I(bound)*partial[k]+I(A)*(n-k),n*(A/S)));
}

void evaluate(int N,int mask,const vector<int>& divs){
    ++seen;
    const int t=divs.size();
    ensure(t>0 && t<=500 && divs[0]==1 && divs.back()==N);
    vector<L> partial(t+1);
    for(int i=0;i<t;i++) partial[i+1]=partial[i]+divs[i];
    int count[271]{};
    for(int d=1;d<=270;d++)count[d]=count[d-1]+int(N%d==0);
    // future[l] prices the uncharged difference on a single new hit.
    // The position immediately after H supplies a lower value of zero.
    L future[H+2]{},result[H+1]{};
    for(auto it=layers.rbegin();it!=layers.rend();++it){
        const auto& z=*it;
        const L p=z.p, a=z.rate, div=p*(D-a);
        const int k=(K-1)/p;
        const L num=p*p*(p-1), lost=count[k]*p+count[k/p];
        const L excluded=min(t,k/37);
        auto extend=[](L price,L factor){
            return narrow(min(I(A),(I(price)*factor+D-1)/D));
        };
        L bound=extend(extend(ticket,p*(D-a)),z.factors[0]);
        L prior[H+2]{},frac[H+2]{};
        for(int l=0;l<=H;l++){
            const L h=L(t)<<l;
            const L high=h*p*p-lost*(p-1);
            ensure(high>=0);
            if(high*D<num*a){
                // Current load is below the threshold. The exact rate
                // difference is (a*num-D*high)/((D-a)*(num-high)).
                L m=min(future[l]/p,narrow(I(S)*(num-high)/num));
                L bonus=narrow(I(m)*(num*a-high*D)/((D-a)*(num-high)));
                result[l]+=narrow(I(z.reach[l])*bonus/S);
            }
            const L low=max(L(0),high-excluded*l*p*(p-1));
            const L inc=max(L(0),D*(h-excluded)-max(L(0),p*a-D*low/(p*(p-1))));
            // Net change before multiplication by c_p/p. Units D*S.
            I net=I(S)*inc;
            if(l){
                const int last=l+1;
                bound=extend(bound,z.factors[l]);
                frac[last]=fraction(bound,last,int(p),divs,partial);
                ensure(frac[last]>=frac[l]);
                int b=last, prefix=last+1;
                I paid=0;
                for(int j=2;j<=last;j++){
                    b=b*(last-j+1)/j;
                    const L here=max(L(0),L(t)*D*(prefix+b)-z.high)
                                -max(L(0),L(t)*D*prefix-z.high);
                    ensure(here>=prior[j]);
                    paid+=I(frac[j])*(here-prior[j]);
                    prior[j]=here;
                    prefix+=b;
                }
                L scaling=up(I(frac[last])*h,h-excluded);
                ensure(scaling<=S);
                net=max(I(S-scaling)*inc,net-paid);
            }
            // Descending primes, ascending counts. Use the next-stage
            // values on the right before overwriting future[l].
            I local=net/div;
            I later=(I(div-D)*future[l]+I(D)*future[l+1])/div;
            future[l]=narrow(min(I(CEILING),local+later));
        }
    }
    for(int l=0;l<=H;l++)award[l]+=narrow(I(result[l])*old[mask]/(I(N)*S));
}

void generate(int next,int n,int mask,const vector<int>& divisors){
    auto sorted=divisors;
    sort(sorted.begin(),sorted.end());
    evaluate(n,mask,sorted);
    for(int i=next;i>=0;i--){
        int p=OLD[i], m=n;
        auto all=divisors;
        while(m<=LIMIT/p){
            m*=p;
            for(int d:divisors)all.push_back(d*(m/n));
            generate(i-1,m,mask|(1<<i),all);
        }
    }
}

int main(){
    ifstream in("residual.txt");
    int length,type;
    ensure(bool(in>>length>>type>>ticket)&&length>0&&(type==0||type==1)&&ticket>0&&ticket<A);
    parts=bool(type);
    for(auto& x:old)ensure(bool(in>>x)&&0<x&&x<A);
    array<L,H+1> prob{};
    prob[0]=S;
    L prev=0;
    vector<L> prior;
    for(int i=0;i<length;i++){
        Stage z;
        ensure(bool(in>>z.p>>z.rate>>z.high));
        L p=z.p, a=z.rate, d=p*(D-a);
        ensure(prev<p && 37<=p && p<=2000 && 0<a && a<D/2 && z.high>=p*a);
        prev=p;
        z.reach=prob;
        // Grow an upper price by the largest distinct earlier r/c_r.
        // A missing factor means the subset is unreachable.
        for(int j=0;j<=H;j++){
            z.factors[j]=j<int(prior.size())?prior[j]:D*p;
            ensure(z.factors[j]>D);
        }
        prior.push_back(d);
        sort(prior.rbegin(),prior.rend());
        layers.push_back(z);
        for(int l=H;l>=0;l--){
            // A miss and an exact first power. All other paths may be omitted.
            prob[l]=narrow(I(prob[l])*(d-D)/d+
                       (l?I(prob[l-1])*(p-1)/(p*p):0));
        }
    }
    generate(10,1,0,{1});
    ensure(seen==48366);
    cout<<seen<<' '<<layers.size()<<' '<<prev;
    for(L x:award)cout<<' '<<x;
    cout<<'\n';
}
