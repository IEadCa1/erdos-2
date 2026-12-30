// Backward lower bounds for the joint gain after reserving tickets.
// All inputs come from the same schedule and price bins as the two counts.
// See ONE_SQUARE.md. The scalar cost, envelope and missing credits
// use the original price bands. The auxiliary marked prime has seven ranges.
// Units are S until we integrate against the old masses in units of A.
#include <algorithm>
#include <array>
#include <cstdint>
#include <map>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
constexpr int Depth=4;
using I = __int128_t;
using L = int64_t;
constexpr int H=9;
constexpr int Old[]={2,3,5,7,11,13,17,19,23,29,31};
constexpr int Limit=10000000;
constexpr L A=L(1)<<60, S=L(1)<<42, D=1000000, cap=4096*S;
#define need(v) do{if(!(v))throw runtime_error("count estimate at line "+to_string(__LINE__));}while(0)
L narrow(I z){need(0<=z && z<=INT64_MAX);return L(z);}
L upper(I v,L d){need(d>0 && v>=0);return narrow((v+d-1)/d);}

constexpr L splits[]={37,53,73,101,211,503,1009};
constexpr int M=sizeof(splits)/sizeof(splits[0]);
int segment(L p){
    return int(upper_bound(splits,splits+M,p)-splits)-1;
}
struct Entry {
    L p, a, high;
    array<L,H+1> w{};
    array<L,M> highmark{};
};
using Row=array<L,H+2>;
struct Data {
    // First index records whether at least one earlier prime has
    // exponent >=2. For saving we keep exactly a single double hit.
    array<Row,2> saving{};
    array<array<Row,2>,M> single{}, repeated{};
};

L old[(Depth+1)*1024], award=0, seen=0, ticket;
bool parts;
int start,nwide=0;
vector<Entry> primes;
// All q>10000 have no exclusions and the state depends only on t.
array<bool,501> computed{};
array<Data,501> wide{};
map<array<int,4>,Data> shelf;

L fraction(L bound,int j,int p,const vector<int>&d,const vector<L>&sum){
    L vmax=p<=270?S-(S>>(j-1)):S;
    if(parts)return min(vmax,upper(bound,A/S));
    if(bound>=A)return vmax;
    need(bound>0);
    L k=upper_bound(d.begin(),d.end(),A/bound)-d.begin();
    L n=d.size();
    return min(vmax,upper(I(bound)*sum[k]+I(A)*(n-k),n*(A/S)));
}

// Lower payment from one of the two rate endpoints. Rates are floored
// in units S, then raised by one on a term with negative coefficient.
L step(L r, L full, L p, L miss, L positive, L next){
    need(0<r && r<=full && full<2*S);
    I diff=I(r)*(p-1)*positive-I(p)*(r+1)*miss;
    diff+=I(max(L(0),full-r-1))*next*p;
    const I den=I(S)*p*p;
    return narrow(I(miss)+(diff>=0?diff/den:-((-diff+den-1)/den)));
}

void update(Data& v, const Entry& z, int t, const array<int,271>&count,
            const vector<int>& divs, const vector<L>& sums){
    L p=z.p, a=z.a, div=p*(D-a), k=10000/p;
    L earlier=count[k]*p+count[k/p], ex=count[k/37];
    L den=p*p*(p-1), c=narrow(I(S)*D/(D-a));
    auto extend=[](L v,L f){return narrow(min(I(A),(I(v)*f+D-1)/D));};
    // Above 2000 all groups use the same lower bound. At and below
    // 2000 only potential earlier distinguished primes are needed.
    const int chosen=p>2000?0:segment(p);
    L bound=extend(extend(ticket,div),z.w[0]);
    array<L,H+2> before{},frac{};
    array<array<L,H+2>,M> price{};
    constexpr L first[]={37,41,43,47,53,59,61,67,71,73,79,83};
    L deducted=0;
    // j counts the selected earlier primes including the repeated one.
    // Keep the unthinned increment for each j, times a divisor ceiling.
    array<L,H+2> repeatedPrev{},many{};
    array<array<L,H+2>,M> added{};
    const bool second=(p>270&&p<=750000);
    if(second && p<=2000){
        const L upperD=ticket;
        L all=extend(extend(upperD,div),D*p);
        array<L,M> marked{};
        for(int b=0;b<=chosen;b++){
            L capPrime=(b+1<M)?min(p,splits[b+1]-1):p;
            marked[b]=extend(extend(extend(upperD,div),z.highmark[b]),D*capPrime);
        }
        for(int j=1;j<=H+1;j++){
            all=extend(all,z.w[j-1]);
            if(j>=2)many[j]=fraction(all,j,int(p),divs,sums);
            if(j>=2)for(int b=0;b<=chosen;b++){
                marked[b]=extend(marked[b],z.w[j-2]);
                added[b][j]=fraction(marked[b],j,int(p),divs,sums);
            }
        }
    }
    for(int l=0;l<=H;l++){
        if(l) deducted+=count[k/first[l-1]];
        L basic=L(t)<<l;
        I debit=0;array<I,M> refund{};
        L scale=0;
        if(l && p<=750000){
            if(p<=2000){
                int last=l+1;
                for(int b=0;b<=chosen;b++){
                    L v=extend(bound,min(z.w[l],z.highmark[b]));
                    price[b][last]=fraction(v,last,int(p),divs,sums);
                }
                bound=extend(bound,z.w[l]);
                frac[last]=fraction(bound,last,int(p),divs,sums);
                need(frac[last]>=frac[l]);
                int choose=last,prefix=last+1;
                I paid=0;
                for(int j=2;j<=last;j++){
                    choose=choose*(last-j+1)/j;
                    L here=max(L(0),L(t)*D*(prefix+choose)-z.high)
                           -max(L(0),L(t)*D*prefix-z.high);
                    need(here>=before[j]);
                    if(j>=start){
                        paid+=I(frac[j])*(here-before[j]);
                        need((here-before[j])*last>=here*j);
                        // The fraction j/(l+1) of the new total is on
                        // subsets containing the distinguished prime.
                        for(int b=0;b<=chosen;b++)
                            refund[b]+=I(frac[j]-price[b][j])*here*j;
                    }
                    before[j]=here;
                    prefix+=choose;
                }
                scale=upper(I(frac[last])*basic,basic-ex);
                need(scale<=S);
                debit=paid;
            }else{
                // Here ex=0. The total unthinned ticket at all applicable
                // degrees telescopes, and every fraction is at most one.
                auto subtotal=[&](int hits)->L{
                    if(hits<start)return 0;
                    L n=1,m=1;
                    for(int j=1;j<start;j++){
                        m=m*(hits-j+1)/j;
                        n+=m;
                    }
                    return max(L(0),(L(t)*D<<hits)-z.high)-
                           max(L(0),L(t)*D*n-z.high);
                };
                L change=subtotal(l+1)-subtotal(l);
                need(ex==0 && 0<=change && change<=basic*D);
                debit=I(S)*change;scale=S;
            }
        }
        for(int b=0;b<=chosen;b++)need(0<=refund[b]&&refund[b]/(l+1)<=debit);
        I singleCost=0;
        array<I,M> squareCost{};
        if(second && l+1>=start){
            L pairs=1,prefix=1;
            if(p>2000){
                auto subtotal=[&](int hits)->L{
                    if(hits<start)return 0;
                    L n=1,m=1;
                    for(int j=1;j<start-1;++j){m=m*(hits-j)/j;n+=m;}
                    L full=(L(t)*D<<hits);
                    return max(L(0),full+full/2-z.high)-
                        max(L(0),full+L(t)*D*n-z.high);
                };
                L amount=subtotal(l+1);
                need(amount>=subtotal(l));
                squareCost[0]=I(S)*amount;
                singleCost=I(S)*(amount-subtotal(l));
            }else{
                for(int j=2;j<=l+1;++j){
                    pairs=pairs*(l-j+2)/(j-1);
                    L before=(2*basic+L(t)*prefix)*D;
                    L a=max(L(0),before+L(t)*D*pairs-z.high)-max(L(0),before-z.high);
                    need(a>=repeatedPrev[j]);
                    if(j>=start){
                        singleCost+=I(many[j])*(a-repeatedPrev[j]);
                        for(int b=0;b<=chosen;b++)squareCost[b]+=I(added[b][j])*a;
                    }
                    repeatedPrev[j]=a;
                    prefix+=pairs;
                }
            }
        }
        // Ascending l is important. All children below still have
        // their next-stage values.
        for(int r=0;r<=(l>0);r++){
            const L h=r?3*(basic/2):basic;
            const L hi=h*p*p-earlier*(p-1);
            need(hi>=0 && h<=384000);
            const L lo=max(L(0),hi-deducted*p*(p-1));
            // At the stage being assessed p itself can supply the
            // distinguished prime for each future comparison.
            L mark=v.single[chosen][r][l],twice=v.repeated[chosen][r][l];
            L hit=mark-mark/p-((mark%p)>0)+twice/p;
            need(hit>=0);
            L miss=v.saving[r][l],positive=v.saving[r][l+1]+(r?0:v.saving[1][l+1]/p);
            L save=step(c,c,p,miss,positive,hit);
            if(I(lo)*D<I(den)*a){
                L left=narrow(I(den)*S/(den-lo));
                L right=I(hi)*D>=I(den)*a?c:narrow(I(den)*S/(den-hi));
                L immediate=narrow(max(I(0),I(a)*den-I(D)*hi)*S/(I(den)*(D-a)));
                save=min({save+immediate,step(left,c,p,miss,positive,hit),
                          step(right,c,p,miss,positive,hit)});
            }
            v.saving[r][l]=min(cap,save);
            for(int b=0;b<=chosen;b++)for(int kmark=1;kmark<=2;kmark++){
                const L loss=count[k/splits[b]];
                auto &x=kmark==1?v.single[b]:v.repeated[b];
                // Includes the repeats of the last prime on the newly
                // introduced divisors. Repeats are always eligible.
                L increase=L(D)*(kmark*h-loss)+L(D)*kmark*h/(p-1);
                L inc=max(L(0),increase-max(L(0),p*a-narrow(I(D)*lo/(p*(p-1)))));
                I extra=r==1?(kmark==1?singleCost:0):(kmark==2?squareCost[b]:0);
                I gross=max(I(S-scale)*inc,I(S)*inc-debit+refund[b]/(l+1));
                I local=max(I(0),gross-extra)/div;
                I later=(I(div-D)*x[r][l]*p+I(D)*((p-1)*I(x[r][l+1])+x[1][l+1]))/(I(div)*p);
                x[r][l]=narrow(min(I(cap),local+later));
            }
        }
    }
}

void evaluate(int N,int mask,const vector<int>&d){
    seen++;
    int t=int(d.size());
    need(0<t && t<=500 && d.front()==1 && d.back()==N);
    vector<L> sums(t+1);
    for(int j=0;j<t;j++) sums[j+1]=sums[j]+d[j];
    array<int,271> count{};
    for(int k=1;k<=270;k++)count[k]=count[k-1]+(N%k==0);
    int end=upper_bound(primes.begin(),primes.end(),10000,[](int a,const Entry&z){return a<z.p;})-primes.begin();
    if(!computed[t]){
        nwide++;
        for(int j=int(primes.size())-1;j>=end;j--)
            update(wide[t],primes[j],t,count,d,sums);
        computed[t]=true;
    }
    array<int,4> code={t,count[2],count[3],count[4]};
    int small=upper_bound(primes.begin(),primes.end(),2000,[](int a,const Entry&z){return a<z.p;})-primes.begin();
    if(!shelf.count(code)){
        Data x=wide[t];
        for(int j=end-1;j>=small;j--)update(x,primes[j],t,count,d,sums);
        shelf.emplace(code,x);
    }
    Data v=shelf.at(code);
    for(int b=1;b<M;b++){
        v.single[b]=v.single[0];
        v.repeated[b]=v.repeated[0];
    }
    for(int j=small-1;j>=0;j--) update(v,primes[j],t,count,d,sums);
    award=narrow(I(award)+I(v.saving[0][0])*old[(mask>>1)+1024*min(Depth,__builtin_ctz(unsigned(N)))]/(I(N)*S));
}
void generate(int next,int n,int mask,const vector<int>&d){
    auto sorted=d;
    sort(sorted.begin(),sorted.end());
    evaluate(n,mask,sorted);
    for(int j=next;j>=0;j--){
        int p=Old[j], m=n;
        auto add=d;
        while(m<=Limit/p){
            m*=p;
            for(int x:d)add.push_back(x*(m/n));
            generate(j-1,m,mask|(1<<j),add);
        }
    }
}
int main(){
    int length,kind;
    need(bool(cin>>length>>kind>>ticket>>start) && 0<length && length<=120000);
    need(kind==0 || kind==1);
    need(kind==0 && ticket==8192 && 2<=start && start<=3);
    need((ticket-1)*(ticket-1)<(L(1)<<26) && ticket*ticket>=(L(1)<<26));
    parts=bool(kind);
    for(auto&x:old)need(bool(cin>>x)&&x>0&&x<A);
    vector<L> prev;
    L prior=0; array<L,M> mask{};
    for(int i=0;i<length;i++){
        Entry z;
        need(bool(cin>>z.p>>z.a>>z.high));
        L p=z.p;
        need(p>=37 && prior<p && p<=1500000 && z.a>0 && z.a<D/2);
        need((p>750000 && z.high==0)||(z.high>=p*z.a && z.high<1000000*D));
        prior=p;
        for(int j=0;j<=H;j++)z.w[j]=j<int(prev.size())?prev[j]:D*p;
        if(p<=2000){
            int b=segment(p);
            mask[b]=max(mask[b],p*(D-z.a));
            z.highmark=mask;
            prev.push_back(p*(D-z.a));
            sort(prev.rbegin(),prev.rend());
        }
        primes.push_back(z);
    }
    generate(10,1,0,{1});
    need(seen==48366 && 0<award && award<A && prior==1499977);
    cout<<seen<<' '<<primes.size()<<' '<<prior<<' '<<nwide<<' '<<shelf.size()<<' '<<award<<'\n';
}
