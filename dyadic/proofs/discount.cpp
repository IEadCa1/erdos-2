/* Complementary finite calculation with concave discount tables. */
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <memory>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
using L=int64_t; using U=uint64_t; using I=__int128_t;
constexpr int H=12000, R=239999, MAXP=113;
constexpr int B=360;
constexpr L S=L(1)<<39, D0=1000000;
constexpr L NMAX=10000000000000LL;
int K; vector<int> ps,small;
#define test(x) do{if(!(x))throw runtime_error(to_string(__LINE__));}while(0)
inline L narrow(I x){
    test(x>=numeric_limits<L>::min()&&x<=numeric_limits<L>::max()); return L(x);
}
inline L low(I a,L b){test(b>0);return narrow(a>=0?a/b:-1-((-1-a)/b));}
inline L high(I a,L b){return -low(-a,b);}
inline L pos(L a){return max(a,L(0));}
struct Prime{
    int p,k;
    L a,den,den2;
    Prime(int p,int a):p(p),k((K-1)/p),a(a),den(D0-a),den2(L(p)*p*(p-1)){}
};
vector<Prime>P;
int relevant[H+1];
U mask_req[B+1],prefix[B+1],lower_prime[B+1],bit[B+1];
vector<pair<int,U>> powers;
// A bit for every relevant prime power. A high bit always means impossible.
void init(){
    ifstream f("deltas.txt");
    int v;
    for(int p=2;p<=R;p++){
        bool prime=true;
        for(int d=2;d*d<=p;d++)if(p%d==0){prime=false;break;}
        if(!prime)continue;
        if(p<=MAXP)ps.push_back(p);
        if(p<37){small.push_back(p);continue;}
        test(bool(f>>v)&&v>0&&v<500000);
        P.emplace_back(p,v);
    }
    test(P.size()==21210 && (K-1)/37<=B && MAXP==113);
    for(int p:ps)for(int j=p;j<=B;j*=p)powers.push_back({j,U(p)});
    sort(powers.begin(),powers.end());
    test(powers.size()<63);
    for(int k=0;k<=B;k++){
      prefix[k]=lower_prime[k]=0;
      for(int j=0;j<int(powers.size());j++){
        int pe=powers[j].first;
        if(pe<=k)prefix[k]|=U(1)<<j;
        if(int(powers[j].second)<k)lower_prime[k]|=U(1)<<j;
        if(pe==k)bit[k]=U(1)<<j;
      }
      if(!k)continue;
      int t=k; U req=0;
      for(int p:ps){int x=1;while(t%p==0)t/=p,x*=p;if(x>1)req|=bit[x];}
      if(t>1)req=U(1)<<63;
      mask_req[k]=req;
    }
}
// For a fixed divisor count, move larger exponents to smaller primes.
// This can only increase every small-divisor count.
void partition_max(int i,int h,int ceiling, const vector<int>&divs,array<int,B+1>&mx){
    if(h==1){
        int a[B+1]={};
        for(int d:divs)++a[d];
        for(int d=1;d<=B;d++){a[d]+=a[d-1];mx[d]=max(mx[d],a[d]);}
        return;
    }
    for(int e=2;e<=min(h,ceiling);e++)if(h%e==0){
        vector<int> temp;
        int c=1;
        for(int j=0;j<e&&c<=B;j++,c*=ps[i])
            for(int d:divs)if(d*c<=B)temp.push_back(d*c);
        partition_max(i+1,h/e,e,temp,mx);
    }
}
// If k > relevant[h], only the affine update is possible. The mask
// loses bits (never gains old bits) along every future history.
void cutoffs(){
    for(int h=H;h>=1;h--){
        array<int,B+1> mx;
        if(h<=400){mx.fill(0);partition_max(0,h,h,{1},mx);}
        else for(int d=0;d<=B;d++)mx[d]=d;
        int m=h==H?1:relevant[h+1];
        for(auto&prime:P){
           int p=prime.p,k=prime.k;
           if(!k)break;
           if(k<=m&&h!=H)break;
           I z=I(h)*p*p-I(p-1)*(mx[k]*p+mx[k/p]);
           if(z*D0<I(prime.a)*prime.den2){
             test(h<H);
             m=k;break;
           }
        }
        relevant[h]=m;
    }
}
// Z = Lambda h - E - V. The residual lies between zero and the
// sum of the affine intercepts. A lower bound for Z gives an upper V.
#ifdef UPPER_PRICE
constexpr bool below=true;
#else
constexpr bool below=false;
#endif
inline L zq(I x,L d){return below?low(x,d):high(x,d);}
inline L reverse_q(I x,L d){return below?high(x,d):low(x,d);}
struct Grid{
    static constexpr int BASE=1536,MAXH=BASE*128;
    vector<int> x;
    vector<L> table,temp;
    L upper_slope=0,lower_slope=0,limit=0;
    Grid(){
        for(int i=0;i<BASE;i++)x.push_back(i);
        for(int v=1;v<=64;v*=2)for(int i=BASE;i<2*BASE;i++)x.push_back(i*v);
        table.resize(x.size());temp.resize(x.size());
    }
    L rate()const{return below?lower_slope:upper_slope;}
    L val(int h)const{
        if(h>=MAXH)return limit; // MAXH > (p-1)delta for every p.
        if(h<2*BASE)return table[h];
        int a=31-__builtin_clz(h/BASE);
        int pos=a*BASE+(h>>a);
        int gap=1<<a,r=h%gap;
        L y=table[pos],z=pos+1==int(x.size())?limit:table[pos+1];
        if(below)return y+low(I(r)*(z-y),gap);
        return min(limit,high(I(y)*h,h-r));
    }
    L eval(int h,const Prime&q)const{
        int p=q.p;
        L base=val(h),hit=below?0:limit;
        for(int d=7;d>=2;d--){
            L t=val(h*d);
            hit=t+zq(I(hit)-t,p);
        }
        L A=zq(I(hit)-base,p);
        L full=base+zq(I(D0)*A+I(q.a)*S,q.den);
        if(h*D0>=q.a*(p-1))return full;
        L Z=zq(I(S)*h,p-1),shadow=zq(I(rate())*h,p-1);
        L partial=base+zq(I(D0)*(Z+shadow),q.den)
                     +zq(I(p-1)*(A-shadow),p-1-h);
        return min(full,partial);
    }
    void step(const Prime&q){
        for(int j=1;j<int(x.size());j++)temp[j]=max(L(0),eval(x[j],q));
        lower_slope+=low(I(lower_slope+S)*D0,q.den*(q.p-1));
        upper_slope+=high(I(upper_slope+S)*D0,q.den*(q.p-1));
        limit+=zq(I(S)*q.a,q.den);
        table.swap(temp);
    }
};

// Large h: enumerate all bit masks compatible with the order of
// powers. Small h: generate only combinations whose unclipped
// exponent factors divide h. Hash collisions are resolved by full keys.
struct Dict {
    U mask=0;vector<U> words;
    vector<int> ids;size_t mod=0;
    size_t hash(U x)const{
        x^=x>>29;x*=0x9e3779b97f4a7c15ULL;
        x^=x>>34;x*=0xd6e8feb86659fd93ULL;
        return (x^(x>>31))&mod;
    }
    int index(U word)const{
        U x=word&mask;
        if(!x)return 0;
        size_t i=hash(x);
        while(true){
            int t=ids[i];test(t>=0);
            if(words[t]==x)return t;
            i=(i+1)&mod;
        }
    }
    vector<vector<U>> choices;
    void dense(int i,U x) {
        if(i==int(choices.size())){words.push_back(x);return;}
        for(U z:choices[i])dense(i+1,x|z);
    }
    void sparse(int i,int left,U x){
        words.push_back(x);
        for(int j=i;j<int(choices.size());j++){
            auto&v=choices[j];
            for(int d=2;d<=left;d++)if((left%d)==0){
                U n=v[min(d,int(v.size()))-1];
                sparse(j+1,left/d,x|n);
            }
        }
    }
    Dict(int h,U mask):mask(mask){
        for(int p:ps){
            if(!(bit[p]&mask))continue;
            vector<U>v{0};
            for(int x=p;x<=B&&(bit[x]&mask);x*=p)v.push_back(v.back()|bit[x]);
            choices.emplace_back(move(v));
        }
        if(h>=140){
            size_t n=1;for(auto&r:choices)n*=r.size();
            test(n<=50000);words.reserve(n);
            dense(0,0);
        }else{
            sparse(0,h,0);sort(words.begin(),words.end());
            words.erase(unique(words.begin(),words.end()),words.end());
        }
        test(words.front()==0);
        size_t n=2;
        while(n<words.size()*2)n*=2;
        mod=n-1;ids.assign(n,-1);
        for(int j=0;j<int(words.size());j++){
            auto i=hash(words[j]);while(ids[i]>=0)i=(i+1)&mod;ids[i]=j;
        }
    }
};
struct Level {
    shared_ptr<Dict> dict; vector<L> val{0};
    inline L get(U m)const{return !dict?val[0]:val[dict->index(m)];}
};
Level layer[H+1];
map<U,shared_ptr<Dict>> denseMap;

long long states=0;
L crossAt[B+1];

struct Calculator {
    int h,k,p;
    const Prime &q;
    const Grid& grid;
    Calculator(int h,const Prime&prime,const Grid&g):h(h),k(prime.k),p(prime.p),q(prime),grid(g){}
    L eval(U m)const{
        L miss=layer[h].get(m),hit=below?0:grid.limit;
        U shifted=m|(p<=MAXP?bit[p]:0);
        for(int d=8;d>=2;--d){
            L v=d*h>H?grid.val(d*h):layer[d*h].get(shifted);
            hit=v+zq(I(hit)-v,p);
        }
        L A=zq(I(hit)-miss,p);
        L full=miss+zq(I(D0)*A+I(q.a)*S,q.den);
        if(k>relevant[h])return full;
        int one=0,two=0;
        for(int b=1;b<=k;b++)if((m&mask_req[b])==mask_req[b]){
            one++;if(b<=k/p)two++;
        }
        L x=L(h)*p*p-(p-1)*(L(one)*p+two);
        if(x<0)return 0; // unreachable profile
        if(I(x)*D0>=I(q.a)*q.den2)return full;
        L portion=zq(I(grid.rate())*h,p-1);
        for(int i=1;i<=k/37;i++)if((m&mask_req[i])==mask_req[i])portion-=crossAt[i];
        L Z=zq(I(x)*S,q.den2);
        L partial=miss+zq(I(D0)*(Z+portion),q.den)
                      +zq(I(q.den2)*(A-portion),q.den2-x);
        return max(L(0),min(full,partial));
    }
};

void backward(const Prime&q,const Grid&g){
    int p=q.p,k=q.k;
    fill(begin(crossAt),end(crossAt),0);
    if(k>=37)for(auto &r:P) {
        if(r.p<=p)continue;
        if(r.p>k)break;
        for(int d=1;d<=k/r.p;d++)crossAt[d]+=reverse_q(I(D0)*S,L(p)*r.p*r.den);
    }
    for(int h=1;h<=H;h++){
        int a=min(k,relevant[h]);
        U mask=prefix[a]&lower_prime[min(p,B)];
        auto& st=layer[h];
        Calculator f(h,q,g);
        if(mask==0){test(!st.dict);st.val[0]=f.eval(0);states++;continue;}
        shared_ptr<Dict> dict;
        if(st.dict&&st.dict->mask==mask)dict=st.dict;
        else if(h>=140){
           auto&ptr=denseMap[mask];if(!ptr)ptr=make_shared<Dict>(h,mask);
           dict=ptr;
        }else dict=make_shared<Dict>(h,mask);
        int len=dict->words.size();
        vector<L> v(len);
        for(int i=0;i<len;i++)v[i]=f.eval(dict->words[i]);
        states+=len;
        st.dict=move(dict);
        st.val.swap(v);
    }
}
constexpr L DEN=1LL<<60;
L wm[2048],coef[B+1],density;
I discount=0,odd_discount=0,odd_lower=0,amount[2][1024]={};
Grid grid;
long long visits=0;
L base_value(int h,U mask){return h>H?grid.val(h):layer[h].get(mask);}
bool filters=false;
constexpr int TOP=64;
struct Axis{int t,p,j,expo,other;};
vector<Axis> axes;
I costs[TOP+1][11];
int powers_table[TOP+1][11],history[11];
void descriptors(){
    for(int t=2;t<=TOP;t++){
        int z=t;
        for(int j=0;j<11;j++){
            while(z%small[j]==0){powers_table[t][j]++;z/=small[j];}
        }
        if(z!=1)continue;
        for(int i=0;i<11;i++)if(powers_table[t][i]){
            int other=t;while(other%small[i]==0)other/=small[i];
            axes.push_back({t,small[i],i,powers_table[t][i],other});
        }
    }
}
void collect(int signature,L n,int h,L loss){
    L v=pos(narrow(I(below?grid.upper_slope:grid.lower_slope)*h-loss));
    if(!v)return;
    for(const auto&d:axes){
        if(below?(history[d.j]!=d.expo-1):(history[d.j]<d.expo))continue;
        if(n%d.other)continue;
        L num=1,den=1;
        for(int j=0;j<11;j++){
            int a=powers_table[d.other][j];
            if(a)num*=history[j]+1-a,den*=history[j]+1;
        }
        test(num>0&&num<=den&&den<=h);
        I fee=I(den)*n*(below?d.p-1:1);
        I base=I(v)*(wm[signature|(1<<d.j)]+(below?1:0));
        costs[d.t][d.j]+=((base+(below?fee-1:0))/fee)*num;
    }
}

void visit(int j,L n,int h,int signature,U mask,const vector<int>&divs,int e){
    if(j==11){
        visits++;
        L w=density/n;
        if(below&&e){
            U word=mask;
            if(e<=8)word^=bit[1<<e];
            int b=h/(e+1)*e;
            L ex=0;
            for(int d:divs)if(e>8||(d&-d)<(1<<e))ex+=coef[d];
            L upper=pos(narrow(I(grid.upper_slope)*b-base_value(b,word)-ex));
            amount[e>1][signature>>1]+=I(w)*upper;
        }
        L ex=0;
        for(int d:divs)ex+=coef[d];
        L deduction=base_value(h,mask)+ex;
        test(deduction>=0);
        if(filters)collect(signature,n,h,deduction);
        if(below){
            discount+=I(wm[signature]/n)*deduction;
            if(!e)odd_discount+=I(w)*deduction;
        }else{
            L lower=pos(narrow(I(grid.lower_slope)*h-deduction));
            if(e)amount[e>1][signature>>1]+=I(w)*lower;
            else odd_lower+=I(w)*lower;
        }
        return;
    }
    int p=small[j];
    history[j]=0;
    visit(j+1,n,h,signature,mask,divs,e);
    vector<int> v=divs;int z=1;
    for(int t=1;n<=NMAX/p;t++){
        history[j]=t;n*=p;
        if(z<=B/p){
            z*=p;mask|=bit[z];
            for(int u:divs)if(u*z<=B)v.push_back(u*z);
        }
        visit(j+1,n,h*(t+1),signature|(1<<j),mask,v,j?e:t);
    }
}
int main(int argc,char**argv){
    filters=argc==2 && string(argv[1])=="--filters";
    test(argc==1||filters);
    K=filters?10001:12900;init();cutoffs();
    if(filters)descriptors();
    bool first=true;
    for(int i=int(P.size())-1;i>=0;i--){
        const Prime&q=P[i];
        if(q.k){
            if(first){
                for(int h=1;h<=H;h++)layer[h].val[0]=grid.val(h);
                first=false;
            }
            backward(q,grid);
        }
        grid.step(q);
    }
    ifstream in("wts.txt");
    test(bool(in>>density)&&density>0&&density<DEN);
    for(auto& x:wm)test(bool(in>>x)&&x>0&&x<DEN);
    for(int d=1;d<=B;d++)for(const auto&q:P){
        if(d*q.p>=K)break;
        coef[d]+=zq(I(D0)*S,q.den*q.p);
        if(L(d)*q.p*q.p<K)coef[d]+=zq(I(D0)*S,q.den*q.p*q.p);
        for(const auto&r:P){
            if(r.p>=q.p||L(d)*q.p*r.p>=K)break;
            coef[d]+=zq(I(D0)*D0*S,r.den*r.p*q.den*q.p);
        }
    }
    visit(0,1,1,0,0,{1},0);
    cout<<visits<<' '<<states<<' '<<S<<' '<<grid.lower_slope<<' '<<grid.upper_slope<<' '
        <<low(discount,DEN)<<' '<<low(odd_discount,DEN)<<' '<<low(odd_lower,DEN)<<'\n';
    for(int i=0;i<1024;i++)cout<<reverse_q(amount[0][i],DEN)<<' '<<reverse_q(amount[1][i],DEN)<<'\n';
    for(const auto& a:axes)cout<<a.t<<' '<<a.p<<' '<<reverse_q(costs[a.t][a.j],DEN)<<'\n';
}
