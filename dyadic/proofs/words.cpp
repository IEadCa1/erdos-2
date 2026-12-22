// Lower bound on the positive-part defect when no binary word captures a divisor box.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <vector>
using namespace std;
using L=int64_t;
using I=__int128_t;
constexpr L ONE=1LL<<60, D=1000000, LIMIT=10000000000LL;
constexpr int P[]={3,5,7,11,13,17,19,23,29,31};
constexpr int J=13, C=270, A=16,B=3, MAXP=30000;
void insist(bool ok){if(!ok)throw runtime_error("split calculation");}
L small(I x){insist(x>=0&&x<=(I(1)<<62));return L(x);}
struct Root {
    int t;
    L w;
    array<uint16_t,C+1> s;
};
vector<Root> roots;
L weights[1024];
void add(int start,L n,int t,int mask,const vector<int>&ds){
    Root r{t,weights[mask]/n,{}};
    for(int d:ds)r.s[d]++;
    for(int k=1;k<=C;k++)r.s[k]+=r.s[k-1];
    roots.push_back(r);
    for(int i=start;i>=0;i--){
        int p=P[i];L a=n;
        vector<int> d=ds;
        int v=1;
        for(int j=2;a<=LIMIT/p;j++){
            a*=p;
            if(v<=C/p){
                v*=p;
                for(int z:ds)if(z*v<=C)d.push_back(z*v);
            }
            add(i-1,a,t*j,mask|(1<<i),d);
        }
    }
}
// First entries are divisor counts up to 270. The entries for k/37,
// k/p upper bound the cross exclusions and second-power exclusions.
using Key=array<int,1+9+4+4>;
vector<pair<Key,L>> groups;
void group(int k,int k2){
    map<Key,L> w;
    for(const auto&r:roots){
        Key key{};
        key[0]=r.t;
        for(int j=0;j<=8;j++)key[1+j]=r.s[k>>j];
        for(int j=0;j<4;j++){
            key[10+j]=r.s[(k/37)>>j];
            key[14+j]=r.s[k2>>j];
        }
        w[key]+=r.w;
    }
    groups.assign(w.begin(),w.end());
}
using Law=array<array<L,B+1>,A+1>;
Law dist;
void advance_prime(int p,L a){
    L den=L(p)*(D-a);
    Law next{};
    for(int i=0;i<=A;i++)for(int j=0;j<=B;j++){
        L x=dist[i][j];
        if(!x)continue;
        next[i][j]+=small(I(x)*(den-D)/den);
        L v=small(I(x)*D*(p-1)/(den*p));
        if(i<A)next[i+1][j]+=v;
        if(j<B)next[i][j+1]+=v/p;
        if(i+2<=A)next[i+2][j]+=v/(p*p);
    }
    dist=next;
}
constexpr L UNIT=1LL<<38;
L fl(I x,I y){
    insist(y>0);
    return x>=0?small(x/y):-small((-x+y-1)/y);
}
L unit(L x,int e){return fl(x,L(1)<<e);}

L layer(int p,L a){
    L pp=L(p)*p;
    L den=pp*(p-1);
    I th=I(a)*den,price=I(D-a)*den;
    I sum=0;
    for(const auto& rec:groups){
        const Key&k=rec.first;
        int t=k[0];
        L prior=(L(k[1])*p+k[14])*(p-1);
        int trip=1;
        for(int j=0;j<=B;j++,trip*=3)for(int i=0;i<=A;i++){
            L w=dist[i][j];
            if(!w)continue;
            L h=L(t)*trip*(1<<i);
            if(h*J<32||I(h)*(J+1)*D<=I(a)*(p-1))continue;
            I base=I(h)*pp-prior;
            I head=th-base*D;
            if(head<=0)break;
            I all=base-I(i+j)*k[10]*p*(p-1);
            L count=0;
            I high=base;
            L ar=fl((th-base*D)*UNIT,price);
            L br=fl((all*D-th)*UNIT,price);
            L earn=0,positive=0;
            for(int e=1;e<=J;e++){
                L drop=(e<=8?k[1+e]:0)+(e<4?(i+j)*k[10+e]:0);
                L u=e<4?k[14+e]:0;
                high+=I(h)*pp-(I(p)*(e<=8?k[1+e]:0)+u)*(p-1);
                count+=max(L(0),h-drop);
                all+=I(h)*pp-(I(p)*drop+u)*(p-1);
                I mark=(count>=32 && e>=2)?I(8)*D*((3*count+7)/8)*p*(p-1):I(0);
                L slope=fl((8*(th-D*high)+mark)*UNIT,8*price);
                L loss=fl((all*D-th)*UNIT,price);
                L intercept=positive+unit(loss,e);
                if(slope>=0){
                    earn=max(earn,intercept);
                    ar=slope;br=intercept;
                }else{
                    earn=max(earn,fl(I(intercept)*ar-I(br)*slope,I(ar)-slope));
                }
                positive+=unit(max(L(0),loss),e+1);
            }
            if(earn>0){
                L arrive=small(I(rec.second)*w/ONE);
                sum+=I(earn)*arrive;
            }
        }
    }
    return small(sum/UNIT);
}
int main(){
    ifstream in("oddweights.txt");
    for(auto&v:weights)insist(bool(in>>v)&&v>0&&v<ONE);
    add(9,1,1,0,{1});
    ifstream rates("deltas.txt");
    dist[0][0]=ONE;
    int prev=-1,prev2=-1;
    for(int p=37;p<=MAXP;p++){
        bool prime=true;
        for(int i=2;i*i<=p;i++)if(p%i==0){prime=false;break;}
        if(!prime)continue;
        L a;insist(bool(rates>>a)&&a>0&&2*a<D);
        int k=10000/p,k2=k/p;
        if(k!=prev||k2!=prev2){group(k,k2);prev=k;prev2=k2;}
        L gain=layer(p,a);
        cout<<p<<' '<<gain<<'\n';
        advance_prime(p,a);
    }
    cerr<<"odd roots "<<roots.size()<<"\n";
}
