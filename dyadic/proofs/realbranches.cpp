// Simultaneous lower prices on all 64 real binary branches of the scalar obstruction.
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
constexpr int J=13, C=270, A=16,B=3, MAXP=239999;
void insist(bool ok){if(!ok)throw runtime_error("split calculation");}
L small(I x){insist(x>=0&&x<=(I(1)<<62));return L(x);}
struct Root {
    int t;
    int m;L n;
    array<uint16_t,C+1> s;
};
vector<Root> roots;
constexpr int SIZE=64;
using Bundle=array<L,SIZE>;
Bundle weights[1024],survival;
void add(int start,L n,int t,int mask,const vector<int>&ds){
    Root r{t,mask,n,{}};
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
using Key=array<int,1+9+4+8>;
vector<pair<Key,Bundle>> groups;
void group(int k,int k2){
    map<Key,Bundle> w;
    for(const auto&r:roots){
        Key key{};
        key[0]=r.t;
        for(int j=0;j<=8;j++)key[1+j]=r.s[k>>j];
        for(int j=0;j<4;j++){
            key[10+j]=r.s[k2>>j];
            
        }
        for(int z=1;z<=k/37;z++)key[14+z]=r.s[z];
        auto &row=w[key];for(int j=0;j<SIZE;++j)row[j]+=weights[r.m][j]/r.n;
    }
    groups.assign(w.begin(),w.end());
}
// Lower bound by Jensen on histories with a given divisor multiplier.
constexpr int DEP=8;
using Law=array<array<L,B+1>,A+1>;
Law dist,above;
vector<pair<int,Law>> hitlaw;
L divide(I x,L den,bool up){
   insist(den>0&&x>=0);
   return small((x+(up?den-1:0))/den);
}
void advance_prime(int p,L a){
    L den=L(p)*(D-a);
    auto advance=[&](Law&old,bool up,bool onlyHit){
        Law next{};
        for(int i=0;i<=A;++i)for(int j=0;j<=B;++j){
            L x=old[i][j];if(!x)continue;
            if(!onlyHit)next[i][j]+=divide(I(x)*(den-D),den,up);
            L v=divide(I(x)*D*(p-1),den*p,up);
            if(i<A)next[i+1][j]+=v;
            if(j<B)next[i][j+1]+=divide(v,p,up);
            if(i+2<=A)next[i+2][j]+=divide(v,L(p)*p,up);
        }
        old=next;
    };
    if(p<=270){
        for(auto& [r,w]:hitlaw){advance(w,true,false);} if(p<=100){
        hitlaw.emplace_back(p,above);
        advance(hitlaw.back().second,true,true);
        advance(above,true,false); }
    }
    advance(dist,false,false);
}
using Result=array<Bundle,DEP+1>;
Result layer(int p,L a){
    L pp=L(p)*p,P0=pp*(p-1);
    I th=I(a)*P0,denom=I(D-a)*P0;
    I sums[DEP+1][SIZE]={};
    int k0=10000/p;
    if(!k0){pp=1;P0=p-1;th=I(a)*P0;denom=I(D-a)*P0;}
    for(const auto& [k,weight]:groups){
        int t=k[0];
        L sub[DEP+1]={};int hit[18][DEP+1]={};
        int c=0;
        for(auto& [r,w]:hitlaw){
            if(r>k0)break;
            insist(c<18);
            for(int e=0;e<=DEP;e++){
                hit[c][e]=(e?hit[c][e-1]:0)+k[14+((k0/r)>>e)];
            }
            c++;
        }
        for(int e=0;e<=DEP;e++){
            sub[e]=(e?sub[e-1]:0)+(p*L(e<=8?k[1+e]:0)+(e<4?k[10+e]:0))*(p-1);
        }
        I amount[DEP+1]={};
        for(int j=0,trip=1;j<=B;++j,trip*=3)for(int i=0;i<=A;++i){
            L w=dist[i][j];
            if(!w)continue;
            L h=L(t)*trip*(1<<i);
            if(I(h)*(DEP+1)*D<=I(a)*(p-1))continue;
            I step=I(h)*pp*D;
            for(int e=0;e<=DEP;e++){
                I charge=(e+1)*step-th-I(D)*sub[e];
                if(charge<=0)continue;
                I loss=0;
                for(int r=0;r<c;r++)loss+=I(hit[r][e])*hitlaw[r].second[i][j];
                I gross=I(w)*charge-loss*(p-1)*p*D;
                if(gross>0)amount[e]+=gross/denom;
            }
        }
        for(int e=0;e<=DEP;e++){
            if(!amount[e])continue;
            for(int r=0;r<SIZE;r++)sums[e][r]+=amount[e]*weight[r]/ONE;
        }
    }
    Result out;
    for(int e=0;e<=DEP;++e)for(int r=0;r<SIZE;r++)out[e][r]=small(sums[e][r]);
    return out;
}
int main(int argc,char**argv){
    insist(argc==2);
    ifstream in(argv[1]);
    for(auto&v:survival)insist(bool(in>>v)&&v>0&&v<ONE);
    for(auto&row:weights)for(auto&v:row)insist(bool(in>>v)&&v>0&&v<ONE);
    ifstream labels("centres.txt");
    I total[SIZE]={};
    int used=0;
#ifdef MAKE_TABLE
    ofstream out("profiles.bin",ios::binary);
#endif
    add(9,1,1,0,{1});
    ifstream rates("deltas.txt");
    above[0][0]=dist[0][0]=ONE;
    int prev=-1,prev2=-1;
    for(int p=37;p<=MAXP;p++){
        bool prime=true;
        for(int i=2;i*i<=p;i++)if(p%i==0){prime=false;break;}
        if(!prime)continue;
        L a;insist(bool(rates>>a)&&a>0&&2*a<D);
        int k=10000/p,k2=k/p;
        if(k!=prev||k2!=prev2){group(k,k2);prev=k;prev2=k2;}
        auto gain=layer(p,a);
#ifdef MAKE_TABLE
        out.write((const char*)&gain,sizeof(gain));
#endif
        int len,word;
        insist(bool(labels>>len>>word)&&(len==5||len==6)&&word>=0&&word<(1<<len));
        for(int b=0;b<SIZE;b++){
            int x=(b^word)&((1<<len)-1);
            int t=x?__builtin_ctz(unsigned(x)):len+1;
            total[b]+=gain[t][b];
        }
        used++;
        advance_prime(p,a);
    }
    insist(used==21210&&roots.size()==116780);
    for(int i=0;i<SIZE;i++)cout<<i<<' '<<small(total[i])<<' '<<survival[i]<<'\n';
}
