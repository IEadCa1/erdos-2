// Two-coordinate concentration. The numerical search only proposes valid lower bounds.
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
constexpr int P[]={5,7,11,13,17,19,23,29,31};
constexpr int J=13, C=270, A=16,B=3, MAXP=30000;
void insist(bool ok){if(!ok)throw runtime_error("split calculation");}
L small(I x){insist(x>=0&&x<=(I(1)<<62));return L(x);}
struct Root {
    int t;
    L w;
    array<uint16_t,C+1> s;
};
vector<Root> roots;
L weights[512];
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
struct Ex{int a,b,s;};
vector<Ex> grid;
constexpr int LENGTH=60;
using Key=array<int,3*LENGTH+1>;
vector<pair<Key,L>> groups;
void group(int k,int k2){
  map<Key,L> v;
  for(const auto&r:roots){
    Key K{};
    K[0]=r.t;
    int i=1;
    for(auto p:grid){
       if(p.s>k)break;
       K[i++]=r.s[k/p.s];
       K[i++]=r.s[k2/p.s];
       K[i++]=r.s[(k/37)/p.s];
    }
    v[K]+=r.w;
  }
  groups.assign(v.begin(),v.end());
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


constexpr int N=2;
constexpr int MAXG=4096*6561;
int outside=MAXG;
int wt[LENGTH];
struct Cut {
    L a=0,b=0,best=0;
    void add(L m,L v){
        if(m>0){
            best=max(best,v);a=m;b=v;
        }else if(!m)best=max(best,v);
        else if(a>0)best=max(best,fl(I(v)*a-I(b)*m,I(a)-m));
    }
};
array<L,N> layer(int p,L A0){
    L pp=L(p)*p,P0=pp*(p-1);
    I denom=I(D-A0)*P0;
    L delta=fl(I(A0)*UNIT,D-A0);
    I sum[N]={};
    for(const auto& rec:groups){
        const Key&k=rec.first;
        int trip=1;
        for(int j=0;j<=B;j++,trip*=3)for(int i=0;i<=A;i++){
            L w=dist[i][j];if(!w)continue;
            L h=L(k[0])*trip*(1<<i);
            if((I(h)*pp-(I(k[1])*p+k[2])*(p-1))*D>=I(A0)*P0)break;
            if(I(h)*grid.size()*D<=I(A0)*(p-1))continue;
            L arrive=small(I(rec.second)*w/ONE);if(!arrive)continue;
            L surf[14][9]={},under[14][9]={},disc=-delta-1,x=0,revenue=0,count=0;
            L thin[LENGTH],lo[LENGTH],hi[LENGTH];
            L lowval[LENGTH],highval[LENGTH],vert[LENGTH]={};
            int at=0;
            for(Ex ex:grid){
                L drop=k[3*at+1],more=drop+(i+j)*k[3*at+3],second=k[3*at+2];
                I high=I(h)*pp-(I(p)*drop+second)*(p-1);
                I low=I(h)*pp-(I(p)*more+second)*(p-1);
                L upper=-fl(-high*D*UNIT,denom);
                L lower=max(L(0),fl(low*D*UNIT,denom));
                int u=ex.a,v=ex.b;
                L total=upper;
                if(u)total+=surf[u-1][v];
                if(v)total+=surf[u][v-1];
                if(u&&v)total-=surf[u-1][v-1];
                surf[u][v]=total;
                L y=lower;
                if(u)y+=under[u-1][v];
                if(v)y+=under[u][v-1];
                if(u&&v)y-=under[u-1][v-1];
                under[u][v]=y;
                lowval[at]=y-delta-1;highval[at]=total-delta;
                if(total<delta)disc+=(delta-total)/(3*ex.s);
                thin[at]=max(L(0),h-more);
                lo[at]=lower/ex.s;
                hi[at]=upper;
                ++at;
            }
            Cut c[N];
            L both[2]={};
            at=0;
            for(Ex ex:grid){
                if(at)count+=thin[at];
                if(ex.a)both[0]+=thin[at];
                if(ex.b)both[1]+=thin[at];
                x+=hi[at];revenue+=lo[at];
                if(at<20){
                    int i0=0;
                    for(Ex ab:grid){
                        if(ab.a<ex.a||ab.b<ex.b)vert[i0]+=hi[at];
                        i0++;
                    }
                }
                L missing=(ex.s>=6&&count>=32)?min({(count+1)/2,both[0],both[1]}):0;
                L mark=fl(I(D)*UNIT*missing,L(p)*(D-A0));
                L slope=delta-x+mark;
                c[0].add(slope,disc+revenue);
                if(mark&&at<20&&slope>=5*highval[0]){
                    L worst=max(L(0),vert[0]-mark);
                    L first=worst?min(L(4096),(-highval[0]*4096)/worst):4096;
                    L choices[]={4096,first,first/2,first/4};
                    L previous=0;
                    for(L r:choices){
                        if(!r||r==previous)continue;
                        previous=r;
                        I val=-I(r)*worst*outside;
                        for(int l=0;l<(int)grid.size();l++){
                            L shift=(vert[l]-mark)*r;
                            L old=(shift>0?highval[l]:lowval[l])*4096;
                            L gain=max(L(0),old)-max(L(0),old+shift);
                            val+=I(gain)*wt[l];
                        }
                        if(val>0)c[1].best=max(c[1].best,small(val/(4096LL*MAXG)));
                    }
                }
                at++;
            }
            sum[0]+=I(c[0].best)*arrive;
            sum[1]+=I(max(c[0].best,c[1].best))*arrive;
        }
    }
    array<L,N> out;
    for(int i=0;i<N;i++)out[i]=small(sum[i]/UNIT);
    return out;
}
int main(){
    for(int i=0;i<=12;i++)for(int j=0,z=1;j<=8;j++,z*=3)
        if(z*(1<<i)<=4096)grid.push_back({i,j,z*(1<<i)});
    sort(grid.begin(),grid.end(),[](Ex a,Ex b){return a.s<b.s;});
    insist(grid.size()<=LENGTH);
    cerr<<"positions "<<grid.size()<<"\n";
    for(unsigned j=0;j<grid.size();j++){
        int x=3*grid[j].s;insist(MAXG%x==0);
        wt[j]=MAXG/x;outside-=wt[j];
    }
    insist(outside>0);
    ifstream in("mixedweights.txt");
    for(auto&v:weights)insist(bool(in>>v)&&v>0&&v<ONE);
    add(8,1,1,0,{1});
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
        auto gain=layer(p,a);
        cout<<p;for(auto x:gain)cout<<' '<<x;cout<<'\n';
        advance_prime(p,a);
    }
    cerr<<"roots coprime to 6 "<<roots.size()<<"\n";
}

