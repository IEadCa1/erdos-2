// Cut a pointed 24-dimensional cone by the 120 inequalities at mod 420.
// The minimal sets omitted from the tight rows of a fixed old ray
// identify precisely its neighbors on the current base polytope.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
using namespace std;
constexpr int N=24, M=120, D=N+M;
using L=int64_t;
using Wide=__int128_t;
using U=uint64_t;
using Row=array<L,N>;
using Mask=array<U,3>;
constexpr L Cap=1000000000;
#define guard(x) do{if(!(x))throw runtime_error("cone check line "+to_string(__LINE__));}while(0)

void setbit(Mask& a,int i){a[i/64]|=U(1)<<(i%64);}
Mask meet(const Mask& a,const Mask& b){
    return {a[0]&b[0],a[1]&b[1],a[2]&b[2]};
}
Mask omit(const Mask& a,const Mask& b){
    return {a[0]&~b[0],a[1]&~b[1],a[2]&~b[2]};
}
int size_of(const Mask& a){
    return __builtin_popcountll(a[0])+__builtin_popcountll(a[1])+__builtin_popcountll(a[2]);
}
bool subset(const Mask& a,const Mask& b){
    return ((a[0]&~b[0])|(a[1]&~b[1])|(a[2]&~b[2]))==0;
}
struct Step{
    int idx,priority;
    Row row;
    vector<pair<int,L>> coeff;
    L operator()(const Row& a)const{
        L z=0;
        for(auto [i,t]:coeff)z+=t*a[i];
        return z;
    }
};
Row intersect(const Row& a,const Row& b,L x,L y){
    guard((x<0&&y>0)||(x>0&&y<0));
    array<Wide,N> v;
    L aa=y<0?-y:y,bb=x<0?-x:x;
    Wide g=0;
    for(int i=0;i<N;i++){
        Wide h=v[i]=Wide(aa)*a[i]+Wide(bb)*b[i];
        while(h){Wide r=g%h;g=h;h=r;}
    }
    guard(g>0);
    Row p;
    for(int i=0;i<N;i++){
        Wide h=v[i]/g;
        guard(0<=h && h<=Cap);
        p[i]=L(h);
    }
    return p;
}
int run(){
    vector<Step> steps;
    for(int i=0;i<M;i++){
        Step s;s.idx=i;
        guard(bool(cin>>s.priority));
        for(int t=0;t<N;t++){
            L a;
            guard(bool(cin>>a)&& -64<=a&&a<=64);
            if(a)s.coeff.emplace_back(t,a);
            s.row[t]=a;
        }
        steps.push_back(s);
    }
    string junk;
    guard(!(cin>>junk)&&cin.eof());
    vector<Mask> tight;
    vector<Row> rays;
    for(int i=0;i<N;i++){
        Row v{};v[i]=1;
        Mask m{};
        for(int j=0;j<N;j++)if(i!=j)setbit(m,j);
        rays.push_back(v);
        tight.push_back(m);
    }
    for(int k=0;k<M;k++){
        int n=int(rays.size());
        guard(n>0&&n<100000);
        int first=steps.front().priority;
        for(auto& e:steps)first=min(first,e.priority);
        L best=-1;
        int use=-1;
        for(int i=0;i<int(steps.size());i++){
            if(steps[i].priority!=first)continue;
            L p=0,q=0;
            for(auto& v:rays){L t=steps[i](v);p+=t>0;q+=t<0;}
            L y=p*q*(n+1)+q;
            if(best<0||y<best){best=y;use=i;}
        }
        guard(use>=0);
        auto step=steps[use];
        steps.erase(steps.begin()+use);
        vector<L> val;
        vector<int> p,q;
        vector<Mask> next;
        vector<Row> face;
        for(int i=0;i<n;i++){
            L t=step(rays[i]);
            val.push_back(t);
            if(t<0)q.push_back(i);
            else {
                Mask m=tight[i];
                if(!t)setbit(m,k+N);else p.push_back(i);
                next.push_back(m);face.push_back(rays[i]);
            }
        }
        if(q.size()>p.size())q.swap(p);
        vector<vector<int>> buckets(D+1);
        vector<Mask> minimal;
        for(int i:q){
            const auto& u=tight[i];
            int maxi=size_of(u)-(N-2);
            guard(maxi>0 && maxi<=D);
            int upto=0;
            for(int b=1;b<=maxi;b++)buckets[b].clear();
            for(int j=0;j<n;j++)if(i!=j){
                int z=size_of(omit(u,tight[j]));
                guard(z>0);
                if(z<=maxi){
                    buckets[z].push_back(j);
                    if(val[j]&&((val[j]>0)!=(val[i]>0)))upto=max(upto,z);
                }
            }
            minimal.clear();
            for(int b=1;b<=upto;b++)for(int j:buckets[b]){
                Mask d=omit(u,tight[j]);
                bool covered=false;
                for(auto& a:minimal)if(subset(a,d)){covered=true;break;}
                if(covered)continue;
                minimal.push_back(d);
                if(!val[j]||((val[j]>0)==(val[i]>0)))continue;
                auto v=intersect(rays[i],rays[j],val[i],val[j]);
                guard(step(v)==0);
                auto m=meet(u,tight[j]);
                setbit(m,N+k);
                next.push_back(m);face.push_back(v);
            }
        }
        cerr<<k<<" "<<step.idx<<" "<<face.size()<<" "<<p.size()<<" "<<q.size()<<'\n';
        face.swap(rays);next.swap(tight);
    }
    sort(rays.begin(),rays.end());
    guard(adjacent_find(rays.begin(),rays.end())==rays.end());
    for(auto& v:rays){
        for(int j=0;j<N;j++)cout<<v[j]<<(j+1==N?'\n':' ');
    }
    return 0;
}
int main(){
    try{return run();}
    catch(const exception& e){cerr<<e.what()<<'\n';return 1;}
}
