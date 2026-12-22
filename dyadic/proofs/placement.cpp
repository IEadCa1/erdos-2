// Optional search only. Pass the generated file back to the fixed integer check.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <random>
#include <map>
#include <numeric>
#include <vector>
using namespace std;
using L=int64_t;
constexpr int N=64,PR=21210;
struct Row{L price[9][N];};
vector<Row>f(PR);
struct Word{int h=0;int b=-1;};
Word words[PR];
double total[N]={};
void add(int i,double mult){
    auto [h,b]=words[i];if(b<0)return;
    for(int j=0;j<N;j++){
        int diff=(j^b)&((1<<h)-1);
        int depth=diff?__builtin_ctz(diff):h+1;
        total[j]+=mult*ldexp(f[i].price[depth][j],-60);
    }
}
void choose(int i,double beta,int a,int b){
    add(i,-1.);
    double v=*min_element(total,total+N);
    double score[N][8];
    for(int j=0;j<N;j++)for(int e=0;e<=7;e++)score[j][e]=exp(-beta*(total[j]-v+ldexp(f[i].price[e][j],-60)));
    double best=1e30;
    for(int h=a;h<=b;h++){
        int m=1<<h;
        for(int d=0;d<m;d++){
            double cost=0;
            for(int j=0;j<N;j++){
                int z=(d^j)&(m-1);
                cost+=score[j][z?__builtin_ctz(z):h+1];
            }
            if(cost<best)best=cost,words[i]={h,d};
        }
    }
    add(i,1.);
}
int main(){
    ifstream in("profiles.bin",ios::binary);
    in.read((char*)f.data(),f.size()*sizeof(Row));
    if(!in)return 1;
    ifstream wt("old.txt");
    for(double&v:total){wt>>v;v=-ldexp(v,-60);}
    vector<int> pri(PR);iota(pri.begin(),pri.end(),0);mt19937 rng(23);
    double best=-100;
    for(double beta:{60.,200.,400.,600.,600.,600.,600.}){
        if(beta>60)shuffle(pri.begin(),pri.end(),rng);
        for(int v:pri)choose(v,beta,5,6);
        double low=*min_element(total,total+N);
        map<int,int> w;for(auto x:words)w[x.h]++;
        cout<<beta<<" min "<<low<<" mean "<<accumulate(total,total+N,0.)/N<<" max "<<*max_element(total,total+N);
        for(auto [j,i]:w){cout<<" k"<<j<<"="<<i;}cout<<endl;
        if(low>best){
            best=low;
            ofstream f("proposal.txt");
            for(auto x:words)f<<x.h<<" "<<x.b<<'\n';
        }
    }
}
