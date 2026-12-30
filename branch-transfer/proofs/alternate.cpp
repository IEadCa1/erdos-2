// Extra output interface for Zhou's complementary discount recurrence.
// The original, unused main is renamed. No evaluation from tower.cpp is used.
#define main upstream_discount_main
#include "../../dyadic/proofs/discount.cpp"
#undef main

namespace comparison {
constexpr int DEPTH=28;
constexpr L SCALE=100000000000LL;
constexpr L ROOT_BOUND=250000000000000LL;
I sub[1024][DEPTH+1], gain[1024][DEPTH+1];
void tabulate(int start,L n,int h,int supp,U oldmask,const vector<int>& ds){
    ++visits;
    L mass=density/n;
    U m=oldmask;
    L exc=0;
    for(int e=0;e<=DEPTH;++e){
        if(e && e<=8)m|=bit[1<<e];
        if((1<<e)<=B)for(int d:ds)if(d<=(B>>e))exc+=coef[d<<e];
        int t=h*(e+1);
        L dsc=base_value(t,m)+exc;
        test(dsc>=0);
        I linear=I(below?grid.upper_slope:grid.lower_slope)*t;
        I value=max(I(0),linear-dsc);
        gain[supp][e]+=value*mass;
        if(below)sub[supp][e]+=(linear-value)*mass;
    }
    for(int j=start;j<11;++j){
        int p=small[j],v=1;L z=n;U w=oldmask;
        vector<int> a=ds;
        for(int r=1;z<=ROOT_BOUND/p;r++){
            z*=p;
            if(v<=B/p){
                v*=p; w|=bit[v];
                for(int d:ds)if(d<=B/v)a.push_back(v*d);
            }
            tabulate(j+1,z,h*(r+1),supp|(1<<(j-1)),w,a);
        }
    }
}
void run(){
    init();cutoffs();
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
    ifstream f("density.txt");
    test(bool(f>>density)&&density>0&&density<DEN);
    for(int d=1;d<=B;d++)for(const auto&q:P){
        if(d*q.p>=K)break;
        coef[d]+=zq(I(D0)*S,q.den*q.p);
        if(L(d)*q.p*q.p<K)coef[d]+=zq(I(D0)*S,q.den*q.p*q.p);
        for(const auto&r:P){
            if(r.p>=q.p||L(d)*q.p*r.p>=K)break;
            coef[d]+=zq(I(D0)*D0*S,r.den*r.p*q.den*q.p);
        }
    }
    tabulate(1,1,1,0,0,{1});
    L slope=below?high(I(grid.upper_slope)*SCALE,S):low(I(grid.lower_slope)*SCALE,S);
    cout<<visits<<' '<<SCALE<<' '<<slope<<' '<<DEPTH<<' '<<(!below)<<' '<<states<<'\n';
    for(int i=0;i<1024;++i){
        for(I v:gain[i])cout<<reverse_q(I(reverse_q(v,DEN))*SCALE,S)<<' ';
        if(below)for(I v:sub[i])cout<<low(I(low(v,DEN))*SCALE,S)<<' ';
        cout<<'\n';
    }
}
}
int main(int argc,char**argv){
    test(argc==2);K=stoi(argv[1]);test(10001<=K&&K<=13000);
    comparison::run();
    return 0;
}
