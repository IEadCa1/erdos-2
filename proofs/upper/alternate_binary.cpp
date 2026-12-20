// Alternate lower bound on the binary margins. Directly average the
// positive-part increments for each fixed binary exponent. Only K=13000.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
using I=__int128_t;
using L=int64_t;
const int old[]={3,5,7,11,13,17,19,23,29,31};
constexpr L U=1LL<<38,P=1LL<<48,MAX=13000-1;
constexpr L target=1000000000000LL;
constexpr int power=12,limit=16;
struct Stage{int p; L a,dmin,dmax;};
vector<Stage> steps;
L eta_num=1,eta_den=1,alpha[1024],single[1024];
void ok(bool x){if(!x)throw runtime_error("bad input or interval");}
L keep(I x){ok(x>=0&&x<(I(1)<<62));return L(x);}
L lower(I a,L b){return keep(a/b);}
L upper(I a,L b){return keep((a+b-1)/b);}
L old_mass(I x,int n){
    // x has scale P*U. Both successive divisions round down.
    L v=keep((x/(P/1024))*target/(1024*I(U)*n));
    return lower(I(v)*eta_num,eta_den);
}
void compute(int n,int mask,int t){
    int cnt[352]={};
    for(int i=1;i<=351;i++)cnt[i]=cnt[i-1]+(n%i==0);
    I total=0,first=0;
    array<L,limit> dist{};
    dist[0]=P;
    for(auto st:steps){
        L p=st.p;
        array<L,limit> next{};
        int cross[power+1]={};
        L base[power+1]={};
        for(int j=0;j<=power;j++){
            int k=int((MAX>>j)/p);
            base[j]=upper(I(U)*(cnt[k]*p+cnt[k/p]),p*p);
        }
        for(int l=0;l<limit;l++){
            if(p<=351 && l)for(int j=0;j<=power;j++)
                cross[j]+=cnt[(MAX>>j)/p/steps[l-1].p];
            if(!dist[l])continue;
            L all=lower(I(U)*(1<<l)*t,p-1);
            auto load=[&](int j){
                return max(L(0),all-base[j]-upper(I(U)*cross[j],p));
            };
            L z=load(0),running=0;
            L shortfall=max(L(0),st.dmax-z);
            L conditional=0;
            for(int j=1;j<=power;j++){
                running+=load(j);
                L excess=lower(I(1000000)*max(L(0),running-shortfall),1000000-st.a);
                conditional+=excess>>(j+1);
                if(j==1)first+=I(excess)*dist[l];
            }
            total+=I(conditional)*dist[l];
            L denom=p*(U-min(z,st.dmin));
            next[l]+=lower(I(dist[l])*(denom-U),denom);
            if(l+1<limit)next[l+1]+=lower(I(dist[l])*U,denom);
        }
        dist=next;
    }
    single[mask]+=old_mass(first,n);
    alpha[mask]+=old_mass(total,n);
}
int main(int argc,char**argv){
    ok(argc==2&&stoi(argv[1])==13000);
    ifstream in("deltas.txt");
    for(int p=37;p<=7000;p+=2){
        int d=3;
        while(d*d<=p&&p%d)d+=2;
        if(d*d<=p)continue;
        L a;ok(bool(in>>a)&&a>0&&a<500000);
        steps.push_back({p,a,lower(I(U)*a,1000000),upper(I(U)*a,1000000)});
    }
    ok(steps.size()==889);
    for(int k:old)eta_num*=k-1,eta_den*=k;
    int count=0;
    for(int n=1;n<=9000000;n+=2){
        int m=n,mask=0,t=1;
        for(int i=9;i>=0;i--){
            int e=0;
            while(m%old[i]==0)m/=old[i],e++;
            t*=1+e;if(e)mask|=1<<i;
        }
        if(m==1){ok(t<=400);compute(n,mask,t);++count;}
    }
    ok(count==11575);
    for(int i=0;i<1024;i++)cout<<alpha[i]<<" "<<single[i]<<"\n";
}
