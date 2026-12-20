// Lower values for the initial miss and the change upon a 37-hit.
// See BARRIER.md section 10. All masses and values use integer endpoints.
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <algorithm>
#include <limits>
#include <vector>
#include <unordered_map>
#include <stdexcept>
using namespace std;
using L=int64_t;
using I=__int128_t;
const int P[]={2,3,5,7,11,13,17,19,23,29,31};
const int LIM=239999,END=500,CAP=6000,TMAX=8192,GRID=96,MAX2=11,MAX3=2;
const L MAX_N=1000000000000LL, EXACT=100000000LL;
const L UNIT=L(1)<<42,S=L(1)<<60,D=1000000;
L plus_w[2048],minus_w[2048];
L late[CAP+1],base[TMAX+1],later[CAP+1],miss[TMAX+1];
I Vlow=0,Blow=0,Plow=0,Alow=0;
struct Layer{L q,d;};
vector<Layer> rows;
void check(bool cond){if(!cond)throw runtime_error("pressure arithmetic check failed");}
L narrow(I n){
    check(-(I(1)<<62)<n && n<(I(1)<<62));return L(n);
}
L down(I n,I den){
    check(den>0);
    return narrow(n>=0?n/den:-1-((-1-n)/den));
}
L upper(I n,I den){return -down(-n,den);}
void setup(){
    ifstream f("pressure.txt");
    for(int i=0;i<2048;i++){
        check(bool(f>>plus_w[i]>>minus_w[i]));
        check(plus_w[i]>0 && plus_w[i]<=minus_w[i] && minus_w[i]<=S);
    }
    for(int q=37;q<=LIM;q++){
        bool prime=true;
        for(int n=2;n*n<=q;n++)if(q%n==0)prime=false;
        if(!prime)continue;
        int d;check(bool(f>>d)&&d>0&&d<D/2);
        if(q==37){check(d==65000);continue;}
        rows.push_back({q,d});
    }
    check(rows.size()==21209);
    // Later layers see no cross exclusions involving the prime 37.
    // Store the two truncated expected sums on the divisor-count grid.
    for(auto it=rows.rbegin();it!=rows.rend();it++){
       auto [q,d]=*it;if(q<=END)break;
       L k=10000/q,den=q*(q-1);
       for(int h=1;h<=CAP;h++){
           L y=h*q,x=y-min(k,L(h))*(q-1);
           L g=max(L(0),y-max(L(0),upper(I(d)*den,D)-x));
           L r=min(x,down(I(d)*den,D));
           L reward=down(I(g)*D*UNIT,I(den)*(D-d));
           L a=late[h],b=late[min(CAP,2*h)],c=late[min(CAP,3*h)];
           I delta=I(q-1)*(b-a)+c-a;
           late[h]=narrow(I(a)+reward+down(I(den)*delta,I(den-r)*q*q));
           L g0=max(L(0),x-upper(I(d)*den,D));
           L lost=down(I(g0)*D*UNIT,I(den)*(D-d));
           L a0=later[h],b0=later[min(CAP,2*h)],c0=later[min(CAP,3*h)];
           I alt=I(q-1)*(b0-a0)+c0-a0;
           later[h]=narrow(I(a0)+lost+down(I(den)*alt,I(den-r)*q*q));
           check(late[h]>=0 && later[h]>=0);
       }
    }
}
// Signed price uses only a lower bound for the increment. At early
// layers track counts of positive depths 1 and >=2 separately.
L pressure(int t,const int*ds,L &cost){
    L prob[MAX2+1][MAX3+1]={};
    prob[0][0]=UNIT;
    I sum=0,V=0;
    for(auto [q,d]:rows){
        if(q>END)break;
        L k=10000/q;
        auto count=[&](L m)->L{return ds?ds[m]:min(m,L(t));};
        L z=count(k),cross=count(k/41),pq=count(k/37),sq=count(k/q);
        L den=q*q*(q-1),lo=den*d/D,hi=upper(I(den)*d,D);
        for(int j=MAX3;j>=0;j--)for(int i=MAX2;i>=0;i--){
            L w=prob[i][j];if(!w)continue;
            L h=L(t)*(1<<i)*(j==2?9:j?3:1);
            L x=max(L(0),h*q*q-(q-1)*(q*min(k,z+(i+j)*cross)+sq));
            L y=h*q*q-q*(q-1)*pq;
            L g=max(L(0),y-max(L(0),hi-x));
            sum+=I(w)*g*D/(I(den)*(D-d));
            V+=I(w)*max(L(0),x-hi)*D/(I(den)*(D-d));
            L r=min(lo,x),bot=(den-r)*q;
            prob[i][j]=down(I(w)*(bot-den),bot);
            if(i<MAX2)prob[i+1][j]+=down(I(w)*den*(q-1),I(bot)*q);
            if(j<MAX3)prob[i][j+1]+=down(I(w)*den,I(bot)*q);
        }
    }
    for(int j=0;j<=MAX3;j++)for(int i=0;i<=MAX2;i++){
        L h=L(t)*(1<<i)*(j==2?9:j?3:1);
        sum+=I(prob[i][j])*late[min(h,L(CAP))]/UNIT;
        V+=I(prob[i][j])*later[min(h,L(CAP))]/UNIT;
    }
    cost=narrow(V);return narrow(sum/37);
}
struct Term{L n,weight;int t;};
vector<Term> nodes;
void visit(int j,L n,int t,int mask){
    if(j<11){
        for(int e=0;;e++){
            visit(j+1,n,t*(e+1),mask);
            if(n>MAX_N/P[j])break;
            n*=P[j];mask|=1<<j;
        }
        return;
    }
    check(t<=TMAX);
    int ds[271]={};
    for(int i=1;i<=270;i++)ds[i]=ds[i-1]+(n%i==0);
    L den=37*37*36;
    L z=L(t)*37*37-(37*ds[270]+ds[7])*36;
    L c0=miss[t],b=n<=EXACT?pressure(t,ds,c0):base[t];
    Vlow+=I(plus_w[mask])*c0/n/UNIT;
    Blow+=I(plus_w[mask])*b/n/UNIT;
    if(z*D>den*65000){
        Plow+=plus_w[mask]/n;
        Alow+=I(plus_w[mask])*z/n/den;
    }

    L signed_price=down(I(z)*UNIT,den)+b-UNIT;
    if(z*D<=den*65000)signed_price=max(L(0),signed_price);
    // Negative coefficients use upper initial masses. The final signed
    // product is rounded towards minus infinity.
    L w=down(I(signed_price)*(signed_price>=0?plus_w[mask]:minus_w[mask]),I(n)*UNIT);
    if(t>GRID)check(w>=0);
    nodes.push_back({n,w,t});
}
// A positive weight can be moved to divisors. This first pass lowers
// the value against every nonnegative increasing test and keeps only
// the vertices with divisor count at most GRID.
void distribute(){
    sort(nodes.begin(),nodes.end(),[](const Term&u,const Term&v){return u.n<v.n;});
    unordered_map<L,int> idx;
    idx.reserve(nodes.size()*2);
    for(int i=0;i<int(nodes.size());i++)idx.emplace(nodes[i].n,i);
    check(idx.size()==2309712);
    ofstream f("atoms.txt");
    for(int t=1;t<=GRID;t++)f<<base[t]<<'\n';
    int retained=0;
    for(int i=int(nodes.size())-1;i>=0;i--){
        auto [n,w,t]=nodes[i];
        if(t>GRID){
           check(w>=0);
           int count=0,children[11]={};
           for(int r:P)if(n%r==0){
              int a=idx.at(n/r);
              if(nodes[a].t>40)children[count++]=a;
           }
           for(int j=0;j<count;j++)nodes[children[j]].weight+=w/count;
        }else{
           ++retained;f<<n<<" "<<w<<'\n';
        }
    }
    check(retained==110090);
    cout<<"Smooth roots "<<nodes.size()<<" compressed to "<<retained<<endl;
}
int main(){
    setup();
    for(int h=1;h<=TMAX;h++)base[h]=pressure(h,nullptr,miss[h]);
    visit(0,1,1,0);
    cout<<"V B indicator active units "<<narrow(Vlow)<<" "<<narrow(Blow)<<" "
        <<narrow(Plow)<<" "<<narrow(Alow)<<" / "<<S<<endl;
    distribute();
}
