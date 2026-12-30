/* Reciprocal potentials and affine chords on the common control.
   Adapted from Zhou's proofs/obstruction/joint.cpp. */
#include "reciprocal.hpp"
namespace reciprocal {
constexpr int multV=60,funcV=80;
constexpr int GAP=GRID/32;
struct Bound{I A=0,B=0;};
struct Curve{
    array<Bound,GRID+1> diff{};
    // Add the chord in c = GRID/(GRID-j) over the half-open interval [l,r).
    inline void chord(int l,int r,I x,I y){
        I a=x+floor_div((x-y)*(GRID-r),r-l);
        I b=floor_div((y-x)*(GRID-l)*(GRID-r),r-l);
        diff[l].A+=a;diff[l].B+=b;
        diff[r].A-=a;diff[r].B-=b;
    }
    inline void last(I x){diff[END].A+=x;}
    I minimum()const{
        I a=0,b=0,m=I(1)<<124;
        for(int j=0;j<GRID;j++){
            a+=diff[j].A;b+=diff[j].B;
            m=min(m,a+floor_div(b,GRID-j));
        }
        return m;
    }
};
struct Potential {Z d=0,h=0;};
using Vector=array<Potential,SIZE>;
// Price sum indexed by activation threshold. Quantities in units S.
struct Charge {
    // low[j] is the total mass with rounded load j/GRID.
    array<Z,GRID> low{},frac{};
    vector<int> keys;
    I above=0,cur=0,lin=0;
    void init(const Group&g,const Stage&st,int s) {
        Z q=st.p;
        I den=I(q)*q*(q-1);
        int k=st.k;
        above=0; cur=0;lin=0; start=0;
        keys.clear();
        for(int d=0;d<END;d+=GAP)keys.push_back(d);
        // Denser chords as c grows.
        for(int b=GAP;b>=2;b/=2)for(int x=b;x>b/2;x-=max(1,b/8))keys.push_back(GRID-x);
        keys.push_back(END);
        for(auto [t,a,z,m]:g.items[k]) {
            I n=I(t)*mult[s]*q*q - I(q-1)*(I(q)*(a+cross(s,k,z))+sig[z][k/q]);
            if(n>=den){
                above+=m;lin+=mul(m,n-den)/den;
            }else if(n>0){
                int d=int(n*GRID/den);
                if(!d)continue;
                if(!low[d])keys.push_back(d);
                low[d]+=m;
                // A fractional load gives a linear lower chord until
                // the last grid interval below its hinge. At the left
                // endpoint of that interval we lower its charge to zero.
                Z u=0;
                #ifdef INCLUDE_41
                u=num(mul(m,n*GRID-I(d)*den)/den);
                #endif
                frac[d]+=u;
                cur+=m;start+=I(m)*d+u;
            }
        }
        sort(keys.begin(),keys.end());
        keys.erase(unique(keys.begin(),keys.end()),keys.end());
    }
    I start=0;
    I at(int d)const{
        I z=GRID*lin;
        for(int t:keys)if(t>d)z+=I(t-d)*low[t]+frac[t];
        return above+z/(GRID-d);
    }
};
// Rounded down integer square root, no floating-point seed.
inline I square_root(I n){
    ENSURE(n>0);
    U hi=U(n>>64);
    int bits=hi?(128-__builtin_clzll(hi)):(64-__builtin_clzll(U(n)));
    I r=I(1)<<((bits+1)/2);
    for(;;){
        I t=(r+n/r)/2;
        if(t>=r)return r;
        r=t;
    }
}
inline I phi(I y,I a,const Active&m,int exponent){
    // Minimize y*r+a/r over the outward ratio interval.
    ENSURE(m.nom>0 && m.hi>=m.nom && m.lo<=m.nom);
    I hi1=floor_div(mul(y,m.hi),m.nom),hi2=floor_div(mul(a,m.nom),m.hi);
    if(a>0 && (y<=0 || hi1<hi2))return hi1+hi2;
    Z h=Z(1)<<(exponent+SHIFT);
    Z l=m.lo,n=m.nom;
    if(I(l)*h<n)l=1,n=h;
    I lo1=floor_div(mul(y,l),n),lo2=floor_div(mul(a,n),l);
    if(a<=0)return min(lo1+lo2,hi1+hi2);
    if(lo1>lo2)return lo1+lo2;
    return 2*square_root(mul(y,a));
}
struct StagePrice {
    I b[3]={};
    Z weight[3]={},alpha=0,offset=0,extra[3]={};int exponent=0;
    Potential prepare(int j,int s,const vector<Layer>&graph,const Vector&f, const Charge& pay) {
        auto& node=graph[j][s];
        auto& st=stages[j];
        Z n=node.mass.nom;
        Z u=num(mul(n,pay.at(st.star))/S);
        Z v=num(up(up(mul(n,pay.at(st.star*multV/100)),S)*funcV,100));
        ENSURE(v>=0&&u>=0);
        alpha=v;exponent=active[s];
        I d=u-v,h=v;
        for(int a=0;a<3;a++){
            int k=dest(j,s,a+1);if(k<0)continue;
            Z den=graph[j+1][k].mass.nom;
            if(!den)continue;
            ENSURE(den>=node.out[a]);
            auto [fd,fh]=f[k];
            Z edge=node.out[a];
            I N=I(edge)*fh;
            Z lower=num(N/den),upper=num(up(N,den));
            weight[a]=lower;extra[a]=upper;
            b[a]=floor_div(I(fd)*n,den);
            h+=upper;
            d+=floor_div(I(fd)*edge,den);
        }
        ENSURE(h>=0);
        offset=num(d);
        return {offset,num(h)};
    }
    I score(const Active& m, int p,Z x,Z ref,I pay)const {
        // Lower bound for the coefficient of r in the one-state inequality.
        I spread=(p-1)*b[1]+b[2]-p*b[0];
        I t=b[0]+floor_div(mul(x,spread),I(p)*p*RATE);
        I y=min(I(S),mul(m.nom,pay)/S+t-offset);
        // alpha <= h_s - sum lambda <= alpha + 3. Lower the
        // coefficient of 1/r using the sign of each transition change.
        I A=alpha;
        if(x>=ref){
            A+=floor_div(I(weight[1]+weight[2])*(x-ref),x);
            A+=floor_div(I(extra[0])*(ref-x),p*RATE-x);
        }else{
            A+=floor_div(I(extra[1]+extra[2])*(x-ref),x);
            A+=floor_div(I(weight[0])*(ref-x),p*RATE-x);
        }
        return phi(y,A,m,exponent)-alpha-3;
    }
};
I backward(const Group&g,vector<Curve>&out) {
    int count=int(stages.size());
    vector<Layer> graph(count+1);
    forward(g,graph);
    Charge pay;
    Vector following{};
    for(int j=count-1;j>=0;j--){
        const auto &st=stages[j];
        Vector current{};
        for(int i=0;i<span(j);i++){
            auto m=graph[j][i].mass;
            if(!m.nom)continue;
            ENSURE(m.hi>=m.nom && m.lo<=m.nom);
            Kernels kernel(g,st,i);
            Z ref=kernel(st.star);
            pay.init(g,st,i);
            StagePrice v;
            current[i]=v.prepare(j,i,graph,following,pay);
            for(int z=0;z<kernel.count;z++) pay.keys.push_back(kernel.knot[z]);
            sort(pay.keys.begin(),pay.keys.end());
            pay.keys.erase(unique(pay.keys.begin(),pay.keys.end()),pay.keys.end());
            I cur=pay.cur,lin=pay.start+GRID*pay.lin;
            int last=-1;
            I old=0;
            for(int d:pay.keys){
                cur-=pay.low[d];
                lin-=I(d)*pay.low[d]+pay.frac[d];
                pay.low[d]=0;pay.frac[d]=0;
                I y=pay.above+(lin-d*cur)/(GRID-d);
                I here=v.score(m,st.p,kernel(d),ref,y);
                if(last>=0)out[j].chord(last,d,old,here);
                old=here;last=d;
            }
            ENSURE(cur==0 && last==END);
            out[j].last(old);
        }
        following=current;
    }
    return following[0].d;
}
void proof(){
    init_shearer();setup();odd(1,1,1,0,{1});
    const int steps=int(stages.size());
    ENSURE(steps==STEPS && odd_count==ODDS && groups.size()==239);
    vector<Group*> list;
    for(auto& [key,g]:groups){g.save();list.push_back(&g);}
    cout<<"primes "<<steps<<", odd roots "<<odd_count<<", groups "<<groups.size()<<endl;
    vector<Curve> cost(steps);
    I initial=0;
    int processed=0;
    int jobs=1;
    #ifdef _OPENMP
    jobs=min(H>=13 ? 2 : 4,omp_get_max_threads());
    #endif
    #ifdef _OPENMP
    #pragma omp parallel num_threads(jobs)
    #endif
    {
        vector<Curve> c(steps);
        I bias=0;
        #ifdef _OPENMP
        #pragma omp for schedule(dynamic,1)
        #endif
        for(int m=0;m<int(list.size());m++){
            bias+=backward(*list[m],c);
            #ifdef _OPENMP
            #pragma omp critical(progress)
            #endif
            {
                ++processed;
                if(processed%10==0)cerr<<processed<<" groups done\n";
            }
        }
        #ifdef _OPENMP
        #pragma omp critical(total)
        #endif
        {
            initial+=bias;
            for(int j=0;j<steps;j++)for(int i=0;i<GRID;i++){
                cost[j].diff[i].A+=c[j].diff[i].A;
                cost[j].diff[i].B+=c[j].diff[i].B;
            }
        }
    }
    (void)jobs;
    I score=initial;
    cout<<"initial adjustment / S = "<<num(initial)<<" / "<<S<<"\n";
    for(int j=0;j<steps;j++){
        score+=cost[j].minimum();
        int p=stages[j].p;
        if(p==113||p==353||p==997||p==4999||p==9973||j+1==steps)
            cout<<"through "<<p<<" cumulative signed price / S = "<<num(score)<<" / "<<S<<"\n";
    }
    cout<<"uniform lower numerator = "<<num(score)<<endl;
}
} // namespace reciprocal
int main(){
    reciprocal::proof();
    return 0;
}
