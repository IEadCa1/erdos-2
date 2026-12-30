// Price an old divisor set omitting multiples of 15 or of 21.
// The containing program supplies the unmodified finite recurrence,
// its scalar interpolation grid and all one-sided rounding helpers.
// See IDEAL_TABLES.md. No fitted data are read here.
namespace ideals {
constexpr int width = 8192, last = 28;
constexpr L cutoff_n = 1000000000000LL;
constexpr int cutoff_e = 24;
constexpr int primes[2] = {5, 7};
#ifdef CHAIN_ALTERNATE
constexpr bool upper = below;
constexpr L probability = DEN;
const auto& stages = P;
const auto& primes0 = ps;
inline U marker(int p) { return bit[p]; }
inline void check(bool pass) { test(pass); }
inline L display(I value) {
    return low(I(low(value, probability)) * SCALE, S);
}
#else
constexpr bool upper = !lo;
constexpr L probability = price_scale;
const auto& stages = listp;
const auto& primes0 = prime;
inline U marker(int p) { return bits[p][1]; }
inline void check(bool pass) { ok(pass); }
inline L display(I value) { return floorq(value, probability); }
#endif

// An identifier includes the surviving divisor count and the exact
// relevant powers. The type of deletion takes the upper byte.
struct Key {
    U mask;
    int h;
    bool operator==(const Key& other) const {
        return mask == other.mask && h == other.h;
    }
};
struct Index {
    size_t operator()(const Key& a) const {
        return hash<U>{}(a.mask * 1125899906842679ULL
                         + U(a.h) * 271828182845904523ULL);
    }
};
struct Stage {
    L ordinary[H+1]{}, shift[10]{};
    vector<L> grid_values;
#ifdef CHAIN_ALTERNATE
    L rate{}, limit{};
    L high_value(int h) const {
        check(h>H && h<9*H);
        int a=31-__builtin_clz(h/Grid::BASE);
        int p=a*Grid::BASE+(h>>a),gap=1<<a,r=h%gap;
        L y=grid_values.at(p),z=grid_values.at(p+1);
        if(below)return y+low(I(r)*(z-y),gap);
        return min(limit,high(I(y)*h,h-r));
    }
#else
    L slope{};
    L high_value(int h) const {
        check(h>H && h<9*H);
        int a=31-__builtin_clz(h)-10;
        int gap=1<<a,g=(h>>a)+1024*a,r=h%gap;
        L y=grid_values.at(g),z=grid_values.at(g+1);
        if(lo)return floorq(I(y)*h,h-r);
        return min(times(slope,h),add_checked(y,ceilq(I(z-y)*r,gap)));
    }
#endif
    unordered_map<Key,L,Index> mem;
};
vector<Stage> table;
int critical_size[H+1];
U masks[B+1];
int stored=0;
I amount[2][width][last+1]{};
I first_trit[width][last+1]{};

#ifdef CHAIN_ALTERNATE
array<array<int,B+1>,301> bounds;
#endif
int ordinary_max(int t, int k) {
    if(k<=0)return 0;
#ifdef CHAIN_ALTERNATE
    return bounds.at(t).at(k);
#else
    return maximum(0,t,k);
#endif
}

// A surviving family contains products of an ordinary divisor and one
// of 1,3,...,3^a or p,...,p^b. Its local multiplier is a+b+1.
// Moving p from 7 down to 5 only increases the number below any cutoff.
int size_bound(int h,int k) {
    if(!k)return 0;
    if(h>300)return k;
    int best=0;
    for(int d=3;d<=h;d++)if(h%d==0) {
        for(int a=1;a<=7 && a+1<d;a++) {
            int total=0;
            for(int r=1,i=0;r<=k && i<=a;i++,r*=3)
                total+=ordinary_max(h/d,k/r);
            for(int r=5,i=1;r<=k && i<d-a;i++,r*=5)
                total+=ordinary_max(h/d,k/r);
            best=max(best,total);
        }
    }
    return min(h,min(k,best));
}
void init_ideal() {
    check(12300<=K && K<=12465 && stages.front().p==47);
    check(B>=350 && B<=360);
#ifdef CHAIN_ALTERNATE
    for(int h=1;h<=300;h++)partition_max(0,h,h,{1},bounds[h]);
    for(int i=1;i<=B;i++)masks[i]=prefix[i];
#else
    for(int p:primes0)for(int i=1,r=p;r<=B;r*=p,i++)masks[r]|=bits[p][i];
    for(int i=1;i<=B;i++)masks[i]|=masks[i-1];
#endif
    check(masks[B] < (U(1)<<56));
    int count=0;
    while(stages.at(count).k>=2)count++;
    check(count>=1 && count<950);
    table.resize(count+1);
    for(int h=1;h<=H;h++) {
        for(int i=0;i<count;i++) {
            const auto& row=stages[i];
            int p=row.p,k=row.k;
            int r=size_bound(h,k),v=size_bound(h,k/p);
            I x=I(h)*p*p-(I(r)*p+v)*(p-1);
            if(x*1000000<I(row.a)*p*p*(p-1)) {
                critical_size[h]=k;
                break;
            }
        }
    }
    for(int h=H;h>1;--h)
        critical_size[h-1]=max(critical_size[h],critical_size[h-1]);
    check(critical_size[H]==0);
}
void remember(int i) {
    if(i>=int(table.size()))return;
    Stage& st=table[i];
#ifdef CHAIN_ALTERNATE
    for(int h=1;h<=H;h++)st.ordinary[h]=layer[h].get(0);
    st.rate=grid.rate();
    st.limit=grid.limit;
    st.grid_values=grid.table;
    copy_n(crossAt,10,st.shift);
#else
    for(int h=1;h<=H;h++)st.ordinary[h]=blocks[h].at(0);
    st.slope=M.slope;
    st.grid_values=M.m;
    copy_n(adjustment,10,st.shift);
#endif
}

struct Short {
    int mark;
    int len=0;
    int divs[B+1];
    L exc=0;
    Short(const vector<int>& odd,int p,int e):mark(3*p) {
        for(int x:odd)if(x%mark) {
            for(int i=0,y=x;i<=e && y<=B;i++,y*=2) {
                check(len<B);
                divs[len++]=y;
#ifdef CHAIN_ALTERNATE
                exc=narrow(I(exc)+coef[y]);
#else
                exc=add_checked(exc,price[y]);
#endif
            }
        }
        sort(divs,divs+len);
        check(len>0 && divs[0]==1 && adjacent_find(divs,divs+len)==divs+len);
    }
    int count(int k,U rough)const {
        int n=int(upper_bound(divs,divs+len,k)-divs);
        // Two rough factors are already too large to enter an exclusion.
        for(int p:primes0)if(p>=47 && p<=k && (rough&marker(p)))
            n+=int(upper_bound(divs,divs+len,k/p)-divs);
        return n;
    }
};
L solve(const Short& ds,int i,int h,U old,U rough=0) {
    auto& st=table.at(i);
    if(h>H)return st.high_value(h);
    const auto& row=stages[i];
    int p=row.p,k=row.k;
    int cut=min(k,critical_size[h]);
    if(cut<2)return st.ordinary[h];
    U m=(old|rough)&masks[cut];
    if(ds.mark<=cut)m|=U(ds.mark)<<56;
    if(!m)return st.ordinary[h];
    const Key key{m,h};
    auto it=st.mem.find(key);
    if(it!=st.mem.end())return it->second;
    ++stored;
    L miss=solve(ds,i+1,h,old,rough);
    U next=rough|(p<=113?marker(p):0);
    L den=L(p)*p*(p-1);
#ifdef CHAIN_ALTERNATE
    L hit=below?0:table[i+1].limit;
    for(int j=8;j>=2;--j) {
        L z=solve(ds,i+1,h*j,old,next);
        hit=z+zq(I(hit)-z,p);
    }
    L A=zq(I(hit)-miss,p);
    L value=miss+zq(I(D0)*A+I(row.a)*S,row.den);
    if(k<=cut) {
        L x=L(h)*p*p-L(p-1)*(L(ds.count(k,rough))*p+ds.count(k/p,rough));
        check(x>=0);
        if(I(x)*D0<I(row.a)*den) {
            L portion=zq(I(table[i+1].rate)*h,p-1);
            for(int j=0;j<ds.len && ds.divs[j]<=k/37;j++)
                portion-=st.shift[ds.divs[j]];
            L Z=zq(I(x)*S,den);
            L alt=miss+zq(I(D0)*(Z+portion),row.den)
                   +zq(I(den)*(A-portion),den-x);
            value=max(L(0),min(value,alt));
        }
    }
#else
    L hit=lo?0:rq(I(table[i+1].slope)*h*(9*p-8),p-1)+U0*1024;
    for(int j=8;j>=2;--j) {
        L z=solve(ds,i+1,h*j,old,next);
        hit=rq(I(p-1)*z+hit,p);
    }
    L add=rq((I(W)*h-row.a*(p-1))*U0,L(p-1)*row.den);
    L value=add_checked(add_checked(miss,add),rq(I(W)*(hit-miss),L(p)*row.den));
    if(k<=cut) {
        L m0=ds.count(k,rough)*p+ds.count(k/p,rough);
        L x=L(h)*p*p-m0*(p-1);
        check(x>=0);
        if(I(x)*W<I(row.a)*den) {
            L v=0;
            for(int j=0;j<ds.len && ds.divs[j]<=k/37;j++)
                v=add_checked(v,st.shift[ds.divs[j]]);
            L bonus=rq(I(W)*(I(m0)*U0+I(v)*p*p),L(p)*p*row.den);
            L other=add_checked(add_checked(miss,bonus),
                     rq(I(den)*(rq(hit-miss,p)-v),den-x));
            value=max(value,other);
        }
    }
#endif
    st.mem.emplace(key,value);
    return value;
}

void collect(L n,int t,int mask,U word,const vector<int>& divs,L mass,
             const array<I,last+1>& prior) {
    if(!upper && !(n%3) && n%9)
        for(int e=0;e<=last;e++)first_trit[mask][e]+=I(mass)*prior[e];
    if(!(mask&1)||!(mask&6)||n>cutoff_n||!mass)return;
    // Clearing the dictionary cannot change any price.
    if(stored>9000000) {
        for(auto& st:table)st.mem.clear();
        stored=0;
    }
    int a=0;
    for(L z=n;z%3==0;z/=3)++a;
    for(int j=0;j<2;j++) {
        int p=primes[j],b=0;
        if(n%p)continue;
        for(L z=n;z%p==0;z/=p)++b;
        check(t%((a+1)*(b+1))==0);
        int key=t/((a+1)*(b+1))*(a+b+1);
        U w=word;
        for(int e=0;e<=cutoff_e;e++) {
#ifdef CHAIN_ALTERNATE
            if(e && e<=8)w|=bit[1<<e];
#else
            if(e && e<=levels[2])w|=bits[2][e];
#endif
            int h=key*(e+1);
            const Short d(divs,p,e);
#ifdef CHAIN_ALTERNATE
            L y=h>H?grid.val(h):solve(d,0,h,w);
            I val=max(I(0),I(below?grid.upper_slope:grid.lower_slope)*h-y-d.exc);
            I original=prior[e];
#else
            L y=h>H?M.val(h):solve(d,0,h,w);
            I val=max(I(0),I(y)-d.exc);
            I original=min(prior[e],I(M.slope)*t*(e+1));
#endif
            amount[j][mask][e]+=I(mass)*(upper?max(I(0),original-val):val);
        }
    }
}
void finish() {
    for(int j=0;j<(upper?2:3);++j) {
        cout<<(j==2?3:3*primes[j])<<'\n';
        for(int i=0;i<width;i++) {
            for(int e=0;e<=last;e++)
                cout<<display(j==2?first_trit[i][e]:amount[j][i][e])<<' ';
            cout<<'\n';
        }
    }
}
}
