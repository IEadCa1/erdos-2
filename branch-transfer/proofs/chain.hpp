// Compare a divisor family at the current root with a product of prime
// powers. The support weights always refer to the ORIGINAL root.
// This header is inserted beside the ordinary root summation code.
namespace chain {
constexpr int last = 28;
constexpr L limit_n = 100000000000LL;
constexpr int limit_e = 18;
static void insist(bool flag) {
    if (!flag) throw runtime_error("invalid chain approximation");
}
static U mark(int p,int e,int power) {
#ifdef CHAIN_ALTERNATE
    (void)p;
    (void)e;
    return bit[power];
#else
    (void)power;
    return bits[p][e];
#endif
}

struct Group {
    int number, odd, two = 0;
    vector<int> primes, target;
    U erased = 0;
    // Extra discounts are rounded downward only after accumulating the
    // geometric lower probabilities by original support and binary depth.
    vector<array<I, last+1>> save;
    explicit Group(int b): number(b), odd(b), save(1024) {
        insist(b>=2 && b<=1000);
        while (!(odd%2)) { odd/=2; ++two; }
        for (int p=2; p<=31; ++p) if (b%p==0) {
            int a=0;
            do { b/=p; ++a; } while (b%p==0);
            primes.push_back(p);
            target.push_back(a);
            for (int x=p,e=1; x<=B; x*=p,++e) erased|=mark(p,e,x);
        }
        insist(b==1 && !primes.empty());
    }
    void charge(L n,int height,int support,U word,const vector<int>& divs,L mass,
                const array<I,last+1>& prior) {
        if (n%odd) return;
        L original=n;
        int h=1,loss=1;
        for (int j=(two?1:0);j<int(primes.size());++j) {
            int p=primes[j], count=0;
            while (n%p==0) { n/=p; ++count; }
            insist(count>=target[j]);
            h*=count+1;
            loss*=count-target[j]+1;
        }
        insist(height%h==0);
        U fixed=word&~erased;
        // The unaffected old divisors below the exclusion threshold.
        vector<int> outside;
        for (int x:divs) {
            bool keep=true;
            for (int p:primes) if (x%p==0) {keep=false;break;}
            if (keep) outside.push_back(x);
        }
        insist(!outside.empty() && outside[0]==1);
        // Among prime axes not present in the outside factor, choose
        // the first that passes every short-divisor test.
        vector<int> small;
        const L local=original/n;
        for (int d:divs) if (!(local%d)) {
            int y=d;
            for (int j=0; y<=B && j<=(two?8:0); j++,y*=2) {
                if (y%number) small.push_back(y);
            }
        }
        sort(small.begin(),small.end());
        insist(!small.empty() && small[0]==1);
        int q=0;
        for (int e=two; e<=limit_e; ++e) {
            int full=h*(two?e+1:1);
            int allow=full-loss*(two?e-two+1:1);
            int t=(height/h)*allow*(two?1:e+1);
            insist(0<t && t<=height*(e+1));
            if (!q || two) {
                q=0;
                for (int r:{2,3,5,7,11,13,17,19,23,29,31}) {
                    if (r==2 && !two) continue;
                    if (!(n%r)) continue;
                    int i=0,multiplier=1;
                    for (int d:small) {
                        if (two && __builtin_ctz(unsigned(d))>e) continue;
                        if (d>multiplier) break;
                        ++i;
                        multiplier*=r;
                        if (i>=allow || multiplier>B) break;
                    }
                    if (i>=allow || multiplier>B) { q=r; break; }
                }
                insist(q>0 && q<=primes.back());
            }
            U signature;
            if (!two && e>0 && e<=8) fixed|=mark(2,e,1<<e);
            signature=fixed;
            I correction=0;
            for (int i=0,power=1; i<allow && power<=B; ++i,power*=q) {
                if (i) signature|=mark(q,i,power);
                for (int x:outside) if (x<=B/power) {
                    int y=x*power;
                    for (int j=0;j<=(two?0:e) && y<=B;++j,y*=2) {
#ifdef CHAIN_ALTERNATE
                        correction+=coef[y];
#else
                        correction+=price[y];
#endif
                    }
                }
            }
            I linear,upper;
#ifdef CHAIN_ALTERNATE
            linear=I(grid.upper_slope)*height*(e+1);
            upper=max(I(0),I(grid.upper_slope)*t-base_value(t,signature)-correction);
#else
            linear=I(M.slope)*height*(e+1);
            upper=max(I(0),I(t<=H?blocks[t].at(signature):M.val(t))-correction);
#endif
            save[support][e]+=I(mass)*max(I(0),linear-upper-prior[e]);
        }
    }
};

static vector<Group> groups;
static void begin_groups() {
    ifstream in("targets.txt");
    int b;
    while (in>>b) {
        groups.emplace_back(b);
        insist(groups.size()<=100);
    }
    insist(in.eof() && !groups.empty());
}
static void collect(L n,int t,int supp,U word,const vector<int>& divs,L mass,
                    const array<I,last+1>& prior) {
    if (n>limit_n) return;
    insist(t>0 && mass>0 && 0<=supp && supp<1024);
    for (auto& g:groups) g.charge(n,t,supp,word,divs,mass,prior);
}
static void finish() {
    for (auto& g:groups) {
        cout<<g.number<<'\n';
        for (auto& row:g.save) {
            for (I v:row) {
#ifdef CHAIN_ALTERNATE
                cout<<low(I(low(v,DEN))*SCALE,S)<<' ';
#else
                cout<<floorq(v,price_scale)<<' ';
#endif
            }
            cout<<'\n';
        }
    }
}
} // namespace chain
