// An upper expectation for the extra prime range. See CONTINUATION.md.
// Inputs are the rates already used through 239999 and two grid parameters.
// Every grid assignment and every division goes in the upper direction.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
using L = int64_t;
using I = __int128_t;
#define check(v) do { if (!(v)) throw runtime_error("suffix check at " + to_string(__LINE__)); } while (0)

constexpr L LAST = 2000000000;
constexpr L GRID_END = L(1) << 31;
constexpr L RATE = 1000000;
#ifdef SHORT_BINARY
// In the restricted calculation the old primes stop at 31, and the
// binary exponent stops at six. No new column at 103 is being priced.
constexpr L OLD = 31;
constexpr L CUT = 239999;
constexpr bool CAPPED = true;
#else
constexpr L OLD = 43;
#ifdef PRIME_WINDOWS
constexpr L CUT = 4493;
static L stopBefore, resumeAfter;
#else
constexpr L CUT = 1500000;
#endif
constexpr bool CAPPED = false;
#endif
#ifdef PRIME_WINDOWS
constexpr bool EXTRA_TEST = true;
#else
constexpr bool EXTRA_TEST = CAPPED;
#endif
constexpr I S = I(1) << 54;

static string show(I a) {
    check(a >= 0);
    string s;
    do {
        s.push_back('0' + int(a % 10));
        a /= 10;
    } while (a);
    reverse(s.begin(), s.end());
    return s;
}

static inline I up(I x, I y) {
    check(x >= 0 && y > 0);
    return (x + y - 1) / y;
}

// Split first so the product of a remainder by y is below 2^124.
static inline I mult(I x, L y, L z) {
    check(x >= 0 && y >= 0 && y < (L(1)<<62) && z > 0 && z < (L(1)<<62));
    return (x/z)*y + up((x%z)*y,z);
}

struct Block { L p, size, delta; };
static vector<Block> steps;

static void sieve(istream& file, int width) {
    vector<int> small;
    vector<bool> bits(50000, true);
    for (int i = 2; i < 50000; ++i) if (bits[i]) {
        small.push_back(i);
        for (int j = i*2; j < 50000; j += i) bits[j] = false;
    }
    constexpr L length = 1 << 19;
    vector<uint8_t> val(length);
    L bitSum = 0, primes = 0, through = 0, old = 0, rates = 0;
    for (L a = 1; a <= LAST; a += length) {
        L b = min(LAST+1, a+length);
        fill(val.begin(), val.end(), 1);
        for (L p : small) {
            if (p*p >= b) break;
            for (L i = max(p*p, (a+p-1)/p*p); i < b; i += p) val[i-a] = 0;
        }
        for (L p = max(L(2), a); p < b; ++p) if (val[p-a]) {
            ++primes;
            bitSum += 63 - __builtin_clzll(p);
            L delta = 0;
            if (p <= OLD) ++old;
#ifdef PRIME_WINDOWS
            // Sieve every prime for the common infinite envelope. The
            // product being priced omits the open-closed interval below.
            if (p > stopBefore && p <= resumeAfter) continue;
            if (p > OLD && p <= CUT) {
                check(bool(file >> delta) && delta > 0 && delta <= 700000);
                ++rates;
            } else if (p > CUT) {
                delta = p <= stopBefore ? 500000 : 480000;
            }
#else
            if (p >= 37 && p <= 239999) {
                L v;
                check(bool(file >> v) && 0 < v && v < 500000);
                ++rates;
                if (p > OLD) delta = v;
            } else if (p > 239999) {
                delta = p > CUT ? (CAPPED ? 500000 : 511000) : p <= 500000 ? 450000 : 428800;
            }
#endif
            if (p <= CUT && p > OLD) ++through;
            if (p <= 239999 || delta != steps.back().delta ||
                    (p-steps.back().p)*width > steps.back().p) {
                steps.push_back({p,1,delta});
            } else {
                ++steps.back().size;
            }
        }
    }
    string more;
    check(!(file >> more) && file.eof());
#ifdef PRIME_WINDOWS
    check(rates == 596 && primes == 98222287 && old == 14 && through == 596);
    check(steps[old].p == 47 && steps[old+through-1].p == CUT);
#else
    check(rates == 21210 && primes == 98222287);
    if (CAPPED) {
        check(old == 11 && through == 21210 && steps[old].p == 37);
    } else {
        check(old == 14 && through == 114141);
        check(steps[old].p == 47 && steps[old+12].p == 103);
    }
#endif
    check(bitSum == 2833551430 && 693*bitSum > 1110*(17*primes+1));
    check((L(1)<<30) < LAST && 30*693 > 17*1110);
    cout << "Sieve " << primes << " " << bitSum << " blocks " << steps.size()
         << " grid unit " << show(S) << endl;
}

struct Selector {
    L base, jump;
    explicit Selector(L t) : base(t), jump(0) {
        check(t >= 128 && t <= 2048 && !(t & (t-1)));
        jump = 63 - __builtin_clzll(t);
    }
    // Grid indices start at one. Over the last knot use a linear bound.
    int ceiling(L h) const {
        check(h > 0);
        if (h >= GRID_END) return -1;
        if (h < 2*base) return int(h);
        L a = 63 - __builtin_clzll(h) - jump;
        return int(a*base + ((h+(L(1)<<a)-1)>>a));
    }
};

struct Knot {
    L h;
    array<int,7> idx;
};
static vector<Knot> grid;

static void makeGrid(const Selector& sel) {
    for (L d = 1; d*sel.base < GRID_END; d *= 2) {
        for (L h = (d == 1 ? 1 : sel.base); h < 2*sel.base; ++h) {
            Knot x{};
            x.h = h*d;
            check(sel.ceiling(x.h) == int(grid.size()+1));
            for (int j = 2; j <= 8; ++j) x.idx[j-2] = sel.ceiling(x.h*j);
            grid.push_back(x);
        }
    }
    check(grid.back().h < GRID_END);
    for (auto& x : grid) for (int v=2; v<=8; ++v) {
        int j = x.idx[v-2];
        if (j <= 0 || j > int(grid.size())) check(x.h*v > grid.back().h);
        else check(grid[j-1].h >= x.h*v && (j == 1 || grid[j-2].h < x.h*v));
    }
}

// For N=1 use the actual factor 1+top/den. For larger N use
// (1+top/den)^N <= 1/(1-N*top/den).
static I slope(I old, L top, L den, L N) {
    check(top > 0 && den > 0 && N >= 1 && (N == 1 || N*top < den));
    return old + mult(old,N*top,den-(N > 1 ? N*top : 0));
}

// The multiplier, given it is at least depth, has mean depth+1/(p-1).
// Work backwards using the conditional hit distribution.
static I conditional_hit_value(const Selector& sel, const Knot& x, int j, I slopeH,
                     const vector<I>& eval, int depth, L p) {
    L h=x.h;
    int n=int(grid.size());
    I price = slopeH*depth + up(slopeH,p-1);
    if (CAPPED && p == 2) {
        // Every binary exponent >=6 has the same contribution.
        int at=x.idx[5];
        check(depth==7);
        price=at>0 && at<=n ? eval[at] : slopeH*7;
    }
    for (int v=depth-1; v>=2; --v) {
        int at=v<=8 ? x.idx[v-2] : sel.ceiling(h*v);
        if (at<0 || at>n) {
            check(h*v>grid.back().h);
            price=slopeH*v+up(price-slopeH*v,p);
        } else {
            check(at>j && grid[at-1].h>=h*v);
            I before=eval[at];
            price=before+up(max(I(0),price-before),p);
        }
    }
    return price;
}

static void run(const Selector& sel, bool pure) {
    // The pure calculation uses scalar charges from 107 through CUT.
    // Otherwise only p>CUT contribute local charges.
    int n = int(grid.size());
    vector<I> next(n+1,0), now(n+1,0);
    // For the short binary profile a second scalar envelope bounds
    // the hit increment more tightly than the uniform slope.
    vector<I> upper(n+1,0), ahead(n+1,0);
    I lam = S, third = S;
    for (int t = int(steps.size())-1; t >= 0; --t) {
        auto [p,N,d] = steps[t];
#ifdef EXTRA_COLUMNS
        // Read the scalar envelope immediately after each new
        // prime stage. Capture values before inserting the current p.
        check(pure && !CAPPED);
#ifdef THROUGH_12442
        if (p==53 || p==61 || p==67 || p==83 || p==89 || p==127 || p==131 ||
            p==173 || p==211 || p==283 || p==389 || p==461 || p==479 || p==541 ||
            p==593 || p==733 || p==4153 || p==6221 || p==6229 || p==12451 ||
            p==12457) {
            check(N==1);
            const int stop=2048;
#else
        if (p == 67 || p == 89 || p == 733 || p == 4153 || p == 6229 || p == 12457) {
            check(N == 1);
            const int stop = p < 100 ? 108 : 2048;
#endif
            cout << "Probe " << p << " " << show(lam-S);
            for (int h = 1; h <= stop; ++h) {
                const int j=sel.ceiling(h);
                check(j>=1 && j<=n && grid[j-1].h>=h);
                cout << " " << show(min(next[j], (lam-S)*h));
            }
            cout << endl;
#ifdef THROUGH_12442
            if (p == 53) return;
#else
            if (p == 67) return;
#endif
        }
        if (p > CUT) continue;
#else
        if (pure && (p <= 103 || p > CUT)) continue;
#endif
        L u = RATE-d;
        check(p > 1 && u*p > RATE && 0 < N && N < (L(1)<<24));
        if (CAPPED && p == OLD) {
            // The Python verifier applies the starting law with its odd
            // support weights. Also return the ordinary unweighted result.
            cout << "Rough " << show(lam-S) << " " << n << '\n';
            for (int i=1; i<=n; ++i)
                cout << grid[i-1].h << " " << show(next[i]) << '\n';
        }
        I nextSlope = lam-S;
        lam = slope(lam, RATE, u*(p-1), N);
        check(lam >= S && lam < S*256);
        if (!pure) {
            if (p < 13000) {
                check(N == 1);
                L x = RATE*(7*p*p-2*p+1), y = u*(p-1)*(p-1)*(p-1);
                third += mult(third,x,y);
            } else {
                L num = 7001*RATE, den = 1000*u*(p-1);
                third = slope(third,num,den,N);
            }
            check(third > 0 && third < (I(1)<<108));
        }

        // After the first hit within a block, restart from the whole block
        // at a strictly larger height. For a single prime go straight on.
        const auto& eval = N == 1 ? next : now;
        const auto& full = N == 1 ? upper : ahead;
        I lin = N == 1 ? nextSlope : lam-S;
        const int depth = CAPPED && p == 2 ? 7 : p <= OLD ? 88 : p <= 101 ? 11 : p <= 1000 ? 8 :
                          p <= 5000 ? 6 : p <= 50000 ? 5 : 4;
        const bool paid = pure || p > CUT;
        for (int j = n; j > 0; --j) {
            const Knot& x = grid[j-1];
            L h = x.h;
            const I slopeH = lin*h;
            I price = conditional_hit_value(sel,x,j,slopeH,eval,depth,p);
            bool low = lam*h <= I(p-1)*S;
            if (EXTRA_TEST && p > OLD) {
                // All future primes pay here, with the full scalar kernels.
                I hitPrice = conditional_hit_value(sel,x,j,slopeH,full,depth,p);
                I trial = upper[j]+mult(max(I(0),hitPrice-upper[j]),N*RATE,p*u);
                if (h*RATE > d*(p-1)) {
                    trial += mult(S*N,h*RATE-d*(p-1),u*(p-1));
                }
                ahead[j] = min(trial,(lam-S)*h);
                // Drop the miss. Bound exponent one explicitly and all
                // higher exponents by the slope times their conditional mean.
                int at = x.idx[0];
                I first = at > 0 && at <= n ? full[at] : slopeH*2;
                I boost = up(first,p) + up(slopeH*3 + up(slopeH,p-1),p*p);
                if (up(I(h)*S,p-1)+boost <= S) low = true;
            }
            I extra = max(I(0),price-next[j]);
            L num = RATE, den = u;
            // A sufficient test for the low branch of the larger joint value.
            if (!pure && p > OLD && low && RATE*h < d*(p-1)) {
                num = p-1;
                den = p-1-h;
            }
            check(num*N < den*p);
            I cost = next[j] + mult(extra,N*num,p*den);
            if (paid && h*RATE > d*(p-1)) {
                cost += mult(S*N,h*RATE-d*(p-1),u*(p-1));
            }
            now[j] = min(cost,(lam-S)*h);
        }
        now.swap(next);
        if (EXTRA_TEST && p > OLD) ahead.swap(upper);
    }
    if (pure) {
        cout << "Scalar " << show(lam-S);
        for (int h = 1; h <= 108; ++h) {
            check(grid[h-1].h == h);
            cout << " " << show(next[h]);
        }
        cout << endl;
    } else {
        cout << "Extra " << show(next[1]) << " moment " << show(third)
             << " slope " << show(lam-S) << endl;
    }
}

int main(int argc,char**argv) {
#ifdef PRIME_WINDOWS
    check(argc == 6);
    stopBefore=stoll(argv[4]);
    resumeAfter=stoll(argv[5]);
    check(CUT <= stopBefore && stopBefore < 5000 && stopBefore < resumeAfter && resumeAfter < LAST);
#else
    check(argc == 4);
#endif
    ifstream f(argv[1]);
    int width = stoi(argv[2]);
    check(width >= 64 && width <= 1000000);
    sieve(f,width);
    Selector sel(stoi(argv[3]));
    makeGrid(sel);
#ifdef EXTRA_COLUMNS
    run(sel,true);
#else
    run(sel,false);
#ifndef PRIME_WINDOWS
    if (!CAPPED) run(sel,true);
#endif
#endif
}
