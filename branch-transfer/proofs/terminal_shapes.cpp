// Terminal-prime receipts, small divisor patterns and complete subgraphs.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using L = int64_t;
using I = __int128_t;
#define test(v)                                                                                  \
    do {                                                                                         \
        if (!(v))                                                                                \
            throw runtime_error("terminal price at " + to_string(__LINE__));                     \
    } while (0)
constexpr L A = L(1) << 60, D = 1000000, LIM = 10000000000000LL;
constexpr int P[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31}, H = 18, Rep = 2;
L wt[5120]{};
L fit(I x) {
    test(0 <= x && x <= INT64_MAX);
    return L(x);
}
L down(L a, L b) {
    return fit(I(a) * b >> 60);
}
L up(L a, L b) {
    return fit((I(a) * b + A - 1) >> 60);
}
L power(L x, int k, bool over) {
    L y = A;
    while (k) {
        if (k & 1)
            y = over ? up(y, x) : down(y, x);
        k >>= 1;
        x = over ? up(x, x) : down(x, x);
    }
    return y;
}
struct Prime {
    L p, a;
};
vector<Prime> primes;
struct Band {
    L first, last, top = 0, slow = D;
    int k, size = 0;
    explicit Band(L p) : first(p), last(p), k(10000 / p) {}
    void put(L p, L a) {
        last = p;
        size++;
        slow = min(slow, a);
        top = max(top, p * a);
    }
};
vector<Band> bands;
struct Box {
    int x, y, z;
};
struct Rect {
    int s, b;
};
using Partition = vector<int>;
const vector<Box> spec = {{1, 1, 1}, {2, 1, 1}, {3, 1, 1}, {4, 1, 1}, {5, 1, 1}, {1, 2, 1},
                          {1, 3, 1}, {1, 4, 1}, {2, 2, 1}, {3, 2, 1}, {1, 1, 2}, {1, 1, 3},
                          {2, 1, 2}, {1, 2, 2}, {2, 1, 0}, {3, 1, 0}, {4, 1, 0}, {5, 1, 0},
                          {1, 2, 0}, {1, 3, 0}, {2, 2, 0}};
vector<Rect> rect;
constexpr int HS = 9, HF = 4;
int rank0[28001]{};
struct Group {
    int height = INT32_MAX;
    array<int, 271> small{};
    map<Partition, L> amounts;
    vector<map<L, L>> starts;
    L w = 0;
    Group() : starts(spec.size()) {}
};
map<int, Group> groups;
int roots = 0;
void expand(int top, L n, int h, int mask, array<int, 11> &e) {
    test(1 <= h && h <= 28000);
    ++roots;
    int key = rank0[h] * 8;
    if (h <= 100) {
        int z = 0;
        for (int j = 1; j <= 92; j++)
            z += n % j == 0;
        key += min(3, z * 4 / h);
    }
    auto &g = groups[key];
    g.height = min(g.height, h);
    if (h <= 500) {
        int z = 0;
        for (int j = 1; j <= 270; j++) {
            z += n % j == 0;
            g.small[j] = max(g.small[j], z);
        }
    } else if (g.small[270] != 270) {
        for (int j = 1; j <= 270; j++)
            g.small[j] = j;
    }
    int a = 1 + e[0], b = 1 + e[1], c = 1 + e[2];
    L w = wt[(mask >> 1) + 1024 * min(4, a - 1)] / n;
    g.w += w;
    Partition parts;
    for (int j : e)
        if (j)
            parts.push_back(j + 1);
    sort(parts.begin(), parts.end(), greater<int>());
    g.amounts[parts] += w;
    int t = h / a / b / c;
    test(t * a * b * c == h);
    for (size_t i = 0; i < spec.size(); i++) {
        auto [x, y, z] = spec[i];
        L v = z ? t * (a / x) * (b / y) * (c / z)
                : t * c * (x > 1 ? int(a >= x) : a) * (y > 1 ? int(b >= y) : b);
        if (v)
            g.starts[i][v] += w;
    }
    for (int i = top; i >= 0; --i) {
        L m = n;
        for (int j = 1; m <= LIM / P[i]; j++) {
            m *= P[i];
            e[i] = j;
            expand(i - 1, m, h * (j + 1), mask | (1 << i), e);
        }
        e[i] = 0;
    }
}
int ordp(int n, int p) {
    int j = 0;
    while (n % p == 0) {
        j++;
        n /= p;
    }
    return j;
}
vector<array<int, 271>> exceptionsBefore;
void init() {
    ifstream f("census.txt");
    int count;
    L h, unused;
    test(bool(f >> count >> h >> unused) && count == 114144);
    for (L &z : wt)
        test(bool(f >> z) && z > 0 && z <= h);
    for (int i = 0; i < 33 + 129 + 55; i++)
        test(bool(f >> unused));
    for (int i = 0; i < count; i++) {
        L p, a;
        test(bool(f >> p >> a >> unused) && p >= 37 && a > 0 && 2 * a < D);
        test(!i || primes.back().p < p);
        primes.push_back({p, a});
        if (!i || bands.back().first <= 270 ||
            bands.back().first * 241 <= bands.back().last * 240 || bands.back().last == 749993)
            bands.emplace_back(p);
        bands.back().put(p, a);
    }
    test(primes.front().p == 37 && primes.back().p == 1499977 && !(f >> unused));
    int k = 1;
    for (int i = 1; i <= 28000; i++) {
        if (i <= 230 || i >= k + max(1, k / 36))
            k = i;
        rank0[i] = k;
    }
    for (auto [x, y, z] : spec) {
        array<int, 271> a{};
        for (int j = 1; j <= 270; j++) {
            int b = ordp(j, 2), d = ordp(j, 3), c = ordp(j, 5);
            bool ok =
                z ? (b % x == 0 && d % y == 0 && c % z == 0) : ((x == 1 || !b) && (y == 1 || !d));
            a[j] = a[j - 1] + int(ok);
        }
        exceptionsBefore.push_back(a);
    }
    for (int j : {1,   2,   3,   4,   5,   6,   7,   8,   9,   10,  12,  15,  16,  20,
                  24,  25,  30,  32,  36,  40,  48,  50,  60,  64,  72,  80,  90,  96,
                  100, 112, 120, 125, 140, 150, 160, 175, 180, 185, 190, 195, 200, 225}) {
        for (int b : {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 16, 24, 32, 36, 40, 48}) {
            if (b == 1 && j < 64 && j != 1)
                continue;
            if (b == 2 && (j < 24 || j > 125) && j != 2)
                continue;
            if (b == 3 && (j < 16 || j > 80) && j != 3)
                continue;
            if (b == 4 && (j < 15 || j > 60) && j != 4)
                continue;
            if (b >= 5 && b <= 6 && (j > 32 || j < 5))
                continue;
            if (b == 7 && (j < 7 || j > 16))
                continue;
            if (b >= 8 && j > 10)
                continue;
            if (b >= 16 && j > 4)
                continue;
            if (b >= 32 && j > 1)
                continue;
            rect.push_back({j, b});
        }
    }
    array<int, 11> e{};
    expand(10, 1, 1, 0, e);
    test(roots == 4326835 && groups.size() == 418);
    cout << "Smooth " << roots << " classes " << groups.size() << " bands " << bands.size()
         << " rectangles " << rect.size() << endl;
}
// Rectangular incidence bound. Use the chord of the integer binomial
// at the two degrees next to the mean. Big binomials are needed only
// on the side with exponent <= 6.
I comb(L n, int k) {
    if (n < k)
        return 0;
    test(n <= 262144 && k <= 6 && k >= 0);
    I v = 1;
    for (int i = 1; i <= k; i++)
        v = v * (n - i + 1) / i;
    return v;
}
L edges(int t, int B, int s, int b) {
    if (s > t || b > B)
        return L(t) * B;
    if (b > 6) {
        // Normalize the integer chord by C(B,b). Round both nonnegative
        // ratios down before using the restriction on the number of edges.
        auto low = [&](int m, int k) {
            if (m < k)
                return L(0);
            L w = A;
            for (int i = 0; i < k; i++)
                w = fit(I(w) * (m - i) / (B - i));
            return w;
        };
        I threshold = I(s - 1) * A;
        int l = b - 1, h = B;
        while (l < h) {
            int m = (l + h + 1) / 2;
            if (I(low(m, b)) * t > threshold)
                h = m - 1;
            else
                l = m;
        }
        if (l == B)
            return L(t) * B;
        I step = I(low(l, b - 1)) * b / (B - b + 1);
        I remaining = threshold - I(low(l, b)) * t;
        test(step >= 0 && remaining >= 0);
        return L(t) * l + fit(step ? min(I(t - 1), remaining / step) : I(t - 1));
    }
    I r = comb(B, b) * (s - 1);
    int l = b - 1, h = B;
    while (h > l) {
        int m = (l + h + 1) / 2;
        if (comb(m, b) * t > r)
            h = m - 1;
        else
            l = m;
    }
    if (l == B)
        return L(t) * B;
    return L(t) * l + fit((r - comb(l, b) * t) / comb(l, b - 1));
}
L missing(int t, int B, int s, int b) {
    return L(t) * B - min(edges(t, B, s, b), edges(B, t, b, s));
}
// A symmetric chain decomposition of a product of consecutive
// exponent intervals, and disjoint Boolean cubes of one-step moves.
struct Count {
    array<L, 2 * HS + HF> loss{};
    L height = 0;
};
Count stats(const Partition &shape) {
    vector<L> ranks{1}, faces{1};
    for (int k : shape) {
        vector<L> r(ranks.size() + k - 1), v(faces.size() + 1);
        for (size_t j = 0; j < ranks.size(); j++)
            for (int b = 0; b < k; b++)
                r[j + b] += ranks[j];
        ranks.swap(r);
        for (size_t j = 0; j < faces.size(); j++) {
            v[j] += faces[j] * (k % 2);
            v[j + 1] += faces[j] * (k / 2);
        }
        faces.swap(v);
    }
    Count out;
    out.height = accumulate(ranks.begin(), ranks.end(), L(0));
    L control = 0, cubes = 0;
    int maxrank = int(ranks.size()) - 1;
    for (int j = 0; 2 * j <= maxrank; j++) {
        L n = ranks[j] - (j ? ranks[j - 1] : 0), len = maxrank + 1 - 2 * j;
        test(n >= 0);
        control += len * n;
        for (int k = 0; k < HS; k++) {
            L r = k + 2;
            out.loss[k] += n * max(L(0), len + 1 - r);
            out.loss[HS + k] += n * (len / r);
        }
    }
    for (size_t j = 0; j < faces.size(); j++) {
        L n = faces[j];
        cubes += n << j;
        for (int k = 0; k < HF; k++) {
            size_t r = k + 1;
            if (j < r)
                continue;
            int minimum = (j >= r + 2 && r > 1 ? (r == 2 ? 5 : 6) : 4);
            out.loss[2 * HS + k] += (n << (j - r)) * minimum / 4;
        }
    }
    test(control == out.height && cubes == control);
    return out;
}
struct Measure {
    vector<L> point, weight;
    vector<I> price;
    void setup(const map<L, L> &entries) {
        L sum = 0;
        I total = 0;
        for (auto [x, v] : entries)
            if (x > 0 && v > 0) {
                test(v <= A && x > 0);
                point.push_back(x);
                weight.push_back(sum);
                price.push_back(total);
                sum += v;
                total += I(v) * x;
            }
        weight.push_back(sum);
        price.push_back(total);
        test(sum <= A);
    }
    // Sum weights times min((s*n-cut)_+, cap/D), with lower rounding.
    I receipt(L s, int cut, L cap) const {
        if (point.empty() || s * point.back() <= cut)
            return 0;
        size_t a = 0, b = point.size();
        if (cut >= s * point[0])
            a = upper_bound(point.begin(), point.end(), cut / s) - point.begin();
        if (s * point.back() * D > cap + D * cut)
            b = upper_bound(point.begin() + a, point.end(), (cap + D * cut) / (D * s)) -
                point.begin();
        if (a == b)
            return I(weight.back() - weight[b]) * cap / D;
        I val = (price[b] - price[a]) * s - I(weight[b] - weight[a]) * cut;
        if (b < point.size())
            val += I(weight.back() - weight[b]) * cap / D;
        test(val >= 0);
        return val;
    }
};

int width;
vector<vector<L>> paid;
using Law = array<array<L, Rep + 1>, H + 1>;
struct Event {
    size_t band;
    int k, excluded;
    L prob, available;
};
using File = array<array<vector<Event>, Rep + 1>, H + 1>;
void group_events(const Group &g, File &file) {
    Law law{};
    law[0][0] = A;
    for (size_t i = 0; i < bands.size(); i++) {
        const auto &z = bands[i];
        L p = z.first, r = z.last;
        int k = z.k;
        test(k < 37 || z.size == 1);
        Law next{};
        for (int l = 0; l <= H; l++) {
            L d = g.small[k];
            for (int j = 0; j < l && primes[j].p <= k; j++)
                d += g.small[k / primes[j].p];
            d = min(d, L(k));
            L d2 = g.small[k / p];
            for (int b = 0; b <= min(l, Rep); b++) {
                L x = law[l][b];
                if (!x)
                    continue;
                L mult = (L(1) << (l - b)) * (b == 2 ? 9 : b == 1 ? 3 : 1);
                L h = g.height * mult;
                L cap = (h - d) * D + (h * D) / (r - 1) - (d2 * D + p - 1) / p - z.top;
                if (cap > 0)
                    file[l][b].push_back({i, k, int(d), x, cap});
                // The lower bound on the rate holds until the first
                // hit of the band. Use zero rate on any remaining steps.
                L a = max(L(0), (h * D) / (r - 1) - (d * D + p - 1) / p -
                                    (d2 * D + p * p - 1) / (p * p));
                L v = fit(I(A) * D / (r * (D - min(a, z.slow))));
                L miss = power(A - v, z.size, false);
                L hit = A - power(A - v, z.size, true);
                test(miss >= 0 && hit >= 0 && miss + hit <= A);
                next[l][b] += down(x, miss);
                if (l < H) {
                    L take = down(x, hit);
                    if (b == Rep)
                        next[l + 1][b] += take;
                    else {
                        next[l + 1][b + 1] += take / r;
                        next[l + 1][b] += fit(I(take) * (r - 1) / r);
                    }
                }
            }
        }
        law = next;
    }
}
void process(const Group &g) {
    File file;
    group_events(g, file);
    size_t np = spec.size(), ng = rect.size();
    vector<Measure> simple(np);
    for (size_t i = 0; i < np; i++)
        simple[i].setup(g.starts[i]);
    for (int l = 0; l <= H; l++) {
        int m = 1 << l, u = m - 1 - l;
        vector<L> full(ng), rest(ng);
        for (size_t j = 0; j < ng; j++) {
            auto [s, b] = rect[j];
            full[j] = missing(g.height, m, s, b);
            rest[j] = missing(g.height, u, s, b);
        }
        for (int rep = 0; rep <= min(l, Rep); rep++) {
            auto &events = file[l][rep];
            if (events.empty())
                continue;
            L mult = (m >> rep) * (rep == 2 ? 9 : rep == 1 ? 3 : 1);
            array<map<L, L>, 2 * HS + HF> hist;
            for (const auto &entry : g.amounts) {
                auto z = entry.first;
                for (int i = 0; i < l; i++)
                    z.push_back(i < rep ? 3 : 2);
                auto parts = stats(z);
                test(parts.height >= g.height * mult);
                int j = 0;
                for (L v : parts.loss) {
                    test(v >= 0 && v <= parts.height);
                    if (v)
                        hist[j][v] += entry.second;
                    j++;
                }
            }
            array<Measure, 2 * HS + HF> complex;
            for (size_t j = 0; j < hist.size(); j++)
                complex[j].setup(hist[j]);
            for (auto z : events) {
                int d = z.excluded;
                L cap = z.available;
                auto &out = paid[z.band];
                auto take = [&](size_t i, I val) {
                    // Before the history factor the price can be
                    // larger than eight. Split the product before scaling.
                    if (val > 0) {
                        I gain = (val >> 60) * z.prob + (((val % A) * z.prob) >> 60);
                        out[i] = fit(I(out[i]) + gain);
                    }
                };
                for (size_t j = 0; j < np; j++) {
                    int off = min(d, exceptionsBefore[j][z.k]);
                    take(j, simple[j].receipt(mult, off, cap));
                }
                for (size_t j = 0; j < ng; j++) {
                    L v = max(rest[j], full[j] - d);
                    if (v > 0)
                        take(np + j, I(g.w) * min(v * D, cap) / D);
                }
                for (size_t j = 0; j < complex.size(); j++) {
                    take(np + ng + j, complex[j].receipt(1, d, cap));
                }
            }
        }
    }
}
void report() {
    L bound;
    ifstream f("joint-limit.txt");
    test(bool(f >> bound) && bound > 0 && bound < A);
    int j = 0;
    auto line = [&](string name, int n, int b, int c) {
        vector<pair<L, L>> entries;
        L initial = 0;
        size_t k = 0;
        for (size_t i = 0; i < bands.size(); i++) {
            auto &g = bands[i];
            for (int h = 0; h < g.size; h++) {
                auto [p, a] = primes[k++];
                test(g.first <= p && p <= g.last);
                L x = fit(I(paid[i][j]) * D / (p * (D - a)));
                if (x) {
                    initial += x;
                    entries.emplace_back(x, p);
                }
            }
        }
        test(k == primes.size() && initial >= 0 && initial <= A);
        sort(entries.rbegin(), entries.rend());
        L sum = initial, prev = initial;
        size_t index = 0;
        while (sum > bound) {
            prev = sum;
            sum -= entries.at(index++).first;
        }
        cout << name << " " << n << " " << b << " " << c << " " << initial << " " << index << " "
             << prev << " " << sum << "\n";
        ++j;
    };
    for (auto [x, y, z] : spec)
        line("Divisors", x, y, z);
    for (auto [s, t] : rect)
        line("Grid", s, t, 0);
    for (int n = 2; n <= HS + 1; n++)
        line("Chain", n, 0, 0);
    for (int n = 2; n <= HS + 1; n++)
        line("Steps", n, 0, 0);
    for (int n = 1; n <= HF; n++)
        line("Cube", n, 0, 0);
    test(j == width);
}
int main() {
    init();
    width = int(spec.size() + rect.size()) + 2 * HS + HF;
    paid.assign(bands.size(), vector<L>(width));
    for (const auto &item : groups)
        process(item.second);
    report();
}
