// Divisor-pair transfer. Adapted from branch-transfer/proofs/joint_count.cpp.
// Keep the original history law and the three repeat states. Within
// each selected rough set redistribute the allowance between d and N/d.
// The only changed ceilings use the high member's clipped double share.
// See PAIRED_COUNT.md for the input/output contract and proof.
// All additions and products in this program are for lower bounds except
// the cofactor ceilings, band thresholds, and count of exclusions.
#include <algorithm>
#include <array>
#include <atomic>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

using namespace std;
using L = int64_t;
using I = __int128_t;
#define check(v)                                                                                   \
    do {                                                                                           \
        if (!(v))                                                                                  \
            throw runtime_error("arithmetic check at " + to_string(__LINE__));                     \
    } while (0)
constexpr L A = L(1) << 60, LIM = 10000000000000LL, D = 1000000;
constexpr int P[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31};
constexpr int H = 18, CROSS = 2, PROFILES = 12;
#if defined(C90_SIXTEENTH)
constexpr int R = 16, E = 840, LANES = 2, FREQ = 720, STRIDE = 4;
#elif defined(C90_FINE)
constexpr int R = 8, E = 421, LANES = 3, FREQ = 320, STRIDE = 1;
#else
constexpr int R = 4, E = 212, LANES = 5, FREQ = 160, STRIDE = 1;
#endif
constexpr int U = 55, MAXT = 28000, IDX = PROFILES * U, WIDTH = 12 * MAXT;

static_assert(128 % R == 0 && CROSS >= 1 && H >= 3);
inline L fit(I z) {
    check(z >= 0 && z <= INT64_MAX);
    return L(z);
}
inline L mul(L x, L y) { return fit((I(x) * y) >> 60); }
L den, wm[5120], unit[R + 1], stepdown;
int bin0[U], rank0[MAXT + 1], represent[MAXT + 1];
int choose[H + 1][H + 1], pref[H + 1][H + 1];
L freq[PROFILES][WIDTH + 1], tail[PROFILES][WIDTH + 2], inv[PROFILES][WIDTH + 2],
    ceil_inv[PROFILES][WIDTH + 2];
// A downward normalized dyadic number a*2^b/A. The interpolation below
// uses upward endpoints so that the mean multiplier stays below this value.
struct Ratio {
    L a;
    int b;
    static Ratio make(L x, L y) {
        check(x >= y && y > 0);
        int k = 63 - __builtin_clzll(x / y);
        check(0 <= k && k <= 60);
        L v = fit((I(x) << (60 - k)) / y);
        check(A <= v && v < 2 * A);
        return {v, k};
    }
    Ratio times(Ratio other) const {
        L v = mul(a, other.a);
        return v >= 2 * A ? Ratio{v / 2, b + other.b + 1} : Ratio{v, b + other.b};
    }
    bool operator<(Ratio other) const { return b != other.b ? b < other.b : a < other.a; }
};
struct Pair {
    int k;
    L x, y;
};
inline Pair split(L mass, Ratio m) {
    if (m.b * R >= E)
        return {E, mass, 0};
    int j = 0;
    // Fractional powers in unit[] are rounded upwards.
    while (j + 1 < R && unit[j + 1] <= m.a)
        ++j;
    L y = fit(I(mass) * (m.a - unit[j]) / (unit[j + 1] - unit[j]));
    return {m.b * R + j, mass - y, y};
}
int first(int j, int r) { return min(E, (j + r) * 5 * R); }
constexpr int CUT = 32;
struct Triple {
    int idx;
    L plus, minus;
};
struct Bucket {
    int height = INT32_MAX;
    array<int, 271> counter{};
    vector<L> amounts;
    vector<L> positive;
    vector<Triple> active;
    L sum = 0;
    Bucket() : amounts(IDX * (E + 1), 0), positive(IDX * (E + 1), 0) {}
};
map<int, Bucket> compact;
struct Small {
    L d;
    int v;
};
L roots = 0;
void smooth(int top, L n, int t, int mask, const vector<Small> &f) {
    check(t > 0 && t <= MAXT && int(f.size()) == t);
    ++roots;
    int a = __builtin_ctzll(n), b = 0, c = 0;
    for (L w = n; w % 3 == 0; w /= 3)
        b++;
    for (L w = n; w % 5 == 0; w /= 5)
        c++;
    for (int s = 0; s < PROFILES; s++) {
        int x = t;
        if (s % 3)
            x = x / (1 + a) * (1 + a + s % 3);
        if ((s / 3) % 2)
            x = x / (1 + b) * (2 + b);
        if (s / 6)
            x = x / (1 + c) * (2 + c);
        check(0 < x && x <= WIDTH);
        freq[s][x] += den / n;
    }
    // Refine the small heights by the proportion of short divisors.
    // At larger heights the M_g array may simply use the whole range.
    int code = represent[t] * 8;
    if (t <= 100) {
        int h = 0;
        for (auto y : f)
            h += int(y.d <= 92);
        code += min(3, h * 4 / t);
    }
    auto &g = compact[code];
    g.height = min(g.height, t);
    int total = 0;
    if (g.height < 500) {
        for (int k = 1; k <= 270; k++) {
            total += (n % k == 0);
            g.counter[k] = max(g.counter[k], total);
        }
    } else
        for (int k = 1; k <= 270; k++)
            g.counter[k] = k;
    L raw = wm[(mask >> 1) + 1024 * min(4, a)], w = raw / n;
    Ratio mult = Ratio::make(den, raw);
    for (auto d : f) {
        int i = rank0[d.v] +
                U * (min(2, __builtin_ctzll(d.d)) + 3 * int(d.d % 3 == 0) + 6 * int(d.d % 5 == 0));
        // d times the inverse weight is rounded down before interpolation.
        int q = 63 - __builtin_clzll(d.d);
        Ratio m{d.d << (60 - q), q};
        auto z = split(w, m.times(mult));
        int b = i * (E + 1) + z.k;
        // sign +1 receives theta_+, -1 receives theta_-. A tie
        // receives their mean. Round its high-side mass downward.
        check(n % d.d == 0);
        L other = n / d.d;
        int sign = max(d.d, other) < CUT ? 0 : (d.d > other) - (d.d < other);
        if (d.d >= CUT)
            check(z.k >= 5 * R);
        auto update = [&](int id, L row) {
            g.amounts[id] += row;
            g.positive[id] += sign > 0 ? row : (sign == 0 ? row / 2 : 0);
        };
        update(b, z.x);
        if (z.y)
            update(b + 1, z.y);
    }
    g.sum += w * t;
    for (int i = top; i >= 0; --i) {
        L pw = 1;
        auto v = f;
        for (int j = 1; pw <= LIM / n / P[i]; j++) {
            pw *= P[i];
            for (auto d : f)
                v.push_back({pw * d.d, d.v * (j + 1)});
            smooth(i - 1, n * pw, t * (j + 1), mask | (1 << i), v);
        }
    }
}
void init() {
    int a = 1;
    for (int i = 1; i <= MAXT; i++) {
        int u = int(lower_bound(bin0, bin0 + U, i) - bin0);
        check(u < U);
        rank0[i] = u;
        if (i <= 230 || i >= a + max(1, a / 36))
            a = i;
        represent[i] = a;
    }
    for (int l = 0; l <= H; l++)
        for (int j = 0; j <= l; j++) {
            choose[l][j] = (j == 0 || j == l) ? 1 : choose[l - 1][j] + choose[l - 1][j - 1];
            pref[l][j] = choose[l][j] + (j ? pref[l][j - 1] : 0);
        }
    smooth(10, 1, 1, 0, {{1, 1}});
    check(roots == 4326835);
    int total = 0;
    for (auto &entry : compact) {
        auto &g = entry.second;
        L sum = 0;
        for (int j = 0; j < int(g.amounts.size()); j++)
            if (L x = g.amounts[j]) {
                g.active.push_back({j, g.positive[j], x - g.positive[j]});
                sum += x;
            }
        check(sum == g.sum);
        total += g.active.size();
        g.positive.clear();
        g.positive.shrink_to_fit();
        g.amounts.clear();
        g.amounts.shrink_to_fit();
    }
    for (int i = 0; i < PROFILES; i++) {
        for (int t = WIDTH; t >= 1; --t) {
            tail[i][t] = tail[i][t + 1] + freq[i][t];
            inv[i][t] = inv[i][t + 1] + freq[i][t] / t;
            ceil_inv[i][t] = ceil_inv[i][t + 1] + (freq[i][t] + t - 1) / t;
        }
        check(tail[i][1] > 0 && tail[i][1] <= A);
    }
    cout << "Smooth roots " << roots << " classes " << compact.size() << " price cells " << total
         << endl;
}
struct Prime {
    L p, a, take;
};
struct Source {
    int threshold;
    L multiplier;
};
struct Band {
    vector<Prime> row;
    L low = INT64_MAX, high = 0;
    Ratio terminal = {A, 100};
    vector<Source> data, low_data;
    const Source &at(int j, int r, int u) const { return data[(2 * (j - 2) + r) * IDX + u]; }
};
vector<Band> list0;
using Law = array<L, H + 1>;
pair<L, L> allowance(int l, int j, int r) {
    if (!r)
        return {pref[l][j], choose[l][j]};
    return {(1 << l) + pref[l - 1][j - 1], choose[l - 1][j - 1]};
}
int factor(int t) { return (1 + t % 3) * (1 + (t / 3) % 2) * (1 + t / 6); }
constexpr int CH = 79;
Law dist[CH], cdf[CH];
L ceilh[CH];
void prepare() {
    L t = 1;
    for (int i = 0; i < CH; i++) {
        dist[i][0] = A;
        ceilh[i] = t;
        t += max(L(1), t / 4);
    }
    check(ceilh[CH - 1] >= 1500000);
}
void evolve_sources(const Band &w) {
    for (int i = 0; i < CH; i++) {
        L init = ceilh[i];
        auto &m = dist[i];
        for (auto &z : w.row) {
            L p = z.p;
            // upper count process with a deterministic ceiling on the
            // initial height including all forced earlier primes.
            auto at = [&](int k) -> L {
                I v = I(init) << k;
                if (v * D >= I(z.a) * (p - 1))
                    return z.take;
                return fit(I(A) * (p - 1) / (p * (I(p - 1) - v)));
            };
            L left = at(0);
            L out = mul(m[0], A - left - 1);
            L pass = mul(m[0], left);
            m[0] = out;
            for (int l = 1; l <= H; l++) {
                L x = at(l);
                L q = mul(m[l], A - x - 1) + pass;
                pass = mul(m[l], x);
                m[l] = q;
            }
        }
        L sum = 0;
        for (int l = 0; l <= H; l++) {
            sum += m[l];
            cdf[i][l] = sum;
            check(0 <= sum && sum <= A);
        }
    }
}
struct Complement {
    int type;
    L T, U, s, c;
    int a, b;
    Complement(int t, L z, L ceil, L f, L g) : type(t), T(z), U(ceil), s(f), c(g) {
        a = min<L>(WIDTH, T / (U * s));
        b = min<L>(WIDTH, T / (U * (s - c)));
    }
    L price(int x, bool upper) const {
        // Integral through index x of one minus the clipped fraction
        // in this layer. Use rounded reciprocals according to its sign.
        x = min(b, x);
        auto m = tail[type];
        if (x <= a)
            return m[1] - m[x + 1];
        auto y = upper ? ceil_inv[type] : inv[type];
        L n = m[1] - m[a + 1], w = m[a + 1] - m[x + 1], z = y[a + 1] - y[x + 1];
        I part = I(T) * z - I(U) * (s - c) * w;
        return n + fit((max(I(0), part) + (upper ? U * c - 1 : 0)) / (U * c));
    }
};
L upper_cap(int u, int j, int r, L low, bool high) {
    int t = u / U, denom = factor(t);
    L d = bin0[u % U];
    // theta = clamp((s - T/t)/c). For the larger divisor
    // theta_+ = clamp((2s - 2T/t)/c). Keep c unchanged.
    L T = low * denom * (1 + high);
    // Sum the drops of the complement against lower cumulative
    // probabilities for the number of additional hits.
    L used = 0;
    for (int l = j; l <= H; l++) {
        auto [s, c] = allowance(l, j, r);
        Complement p(t, T, D * d, s * (1 + high), c);
        if (!p.b)
            break;
        auto [x, y] = l == H ? make_pair(L(2), L(1)) : allowance(l + 1, j, r);
        Complement next(t, T, D * d, x * (1 + high), y);
        // Lower prefix integrals, sampled at the two clipping transitions.
        auto part = [&](int h) {
            L height = min<L>(1500000, ((3 * d * h << j) + 2 * denom - 1) / (2 * denom));
            check(height > 0);
            int ix = lower_bound(ceilh, ceilh + CH, height) - ceilh;
            check(ix < CH);
            return cdf[ix][l - j];
        };
        L a = p.a ? part(p.a) : 0, b = part(p.b);
        L I0 = p.a ? p.price(p.a, false) - (l == H ? 0 : next.price(p.a, true)) : 0;
        L I1 = p.price(p.b, false) - (l == H ? 0 : next.price(p.b, true));
        used += mul(max(L(0), I1), b) + mul(max(L(0), I0), max(L(0), a - b));
    }
    check(used >= 0 && used < A);
    return A - used;
}
L expminus[E + 1];
void sources() {
    // Building the geometric progression by lower multiplication also
    // works at the saturation threshold, where the top is exactly A.
    expminus[E] = A;
    for (int i = E; i > 0; --i)
        expminus[i - 1] = mul(expminus[i], stepdown);
    prepare();
    for (auto &w : list0) {
        evolve_sources(w);
        for (int j = 2; j <= H && first(j + 1, 0) < E; j++)
            for (int r = 0; r <= 1; r++) {
                for (int u = 0; u < IDX; u++) {
                    L alt = upper_cap(u, j, r, w.low, false);
                    check(alt > 0 && alt <= A);
                    int ll = lower_bound(expminus, expminus + E + 1, alt) - expminus;
                    w.low_data.push_back({ll, ll ? fit(I(expminus[ll]) * A / alt) : 0});
                    L pay = max(alt, upper_cap(u, j, r, w.low, true));
                    check(pay > 0 && pay <= A);
                    int k = lower_bound(expminus, expminus + E + 1, pay) - expminus;
                    w.data.push_back({k, k ? fit(I(expminus[k]) * A / pay) : 0});
                }
            }
    }
}
using Series = array<L, E + 1>;
using State = array<array<array<Series, 3>, H + 1>, H + 1>;
using Scores = L[2][LANES][2][H + 1];
// Transfer coefficients for m positives within one band and zero or one
// of these positives marked to use the square of the prime.
using Mass = array<array<L, CROSS + 1>, 3>;
struct Rates {
    Mass finish{}, bill{};
    Ratio b{A, 100}, both{A, 100};
};
L take(const Prime &z, const Bucket &g, int l, int r) {
    L p = z.p, k = 10000 / p;
    L h = L(g.height) << l;
    if (r)
        h += h / 2;
    // The flag records any earlier repeat, independently of selection.
    // All rates in the band use just its starting height and hit count.
    L off = g.counter[k];
    // Earlier rough divisors in this expression have just one such factor.
    for (int u = 0; u < l && u < int(list0.size()) && list0[u].row[0].p <= k; u++)
        off += g.counter[k / list0[u].row[0].p];
    off = min(k, off);
    I X = max(I(0), I(h) * p * p - (off * p + g.counter[k / p]) * (p - 1));
    L d = p * p * (p - 1);
    L out = X * D >= I(z.a) * d ? z.take : fit(I(A) * p * (p - 1) / (d - X));
    check(out > 0 && out <= z.take);
    return out;
}
Rates factors(const Band &w, const Bucket &g, int l, int r) {
    // Flag 0 has had no repeated hit. Flag 1 has a repeat without a
    // selected square. Flag 2 counts a choice of one marked square.
    // Both flags 1 and 2 use exactly the same rate on the next band.
    Rates q;
    q.finish[r][0] = A;
    for (auto &z : w.row) {
        L v = take(z, g, l, r);

        q.b = min(q.b, Ratio::make(A, v));
        q.both = min(q.both, Ratio::make(A, v).times(Ratio::make(z.p, 1)));
        // A terminal bill is accumulated before advancing this prime.
        for (int m = CROSS; m >= 0; --m) {
            for (int flag = 0; flag < 3; flag++) {
                L x = q.finish[flag][m];
                q.bill[flag][m] += mul(x, z.take);
                q.finish[flag][m] = mul(x, A - v);
            }
            if (m) {
                L f0 = q.finish[0][m - 1], f1 = q.finish[1][m - 1], f2 = q.finish[2][m - 1];
                q.finish[0][m] += mul(f0, v - (v + z.p - 1) / z.p);
                q.finish[1][m] += mul(f1, v) + mul(f0, v / z.p);
                q.finish[2][m] += mul(f2, v) + mul(f0 + f1, v / z.p);
            }
        }
    }
    return q;
}
inline void add(const Series &a, Series &b, int start, const Pair &p) {
    if (!(p.x | p.y))
        return;
    int k = p.k, i = start;
    if (i < E - k) {
        for (; i < E - k; i++) {
            L t = a[i];
            if (!t)
                continue;
            b[i + k] += mul(t, p.x);
            b[i + k + 1] += mul(t, p.y);
        }
    }
    L h = 0;
    for (; i <= E; i++)
        h += a[i];
    b[E] += mul(h, p.x + p.y);
}
struct Worker {
    State past{}, term{};
    Scores gains{};
    static void reset(State &table) {
        for (auto &by_hits : table)
            for (auto &by_degree : by_hits)
                for (auto &by_type : by_degree)
                    by_type.fill(0);
    }
    void evolve(const Bucket &g, const Band &w, int stage) {
        // Work downwards, so all sources still refer to the start of this band.
        for (int l = min(stage, H); l >= 0; --l) {
            for (int r = 0; r <= ((l == 0) ? 0 : 2); r++) {
                auto k = factors(w, g, l, r);
                int tag = r == 2;
                for (int m = 0; m <= min(CROSS, H - l); m++) {
                    for (int next = r; next <= 2; next++) {
                        int mark = (next == 2) - tag;
                        if (!k.finish[next][m] && !k.bill[next][m])
                            continue;
                        for (int a = 0; a <= m - mark; a++) {
                            Ratio scalar{A, 0};
                            if (mark)
                                scalar = k.both;
                            for (int i = 0; i < a; i++)
                                scalar = scalar.times(k.b);
                            // a earlier hits used to exponent one in the band.
                            L choices = choose[m - mark][a];
                            L value = k.finish[next][m] * choices, fee = k.bill[next][m] * choices;
                            check(0 <= value && value <= A && 0 <= fee && fee < A);
                            Pair adv = split(value, scalar),
                                 issue = split(fee, scalar.times(w.terminal));
                            for (int j = tag; j <= l; j++) {
                                int b = j + a + mark;
                                if (b >= 2)
                                    add(past[l][j][r], term[l + m][b][next == 2], first(j, tag),
                                        issue);
                                if (m)
                                    add(past[l][j][r], past[l + m][b][next], first(j, tag), adv);
                            }
                        }
                    }
                }
                for (int j = tag; j <= l; j++) {
                    auto &u = past[l][j][r];
                    for (int b = first(j, tag); b <= E; b++)
                        u[b] = mul(u[b], k.finish[r][0]);
                }
            }
        }
    }
    void utility(const Bucket &g, const Band &w, Series &v, Series &p, int j, int r) {
        if (first(j + 1, r) >= E) {
            v[E] = g.sum;
            p[E] = 0; // no benefit at saturation, give only original allowance here.
            return;
        }
        Series full{}, step{}, highFull{}, highStep{};
        L count = 0;
        for (auto [id, plus, minus] : g.active) {
            int u = id / (E + 1), h = id % (E + 1);
            int n = (2 * (j - 2) + r) * IDX + u;
            check(u >= 0 && u < IDX && n >= 0 && size_t(n) < w.data.size());
            // Only a true d below 32 can enter a bin below 5R. Larger
            // bins always use the larger of the two source ceilings.
            const auto &a = h < 5 * R ? w.low_data[n] : w.data[n];
            int i = max(0, a.threshold - h);
            full[i] += plus + minus;
            highFull[i] += plus;
            count += plus;
            if (i) {
                step[i] += mul(plus + minus, a.multiplier);
                highStep[i] += mul(plus, a.multiplier);
            }
        }
        L high = g.sum, y = 0, ys = 0;
        for (int k = E; k >= first(j + 1, r); --k) {
            v[k] = high + y;
            p[k] = count + ys;
            high -= full[k];
            count -= highFull[k];
            y = mul(stepdown, y + step[k]);
            ys = mul(stepdown, ys + highStep[k]);
        }
    }
    void apply(const Bucket &g, const Band &w) {
        for (int j = 2; j <= H; j++)
            for (int r = 0; r < 2; r++) {
                Series v{}, pos{};
                if (I(g.height) * (1 << H) * D * (2 + r) <= 2 * w.high)
                    continue;
                utility(g, w, v, pos, j, r);
                for (int l = j; l <= H; l++) {
                    auto &a = term[l][j][r];
                    auto [s, c] = allowance(l, j, r);
                    L upper = fit(I(s) * D * g.height);
                    L total = fit(I(c) * D * g.height);
                    L avail = clamp(upper - w.high, L(0), total);
                    if (!avail)
                        continue;
                    L shift = first(j + 1, r) >= E ? 0 : min(avail, total - avail);
                    for (int extra = 0; extra < LANES; extra++) {
                        I cost = 0, tip = 0;
                        for (int b = first(j + 1, r); b <= E; b++) {
                            int ix = min(E, b + STRIDE * extra);
                            cost += I(a[b]) * v[ix];
                            tip += I(a[b]) * pos[ix];
                        }
                        // Nonnegative decomposition into the lower share
                        // on all rows and the share difference on large rows.
                        L y = fit(((cost / A) * (avail - shift) + (tip / A) * (2 * shift)) / total);
                        gains[1][extra][r][j] += y;
                        if (w.row.back().p <= 749993 && (!r || w.row.front().p > 270))
                            gains[0][extra][r][j] += y;
                    }
                }
            }
        reset(term);
    }
    void evaluate(const Bucket &g) {
        reset(past);
        past[0][0][0][0] = A;
        int stage = 0;
        for (const auto &w : list0) {
            evolve(g, w, stage);
            stage += w.row.size();
            apply(g, w);
        }
    }
};
void read() {
    ifstream in("census.txt");
    L len, skip;
    check(bool(in >> len >> den >> skip) && len == 114144 && 0 < den && den < A);
    for (auto &x : wm)
        check(bool(in >> x) && x > 0 && x <= den);
    for (int i = 0; i <= 32; i++) {
        L x;
        check(bool(in >> x) && x >= A && x <= 2 * A);
        if (!(i % (32 / R)))
            unit[i / (32 / R)] = x;
    }
    for (int i = 0; i <= 128; i++) {
        L x;
        check(bool(in >> x) && x >= A && x <= 2 * A);
        if (i == 128 - 128 / R)
            stepdown = x / 2;
    }
    for (auto &x : bin0)
        check(bool(in >> x) && x > 0 && x <= 30000);
    check(unit[0] == A && unit[R] == 2 * A && stepdown > 0 && stepdown < A);
    for (int i = 1; i <= R; ++i)
        check(unit[i] > unit[i - 1]);
    check(is_sorted(bin0, bin0 + U) && bin0[U - 1] >= MAXT);
    int p0 = 0;
    L prev = 0;
    for (int i = 0; i < len; i++) {
        L p, a, v;
        check(bool(in >> p >> a >> v) && p > prev && p <= 1500000 && p >= 37 && a > 0 &&
              2 * a < D && p * (D - a) >= 32 * D);
        prev = p;
        if (!p0) {
            list0.emplace_back();
            p0 = p;
        }
        auto &w = list0.back();
        L t = fit(I(A) * D / (p * (D - a)));
        Ratio term = Ratio::make(p * (D - a), D);
        w.row.push_back({p, a, t});
        w.terminal = min(w.terminal, term);
#if defined(C90_FINE) || defined(C90_SIXTEENTH)
        // Use all terminal powers to bound the full hinge. The rows
        // billed here still carry their largest prime to power one.
        L k = 10000 / p;
        I top = (I(p * a + D * k) * p + D * (k / p)) * (p - 1);
        L x = fit((top + p * p - 1) / (p * p));
#else
        L x = p * a + D * (10000 / p + (p <= 100));
#endif
        w.low = min(w.low, x);
        w.high = max(w.high, x);
        if (p <= 270 || FREQ * p >= (FREQ + 1) * p0 || p == 749993)
            p0 = 0;
    }
    check(prev == 1499977);
    cout << "Terminal stages " << len << " last " << prev << " bands " << list0.size() << endl;
}
#ifndef C90_HISTORY_LIBRARY
int main() {
    read();
    init();
    sources();
    // All tables above are read-only during the sweep. Every smooth
    // group has exactly one owner. Sum scores before any further rounding.
    vector<const Bucket *> work;
    for (const auto &row : compact)
        work.push_back(&row.second);
    int jobs = 1;
    if (const char *s = std::getenv("C90_COUNT_JOBS"))
        jobs = std::stoi(s);
    check(1 <= jobs && jobs <= 8);
    atomic<size_t> cursor{0}, finished{0};
    vector<unique_ptr<Worker>> bins;
    for (int j = 0; j < jobs; j++)
        bins.push_back(make_unique<Worker>());
    auto run = [&](int k) {
        for (;;) {
            size_t i = cursor.fetch_add(1);
            if (i >= work.size())
                break;
            bins[k]->evaluate(*work[i]);
            finished.fetch_add(1);
        }
    };
    vector<thread> pool;
    for (int j = 1; j < jobs; j++)
        pool.emplace_back(run, j);
    run(0);
    for (auto &t : pool)
        t.join();
    check(finished.load() == work.size());
    Scores gains{};
    for (const auto &worker : bins)
        for (int a = 0; a < 2; a++)
            for (int b = 0; b < LANES; b++)
                for (int r = 0; r < 2; r++)
                    for (int j = 2; j <= H; j++)
                        gains[a][b][r][j] = fit(I(gains[a][b][r][j]) + worker->gains[a][b][r][j]);
    for (int mode = 0; mode <= 1; mode++)
        for (int extra = 0; extra < LANES; extra++) {
            L sum = 0;
            auto &data = gains[mode][extra];
            for (int j = H; j >= 2; --j) {
                sum += data[0][j] + data[1][j];
                cout << mode << " " << E - STRIDE * extra << " " << j + 1 << " " << data[0][j] << " "
                     << data[1][j] << " " << sum << endl;
            }
        }
}
#endif
