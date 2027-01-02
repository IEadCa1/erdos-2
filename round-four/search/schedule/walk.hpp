#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
using std::array;
using std::max;
using std::min;
using std::vector;
using I = __int128_t;
using L = int64_t;
using U = uint64_t;
constexpr int P0 = 47, STOP = 180000, B = 212;
constexpr int OLD[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43};
constexpr int SIG = 96;
constexpr L S = L(1) << 53, RATE = L(1) << 35;
constexpr int GRID = 1 << 14;
constexpr L CAP = 5 * RATE / 2;
int extra = 1000;
L ceiling[STOP + 1];
int grain = 64, maxh = 1 << 20;
L root_limit = 100000000000LL;
int ex = 20;
L full = S / 100000, mid = S / 10000000;
struct Fault {
    const char *site;
    int line;
};
#define CHECK(x)                                                                             \
    do {                                                                                     \
        if (!(x))                                                                            \
            throw std::runtime_error(std::string("invariant ") + #x + " at " + __FILE__ +    \
                                     " " + std::to_string(__LINE__));                        \
    } while (0)
inline L safe(I x, int line = __builtin_LINE()) {
    if (!(x >= INT64_MIN && x <= INT64_MAX)) {
        fprintf(stderr, "overflow at %d: %.8g\n", line, double(x));
        throw std::overflow_error("safe");
    }
    return (L)x;
}
inline L ceil_pos(I a, I b) {
    CHECK(a >= 0 && b > 0);
    return safe((a + b - 1) / b);
}
inline I wide_div(I a, I b) {
    CHECK(b > 0);
    return a < 0 ? -1 - ((-1 - a) / b) : a / b;
}
inline L divide(I a, I b, int line = __builtin_LINE()) { return safe(wide_div(a, b), line); }
inline L add(L a, L b) { return safe(I(a) + b); }
int clamp_h(int h) {
    if (h >= maxh)
        return maxh;
    int u = 1;
    while (h >= 2 * grain * u)
        u *= 2;
    return (h / u) * u;
}
int pos[B + 1], level[SIG], LIM;
using Digs = array<uint8_t, SIG>;
struct Stage {
    int p, k, d, pos;
};
vector<Stage> stages;
vector<L> start;
int roots = 0;
void make() {
    std::ifstream w("barW.txt"), f("reference.txt");
    CHECK(w && f);
    start.resize(1 << 14);
    for (auto &v : start) {
        L x;
        CHECK(w >> x && x > 0 && x <= (1LL << 60));
        v = x / (1LL << 7);
    }
    bool used[B + 1] = {};
    for (int p = 2; p <= STOP; p++) {
        bool prime = true;
        for (int t = 2; t * t <= p; t++)
            if (p % t == 0) {
                prime = false;
                break;
            }
        if (!prime)
            continue;
        if (p < P0)
            continue;
        int q;
        CHECK(f >> q && q >= 0 && q <= 500000);
        int k = 10000 / p;
        used[k] = true;
        stages.push_back({p, k, int(I(q) * GRID / 1000000), 0});
    }
    CHECK(stages.size() == 16328 && stages[0].p == 47);
    LIM = 0;
    for (int i = 0; i <= B; i++)
        if (used[i]) {
            CHECK(LIM < SIG);
            level[LIM] = i;
            pos[i] = LIM++;
        }
    for (int i = 1; i <= B; i++)
        if (!used[i])
            pos[i] = pos[i - 1];
    for (auto &v : stages) {
        ceiling[v.p] = RATE * GRID / (GRID - min(GRID * 3 / 5, v.d + GRID * extra / 1000));
        v.pos = pos[v.k];
        CHECK(level[v.pos] == v.k && level[pos[v.k / v.p]] == v.k / v.p);
    }
}
struct Sig {
    int h = 0;
    Digs d{};
    bool operator==(const Sig &v) const { return h == v.h && d == v.d; }
};
struct Mass {
    L n = 0, lo = 0, hi = 0;
};
struct Point {
    Sig a;
    Mass m;
};
struct Node {
    Mass m;
    int h;
    uint8_t d, x;
    int child[3];
};
using Layer = vector<Node>;
using Graph = vector<Layer>;
struct Hash {
    std::size_t operator()(const Sig &a) const {
        U z = U(a.h) * 0x9e3779b97f4a7c15ULL;
        for (int j = 0; j < SIG; j += 8) {
            U y;
            memcpy(&y, a.d.data() + j, 8);
            z = (z ^ y) * 0xc6a4a7935bd1e995ULL;
        }
        return z ^ (z >> 35);
    }
};
struct Builder {
    vector<Point> data;
    std::unordered_map<Sig, int, Hash> index;
    int top;
    Builder(int mx) : top(mx) {}
    int insert(Sig a, Mass m) {
        if (!m.n && !m.hi)
            return -1;
        std::fill(a.d.begin() + top + 1, a.d.end(), 0);
        Sig key{};
        if (m.n >= full || top <= 5)
            key = a;
        else {
            bool fine = m.n >= mid;
            key.h = a.h + (fine ? (1 << 22) : (1 << 23));
            int z = 0;
            const int pts[] = {2, 4, 9, 20, 47, 100, 212};
            for (int l : pts) {
                int g = min(pos[l], top);
                int den = fine ? (l <= 20    ? 1
                                  : l <= 100 ? 2
                                             : 3)
                               : (l <= 9    ? 1
                                  : l <= 47 ? 3
                                            : 6);
                key.d[z++] = a.d[g] / den;
                if (g == top)
                    break;
            }
        }
        auto [it, inserted] = index.emplace(key, int(data.size()));
        if (inserted)
            data.push_back({a, m});
        else {
            auto &[b, v] = data[it->second];
            for (int j = 0; j <= top; j++)
                b.d[j] = max(b.d[j], a.d[j]);
            v.n = add(v.n, m.n);
            v.lo = add(v.lo, m.lo);
            v.hi = add(v.hi, m.hi);
        }
        return it->second;
    }
    vector<Point> purge(Layer *last) {
        std::unordered_map<Sig, int, Hash> unique;
        vector<int> back(data.size(), -1);
        vector<Point> now;
        for (int i = 0; i < (int)data.size(); i++) {
            auto &x = data[i];
            auto [it, fresh] = unique.emplace(x.a, int(now.size()));
            back[i] = it->second;
            if (fresh)
                now.push_back(x);
            else {
                auto &v = now[it->second].m;
                v.n = add(v.n, x.m.n);
                v.lo = add(v.lo, x.m.lo);
                v.hi = add(v.hi, x.m.hi);
            }
        }
        vector<int> code(now.size(), -1);
        int dst = 0;
        for (int i = 0; i < (int)now.size(); i++) {
            auto v = now[i].m;
            if (!v.n || !v.lo)
                continue;
            CHECK(0 < v.lo && v.lo <= v.n && v.n <= v.hi);
            code[i] = dst;
            now[dst++] = now[i];
        }
        now.resize(dst);
        if (last)
            for (auto &u : *last)
                for (auto &j : u.child)
                    if (j >= 0)
                        j = code[back[j]];
        return now;
    }
};
void initial(Builder &b, int j, L n, int t, int mask, const vector<int> &divs) {
    if (j < 14) {
        vector<int> next = divs;
        int p = OLD[j], u = 1;
        for (int a = 1;; a++) {
            initial(b, j + 1, n, t * a, mask, next);
            if (n > root_limit / p)
                break;
            n *= p;
            mask |= 1 << j;
            if (u <= B / p) {
                u *= p;
                for (int x : divs)
                    if (x * u <= B)
                        next.push_back(x * u);
            }
        }
        return;
    }
    roots++;
    uint8_t mark[B + 1] = {}, d[B + 1] = {};
    for (int v : divs)
        mark[v] = 1;
    for (int e = 0; e <= ex; e++) {
        int h = t * (e + 1);
        L m = safe(I(start[mask | (e > 0)]) * h / n / (1 << e));

        Sig a{};
        a.h = clamp_h(h);
        int acc = 0;
        for (int r = 0; r < LIM; r++) {
            int k = level[r];
            for (int x = (r ? level[r - 1] : 0) + 1; x <= k; x++)
                if (!(x & ((1 << e) - 1)))
                    acc += mark[x >> e];
            d[k] += acc;
            a.d[r] = d[k];
            CHECK(d[k] <= k && d[k] <= h);
        }
        if (m)
            b.insert(a, {m, m, m});
    }
}
struct Price {
    I den, a;
    L cap;
    int hinge;
    Price(const Node &u, int p) {
        den = I(p) * p * (p - 1);
        a = max(I(0), I(u.h) * p * p - I(p - 1) * (I(u.d) * p + u.x));
        cap = a * 5 >= den * 3 ? CAP : safe(den * RATE / (den - a));
        cap = min(cap, ceiling[p]);
        hinge = a >= den ? GRID : int(a * GRID / den);
    }
    L rate(int j) const { return min(cap, RATE * GRID / (GRID - j)); }
};
L push(L m, L x, int p, int a, bool ceil = false) {
    I b = a == 0 ? I(p) * RATE : I(p) * p * RATE * (a == 1 ? 1 : p - 1);
    I f = a == 0 ? b - x : I(x) * (a == 1 ? 2 * (p - 1) : 3 * p - 2);
    return safe((I(m) * f + (ceil ? b - 1 : 0)) / b);
}
using std::cerr;
using std::endl;
Graph build() {
    auto base = Builder(LIM - 1);
    initial(base, 1, 1, 1, 0, {1});
    auto now = base.purge(nullptr);
    cerr << "odd " << roots << " sig " << LIM << " roots " << now.size() << endl;
    L tot = 0, maxsize = 0;
    Graph graph(stages.size() + 1);
    double sum = 0;
    for (int j = 0; j < (int)stages.size(); j++) {
        auto st = stages[j];
        int p = st.p;
        Builder next(j + 1 < (int)stages.size() ? stages[j + 1].pos : 0);
        auto &out = graph[j];
        out.reserve(now.size());
        tot += now.size();
        maxsize = max(maxsize, L(now.size()));
        L nom = 0, hih = 0;
        for (auto &x : now) {
            auto [n, lo, hi] = x.m;
            auto &t = x.a;
            nom = add(nom, n);
            hih = max(hih, hi);
            Node u{x.m, t.h, t.d[st.pos], t.d[pos[st.k / p]], {-1, -1, -1}};
            Price q(u, p);
            L ref = q.rate(st.d);
            sum += double(n) / S *
                   max(0., 1. + (double(q.a) / double(q.den) - 1.) * GRID / (GRID - st.d)) /
                   t.h;
            for (int a = 0; a < 3; a++) {
                Mass m = {push(n, ref, p, a), push(lo, a ? RATE : q.cap, p, a),
                          push(hi, a ? q.cap : RATE, p, a, true)};
                Sig to = t;
                if (a) {
                    to.h = clamp_h(t.h * (a + 1));
                    if (p <= st.k)
                        for (int l = pos[p]; l <= next.top; l++) {
                            int k = level[l];
                            CHECK(level[pos[k / p]] == k / p);
                            to.d[l] = min(k, t.d[l] + t.d[pos[k / p]]);
                        }
                }
                u.child[a] = next.insert(to, m);
            }
            out.push_back(u);
        }
        if (p < 110 || p == 199 || p == 499 || p == 997 || p == 1999 || p == 4999 ||
            p == 9973 || p == 179999)
            fprintf(stderr, "%d %d %lld %.7f %.7f %.9f\n", p, (int)now.size(), (long long)tot,
                    double(nom) / S, double(hih) / S, sum);
        now = next.purge(&out);
    }
    for (auto &x : now)
        graph.back().push_back({x.m, x.a.h, 0, 0, {-1, -1, -1}});
    cerr << "nodes " << tot << " largest " << maxsize << " memory "
         << sizeof(Node) * tot / (1 << 20) << endl;
    return graph;
}
