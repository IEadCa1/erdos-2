// Reciprocal potentials on the merged graph. See CONTROLS.md.
// Every value entering a bound is an integer with explicit rounding.
#pragma once
#include "after.hpp"
#include "walk.hpp"
using std::pair;
struct Fwd {
    L d = 0, h = 0;
};
struct Knot {
    I intercept = 0, slope = 0;
};
// A lower chord in c=GRID/(GRID-j), stored by two differences.
// Lower both coefficients before adding the contribution on [l,r).
struct Hull {
    array<Knot, GRID + 1> df;
    void add_one(int a, I x, I y) {
        df[a].intercept += x;
        df[a].slope += y;
    }
    void chord(int l, int r, L x, L y) {
        I z = I(x) - y;
        I a = I(x) + wide_div(z * (GRID - r), r - l);
        I b = wide_div(-z * (GRID - r) * (GRID - l), r - l);
        add_one(l, a, b);
        add_one(r, -a, -b);
    }
    pair<L, int> solve() {
        I at = 0, sl = 0;
        L value = INT64_MAX;
        int id = -1;
        for (int i = 0; i < GRID; i++) {
            at += df[i].intercept;
            sl += df[i].slope;
            df[i] = {};
            L price = safe(at + wide_div(sl, GRID - i));
            if (price < value) {
                value = price;
                id = i;
            }
        }
        return {value, id};
    }
};
inline L isqrt(I n) {
    CHECK(n > 0);
    U head = U(n >> 64);
    int b = head ? (128 - __builtin_clzll(head)) : (64 - __builtin_clzll(U(n)));
    I x = I(1) << ((b + 1) / 2);
    while (true) {
        I y = (x + n / x) / 2;
        if (y >= x)
            return safe(x);
        x = y;
    }
}
// Lower bound for min_{lo/n <= r <= hi/n} (yr+a/r). A comparison
// tie after rounding can use AM-GM if both coefficients are positive.
inline L phi(Mass m, L y, L a) {
    L y1 = divide(I(y) * m.hi, m.n), a1 = divide(I(a) * m.n, m.hi);
    if (a > 0 && (y <= 0 || y1 < a1))
        return add(y1, a1);
    L y0 = divide(I(y) * m.lo, m.n), a0 = divide(I(a) * m.n, m.lo);
    if (a <= 0)
        return min(add(y1, a1), add(y0, a0));
    if (y0 > a0)
        return add(y0, a0);
    return safe(I(2) * isqrt(I(y) * a));
}
constexpr int multV = 60, funcV = 78, boost = 108, density = 24, hard = 72;
int widthppm = 0;
struct Tariff {
    Price q;
    int p;
    L n, ref;
    int h;
    I base, cross;
    L pos[3] = {}, neg[3] = {}, lb[3] = {};
    L v = 0;
    Tariff(const Node &u, Stage st)
        : q(u, st.p), p(st.p), n(u.m.n), ref(q.rate(st.d)), h(u.h) {
        if (widthppm > 0 && q.a < q.den) {
            // A downward round suffices for the smaller effective hinge.
            q.a = max(I(0), q.a - (I(widthppm) * (q.den - q.a) + 999999) / 1000000);
            q.hinge = int(q.a * GRID / q.den);
        }
    }
    L pay(int r, bool upward = false) const {
        if (q.hinge <= r)
            return 0;
        I bot = q.den * (GRID - r) * h;
        I top = I(n) * (q.a * GRID - q.den * r);
        return safe((top + (upward ? bot - 1 : 0)) / bot);
    }
    // The heuristic v selects a dual potential only. Use the exact
    // floored transport on each edge to reproduce its destination mass.
    Fwd prep(const Node &u, Stage st, const Layer &next, const vector<Fwd> &future) {
        L a = pay(st.d);
        v = ceil_pos(I(pay(st.d * multV / 100, true)) * funcV, 100);
        if (q.a < q.den)
            v = max(v, ceil_pos(I(a) * boost, 100));
        if (q.a >= q.den)
            v = ceil_pos(I(v) * hard, 100);
        Fwd out{a - v, v};
        for (int e = 0; e < 3; e++) {
            int k = u.child[e];
            if (k < 0)
                continue;
            L m = next[k].m.n, f = push(n, ref, p, e);
            auto [d, r] = future[k];
            CHECK(f <= m && r >= 0);
            pos[e] = safe(I(r) * f / m);
            neg[e] = ceil_pos(I(r) * f, m);
            lb[e] = divide(I(d) * n, m);
            out.h = add(out.h, neg[e]);
            out.d = add(out.d, divide(I(d) * f, m));
        }
        base = I(lb[0]) - out.d;
        cross =
            I(2) * (p - 1) * (p - 1) * lb[1] + I(3 * p - 2) * lb[2] - I(p) * (p - 1) * lb[0];
        return out;
    }
    // The edge coefficients of the linear terms can have either sign.
    // Round before averaging. The reciprocal terms switch rounding with
    // x-ref. There are at most three ceiling errors in alpha.
    L value(Mass m, int d) const {
        L x = q.rate(d);
        L y = safe(I(pay(d)) + base + divide(I(x) * cross, I(p) * p * (p - 1) * RATE));
        auto &hit = x >= ref ? pos : neg;
        auto &miss = x >= ref ? neg : pos;
        L a = safe(I(v) + divide((I(hit[1]) + hit[2]) * (x - ref), x) +
                   divide(I(miss[0]) * (ref - x), I(p) * RATE - x));
        return safe(I(phi(m, y, a)) - v - 3);
    }
};
vector<int> points(Stage st) {
    vector<int> z;
    for (int a = 0; a < GRID; a += GRID / density)
        z.push_back(a);
    z.push_back(min(3 * GRID / 5, st.d + GRID * extra / 1000));
    z.push_back(3 * GRID / 5);
    z.push_back(3 * GRID / 5 + 1);
    for (int j = 1; j < 10; j++)
        z.push_back(GRID - (GRID >> j));
    for (int a : {0, GRID / 128, GRID / 64, GRID / 32})
        for (int k : {-1, 1})
            if (st.d + k * a >= 0)
                z.push_back(st.d + k * a);
    z.push_back(GRID - 1);
    std::sort(z.begin(), z.end());
    z.erase(unique(z.begin(), z.end()), z.end());
    return z;
}
struct Row {
    int p, j;
    L same, free, reference;
};
vector<Row> calc(const Graph &g, const vector<L> &final, L &first) {
    vector<Row> cost(stages.size());
    vector<Fwd> future;
    L recovered = 0;
    for (auto &u : g.back()) {
        L gross = safe(I(u.m.n) * final[u.h] / VUNIT);
        L q = safe(I(gross) * tailV / 100);
        // gross*r - ((gross-q)*r + q*(1-1/r)) >= q
        // by r + 1/r >= 2. The entire constant is available at the end.
        recovered = add(recovered, q);
        future.push_back({gross - q, q});
    }
    Hull hull{};
    for (int j = int(stages.size()) - 1; j >= 0; j--) {
        auto st = stages[j];
        const auto &layer = g[j];
        const auto &next = g[j + 1];
        auto grid = points(st);
        vector<Fwd> now(layer.size());
        L free = 0, ref = 0;
        for (int i = 0; i < (int)layer.size(); i++) {
            const auto &u = layer[i];
            Tariff z(u, st);
            now[i] = z.prep(u, st, next, future);
            int t = z.q.hinge;
            L mn = INT64_MAX, prev = 0;
            int before = -1;
            auto eval = [&](int r) {
                L x = z.value(u.m, r);
                if (r == st.d)
                    ref = add(ref, x);
                if (before >= 0)
                    hull.chord(before, r, prev, x);
                before = r;
                prev = x;
                mn = min(mn, x);
            };
            for (int r : grid) {
                if (t > before && t < r)
                    eval(t);
                eval(r);
            }
            hull.add_one(GRID - 1, prev, 0);
            free = add(free, mn);
        }
        auto [same, arg] = hull.solve();
        CHECK(free <= same + 2 * (L)layer.size());
        cost[j] = {st.p, arg, max(same, free), free, ref};
        future.swap(now);
        if (st.p == 47 || st.p == 997 || st.p == 4999 || st.p == 49999)
            cerr << "Backward at " << st.p << endl;
    }
    cerr << "Terminal constant " << recovered << endl;
    first = recovered;
    for (auto u : future)
        first = add(first, u.d);
    return cost;
}
void show(std::ostream &os, const vector<Row> &rs, L start) {
    L x = start, y = start, z = start;
    os << "base " << start << "\n";
    for (auto r : rs) {
        x = add(x, r.same);
        y = add(y, r.free);
        z = add(z, r.reference);
        os << r.p << " " << r.j << " " << r.same << " " << r.free << " " << r.reference
           << "\n";
    }
    os << "total " << x << " " << y << " " << z << std::endl;
}
