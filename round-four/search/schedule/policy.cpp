#include "walk.hpp"
#include <iomanip>
struct Pair {
    double a, b;
};
using Line = vector<double>;
using Weights = vector<Line>;
Line terminal() {
    const int T = 1500000;
    vector<int> hh, which(maxh + 1, -1);
    for (int h = 1; h <= maxh; h++)
        if (clamp_h(h) == h) {
            which[h] = int(hh.size());
            hh.push_back(h);
        }
    vector<int> t2, t3;
    for (auto h : hh) {
        t2.push_back(which[clamp_h(2 * h)]);
        t3.push_back(which[clamp_h(3 * h)]);
    }
    vector<bool> bad(T + 1, false);
    for (int p = 2; p * p <= T; p++)
        if (!bad[p])
            for (int r = p * p; r <= T; r += p)
                bad[r] = true;
    vector<double> v(hh.size());
    for (int p = T; p > STOP; p--)
        if (!bad[p]) {
            double rho = .43325;
            const double den = 1. / (p * (double)p);
            for (int i = 0; i < (int)hh.size(); i++) {
                const int h = hh[i];
                double b =
                    (2 * (p - 1) * v[t2[i]] + (3. + 1. / (p - 1)) * v[t3[i]] - p * v[i]) *
                    den;
                double a = h * 1. / (p - 1);
                v[i] += (a >= rho || a + h * b >= 1)
                            ? 1. / h + ((a - 1.) / h + b) / (1. - rho)
                            : b / (1. - a);
            }
        }
    vector<double> z(maxh + 1);
    for (int k = 0; k < (int)hh.size(); k++)
        z[hh[k]] = v[k];
    return z;
}
struct Unit {
    double base, b, load, slope;
};
using std::string;
Line backward(const Graph &g, const Line &end, const Line &input, Weights &W, bool change,
              int it, bool repl = true) {
    Line tail;
    for (auto &u : g.back())
        tail.push_back(end[u.h]);
    Line chosen(input.size());
    std::ofstream trace("pass" + std::to_string(it) + ".tsv");
    trace << std::setprecision(12);
    for (int j = int(input.size()) - 1; j >= 0; j--) {
        int p = stages[j].p;
        const double fac = 1. / (double(p) * p);
        const auto &row = g[j];
        Line current(row.size(), 0);
        vector<Unit> values(row.size());
        double sum = 0, loss = 0, neg = 0, universal = -1;
        vector<Pair> vars;
        for (int i = 0; i < (int)row.size(); i++) {
            auto &u = row[i];
            auto v = [&](int a) {
                int c = u.child[a];
                return c < 0 ? 0. : tail[c];
            };
            double base = v(0);
            double b = (2. * (p - 1) * v(1) + (3. + 1. / (p - 1)) * v(2) - p * base) * fac;
            double a = max(0., u.h * 1. / (p - 1) - u.d * 1. / p - u.x * fac);
            double slope = (a - 1.) / u.h + b;
            double weight = W[j][i];
            if (u.h == 1)
                universal = base;
            if (slope >= 0)
                sum += slope * weight;
            else if (a <= .5) {
                vars.push_back({a, -slope * weight});
                neg += -slope * weight;
            } else
                sum += slope * weight;
            values[i] = {base, b, a, slope};
        }
        double d = input[j];
        if (change) {
            d = .49999;
            if (sum > 0) {
                std::sort(vars.begin(), vars.end(), [](Pair a, Pair b) { return a.a > b.a; });
                d = .000001;
                for (auto &[x, y] : vars) {
                    sum -= y;
                    if (sum < 0) {
                        d = std::clamp(std::round(x * 1e6) * 1e-6, 1e-6, .499999);
                        break;
                    }
                }
            }
        }
        chosen[j] = d;
        double diff = 0, free = 0;
        for (int i = 0; i < (int)row.size(); i++) {
            auto [base, b, a, slope] = values[i];
            double h = row[i].h;
            auto score = [&](double delta) {
                if (a >= delta || slope >= 0)
                    return 1. / h + slope / (1. - delta);
                return b / (1. - a);
            };
            double now = score(d);
            current[i] = base + now;
            diff += W[j][i] * (now - score(input[j]));
            double best = score(slope >= 0. ? 0. : 1. - 1. / p);
            free += W[j][i] * (now - best);
            loss += W[j][i] * now;
            if (repl)
                W[j][i] = 1. / (1. - (slope >= 0 ? d : min(a, d)));
        }
        tail.swap(current);
        trace << p << " " << int(std::round(input[j] * 1e6)) << " "
              << int(std::round(d * 1e6)) << " " << diff << " " << free << " " << loss << " "
              << universal << "\n";
    }
    double total = 0;
    for (int k = 0; k < (int)tail.size(); k++)
        total += tail[k] * g[0][k].m.n / S;
    cerr << it << " total " << std::setprecision(12) << total << endl;
    return chosen;
}
void forward(const Graph &g, Weights &W) {
    Line cur;
    for (auto &u : g[0])
        cur.push_back(u.m.n * 1. / S);
    for (int j = 0; j < (int)stages.size(); j++) {
        int p = stages[j].p;
        double f = 1. / (double(p) * p);
        Line next(g[j + 1].size(), 0);
        for (int i = 0; i < (int)g[j].size(); i++) {
            auto add = [&](int a, double y) {
                int k = g[j][i].child[a];
                if (k < 0)
                    return;
                next[k] += cur[i] * y;
            };
            double x = W[j][i];
            add(0, 1 - x / p);
            add(1, 2 * (p - 1) * x * f);
            add(2, (3. + 1. / (p - 1)) * x * f);
        }
        cur.swap(W[j]);
        cur.swap(next);
    }
}
int main(int c, char **v) {
    if (c > 1)
        grain = atoi(v[1]);
    if (c > 2)
        full = S / atoll(v[2]);
    if (c > 3)
        mid = S / atoll(v[3]);
    if (c > 4)
        root_limit = atoll(v[4]);
    make();
    auto g = build();
    Line end = terminal();
    std::ifstream src("reference.txt");
    Line d(stages.size());
    for (auto &x : d) {
        src >> x;
        x *= 1e-6;
    }
    Weights W(stages.size());
    for (int j = 0; j < (int)stages.size(); j++)
        for (auto &u : g[j])
            W[j].push_back(u.m.n * 1. / S);
    for (int it = 0; it < 6; it++) {
        d = backward(g, end, d, W, it > 0, it);
        forward(g, W);
    }
}
