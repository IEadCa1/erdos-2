// Terminal Bellman minorant. Each remaining state may choose its own
// rate. The depth >= 2 multiplier is reduced to three in this part.
#pragma once
#include "walk.hpp"
constexpr L VUNIT = L(1) << 60;
constexpr int TAIL = 1500000, tailV = 75;
vector<L> terminal() {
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
        CHECK(t2.back() >= 0 && t3.back() >= 0);
    }
    vector<bool> bad(TAIL + 1, false);
    for (int p = 2; p * p <= TAIL; p++)
        if (!bad[p])
            for (int r = p * p; r <= TAIL; r += p)
                bad[r] = true;
    vector<L> v(hh.size());
    int nr = 0;
    for (int p = TAIL; p > STOP; p--)
        if (!bad[p]) {
            nr++;
            const I den = I(p) * p;
            for (int i = 0; i < (int)hh.size(); i++) {
                const int h = hh[i];
                I b = I(2 * (p - 1)) * v[t2[i]] + 3 * I(v[t3[i]]) - I(p) * v[i];
                CHECK(b >= 0);
                I add = (b * (p - 1) + I(VUNIT) * den) / (den * (p - 1));
                if (h < p - 1)
                    add = min(add, b * (p - 1) / (den * (p - 1 - h)));
                v[i] = safe(v[i] + add);
                CHECK(i == 0 || v[i] >= v[i - 1]);
            }
        }
    vector<L> z(maxh + 1);
    for (int k = 0; k < (int)hh.size(); k++)
        z[hh[k]] = v[k];
    CHECK(nr == 97813 && hh.size() == 1792);
    cerr << "terminal " << nr << " grid " << hh.size() << " cap " << v.back() << endl;
    return z;
}
