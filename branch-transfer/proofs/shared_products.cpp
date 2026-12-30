// Count simultaneous full rectangles among the original moduli.
// Use the exact early-hit and forced-column experiments of joint_count.cpp.
#define C90_HISTORY_LIBRARY
#include "joint_count.cpp"

namespace common_rows {
constexpr int cut = 32, types = 4, modes = 6;
constexpr int level[modes] = {1, 2, 3, 4, 6, 12};
using Table = array<array<I, cut + 1>, E + 1>;
Table bank[modes][types]{};
struct Range {
    L small, large, peak = 0;
};
vector<Range> ends;

void exposure(const Bucket &g, const Range &band) {
    int t = g.height;
    L p = band.small;
    int k = int(10000 / p);
    for (int l = 2; l <= H; l++) {
        L off = g.counter[k];
        for (int j = 0; j < l && list0[j].row[0].p <= k; j++)
            off += g.counter[k / list0[j].row[0].p];
        off = min(L(k), off);
        // The contribution of extra current powers is available
        // even without using any earlier repeats.
        L height = L(t) << l;
        L T = max(L(0), band.peak + D * off + (D * g.counter[k / p] + p - 1) / p -
                            (height * D) / (band.large - 1));
        for (int r = 0; r < 2; r++) {
            L total = height * (2 + r) / 2;
            if (total * D <= T)
                continue;
            for (int j = 2; j <= l; j++) {
                auto [s, c] = allowance(l, j, r);
                L maxslot = D * t * c, earlier = D * (total - s * t);
                auto &src = term[l][j][r];
                int kind = r + 2 * (j > 2);
                for (int mode = 0; mode < modes; mode++) {
                    // Leave at most 1/level of the unweighted price
                    // on each group. The groups with more primes go first.
                    L den = maxslot * level[mode];
                    L raw = clamp((total * D - T) * level[mode] - earlier, L(0), maxslot);
                    if (!raw)
                        continue;
                    int h = int(raw * cut / den);
                    L fraction = raw * cut - den * h;
                    check(h <= cut && (!fraction || h < cut));
                    auto &hist = bank[mode][kind];
                    for (int z = first(j + 1, r); z <= E; z++) {
                        L x = src[z];
                        if (!x)
                            continue;
                        L part = fraction ? fit(I(x) * fraction / den) : 0;
                        if (h)
                            hist[z][h] += x - part;
                        if (part)
                            hist[z][h + 1] += part;
                    }
                }
            }
        }
    }
    term = State{};
}

struct Column {
    L mass[cut + 1]{};
    L lower[cut + 1]{};
};
struct Sum {
    array<Column, E + 1> input{};
    vector<int> bins;
    void start(int mode, int group, L w) {
        bins.clear();
        for (int z = first(3, 0); z <= E; z++) {
            I sum = 0;
            auto &row = input[z];
            row = Column{};
            for (int h = 1; h <= cut; h++) {
                I t = 0;
                for (int j = 0; j < types; j++)
                    if ((!(j & 1) || (group & 1)) && (!(group & 2) || (j & 2)))
                        t += bank[mode][j][z][h];
                // Divide before multiplying to keep the inner operation small.
                L x = fit((t >> 60) * w + (((t % A) * w) >> 60));
                sum += x;
                row.mass[h] = x;
            }
            if (!sum)
                continue;
            bins.push_back(z);
            row.mass[0] = fit(sum);
            for (int h = 1; h <= cut; h++) {
                row.lower[h] = row.lower[h - 1] + fit(I(row.mass[h]) * h / cut);
                row.mass[h] = row.mass[h - 1] - row.mass[h];
                check(row.mass[h] >= 0);
            }
            check(row.mass[cut] == 0);
        }
    }
    L price(const L *table) const {
        L y = 0;
        for (int z : bins) {
            auto &row = input[z];
            L t = table[z];
            int j = t >> 55;
            y += row.lower[j] + mul(t, row.mass[j]);
        }
        check(0 <= y && y <= A);
        return y;
    }
};
Sum revenues[modes][types];
void calculate(int code, const Bucket &g) {
    for (auto &policy : bank)
        for (auto &row : policy)
            row = Table{};
    int stage = 0;
    past = State{};
    past[0][0][0][0] = A;
    for (size_t i = 0; i < list0.size(); i++) {
        auto &w = list0[i];
        evolve(g, w, stage);
        exposure(g, ends[i]);
        stage += w.row.size();
    }
    for (int k = 0; k < modes; k++)
        for (int t = 0; t < types; t++)
            revenues[k][t].start(k, t, g.sum);
    cout << "Group " << code << " " << g.height << " " << g.sum << endl;
    int size;
    check(bool(cin >> size) && size > 0 && size <= 100);
    for (int i = 0; i < size; i++) {
        int s;
        check(bool(cin >> s) && s >= 1);
        if (s > g.height)
            continue;
        array<L, 2 * E + 1> grid;
        for (auto &v : grid)
            check(bool(cin >> v) && 0 <= v && v <= A);
        check(is_sorted(grid.begin(), grid.end()));
        for (int t = 0; t < types; t++) {
            cout << s << " " << t;
            L last = A;
            for (int k = 0; k <= E; k += 2) {
                L y = 0;
                for (int mode = 0; mode < modes; mode++)
                    y = max(y, revenues[mode][t].price(grid.data() + E - k));
                check(y <= last);
                last = y;
                cout << " " << y;
            }
            cout << endl;
        }
    }
}
} // namespace common_rows
#ifndef C90_PRODUCTS_LIBRARY
int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    read();
    init();
    for (const auto &band : list0) {
        common_rows::Range z{band.row.front().p, band.row.back().p};
        for (const auto &t : band.row)
            z.peak = max(z.peak, t.p * t.a);
        check(z.small > 270 || z.small == z.large);
        common_rows::ends.push_back(z);
    }
    for (const auto &v : compact)
        common_rows::calculate(v.first, v.second);
    cout << "Done " << common_rows::cut << " " << E << endl;
}
#endif
