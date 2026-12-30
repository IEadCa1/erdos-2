// Joint prices on groups with several smooth divisors.
#define C90_HISTORY_LIBRARY
#include "joint_count.cpp"
namespace grouped {
constexpr int caps[] = {0,  1,  2,  3,  4,  7,  8,  15, 16, 31, 32, 48, 63,
                        64, 79, 80, 85, 87, 89, 90, 91, 92, 93, 94, 95, 99};
constexpr int n = sizeof(caps) / sizeof(int);
constexpr int top = 176, low = 56, Z = top + 12;
static_assert(Z < E);
struct Shape {
    int base;
    L hi[n]{};
    vector<L> rows;
    Shape(int b) : base(min(b, Z)), rows((Z - base + 1) * n, 0) {}
    L *at(int i) { return rows.data() + i * (Z - base + 1); }
};
using ShapeList = vector<Shape>;
struct Shelf {
    Law prob[CH];
    ShapeList hist;
    Shelf() {
        for (int j = 2; j <= H; j++)
            for (int r = 0; r < 2; r++)
                hist.emplace_back(first(j + 1, r));
    }
};
vector<Shelf> book;
void begin_data() {
    expminus[E] = A;
    for (int i = E; i > 0; --i)
        expminus[i - 1] = mul(stepdown, expminus[i]);
    prepare();
    book.reserve(list0.size());
    for (auto &w : list0) {
        evolve_sources(w);
        book.emplace_back();
        auto &v = book.back();
        for (int a = 0; a < CH; a++)
            v.prob[a] = dist[a];
    }
}
// For a fixed level l there are t-m slots per group. Fill them in
// decreasing degree order, normalizing per true divisor. The history
// count t here is the common lower height of a smooth class.
inline L rate(L high, int t, int l, int j, int r, int m, bool up) {
    auto [s, c] = allowance(l, j, r);
    L count = L(t - m) * D;
    L fees = high - (L(t) * D << l) * (2 + r) / 2;
    L rest = ((L(1) << l) * (2 + r) / 2 - s) * count;
    L value = clamp(-fees - rest, L(0), count * c);
    L den = D * t * c;
    return fit((I(value) * A + (up ? den - 1 : 0)) / den);
}
void add_group(const Bucket &g, const Band &w, Shelf &v) {
    int t = g.height;
    for (int j = 2; j <= H; j++) {
        int ix = lower_bound(ceilh, ceilh + CH, min(L(1500000), (3 * L(t) << j) / 2)) - ceilh;
        check(ix < CH);
        auto &model = v.prob[ix];
        for (int r = 0; r < 2; r++) {
            auto &bank = v.hist[2 * (j - 2) + r];
            int origin = first(j + 1, r);
            // Upper source cost under the forced experiment, integrated
            // over all smooth roots, including the actual divisor count.
            for (int i = 0; i < n && caps[i] < t; i++) {
                int m = caps[i];
                L ceiling = fit((I(A) * (t - m) + t - 1) / t);
                L reserved = 0;
                for (int z = 0; z + j <= H; z++) {
                    L used = rate(w.low, t, z + j, j, r, m, true);
                    if (used == ceiling)
                        break;
                    check(used <= ceiling);
                    reserved += mul(model[z], ceiling - used);
                }
                check(reserved <= ceiling);
                bank.hi[i] += fit((I(g.sum) * (ceiling - reserved) + A - 1) >> 60);
            }
            for (int l = j; l <= H; l++) {
                auto &arr = term[l][j][r];
                L gross = 0;
                for (int b = max(Z, origin); b <= E; b++)
                    gross += arr[b];
                // Weight in this history group before the common cap on r.
                L weights[n];
                int end = 0;
                for (int i = 0; i < n && caps[i] < t; i++) {
                    L m = mul(g.sum, rate(w.high, t, l, j, r, caps[i], false));
                    weights[end++] = m;
                    bank.at(i)[Z - bank.base] += mul(gross, m);
                }
                for (int b = origin; b < Z; b++)
                    if (arr[b]) {
                        for (int i = 0; i < end; i++)
                            bank.at(i)[b - origin] += mul(arr[b], weights[i]);
                    }
            }
        }
    }
    term = State{};
}
void calculate(const Bucket &g) {
    int stage = 0;
    past = State{};
    past[0][0][0][0] = A;
    for (size_t i = 0; i < list0.size(); i++) {
        auto &w = list0[i];
        evolve(g, w, stage);
        add_group(g, w, book[i]);
        stage += w.row.size();
    }
}
void report(int i) {
    L income[2][top - low + 1][2][H + 1]{};
    for (size_t k = 0; k < list0.size(); k++) {
        auto &w = list0[k];
        auto &v = book[k];
        for (int j = 2; j <= H; j++)
            for (int r = 0; r < 2; r++) {
                auto &bank = v.hist[2 * (j - 2) + r];
                L pay = bank.hi[i];
                check(0 <= pay && pay <= 7 * A);
                // Division by eight puts this in the unit interval.
                // The exponent adjustment below is 3 times 4.
                L cap = max(L(1), (pay + 7) / 8);
                int sat = lower_bound(expminus, expminus + E + 1, cap) - expminus;
                L y = 0;
                auto row = bank.at(i);
                for (int b = bank.base; b <= Z; ++b)
                    y += row[b - bank.base];
                if (!y)
                    continue;
                for (int a = low; a <= top; a++) {
                    L claim = y;
                    int off = E - a - 12;
                    for (int b = bank.base; b < sat - off; b++)
                        if (L h = row[b - bank.base])
                            claim -= h - fit(I(h) * expminus[b + off] / cap);
                    check(0 <= claim && claim <= y);
                    income[1][a - low][r][j] += claim;
                    if (w.row.back().p <= 749993 && (!r || w.row.front().p > 270))
                        income[0][a - low][r][j] += claim;
                }
            }
    }
    for (int mode = 0; mode < 2; mode++)
        for (int a = low; a <= top; a++) {
            L u = 0, w = 0;
            for (int j = H; j >= 2; --j) {
                u += income[mode][a - low][0][j];
                w += income[mode][a - low][1][j];
                if (j <= 3)
                    cout << caps[i] + 1 << " " << mode << " " << a << " " << j + 1 << " " << u
                         << " " << w << "\n";
            }
        }
    cout.flush();
}
} // namespace grouped
int main() {
    read();
    init();
    grouped::begin_data();
    for (const auto &x : compact) {
        grouped::calculate(x.second);
    }
    for (int i = 0; i < grouped::n; i++)
        grouped::report(i);
}
