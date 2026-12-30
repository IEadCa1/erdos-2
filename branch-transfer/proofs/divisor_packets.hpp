// Additional upper table for disjoint sets of divisors.
// This header is inserted into the direct upper implementation by
// divisor_packets.py. All rates and arithmetic helpers come from it.
namespace packets {
using Ar = array<U, 5>;
struct Entry {
    Ar m;
    bool operator==(const Entry &b) const { return m == b.m; }
};
struct Hash {
    size_t operator()(const Entry &a) const {
        U y = a.m[4];
        for (int j = 0; j < 4; j++) {
            y ^= a.m[j] + 0x9e3779b97f4a7c15ULL + (y << 6) + (y >> 2);
        }
        return (y ^ (y >> 25)) * 0xbf58476d1ce4e5b9ULL;
    }
};
struct Save {
    unordered_map<Entry, L, Hash> tab;
    vector<L> vals;
    L one[H + 1]{}, slope = 0, shift[9]{};
    L val(int t) const {
        ok(t > 0 && t < 9 * H);
        if (t < 2048)
            return vals[t];
        int a = 31 - __builtin_clz(t) - 10, d = 1 << a, k = (t >> a) + 1024 * a, r = t % d;
        return min(times(t, slope),
                   add_checked(vals.at(k), ceilq(I(vals.at(k + 1) - vals.at(k)) * r, d)));
    }
};
vector<Save> tower;
int capline[H + 1], nc = 0;
int gate[271];
int firstK[271];
int count(const Ar &, int);
int earlier(int depth, int h, const Ar &n) {
    // h minus the number of short entries cannot decrease after
    // adding another hit. gate[k] covers all primes with this cutoff.
    for (int k = depth; k > 1; k = firstK[k - 1]) {
        if (h < gate[k] + count(n, k))
            return k;
    }
    return 1;
}
Ar cut[271]{};
int count(const Ar &t, int k) {
    int n = 0;
    for (int j = 0; j <= k / 64; j++)
        n += __builtin_popcountll(t[j] & cut[k][j]);
    return n;
}
bool has(const Ar &v, int k) { return v[k / 64] >> (k % 64) & 1; }
void add(Ar &v, int k) { v[k / 64] |= U(1) << (k % 64); }
L val(int i, int h, const Ar &n) {
    auto &v = tower.at(i);
    if (h > H || i == int(tower.size()) - 1)
        return v.val(h);
    int p = listp[i].p, k = listp[i].k, depth = min(k, capline[h]);
    if (!depth)
        return v.val(h);
    if (depth > 1)
        depth = earlier(depth, h, n);
    if (depth == 1)
        return has(n, 1) ? v.one[h] : v.val(h);

    Ar cur{};
    bool empty = true;
    for (int a = 0; a <= depth / 64; a++) {
        cur[a] = n[a] & cut[depth][a];
        empty &= !cur[a];
    }
    if (empty)
        return v.val(h);
    // Positions 256 through 270 occupy the low 15 bits of this word.
    Entry key{cur};
    key.m[4] |= (U(h) << 32) | (U(depth) << 16);
    auto ptr = v.tab.find(key);
    if (ptr != v.tab.end())
        return ptr->second;
    // These values include the linear price of every excluded small
    // divisor. Hence the affine branch needs no short-divisor parameter.
    L ms = val(i + 1, h, cur),
      hit = ceilq(I(tower[i + 1].slope) * h * (9 * p - 8), p - 1) + U0 * 1024;
    auto shifted = cur;
    for (int r = 1; r * p <= depth; r++)
        if (has(cur, r))
            add(shifted, r * p);
    for (int m = 8; m >= 2; --m) {
        hit = ceilq(I(p - 1) * val(i + 1, h * m, shifted) + hit, p);
    }
    L a = listp[i].a, b = W - a;
    L q = ceilq((I(W) * h - a * (p - 1)) * U0, L(p - 1) * b);
    L out = ms + q + ceilq(I(W) * (hit - ms), L(p) * b);
    if (k <= depth) {
        L c = count(cur, k) * p + count(cur, k / p);
        L den = L(p) * p * (p - 1), x = L(h) * p * p - c * (p - 1);
        ok(x >= 0);
        if (I(x) * W < I(a) * den) {
            L z = 0;
            for (int r = 1; r <= k / 37; r++)
                if (has(cur, r))
                    z += v.shift[r];
            L y = ceilq(I(W) * (I(c) * U0 + I(z) * p * p), L(p) * p * b);
            out = max(out, ms + y + ceilq(I(den) * (ceilq(hit - ms, p) - z), den - x));
        }
    }
    ++nc;
    v.tab.emplace(key, out);
    return out;
}
L wt[5120];
int last = 0;
void setup0() {
    ok(K == 10001 && !lo && H == 12000 && listp[0].p == 37 && listp.size() == 114144);
    while (listp.at(last).k)
        ++last;
    ok(last == 1218);
    tower.resize(last + 1);
    for (int i = 1; i <= 270; i++) {
        cut[i] = cut[i - 1];
        add(cut[i], i);
    }
}
void remember(int i) {
    if (i > last)
        return;
    auto &st = tower.at(i);
    if (i < last) {
        const auto &r = listp[i];
        for (int j = i + 1; listp[j].p <= r.k; j++) {
            auto [q, k, a, b] = listp[j];
            for (int d = 1; d <= r.k / q; d++) {
                ok(d < 9);
                st.shift[d] += ceilq(I(W) * U0, L(q) * b * r.p);
            }
        }
    }
    st.slope = M.slope;
    st.vals = M.m;
}
void prepare() {
    // The reduced count h is at least 2/3 of the ordinary count.
    // Every omitted family has size at most one third.
    for (int i = 0; i < last; i++) {
        auto [p, k, a, b] = listp[i];
        gate[k] = max(gate[k], int((L(p) * a + W - 1) / W) + (p <= 100));
    }
    for (int i = 1; i <= 270; i++)
        firstK[i] = gate[i] ? i : firstK[i - 1];
    static int limits[271][271];
    for (int h = 1; h <= 266; h++)
        for (int k = 1; k <= 270; k++)
            for (int t = h; t <= 3 * h / 2; t++)
                limits[h][k] = max(limits[h][k], maximum(0, t, k));
    for (int h = 1; h <= H; h++) {
        for (int j = 0; j < last; j++) {
            auto [p, k, a, b] = listp[j];
            int d = h <= 266 ? limits[h][k] : k;
            int r = h <= 266 ? limits[h][k / p] : k / p;
            if (I(W) * (I(h) * p * p - (I(d) * p + r) * (p - 1)) < I(a) * p * p * (p - 1)) {
                capline[h] = k;
                break;
            }
        }
    }
    for (int h = H; h >= 2; --h)
        capline[h - 1] = max(capline[h - 1], capline[h]);
    // When only the possible occurrence of 1 still matters, retain
    // its own recursion. All earlier cutoffs there are affine.
    for (int i = last - 1; i >= 0; --i) {
        auto [p, k, a, b] = listp[i];
        Save &v = tower[i], &nx = tower[i + 1];
        for (int h = 1; h <= H; h++) {
            if (capline[h] == 0) {
                v.one[h] = v.val(h);
                continue;
            }

            auto at = [&](int x) -> L {
                if (i + 1 == last || x > H)
                    return nx.val(x);
                ok(nx.one[x] != 0);
                return nx.one[x];
            };
            L hit = ceilq(I(nx.slope) * h * (9 * p - 8), p - 1) + U0 * 1024;
            for (int m = 8; m >= 2; m--)
                hit = ceilq(I(p - 1) * at(h * m) + hit, p);
            L ms = at(h);
            L out = ms + ceilq((I(W) * h - a * (p - 1)) * U0, L(p - 1) * b) +
                    ceilq(I(W) * (hit - ms), L(p) * b);
            if (k == 1) {
                L den = L(p) * p * (p - 1), x = L(h) * p * p - L(p) * (p - 1);
                if (I(x) * W < I(a) * den)
                    out = max(out, ms + ceilq(I(W) * U0, L(p) * b) +
                                       ceilq(I(den) * ceilq(hit - ms, p), den - x));
            }
            v.one[h] = out;
        }
    }
    ok(capline[H] == 0);
    ifstream in("packet-weights.txt");
    for (auto &z : wt)
        ok(bool(in >> z) && 0 < z && z <= price_scale);
    L extra;
    ok(!(in >> extra));
}
struct Part {
    int x, y, z;
};
const vector<Part> specs = {{5, 1, 0}, {2, 2, 0}, {3, 2, 1}, {2, 3, 1},
                            {3, 1, 2}, {1, 1, 3}, {1, 4, 1}};
int a2[271], a3[271], a5[271];
I tally[7]{};
L seen = 0;
constexpr L NMAX = 100000000;
bool matches(int a, int x, int u, bool single) {
    if (u == 1)
        return true;
    if (single)
        return a + 1 >= u && !x;
    return x <= (a + 1 - u) && ((a + 1 - x) % u == 0);
}
void run(int top, L n, int t, int mask, int a, int b, int c, U word, const vector<int> &divs) {
    if (nc >= 7800000) {
        for (auto &v : tower)
            v.tab.clear();
        nc = 0;
    }
    ++seen;
    ok(t > 0 && t <= H && n > 0 && n <= NMAX);
    L w = wt[(mask >> 1) + 1024 * min(4, a)] / n;
    int prior = t / (a + 1) / (b + 1) / (c + 1);
    ok(prior * (1 + a) * (1 + b) * (1 + c) == t);
    // Recover precisely the unmodified upper cost at this smooth
    // root, including its cap by the first-moment line.
    I initial = blocks.at(t).at(word);
    for (int d : divs)
        initial -= price[d];
    initial = clamp(initial, I(0), I(t) * M.slope);
    for (int i = 0; i < int(specs.size()); i++) {
        auto [x, y, z] = specs[i];
        int count = (z ? prior * ((a + 1) / x) * ((b + 1) / y) * ((c + 1) / z)
                       : prior * (x == 1 ? 1 + a : int(a >= x - 1)) *
                             (y == 1 ? 1 + b : int(b >= y - 1)) * (1 + c));
        if (!count)
            continue;
        L h = t - count;
        ok(3 * h >= 2 * t && h < t);
        Ar cur{};
        L paid = 0;
        for (int d : divs)
            if (!matches(a, a2[d], x, !z) || !matches(b, a3[d], y, !z) ||
                !matches(c, a5[d], max(z, 1), !z)) {
                paid += price[d];
                add(cur, d);
            }
        I adjusted = val(0, int(h), cur);
        I upper = max(I(0), adjusted - paid);
        tally[i] += I(w) * max(I(0), initial - upper);
    }
    for (int i = top; i >= 0; --i) {
        L pw = 1;
        auto v = divs;
        U updated = word;
        for (int j = 1; pw <= NMAX / n / prime[i]; j++) {
            pw *= prime[i];
            if (pw <= B)
                updated |= bits[prime[i]][j];
            if (pw <= 270)
                for (auto d : divs)
                    if (pw * d <= 270)
                        v.push_back(pw * d);
            run(i - 1, n * pw, t * (j + 1), mask | (1 << i), i == 0 ? j : a, i == 1 ? j : b,
                i == 2 ? j : c, updated, v);
        }
    }
}
void finish() {
    prepare();
    for (int j = 1; j <= 270; j++) {
        for (int d = j; d % 2 == 0; d /= 2)
            a2[j]++;
        for (int d = j; d % 3 == 0; d /= 3)
            a3[j]++;
        for (int d = j; d % 5 == 0; d /= 5)
            a5[j]++;
    }
    run(10, 1, 1, 0, 0, 0, 0, 0, {1});
    ok(seen == 118599 && specs.size() == 7);
    cout << "Packets " << seen << " " << last << " " << specs.size() << endl;
    for (int i = 0; i < int(specs.size()); i++)
        cout << specs[i].x << " " << specs[i].y << " " << specs[i].z << " "
             << floorq(tally[i], U0) << endl;
}
} // namespace packets
