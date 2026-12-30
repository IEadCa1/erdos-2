// Finite comparison of the 48 balanced distributions on lifts of 4 rows.
// The input consists of all 54 doubled nonnegative prices for modulus 12.
// See SUFFIX_COUPLINGS.md for the coordinatewise implication being tested.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
using Mask = uint64_t;
constexpr int N = 54;
constexpr Mask ALL = (Mask(1) << N) - 1;
constexpr int st[3][5] = {{0, 3, 13, 14, -1}, {0, 5, 11, 14, -1}, {0, 7, 11, 13, 14}};
using Triple = array<int, 3>;
using Vector = array<int, 24>;
// The four binary choices are read most significant bit first.
int branch(int s, int r) { return (s >> (3 - r)) & 1; }
Triple z[N][4];
Vector price[16][N];
int key[N][4];
Mask fit[4][27]{};
int at(Mask m) { return __builtin_ctzll(m); }
int code(Triple row) {
    int v = 0;
    for (auto x : row) {
        if (x < 0)
            return -1;
        v = v * 3 + min(2, x);
    }
    return v;
}
Mask allowed(int i, Triple bound, int mult = 1, int div = 1) {
    for (auto &x : bound) {
        if (x < 0)
            return 0;
        x = x * mult / div;
    }
    return fit[i][code(bound)];
}
void ensure(bool ok) {
    if (!ok)
        throw runtime_error("invalid price or failed domination");
}
void init() {
    for (int i = 0; i < N; i++)
        for (int r = 0; r < 4; r++) {
            for (auto &v : z[i][r])
                ensure(bool(cin >> v) && 0 <= v && v <= 2);
            key[i][r] = code(z[i][r]);
            for (int k = 0; k < 27; k++) {
                if (z[i][r][0] <= k / 9 && z[i][r][1] <= k / 3 % 3 && z[i][r][2] <= k % 3)
                    fit[r][k] |= Mask(1) << i;
            }
            for (int s = 0; s < 16; s++)
                for (int j = 0; j < 3; j++)
                    price[s][i][3 * (r + 4 * branch(s, r)) + j] = z[i][r][j];
        }
    int more;
    ensure(!(cin >> more));
}
bool below(const Vector &v, const Vector &cap) {
    for (int j = 0; j < 24; j++)
        if (v[j] > cap[j])
            return false;
    return true;
}
struct Choice {
    Vector value;
    int slot;
};
bool pack(const vector<Choice> &options, Vector &cap, array<int, 5> &copies, int start,
          int need) {
    for (int p = start; p < int(options.size()); p++) {
        const auto &x = options[p];
        if (!copies[x.slot] || !below(x.value, cap))
            continue;
        if (need == 1)
            return true;
        copies[x.slot]--;
        for (int j = 0; j < 24; j++)
            cap[j] -= x.value[j];
        bool done = pack(options, cap, copies, p, need - 1);
        if (done)
            return true;
        copies[x.slot]++;
        for (int j = 0; j < 24; j++)
            cap[j] += x.value[j];
    }
    return false;
}
// Try two or three half-units. Spending one on distribution slot i
// consumes its current price plus one fixed complementary price.
void remaining(int mode, const array<int, 5> &b) {
    int n = mode == 2 ? 5 : 4;
    array<int, 5> d = {n == 5 ? 4 : 2, 2, 2, 2, 2};
    Vector cap{};
    for (int i = 0; i < n; i++)
        for (int j = 0; j < 24; j++)
            cap[j] += d[i] * price[15 - st[mode][i]][b[i]][j];
    vector<Choice> options;
    for (int i = 0; i < n; i++)
        for (int u = 0; u < N; u++) {
            int s = st[mode][i];
            Vector q;
            for (int j = 0; j < 24; j++)
                q[j] = price[s][u][j] + price[15 - s][b[i]][j];
            if (below(q, cap))
                options.push_back({q, i});
        }
    ensure(pack(options, cap, d, 0, n - 2));
}
void four(int mode) {
    // Each row of a tested cell receives two of the four complementary
    // prices. A single dominated price removes one unit from the sum.
    Mask pair[4][N][N];
    int other[4][4][2] = {};
    for (int r = 0; r < 4; r++) {
        for (int i = 0; i < 4; i++) {
            int k = 0;
            for (int j = 0; j < 4; j++)
                if (branch(st[mode][i], r) != branch(st[mode][j], r)) {
                    ensure(k < 2);
                    other[r][i][k++] = j;
                }
            ensure(k == 2);
        }
        for (int a = 0; a < N; a++)
            for (int b = 0; b < N; b++) {
                Triple row;
                for (int k = 0; k < 3; k++)
                    row[k] = z[a][r][k] + z[b][r][k];
                pair[r][a][b] = allowed(r, row);
            }
    }
    int total = 0, hard = 0;
    for (int a = 0; a < N; a++)
        for (int b = 0; b < N; b++)
            for (int c = 0; c < N; c++)
                for (int d = 0; d < N; d++) {
                    total++;
                    array<int, 5> k = {a, b, c, d, 0};
                    bool done = false;
                    for (int i = 0; i < 4 && !done; i++) {
                        Mask t = ALL;
                        for (int r = 0; r < 4 && t; r++)
                            t &= pair[r][k[other[r][i][0]]][k[other[r][i][1]]];
                        if (t)
                            done = true;
                    }
                    if (!done) {
                        hard++;
                        remaining(mode, k);
                    }
                }
    ensure(total == N * N * N * N);
    cout << "Four slots " << mode << " choices " << total << " final search " << hard << endl;
}
// Slot zero is the heavy slot. Its four rows use the zero flag.
// For each row, three complementary light slots contribute to that side.
using Rows = array<Triple, 4>;
bool heavy(const Rows &s) {
    Mask ok = ALL;
    for (int r = 0; r < 4; r++)
        ok &= allowed(r, s[r], 2, 3);
    if (ok)
        return true;
    // The average of two templates can also be used for the heavy slot.
    for (int i = 0; i < N; i++) {
        Mask t = ALL;
        for (int r = 0; r < 4 && t; r++) {
            Triple v;
            for (int j = 0; j < 3; j++)
                v[j] = 4 * s[r][j] / 3 - z[i][r][j];
            t &= allowed(r, v);
        }
        if (t)
            return true;
    }
    return false;
}
// Use h/2 on slot zero, (3-h)/2 on a single light slot. Those two
// templates overlap only at the row belonging to the light slot.
Mask mixed(const Rows &s, const array<int, 5> &a, Mask todo) {
    for (int h = 1; h <= 2 && todo; h++)
        for (int i = 0; i < 4 && todo; i++) {
            Mask left = ALL;
            for (int r = 0; r < 4 && left; r++)
                if (i != r) {
                    Triple v;
                    for (int k = 0; k < 3; k++)
                        v[k] = 2 * s[r][k] - (3 - h) * z[a[i + 1]][r][k];
                    left &= allowed(r, v, 1, h);
                }
            Mask permit = 0, seen = 0;
            for (Mask q = left; q; q &= q - 1) {
                int j = at(q);
                if ((seen >> key[j][i]) & 1)
                    continue;
                seen |= Mask(1) << key[j][i];
                Triple v;
                for (int k = 0; k < 3; k++)
                    v[k] = 2 * s[i][k] - h * z[j][i][k];
                permit |= allowed(i, v, 1, 3 - h);
            }
            if (!permit)
                continue;
            for (Mask q = todo; q; q &= q - 1) {
                int b = at(q);
                Mask t = permit;
                for (int r = 0; r < 4 && t; r++)
                    if (r != i) {
                        Triple v;
                        for (int k = 0; k < 3; k++)
                            v[k] = (4 - h) * z[b][r][k] + 2 * z[a[r + 1]][r][k];
                        t &= allowed(r, v, 1, 3 - h);
                    }
                if (t)
                    todo ^= Mask(1) << b;
            }
        }
    return todo;
}
void five() {
    for (int r = 0; r < 4; r++)
        for (int j = 0; j < 4; j++)
            ensure(branch(st[2][r + 1], j) == int(r != j));
    int total = 0, refine = 0, hard = 0;
    for (int a = 0; a < N; a++)
        for (int b = 0; b < N; b++)
            for (int c = 0; c < N; c++)
                for (int d = 0; d < N; d++) {
                    total += N;
                    array<int, 5> u = {0, a, b, c, d};
                    Rows s{};
                    for (int r = 0; r < 4; r++)
                        for (int i = 0; i < 4; i++)
                            if (i != r)
                                for (int j = 0; j < 3; j++)
                                    s[r][j] += z[u[i + 1]][r][j];
                    if (heavy(s))
                        continue;
                    refine += N;
                    for (Mask q = mixed(s, u, ALL); q; q &= q - 1) {
                        hard++;
                        u[0] = at(q);
                        remaining(2, u);
                    }
                }
    ensure(total == N * N * N * N * N);
    cout << "Five slots choices " << total << " after heavy " << refine << " final search "
         << hard << endl;
}
int main() {
    init();
    four(0);
    four(1);
    five();
}
