// Independent exact test for 2 through 5 balanced mod-12 laws.
// Enumerate supports and solve by leaf removal. No price files or
// third-party linear algebra are needed. Matrices are in units of 1/12.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <set>
#include <stdexcept>
#include <vector>
using Table = std::array<int, 12>;
using U = std::uint64_t;

void demand(bool yes) {
    if (!yes)
        throw std::logic_error("exhaustive contact check failed");
}

int popcount(unsigned x) {
    int k = 0;
    while (x) {
        ++k;
        x &= x - 1;
    }
    return k;
}

// The margins require a connected acyclic support for an extreme
// point. Non-trees and zero-edge solutions are rejected.
bool solve(unsigned mask, Table &x) {
    if (popcount(mask) != 6)
        return false;
    std::array<int, 7> residual{3, 3, 3, 3, 4, 4, 4};
    while (mask) {
        std::array<int, 7> degree{};
        for (int r = 0; r < 12; ++r)
            if (mask >> r & 1) {
                ++degree[r % 4];
                ++degree[4 + r % 3];
            }
        bool found = false;
        for (int r = 0; r < 12; ++r)
            if (mask >> r & 1) {
                const int a = r % 4, b = 4 + r % 3;
                if (degree[a] != 1 && degree[b] != 1)
                    continue;
                const int v = degree[a] == 1 ? residual[a] : residual[b];
                if (v <= 0 || v > std::min(residual[a], residual[b]))
                    return false;
                x[r] = v;
                residual[a] -= v;
                residual[b] -= v;
                mask ^= 1u << r;
                found = true;
                break;
            }
        if (!found)
            return false;
    }
    return std::all_of(residual.begin(), residual.end(), [](int v) { return v == 0; });
}

int dot(const Table &x, const Table &y) {
    return std::inner_product(x.begin(), x.end(), y.begin(), 0);
}

int main() {
    std::vector<Table> laws;
    for (unsigned mask = 0; mask < (1u << 12); ++mask) {
        Table a{};
        if (solve(mask, a))
            laws.push_back(a);
    }
    demand(laws.size() == 96 && std::set<Table>(laws.begin(), laws.end()).size() == 96);
    std::array<std::array<int, 96>, 96> cost{};
    for (int i = 0; i < 96; ++i)
        for (int j = 0; j < 96; ++j)
            cost[i][j] = dot(laws[i], laws[j]);
    std::cout << "Feasible trees " << laws.size() << " over 12 congruence positions\n";
    std::array<U, 6> count{}, equal{};
    std::array<int, 6> lowest{};
    lowest.fill(1 << 20);
    std::array<int, 5> choice{}, best{};
    auto search = [&](const auto &self, int depth, int first, int value) -> void {
        if (depth >= 2) {
            ++count[depth];
            if (value < lowest[depth]) {
                lowest[depth] = value;
                equal[depth] = 0;
                if (depth == 5)
                    best = choice;
            }
            if (value == lowest[depth])
                ++equal[depth];
        }
        if (depth == 5)
            return;
        for (int i = first; i < 96; ++i) {
            int delta = 0;
            for (int j = 0; j < depth; ++j)
                delta += cost[i][choice[j]];
            choice[depth] = i;
            self(self, depth + 1, i, value + delta);
        }
    };
    search(search, 0, 0, 0);
    U expected = 96;
    for (int k = 2; k <= 5; ++k) {
        expected = expected * (95 + k) / k;
        demand(count[k] == expected);
        int claimed = std::max(0, 6 * k * k - 15 * k) + (k == 5 ? 3 : 0);
        demand(lowest[k] == claimed && equal[k] > 0);
        std::cout << k << " laws, multisets " << count[k] << ", minimum " << lowest[k]
                  << "/144, minimizers " << equal[k] << "\n";
    }
    Table t{};
    int both = 0;
    for (int i : best) {
        for (int j = 0; j < 12; ++j)
            t[j] += laws[i][j];
        if (cost[i][i] == 28)
            ++both;
        else
            demand(cost[i][i] == 30);
    }
    int sq = 0;
    for (int v : t)
        sq += (v - 5) * (v - 5);
    demand(2 * both + sq == 6);
    std::cout << "One minimizing five-tuple in numerical mod-12 order\n";
    for (int i : best) {
        for (int v : laws[i])
            std::cout << v;
        std::cout << "\n";
    }
    std::cout << "PASS exact support enumeration through the exceptional case k=5\n";

    // The optimal triples are disjoint as sets of vertices. The next
    // possible total is 11/144, needed for the stability inequality.
    int seen[96] = {}, next = 1000;
    int ternary = 0;
    for (int i = 0; i < 96; i++)
        for (int j = i; j < 96; j++)
            for (int k = j; k < 96; k++) {
                const int total = cost[i][j] + cost[i][k] + cost[j][k];
                ++ternary;
                if (total == 9) {
                    ++seen[i];
                    ++seen[j];
                    ++seen[k];
                } else
                    next = std::min(next, total);
            }
    demand(ternary == 152096 && next == 11 && equal[3] == 8);
    for (int i = 0; i < 96; i++)
        demand(seen[i] == (cost[i][i] == 30 ? 1 : 0));
    std::cout << "Optimal triples partition 24 type-A vertices; next value " << next << "/144\n";

    // Two triangles ABC and ABD have the edge AB in common.
    // excess is 144*(T_ABC+T_ABD-1/8). The desired bound is
    // 11*144*I_CD+15*excess >= 330, with sharpness at positive excess.
    U checks = 0, at = 0;
    int least = 10000;
    bool critical = false;
    for (int i = 0; i < 96; i++)
        for (int j = i; j < 96; j++) {
            int gap[96];
            for (int k = 0; k < 96; k++)
                gap[k] = cost[i][j] + cost[i][k] + cost[j][k] - 9;
            for (int k = 0; k < 96; k++)
                for (int l = k; l < 96; l++) {
                    ++checks;
                    int excess = gap[k] + gap[l];
                    int value = 11 * cost[k][l] + 15 * excess;
                    least = std::min(least, value);
                    if (value == 330) {
                        ++at;
                        if (excess == 22 && cost[k][l] == 0)
                            critical = true;
                    }
                }
        }
    demand(checks == 21678336 && least == 330 && critical);
    std::cout << "Two unordered pairs, assignments " << checks << ", tight " << at
              << ", minimum integer left side " << least << "\n";
    std::cout << "PASS shared-pair inequality and sharp slope 15/11\n";
}
