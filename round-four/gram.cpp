// Exact trace test for the cost of *any* ordinary diagonal on a fixed form.
// This checker does not use eigensolvers. See DIAGONALS.md.
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using I = __int128_t;
using L = std::int64_t;
constexpr L S = L(1) << 60;
void need(bool x) {
    if (!x)
        throw std::runtime_error("invalid matrix or witness");
}
std::string decimal(I x) {
    if (!x)
        return "0";
    bool neg = x < 0;
    if (neg)
        x = -x;
    std::string s;
    while (x) {
        s.push_back(char('0' + x % 10));
        x /= 10;
    }
    if (neg)
        s.push_back('-');
    std::reverse(s.begin(), s.end());
    return s;
}
template <class T> T get(std::istream &s) {
    T x{};
    need(bool(s >> x));
    return x;
}
void finish(std::istream &s) {
    std::string extra;
    need(!(s >> extra) && s.eof());
}
} // namespace

int main(int argc, char **argv) try {
    std::ios_base::sync_with_stdio(false);
    std::cin.tie(nullptr);
    need(argc == 2);
    std::ifstream f(argv[1]);
    const int n = get<int>(f), m = get<int>(f), r = get<int>(f);
    need(0 < n && n <= 20480 && 0 <= m && m <= n * (n - 1) / 2 && 0 <= r && r <= 16);
    need(get<std::string>(std::cin) == "C90-gram-v1");
    const int h = get<int>(std::cin), rank = get<int>(std::cin), b = get<int>(std::cin);
    need((h == n || h == n - 1) && h > 0 && rank > 0 && rank <= 128 && b > 0 && b <= 524287);
    const L scale = L(b) * b;
    std::vector<L> x(h * rank), diag(n), first(h), lower(h);
    std::vector<I> plus(rank), minus(rank);
    for (int i = 0; i < h; i++) {
        first[i] = get<L>(std::cin);
        lower[i] = get<L>(std::cin);
        need(0 < first[i] && first[i] < (L(1) << 49) && 0 <= lower[i] && lower[i] < S);
    }
    for (auto &y : x) {
        y = get<L>(std::cin);
        need(-b <= y && y <= b);
    }
    finish(std::cin);
    auto inner = [&](int i, int j) {
        L q = 0;
        for (int k = 0; k < rank; ++k)
            q += x[i * rank + k] * x[j * rank + k];
        return q;
    };
    I ordinary = 0, credit = 0;
    for (int i = 0; i < n; i++) {
        diag[i] = get<L>(f);
        need(0 < diag[i] && diag[i] < (L(1) << 52));
        if (i < h) {
            L g = inner(i, i);
            need(0 <= g && g <= scale);
            ordinary += I(first[i] - diag[i]) * g;
            credit += I(lower[i]) * (scale - g);
        } else
            need(diag[i] == S / 16384);
    }
    for (int i = 0; i < n; ++i) {
        L v = get<L>(f);
        need(0 <= v && v < S);
        if (i == h)
            need(!v);
        else
            for (int k = 0; k < rank; ++k)
                plus[k] += I(x[i * rank + k]) * v;
    }
    const int words = (n + 63) / 64;
    std::vector<std::uint64_t> seen(n * words, 0);
    for (int t = 0; t < m; t++) {
        int i = get<int>(f), j = get<int>(f);
        L v = get<L>(f);
        need(0 <= i && i < j && j < n && -(L(1) << 52) < v && v < (L(1) << 52) && v);
        auto &mask = seen[i * words + (j >> 6)];
        auto bit = std::uint64_t(1) << (j & 63);
        need(!(mask & bit));
        mask |= bit;
        if (j == h) {
            for (int k = 0; k < rank; ++k)
                minus[k] += I(x[i * rank + k]) * v;
        } else
            ordinary -= I(2) * v * inner(i, j);
    }
    finish(f);
    std::cout << "C90-trace-v1 " << n << " " << m << " " << r << " " << h << " " << rank
              << " " << b << "\n";
    std::cout << decimal(ordinary) << " " << decimal(credit) << "\n";
    for (const auto &row : {plus, minus}) {
        for (I y : row)
            std::cout << decimal(y) << " ";
        std::cout << "\n";
    }
    return 0;
} catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
}
