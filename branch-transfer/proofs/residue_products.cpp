// Rectangle witnesses with prescribed agreement of the assigned residues.
#define C90_PRODUCTS_LIBRARY
#include "shared_products.cpp"

namespace colored {
using namespace common_rows;
constexpr int denom = 12;
constexpr int moduli[] = {2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 15};
struct Slice {
  L wt = 0;
  int least = MAXT + 1;
};
struct Group {
  map<pair<int, int>, Slice> rows;
  int low = MAXT + 1;
  L check_sum = 0;
};
map<int, Group> groups;
int expo[11]{};
L seen = 0;

// Enumerate the same smooth numbers using their exponents and the
// divisor list truncated at 92. Check both class invariants separately.
void visit(int top, L n, int t, int mask, const vector<int> &small) {
  ++seen;
  check(t >= 1 && t <= MAXT);
  int code = represent[t] * 8;
  if (t <= 100)
    code += min(3, int(small.size()) * 4 / t);
  L w = wm[(mask >> 1) + 1024 * min(4, expo[0])] / n;
  auto &g = groups[code];
  g.low = min(g.low, t);
  g.check_sum = fit(I(g.check_sum) + I(w) * t);
  if (w)
    for (int m : moduli) {
      if (n % m)
        continue;
      int left = m, sub = t;
      for (int j = 0; left > 1; j++) {
        check(j < 11);
        int k = 0;
        while (left % P[j] == 0)
          left /= P[j], ++k;
        if (k) {
          check(k <= expo[j] && sub % (expo[j] + 1) == 0);
          sub = sub / (expo[j] + 1) * (expo[j] + 1 - k);
        }
      }
      check(sub >= 1 && sub <= t);
      int tag = (sub * denom + t - 1) / t;
      check((tag - 1) * t < sub * denom && sub * denom <= tag * t);
      auto &s = g.rows[{m, tag}];
      s.least = min(s.least, sub);
      s.wt = fit(I(s.wt) + I(w) * sub);
    }
  for (int i = top; i >= 0; --i) {
    auto f = small;
    L pw = 1;
    for (int j = 1; pw <= LIM / n / P[i]; j++) {
      pw *= P[i];
      expo[i] = j;
      if (pw <= 92)
        for (int y : small)
          if (y * pw <= 92)
            f.push_back(int(y * pw));
      visit(i - 1, n * pw, t * (j + 1), mask | (1 << i), f);
    }
    expo[i] = 0;
  }
}

struct Bin {
  I part[cut + 1]{};
  L remain[cut + 1]{};
};
struct Price {
  array<Bin, E + 1> cells{};
  vector<int> bins;
  int tag;
  void setup(int mode, int a, L w) {
    tag = a;
    check(1 <= a && a <= denom && w > 0 && w <= A);
    bins.clear();
    for (int z = first(3, 0); z <= E; z++) {
      auto &cell = cells[z];
      cell = Bin{};
      I sum = 0;
      for (int h = 1; h <= cut; h++) {
        I t = 0;
        for (int j = 0; j < types; j++)
          t += bank[mode][j][z][h];
        L x = fit((t >> 60) * w + (((t % A) * w) >> 60));
        cell.remain[h] = x;
        sum += x;
      }
      if (!sum)
        continue;
      bins.push_back(z);
      cell.remain[0] = fit(sum);
      for (int h = 1; h <= cut; h++) {
        // theta/f^+, with f^+ = a/denom. Only entries below
        // the threshold will be used in a prefix.
        L mass = cell.remain[h];
        int slot = min(h * denom, cut * a);
        // Round each available rate to units of 1/A, then combine
        // the entire prefix and suffix before rounding their mass.
        L rate = fit(I(A) * slot / (cut * a));
        cell.part[h] = cell.part[h - 1] + I(mass) * rate;
        check(cell.part[h] <= sum * A);
        cell.remain[h] = cell.remain[h - 1] - mass;
        check(cell.remain[h] >= 0);
      }
      check(!cell.remain[cut]);
    }
  }
  L eval(const L *table) const {
    I y = 0;
    for (int z : bins) {
      const auto &row = cells[z];
      L t = table[z];
      // floor(32 * f^+ * t / A)
      int j = int((I(t) * tag >> 55) / denom);
      check(j >= 0 && j <= cut);
      y += (row.part[j] + I(t) * row.remain[j]) >> 60;
    }
    check(0 <= y && y <= A);
    return L(y);
  }
};
Price prices[modes];

void calculate_color(int code, const Bucket &g) {
  auto &fg = groups.at(code);
  check(fg.low == g.height && fg.check_sum == g.sum);
  for (auto &policy : bank)
    for (auto &row : policy)
      row = Table{};
  int stage = 0;
  past = State{};
  past[0][0][0][0] = A;
  for (size_t i = 0; i < list0.size(); i++) {
    auto &w = list0[i];
    evolve(g, w, stage);
    exposure(g, common_rows::ends[i]);
    stage += w.row.size();
  }
  cout << "Group " << code << " " << fg.rows.size() << " " << g.sum << endl;
  for (auto &[key, sub] : fg.rows) {
    auto [m, a] = key;
    check(sub.least >= 1 && sub.least <= MAXT && sub.wt <= g.sum);
    cout << "Slice " << m << " " << a << " " << sub.least << " " << sub.wt
         << endl;
    int size;
    check(bool(cin >> size) && 0 <= size && size <= 90);
    if (!size)
      continue;
    for (int j = 0; j < modes; j++)
      prices[j].setup(j, a, sub.wt);
    for (int i = 0; i < size; i++) {
      int r, s;
      check(bool(cin >> r >> s) && (r == 1 || r == m) && s >= 1 &&
            r * (s - 1) < sub.least);
      array<L, 2 * E + 1> grid;
      for (auto &v : grid)
        check(bool(cin >> v) && 0 <= v && v <= A);
      check(is_sorted(grid.begin(), grid.end()));
      cout << r << " " << s;
      L last = A;
      for (int k = 0; k <= E; k += 2) {
        L y = 0;
        for (auto &price : prices)
          y = max(y, price.eval(grid.data() + E - k));
        check(y <= last);
        last = y;
        cout << " " << y;
      }
      cout << endl;
    }
  }
}
} // namespace colored
int main() {
  ios::sync_with_stdio(false);
  cin.tie(nullptr);
  read();
  init();
  colored::visit(10, 1, 1, 0, {1});
  check(colored::seen == roots && colored::groups.size() == compact.size());
  for (const auto &band : list0) {
    common_rows::Range z{band.row.front().p, band.row.back().p};
    for (const auto &t : band.row)
      z.peak = max(z.peak, t.p * t.a);
    check(z.small > 270 || z.small == z.large);
    common_rows::ends.push_back(z);
  }
  for (const auto &v : compact)
    colored::calculate_color(v.first, v.second);
  cout << "Completed " << colored::denom << " " << E << endl;
}
