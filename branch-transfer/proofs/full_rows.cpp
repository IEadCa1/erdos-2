// Count families reusing an entire smooth residue, one price per
// possible smooth part. See FULL_ROWS.md.
#define C90_PRODUCTS_LIBRARY
#include "shared_products.cpp"
#include <numeric>
#include <tuple>

namespace full_rows {
using namespace common_rows;
constexpr int bound = 131072, frac = 12, trials = 107;
constexpr int modulus[] = {1, 2, 3, 4, 6, 8, 12};
constexpr int M = sizeof(modulus) / sizeof(modulus[0]);
struct Test {
  int which, lo;
  L need;
  I score = 0;
  vector<I> income;
};
vector<Test> tests;
struct Seed {
  L n, w;
  int t;
};
map<int, vector<Seed>> seeds;
vector<int> uniq;
int index_of[bound + 1]{};
vector<int> admissible[bound + 1];
L lm[trials], low[E + 1];
int at(int d) {
  check(1 <= d && d <= bound && index_of[d] >= 0);
  return index_of[d];
}
L total_seen = 0;

// The same class key as in the joint calculation. Rows with zero mass
// are kept for the class checks, but do not enter the last sum.
void collect(int top, L n, int t, int mask, const vector<int> &tiny,
             int power = 0) {
  check(1 <= t && t <= MAXT);
  int code = 8 * represent[t];
  if (t <= 100)
    code += min(3, int(tiny.size()) * 4 / t);
  L w = wm[(mask >> 1) + 1024 * min(4, power)] / n;
  seeds[code].push_back({n, w, t});
  if (n <= bound)
    uniq.push_back(int(n));
  ++total_seen;
  for (int i = top; i >= 0; i--) {
    auto small = tiny;
    L pw = 1;
    for (int j = 1; pw <= LIM / n / P[i]; j++) {
      pw *= P[i];
      if (pw <= 92)
        for (int d : tiny)
          if (pw * d <= 92)
            small.push_back(int(pw * d));
      collect(i - 1, n * pw, t * (j + 1), mask | (1 << i), small,
              i ? power : j);
    }
  }
}
using Weight = vector<L>;
Weight weights[M][frac + 1];
void amounts(int code, const Bucket &g) {
  for (auto &v : weights)
    for (auto &w : v)
      w.assign(uniq.size(), 0);
  I sum = 0;
  int height = MAXT;
  vector<int> divisors;
  for (auto [n, w, t] : seeds.at(code)) {
    sum += I(w) * t;
    height = min(height, t);
    if (!w)
      continue;
    divisors.clear();
    divisors.push_back(1);
    L z = n;
    int count = 1;
    for (int p : P) {
      if (z % p)
        continue;
      size_t old = divisors.size();
      L v = 1;
      int e = 0;
      do {
        z /= p;
        v *= p;
        ++e;
        if (v <= bound)
          for (size_t i = 0; i < old; i++) {
            L a = v * divisors[i];
            if (a <= bound)
              divisors.push_back(int(a));
          }
      } while (z % p == 0);
      count *= 1 + e;
    }
    check(z == 1 && t == count && int(divisors.size()) <= t);
    int occ[M]{}, tag[M]{};
    for (int d : divisors)
      for (int j : admissible[d])
        occ[j]++;
    for (int j = 0; j < M; j++) {
      int a = (frac * occ[j] + t - 1) / t;
      check(a >= 0 && a <= frac && t * a >= frac * occ[j]);
      tag[j] = a;
    }
    for (int d : divisors) {
      int h = at(d);
      for (int j : admissible[d])
        weights[j][tag[j]][h] += w;
    }
  }
  check(sum == g.sum && height == g.height && sum <= A);
  for (auto &v : weights) {
    I total = 0;
    for (auto &w : v)
      for (L x : w)
        total += x;
    check(total <= sum);
  }
}
struct Line {
  L y, r;
  I net(L x) const { return I(y) - I(r) * x; }
};
struct Tariff {
  vector<Line> items;
  void append(L y, L r) {
    // Drop redundant candidates. Keeping fewer lines is always safe.
    check(y >= 0 && y <= 4 * A && r > 0 && r <= A);
    while (items.size() >= 2) {
      auto m = items.back(), p = items[items.size() - 2];
      if (I(p.y - m.y) * (m.r - r) < I(m.y - y) * (p.r - m.r))
        break;
      items.pop_back();
    }
    items.push_back({y, r});
  }
  L price(L slope, size_t &j) const {
    while (j + 1 < items.size() &&
           items[j + 1].net(slope) >= items[j].net(slope))
      j++;
    return fit(max(I(0), items[j].net(slope)));
  }
};
Tariff tariff[frac + 1][modes];
I clipped(I x, L rate) { return (x >> 60) * rate + ((x % A) * rate >> 60); }
void build_tariffs(int a) {
  for (int m = 0; m < modes; m++) {
    // Accumulate histogram weights by the largest effective price index.
    auto &lines = tariff[a][m];
    lines.items.clear();
    struct Node {
      L maxrate;
      int bin;
      I mass;
    };
    vector<Node> terms;
    for (int z = first(3, 0); z <= E; z++)
      for (int h = 1; h <= cut; h++) {
        I sum = 0;
        for (int j = 0; j < types; j++)
          sum += bank[m][j][z][h];
        if (!sum)
          continue;
        check(sum > 0 && sum < (I(1) << 100));
        L rate = fit(min(I(A), I(A) * h * frac / (cut * a)));
        terms.push_back({rate, z, sum});
      }
    for (int j = 0; j < trials; j++) {
      I total = 0;
      for (auto &v : terms) {
        int left = max(0, 2 * j - v.bin);
        total += clipped(v.mass, min(v.maxrate, low[left]));
      }
      lines.append(fit(min(I(4 * A), total)), lm[j]);
    }
  }
}
void issue(int code, const Bucket &g) {
  amounts(code, g);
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
  for (int a = 1; a <= frac; a++) {
    bool live = false;
    for (auto &v : weights)
      live |= any_of(v[a].begin(), v[a].end(), [](L x) { return x > 0; });
    if (!live)
      continue;
    build_tariffs(a);
    for (int i = 0; i < M; i++) {
      vector<pair<int, L>> active;
      const auto &w = weights[i][a];
      for (size_t h = 0; h < w.size(); h++)
        if (w[h])
          active.emplace_back(int(h), w[h]);
      if (active.empty())
        continue;
      for (auto &t : tests)
        if (t.which == i) {
          I best = -1;
          int keep = -1;
          // One common clipping policy throughout the same history.
          for (int p = 0; p < modes; p++) {
            const auto &f = tariff[a][p];
            I value = 0;
            size_t j = 0;
            for (auto [key, wt] : active)
              if (uniq[key] >= t.lo)
                value += I(wt) * f.price((t.need - 1) * uniq[key], j);
            if (value > best) {
              keep = p;
              best = value;
            }
          }
          check(keep >= 0);
          const auto &f = tariff[a][keep];
          size_t j = 0;
          for (auto [key, wt] : active)
            if (uniq[key] >= t.lo)
              t.income[key] += I(wt) * f.price((t.need - 1) * uniq[key], j);
          t.score += best;
        }
    }
  }
}

string display(I x) {
  check(x >= 0);
  string s;
  do {
    s.push_back(char('0' + int(x % 10)));
    x /= 10;
  } while (x);
  reverse(s.begin(), s.end());
  return s;
}
void setup() {
  collect(10, 1, 1, 0, {1});
  check(total_seen == roots && seeds.size() == compact.size());
  sort(uniq.begin(), uniq.end());
  check(uniq.size() == 6948 &&
        adjacent_find(uniq.begin(), uniq.end()) == uniq.end());
  fill(index_of, index_of + bound + 1, -1);
  for (size_t i = 0; i < uniq.size(); i++) {
    int d = uniq[i];
    index_of[d] = int(i);
    for (int j = 0; j < M; j++)
      if (d >= 2 && d % modulus[j] == 0)
        admissible[d].push_back(j);
  }
  for (const auto &band : list0) {
    common_rows::Range z{band.row.front().p, band.row.back().p};
    for (const auto &t : band.row)
      z.peak = max(z.peak, t.p * t.a);
    check(z.small > 270 || z.small == z.large);
    common_rows::ends.push_back(z);
  }
  for (L &x : low)
    check(bool(cin >> x) && x >= 0 && x <= A);
  for (L &x : lm)
    check(bool(cin >> x) && x > 0 && x <= A);
  check(is_sorted(low, low + E + 1, greater<L>()) &&
        is_sorted(lm, lm + trials, greater<L>()));
  int len;
  check(bool(cin >> len) && len > 0 && len <= 500);
  for (int j = 0; j < len; j++) {
    int m, h;
    L b;
    check(bool(cin >> m >> h >> b) && h >= 2 && h <= bound && b >= 1 &&
          b <= 1000000000);
    int pos = int(find(modulus, modulus + M, m) - modulus);
    check(pos < M);
    tests.push_back({pos, h, b, 0, vector<I>(uniq.size(), 0)});
  }
}
void finish(L gap) {
  for (auto &t : tests) {
    I low_bound = I(gap) * A;
    I sum = accumulate(t.income.begin(), t.income.end(), I(0));
    check(sum == t.score);
    sort(t.income.begin(), t.income.end(), greater<I>());
    size_t count = 0;
    I last = 0;
    while (sum > low_bound) {
      check(count < t.income.size() && t.income[count] > 0);
      last = sum;
      sum -= t.income[count++];
    }
    cout << modulus[t.which] << " " << t.lo << " " << t.need << " " << count
         << " " << display(t.score) << " " << display(last) << " "
         << display(sum) << endl;
  }
}
} // namespace full_rows
int main() {
  ios::sync_with_stdio(false);
  cin.tie(nullptr);
  read();
  init();
  L bound;
  check(bool(cin >> bound) && bound > 0 && bound < A);
  full_rows::setup();
  for (auto &g : compact)
    full_rows::issue(g.first, g.second);
  full_rows::finish(bound);
}
