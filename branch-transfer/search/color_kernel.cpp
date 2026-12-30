// Optional floating-point search only. The proof checker never loads this file.
// Maximize the short regularized price over [0,capacity], one unordered pair at
// a time. Accumulate the envelope gradient, with a half gradient on the vectors.
#include <algorithm>
#include <cstdint>

extern "C" double update(int dim, int edges, const int32_t *i, const int32_t *j,
                         const double *capacity, const double *price,
                         const double *x, double *half_gradient, double *proposal,
                         double speed, const double *missing, double *derivative) {
    double total = 0;
    for (int e = 0; e < edges; ++e) {
        const int a = i[e], b = j[e], ia = a * dim, ib = b * dim;
        double dot = 0;
        for (int k = 0; k < dim; ++k) dot += x[ia + k] * x[ib + k];
        const double gain = 1 + 2 * dot - missing[a] - missing[b];
        const double step = speed * capacity[e];
        const double h = std::clamp(price[e] + step * gain, 0., capacity[e]);
        proposal[e] = h;
        derivative[a] -= h;
        derivative[b] -= h;
        for (int k = 0; k < dim; ++k) {
            half_gradient[ia + k] += h * x[ib + k];
            half_gradient[ib + k] += h * x[ia + k];
        }
        const double change = h - price[e];
        total += h * gain - change * change / (2 * step);
    }
    return total;
}
