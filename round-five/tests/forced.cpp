// Exercise the production source ceiling on small, externally checkable laws.
#define C90_HISTORY_LIBRARY
#include "../counting/joint_count.cpp"
int main() {
    for (int l = 0; l <= H; l++)
        for (int j = 0; j <= l; j++) {
            choose[l][j] = (j == 0 || j == l) ? 1 : choose[l - 1][j] + choose[l - 1][j - 1];
            pref[l][j] = choose[l][j] + (j ? pref[l][j - 1] : 0);
        }
    const int sizes[] = {1, 4, 11, 29, 109};
    for (int j = 0; j < 5; j++)
        bin0[j] = sizes[j];
    for (int t = 0; t < 12; t++) {
        int m = factor(t);
        const int slots[] = {m, m + 1, 2 * m + 1, 4 * m + 3, 10 * m + 7};
        for (int k = 0; k < 5; k++)
            freq[t][slots[k]] += A >> (k + 1);
        for (int x = WIDTH; x >= 1; x--) {
            L w = freq[t][x];
            tail[t][x] = tail[t][x + 1] + w;
            inv[t][x] = inv[t][x + 1] + w / x;
            ceil_inv[t][x] = ceil_inv[t][x + 1] + (w + x - 1) / x;
        }
    }
    prepare();
    Band band;
    for (L p : {37, 53, 107, 211, 509, 997, 1999, 4001, 10009}) {
        L a = 43000 + (p % 19) * 19000;
        band.row.push_back({p, a, fit(I(A) * D / (p * (D - a)))});
    }
    evolve_sources(band);
    for (int t : {0, 1, 5, 11})
        for (int bin = 0; bin < 5; bin++)
            for (int j = 2; j <= 5; j++)
                for (int r = 0; r <= 1; r++)
                    for (L low : {2 * D, 19 * D + D / 7, 57 * D, 179 * D + D / 17, 899 * D,
                                  22200 * D, 240000 * D})
                        for (bool high : {false, true})
                            cout << t << " " << sizes[bin] << " " << j << " " << r << " " << low
                                 << " " << int(high) << " "
                                 << upper_cap(t * U + bin, j, r, low, high) << "\n";
}
