// For each target point, the distance to the nearest cell (center) reached within k folds (k = 1..6), from a GRID
// file of src/alg. Sparse depths are scanned as lists, dense ones by a ring search.
// usage: nearest grid.bin layer(0 all, 1 angle>=20deg) targets.txt > out   (error of the answer <= half a cell diagonal)
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
int main(int argc, char** argv) {
    const int N = 16384;
    vector<uint8_t> g((size_t)N * N);
    FILE* f = fopen(argv[1], "rb");
    fseek(f, (long)atoi(argv[2]) * N * N, SEEK_SET);
    if (fread(g.data(), 1, g.size(), f) != g.size()) return 1;
    fclose(f);
    vector<vector<pair<int, int>>> cells(8);  // cells with depth exactly d
    vector<size_t> cnt(8, 0);
    for (size_t c = 0; c < g.size(); c++) if (g[c] <= 6) cnt[g[c]]++;
    size_t cum = 0; int sparse = 0;
    for (int d = 0; d <= 6; d++) { cum += cnt[d]; if (cum < 3000000) sparse = d; }
    for (size_t c = 0; c < g.size(); c++) if (g[c] <= sparse) cells[g[c]].push_back({(int)(c % N), (int)(c / N)});
    fprintf(stderr, "cells per depth:"); for (int d = 0; d <= 6; d++) fprintf(stderr, " %zu", cnt[d]); fprintf(stderr, "; list up to %d\n", sparse);
    vector<pair<double, double>> T; double x, y;
    ifstream t(argv[3]); while (t >> x >> y) T.push_back({x, y});
    vector<array<double, 8>> out(T.size());
#pragma omp parallel for schedule(dynamic)
    for (size_t i = 0; i < T.size(); i++) {
        double x = T[i].first, y = T[i].second;
        array<double, 8> best; best.fill(9);
        for (int d = 0; d <= sparse; d++)
            for (auto& c : cells[d]) {
                double e = hypot((c.first + 0.5) / N - x, (c.second + 0.5) / N - y);
                for (int k = d; k <= 6; k++) best[k] = min(best[k], e);
            }
        int cx = min(N - 1, (int)(x * N)), cy = min(N - 1, (int)(y * N));
        for (int r = 0; r < N; r++) {  // ring search for depths above the list
            if (max(0, r - 1) / (double)N > best[sparse + 1 <= 6 ? sparse + 1 : 6]) break;
            for (int dy = -r; dy <= r; dy++) {
                int step = (abs(dy) == r || r == 0) ? 1 : 2 * r;
                for (int dx = -r; dx <= r; dx += step) {
                    int ix = cx + dx, iy = cy + dy;
                    if (ix >= 0 && iy >= 0 && ix < N && iy < N) {
                        int d = g[(size_t)iy * N + ix];
                        if (d <= 6 && d > sparse) {
                            double e = hypot((ix + 0.5) / N - x, (iy + 0.5) / N - y);
                            for (int k = d; k <= 6; k++) best[k] = min(best[k], e);
                        }
                    }
                    if (r == 0) break;
                }
            }
        }
        out[i] = best;
    }
    for (size_t i = 0; i < T.size(); i++) {
        printf("%.12f %.12f", T[i].first, T[i].second);
        for (int k = 1; k <= 6; k++) printf(" %.6g", out[i][k]);
        printf("\n");
    }
}
