#include "gen_synth.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>

// Mode: 0 = STD (pure configuration model, c4 ~ 1.0x)
//       1 = REAL (matches official publish_20261125 / publish.in: c4 ~ 0.48x, ov <= 2)
//       2 = G6 (strict c4 = 0)
static CachedDS gen_topo_ds(int mode, int N, int K, int rw, double snr, int B, uint64_t seed, int& out_c4) {
  auto ds = generate_synthetic_ds(0, N, K, rw, snr, B, seed);
  int M = ds.M, d_info = rw - 1;
  std::mt19937_64 rng(seed ^ 0x9E3779B97F4A7C15ULL);
  std::vector<std::vector<int>> adj(M), v2c(K);
  for (int m = 0; m < M; ++m) {
    adj[m].assign(ds.icol_idx.begin() + m * d_info, ds.icol_idx.begin() + (m + 1) * d_info);
    for (int v : adj[m]) v2c[v].push_back(m);
  }
  auto has_v = [&](int m, int v) { for (int x : adj[m]) if (x == v) return true; return false; };
  auto c4_of = [&](int m) {
    int c = 0;
    for (int i = 0; i < d_info; ++i) for (int m2 : v2c[adj[m][i]]) if (m2 != m) {
      int sh = 0; for (int j = 0; j < d_info; ++j) if (has_v(m2, adj[m][j])) sh++;
      if (sh >= 2) c += sh - 1;
    }
    return c;
  };
  auto count_c4 = [&]() {
    int c = 0;
    for (int m1 = 0; m1 < M; ++m1) {
      std::vector<int> touched;
      static thread_local std::vector<int> cnt;
      if ((int)cnt.size() < M) cnt.assign(M, 0);
      for (int v : adj[m1]) for (int m2 : v2c[v]) if (m2 > m1) { if (!cnt[m2]) touched.push_back(m2); cnt[m2]++; }
      for (int m2 : touched) { int ov = cnt[m2]; cnt[m2] = 0; if (ov >= 2) c += ov * (ov - 1) / 2; }
    }
    return c;
  };
  int cur_c4 = count_c4();
  int target_c4 = (mode == 2) ? 0 : (mode == 1 ? (int)std::round(cur_c4 * 0.48) : cur_c4);
  if (mode == 1) {
    // Official publish_20261125 empirical c4 targets: R4 ~ 79, R1 ~ 11, R0 ~ 3
    int cw = (M * d_info) / K;
    if (cw == 6) target_c4 = 79;
    else if (cw == 3) target_c4 = 11;
    else if (cw == 2) target_c4 = 3;
  }
  if (mode != 0 && cur_c4 > target_c4) {
    int max_pass = (mode == 2) ? 80 : 12;
    for (int pass = 0; pass < max_pass && cur_c4 > target_c4; ++pass) {
      int imp = 0;
      for (int m1 = 0; m1 < M && cur_c4 > target_c4; ++m1) {
        if (c4_of(m1) == 0) continue;
        for (int tr = 0; tr < 48; ++tr) {
          int m2 = (int)(rng() % (uint64_t)M); if (m2 == m1) continue;
          int i1 = (int)(rng() % (uint64_t)d_info), i2 = (int)(rng() % (uint64_t)d_info);
          int v1 = adj[m1][i1], v2 = adj[m2][i2];
          if (v1 == v2 || has_v(m1, v2) || has_v(m2, v1)) continue;
          int old_c = c4_of(m1) + c4_of(m2);
          auto& l1 = v2c[v1]; auto& l2 = v2c[v2];
          adj[m1][i1] = v2; adj[m2][i2] = v1;
          *std::find(l1.begin(), l1.end(), m1) = m2;
          *std::find(l2.begin(), l2.end(), m2) = m1;
          int new_c = c4_of(m1) + c4_of(m2);
          if (new_c < old_c) {
            // Note: c4_of(m1)+c4_of(m2) counts each 4-cycle involving m1 or m2 once, EXCEPT cycles between m1 and m2 (counted twice);
            // recompute exact decrement safely via count_c4 every few improvements or exact delta:
            cur_c4 = count_c4();
            imp++;
            break;
          }
          adj[m1][i1] = v1; adj[m2][i2] = v2;
          *std::find(l1.begin(), l1.end(), m2) = m1;
          *std::find(l2.begin(), l2.end(), m1) = m2;
        }
      }
      if (imp == 0) break;
    }
    cur_c4 = count_c4();
    ds.row_off.assign(M + 1, 0); ds.col_idx.clear(); ds.icol_idx.clear();
    for (int m = 0; m < M; ++m) {
      std::sort(adj[m].begin(), adj[m].end());
      ds.row_off[m] = (int)ds.col_idx.size();
      for (int v : adj[m]) { ds.col_idx.push_back(v); ds.icol_idx.push_back(v); }
      ds.col_idx.push_back(K + m);
    }
    ds.row_off[M] = (int)ds.col_idx.size();
    double sigma = sqrt(ds.qam_s2);
    std::normal_distribution<double> nd(0.0, sigma);
    std::mt19937_64 brng(seed ^ 0xA5A5A5A5ULL);
    for (int b = 0; b < B; ++b) {
      uint8_t* cw_b = ds.ans.data() + (size_t)b * N;
      float* llr = ds.llrs.data() + (size_t)b * N;
      for (int i = 0; i < K; ++i) cw_b[i] = (uint8_t)(brng() & 1ULL);
      for (int m = 0; m < M; ++m) { uint8_t p = 0; for (int v : adj[m]) p ^= cw_b[v]; cw_b[K + m] = p; }
      for (int k = 0; k < N / 2; ++k) {
        int s0 = (cw_b[2 * k] == 0) ? 1 : -1, s1 = (cw_b[2 * k + 1] == 0) ? 1 : -1;
        auto pr = pam4_llrs(s0 * (2 + s1) * ds.qam_d + nd(brng), ds.qam_d, ds.qam_s2);
        llr[2 * k] = (float)pr.first; llr[2 * k + 1] = (float)pr.second;
      }
    }
  }
  out_c4 = cur_c4;
  return ds;
}

int main(int argc, char** argv) {
  if (argc < 10) { fprintf(stderr, "Usage: mode N K rw B snr seed in_path gt_path\n"); return 1; }
  int mode = atoi(argv[1]), N = atoi(argv[2]), K = atoi(argv[3]), rw = atoi(argv[4]), B = atoi(argv[5]);
  double snr = atof(argv[6]);
  uint64_t seed = strtoull(argv[7], nullptr, 10);
  const char* in_path = argv[8];
  const char* gt_path = argv[9];
  int c4 = 0;
  auto ds = gen_topo_ds(mode, N, K, rw, snr, B, seed, c4);
  FILE* fi = fopen(in_path, "wb");
  fprintf(fi, "%d %d %d %.4f\n", ds.N, ds.K, ds.B, ds.snr);
  std::vector<char> row_str(2 * ds.N + 1);
  for (int m = 0; m < ds.M; ++m) {
    for (int j = 0; j < ds.N; ++j) { row_str[2 * j] = '0'; row_str[2 * j + 1] = (j + 1 == ds.N) ? '\n' : ' '; }
    for (int e = ds.row_off[m]; e < ds.row_off[m + 1]; ++e) row_str[2 * ds.col_idx[e]] = '1';
    fwrite(row_str.data(), 1, 2 * ds.N, fi);
  }
  for (int b = 0; b < ds.B; ++b) {
    const float* r = ds.llrs.data() + (size_t)b * ds.N;
    for (int j = 0; j < ds.N; ++j) fprintf(fi, j + 1 == ds.N ? "%.6f\n" : "%.6f ", (double)r[j]);
  }
  for (int j = 0; j < ds.N; ++j) { row_str[2 * j] = '0'; row_str[2 * j + 1] = (j + 1 == ds.N) ? '\n' : ' '; }
  for (int k = 0; k < ds.K; ++k) fwrite(row_str.data(), 1, 2 * ds.N, fi);
  fclose(fi);
  FILE* fg = fopen(gt_path, "wb");
  fwrite(ds.ans.data(), 1, ds.ans.size(), fg);
  fclose(fg);
  printf("c4=%d\n", c4);
  return 0;
}
