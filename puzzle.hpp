// Shared pieces: packed states, md-decreasing moves, linear-conflict pruning.
// Compile with -DN=<board side>, 4..15. Goal is 1,2,...,N*N-1,blank.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <random>
#include <set>
#include <string>
#include <vector>
#include <omp.h>
#ifndef N
#error "compile with -DN=<side>"
#endif
static_assert(N >= 3 && N <= 15, "N must be 3..15");
using std::string; using std::vector;

const int M = N * N, BITS = N <= 8 ? 6 : N <= 11 ? 7 : 8, PER = 64 / BITS, W = (M + PER - 1) / PER;
const int STEP[4] = {-N, N, -1, 1};          // blank moves U D L R
const char NAME[] = "UDLR", OPP[] = "DURL";

struct State { uint64_t k[W]; double w; };   // w: (estimated) number of paths reaching the state
inline bool same(const State& a, const State& b) { return !memcmp(a.k, b.k, sizeof a.k); }
inline bool less_(const State& a, const State& b) {
  for (int i = 0; i < W; i++) if (a.k[i] != b.k[i]) return a.k[i] < b.k[i];
  return false;
}
inline State pack(const int* a, double w = 0) {
  State s; s.w = w;
  for (int i = 0; i < W; i++) {
    uint64_t x = 0;
    for (int j = 0; j < PER; j++) x = x << BITS | (uint64_t)(i * PER + j < M ? a[i * PER + j] : 0);
    s.k[i] = x;
  }
  return s;
}
inline void unpack(const State& s, int* a) {
  for (int i = 0; i < M; i++) a[i] = s.k[i / PER] >> (BITS * (PER - 1 - i % PER)) & ((1 << BITS) - 1);
}
inline uint64_t hash_(const State& s) {
  uint64_t x = 0;
  for (int i = 0; i < W; i++) { x ^= s.k[i]; x *= 0x9E3779B97F4A7C15ull; x ^= x >> 29; }
  return x;
}

// A layer (all kept states at one depth) is split by hash into sorted parts.
const int PARTS = 256;
typedef vector<vector<State>> Layer;
inline const State* find_(const Layer& L, const State& q) {
  auto& v = L[hash_(q) % PARTS];
  auto it = std::lower_bound(v.begin(), v.end(), q, less_);
  return it != v.end() && same(*it, q) ? &*it : nullptr;
}
inline size_t count_(const Layer& L) { size_t n = 0; for (auto& v : L) n += v.size(); return n; }

int start_[M], goal_[M], target[M], md;
inline int dist(int p, int q) { return abs(p / N - q / N) + abs(p % N - q % N); }
// Searching backward is the same problem with start and goal exchanged.
inline void aim(bool back) { for (int i = 0; i < M; i++) target[(back ? start_ : goal_)[i]] = i; }
inline bool readStart(std::istream& in) {
  vector<bool> seen(M);
  for (int i = 0; i < M; i++) {
    if (!(in >> start_[i]) || start_[i] < 0 || start_[i] >= M || seen[start_[i]]) return false;
    seen[start_[i]] = true; goal_[i] = (i + 1) % M;
  }
  aim(false); md = 0;
  for (int i = 0; i < M; i++) if (start_[i]) md += dist(i, target[start_[i]]);
  return true;
}
inline int blankOf(const int* a) { int z = 0; while (a[z]) z++; return z; }
inline bool legal(int z, int k) {
  return !((k == 0 && z < N) || (k == 1 && z >= M - N) || (k == 2 && z % N == 0) || (k == 3 && z % N == N - 1));
}
// Two tiles already in their target line but in the wrong order: md can no longer be met.
inline bool conflict(const int* a, int line, bool row) {
  int top = -1;
  for (int i = 0; i < N; i++) {
    int t = a[row ? line * N + i : i * N + line]; if (!t) continue;
    int g = target[t]; if ((row ? g / N : g % N) != line) continue;
    int q = row ? g % N : g / N; if (q < top) return true; top = q;
  }
  return false;
}
// Calls f(k) on every move that brings the moved tile closer to its target; a holds the new board.
template <class F> void moves(int* a, F f) {
  int z = blankOf(a);
  for (int k = 0; k < 4; k++) if (legal(z, k)) {
    int y = z + STEP[k], t = a[y];
    if (dist(z, target[t]) >= dist(y, target[t])) continue;
    a[z] = t; a[y] = 0;
    if (!(k < 2 ? conflict(a, z / N, true) : conflict(a, z % N, false))) f(k);
    a[z] = 0; a[y] = t;
  }
}
