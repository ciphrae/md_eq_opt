// Grow a set of known solutions: add every md-optimal path of up to --window moves between
// known positions, until nothing new appears. If the window is >= md the result is complete.
// usage: expand start.txt solutions.txt out.txt [window=80] [cap=2e7]
#include "puzzle.hpp"
#include <functional>
Layer step(const Layer& L, bool back, const Layer* only = nullptr) {
  aim(back); vector<Layer> out(omp_get_max_threads(), Layer(PARTS));
  #pragma omp parallel for schedule(dynamic)
  for (int p = 0; p < PARTS; p++) {
    auto& O = out[omp_get_thread_num()]; int a[M];
    for (auto& s : L[p]) { unpack(s, a); moves(a, [&](int) { State q = pack(a); if (!only || find_(*only, q)) O[hash_(q) % PARTS].push_back(q); }); }
  }
  Layer X(PARTS);
  #pragma omp parallel for schedule(dynamic)
  for (int p = 0; p < PARTS; p++) {
    for (auto& o : out) X[p].insert(X[p].end(), o[p].begin(), o[p].end());
    std::sort(X[p].begin(), X[p].end(), less_); X[p].erase(std::unique(X[p].begin(), X[p].end(), same), X[p].end()); X[p].shrink_to_fit();
  }
  return X;
}
vector<Layer> live;
size_t add(int d, const Layer& x) {
  size_t before = count_(live[d]);
  for (int p = 0; p < PARTS; p++) if (!x[p].empty()) {
    vector<State> m; std::set_union(live[d][p].begin(), live[d][p].end(), x[p].begin(), x[p].end(), back_inserter(m), less_); live[d][p].swap(m);
  }
  return count_(live[d]) - before;
}
double solutions() {                          // number of start->goal paths through live states
  aim(false); live[0] = Layer(PARTS); State s0 = pack(start_, 1); live[0][hash_(s0) % PARTS].push_back(s0);
  for (int d = 1; d <= md; d++) {
    for (auto& v : live[d]) for (auto& s : v) s.w = 0;
    for (auto& v : live[d - 1]) for (auto& s : v) { int a[M]; unpack(s, a); moves(a, [&](int) { if (auto* q = find_(live[d], pack(a))) const_cast<State*>(q)->w += s.w; }); }
  }
  double t = 0; for (auto& v : live[md]) for (auto& s : v) t += s.w; return t;
}
int main(int c, char** v) {
  if (c < 4) { fprintf(stderr, "usage: expand start.txt solutions.txt out.txt [window] [cap]\n"); return 2; }
  int win = c > 4 ? atoi(v[4]) : 80; size_t cap = c > 5 ? (size_t)atof(v[5]) : 20000000;
  std::ifstream f(v[1]), g(v[2]); if (!readStart(f) || win < 2) { fprintf(stderr, "bad input\n"); return 2; }
  live.assign(md + 1, Layer(PARTS)); vector<vector<State>> in(md + 1); string l; size_t used = 0;
  while (g >> l) {
    int a[M]; memcpy(a, start_, sizeof a); vector<State> path{pack(a)}; int z = blankOf(a); bool ok = (int)l.size() == md;
    for (char ch : l) { const char* q = strchr(NAME, ch); if (!q || !legal(z, q - NAME)) { ok = false; break; } int y = z + STEP[q - NAME]; std::swap(a[z], a[y]); z = y; path.push_back(pack(a)); }
    if (!ok || memcmp(a, goal_, sizeof a)) { fprintf(stderr, "skipping an invalid solution\n"); continue; }
    used++; for (int d = 0; d <= md; d++) in[d].push_back(path[d]);
  }
  if (!used) { fprintf(stderr, "no valid solutions given\n"); return 2; }
  for (int d = 0; d <= md; d++) {
    Layer X(PARTS); for (auto& s : in[d]) X[hash_(s) % PARTS].push_back(s);
    for (auto& x : X) { std::sort(x.begin(), x.end(), less_); x.erase(std::unique(x.begin(), x.end(), same), x.end()); }
    add(d, X);
  }
  printf("%zu solutions in; combining them gives %.0f\n", used, solutions()); bool full = false;
  for (int round = 1;; round++) {
    size_t fresh = 0, skipped = 0; bool whole = false;
    for (int s = win >= md ? 0 : -win / 2; s < md; s += std::max(1, win / 2)) {
      int lo = std::max(s, 0), hi = std::min(md, s + win), i = lo, j = hi; if (hi <= lo) continue;
      vector<Layer> F{live[lo]}, B{live[hi]}; bool ok = true;
      while (i < j) {
        if (count_(F.back()) <= count_(B.back())) { F.push_back(step(F.back(), false)); i++; } else { B.push_back(step(B.back(), true)); j--; }
        if (std::max(count_(F.back()), count_(B.back())) > cap) { ok = false; break; }
      }
      if (!ok) { skipped++; continue; }
      if (lo == 0 && hi == md) whole = true;
      Layer J(PARTS); for (int p = 0; p < PARTS; p++) std::set_intersection(F.back()[p].begin(), F.back()[p].end(), B.back()[p].begin(), B.back()[p].end(), back_inserter(J[p]), less_);
      fresh += add(i, J); Layer X = J;
      for (int d = i - 1; d > lo; d--) { X = step(X, true, &F[d - lo]); fresh += add(d, X); }
      X = J; for (int d = i + 1; d < hi; d++) { X = step(X, false, &B[hi - d]); fresh += add(d, X); }
      if (whole) break;
    }
    printf("round %d: %zu new positions, %.0f solutions%s\n", round, fresh, solutions(), skipped ? " (some windows over cap, skipped)" : ""); fflush(stdout);
    if (whole) { full = true; break; } if (!fresh) break;
  }
  double total = solutions(); puts(full ? "Complete: this is every md-optimal solution." : "Lower bound: other solutions may exist.");
  if (total > 1e6) { puts("Too many to list; nothing written."); return 0; }
  vector<Layer> al(md + 1); al[md] = live[md]; for (int d = md - 1; d >= 0; d--) al[d] = step(al[d + 1], true, &live[d]);
  aim(false); std::ofstream out(v[3]); string w; int a[M]; memcpy(a, start_, sizeof a);
  std::function<void(int)> go = [&](int d) {
    if (d == md) { out << w << "\n"; return; }
    vector<int> ks; moves(a, [&](int k) { if (find_(al[d + 1], pack(a))) ks.push_back(k); });
    for (int k : ks) { int z = blankOf(a), y = z + STEP[k]; std::swap(a[z], a[y]); w += NAME[k]; go(d + 1); w.pop_back(); std::swap(a[z], a[y]); }
  };
  go(0);
}
