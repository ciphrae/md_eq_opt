// Guided beam search for md-optimal solutions. Reads the start position from stdin.
// Passes alternate start->goal and goal->start; each one is steered by where the tiles
// were, at the same depth, in earlier passes (and in the optional guide file).
#include "puzzle.hpp"
#include <map>
typedef vector<float> Table;                  // log P(tile t at cell p | depth d), index [d][t][p]
double BETA, ALPHA;
size_t at(int d) { return (size_t)d * M * M; }

// One pass; returns the estimated number of md-optimal solutions (0 = goal not reached).
double pass(bool back, double width, uint64_t seed, double beta, const Table& guide, Table& seen, vector<Layer>& H, int& reached) {
  aim(back); int T = omp_get_max_threads();
  vector<std::mt19937_64> rng(PARTS); for (int p = 0; p < PARTS; p++) rng[p].seed(seed * 1000003ull + p);
  seen.assign(at(md + 1), 0.f); H.assign(1, Layer(PARTS));
  State s0 = pack(back ? goal_ : start_, 1); H[0][hash_(s0) % PARTS].push_back(s0);
  for (int d = 0; d < md; d++) {
    int D = back ? md - d - 1 : d + 1; const float* G = &guide[at(D)];
    vector<Layer> out(T, Layer(PARTS)); const Layer& L = H.back();
    #pragma omp parallel for schedule(dynamic)
    for (int p = 0; p < PARTS; p++) {
      auto& O = out[omp_get_thread_num()]; int a[M];
      for (auto& s : L[p]) { unpack(s, a); moves(a, [&](int) { State q = pack(a, s.w); O[hash_(q) % PARTS].push_back(q); }); }
    }
    Layer X(PARTS); vector<vector<double>> U(PARTS); size_t tot = 0; double sum = 0, mx = -1e300;
    #pragma omp parallel for schedule(dynamic) reduction(+:tot,sum) reduction(max:mx)
    for (int p = 0; p < PARTS; p++) {         // merge duplicates, then score
      auto& R = X[p]; int a[M];
      for (auto& o : out) { R.insert(R.end(), o[p].begin(), o[p].end()); vector<State>().swap(o[p]); }
      std::sort(R.begin(), R.end(), less_); size_t w = 0;
      for (size_t i = 0; i < R.size(); i++) if (w && same(R[w - 1], R[i])) R[w - 1].w += R[i].w; else R[w++] = R[i];
      R.resize(w); tot += w; U[p].resize(w);
      for (size_t i = 0; i < w; i++) {
        sum += R[i].w; unpack(R[i], a); double q = 0; for (int j = 0; j < M; j++) q += G[a[j] * M + j];
        U[p][i] = ALPHA * log(R[i].w) + beta * q; mx = std::max(mx, U[p][i]);
      }
    }
    if (!tot) { reached = d; return 0; }
    double cut = -1e300;                      // keep with probability min(1, exp(score - cut))
    if (tot > width) {
      double lo = mx - 400, hi = mx + 50;
      for (int it = 0; it < 40; it++) {
        double m = (lo + hi) / 2, e = 0;
        #pragma omp parallel for reduction(+:e)
        for (int p = 0; p < PARTS; p++) for (double u : U[p]) e += std::min(1., exp(u - m));
        (e > width ? lo : hi) = m;
      }
      cut = hi;
    }
    vector<vector<double>> C(T, vector<double>(M * M));
    #pragma omp parallel for
    for (int p = 0; p < PARTS; p++) {
      auto& c = C[omp_get_thread_num()]; size_t w = 0; int a[M];
      for (size_t i = 0; i < X[p].size(); i++) {
        double q = std::min(1., exp(U[p][i] - cut)); if ((rng[p]() >> 11) * 0x1p-53 >= q) continue;
        State s = X[p][i]; s.w /= q; X[p][w++] = s;           // dividing by q keeps the estimate unbiased
        double u = exp(std::max(U[p][i], cut) - mx); unpack(s, a); for (int j = 0; j < M; j++) c[a[j] * M + j] += u;
      }
      X[p].resize(w); X[p].shrink_to_fit();
    }
    for (int i = 1; i < T; i++) for (int j = 0; j < M * M; j++) C[0][j] += C[i][j];
    double z = 0; for (int j = 0; j < M; j++) z += C[0][j];
    if (z > 0) for (int j = 0; j < M * M; j++) seen[at(D) + j] = log(C[0][j] / z + 1e-4);
    H.push_back(std::move(X)); reached = d + 1;
    if (d == md - 1) return sum;
  }
  return 0;
}
// Random walk back through the stored layers; returns the solution as start->goal blank moves.
string extract(const vector<Layer>& H, bool back, std::mt19937_64& rng) {
  int a[M]; memcpy(a, back ? start_ : goal_, sizeof a); string out;
  for (int d = md; d > 0; d--) {
    int z = blankOf(a), pick = -1; double tot = 0;
    for (int k = 0; k < 4; k++) if (legal(z, k)) {
      std::swap(a[z], a[z + STEP[k]]);
      if (auto* s = find_(H[d - 1], pack(a))) { tot += s->w; if ((rng() >> 11) * 0x1p-53 * tot < s->w) pick = k; }
      std::swap(a[z], a[z + STEP[k]]);
    }
    if (pick < 0) return "";
    std::swap(a[z], a[z + STEP[pick]]); out += back ? NAME[pick] : OPP[pick];
  }
  if (!back) std::reverse(out.begin(), out.end());
  return out;
}
bool valid(const string& s) {
  int a[M]; memcpy(a, start_, sizeof a); int z = blankOf(a);
  for (char c : s) { int k = strchr(NAME, c) - NAME; if (!legal(z, k)) return false; std::swap(a[z], a[z + STEP[k]]); z += STEP[k]; }
  return (int)s.size() == md && !memcmp(a, goal_, sizeof a);
}
int main(int argc, char** argv) {
  std::map<string, string> o = {{"width","300000"},{"passes","12"},{"seed","1"},{"beta","0.5"},{"alpha","0.6"},{"samples","300"},{"want","0"},{"guide",""},{"out","solutions.txt"}};
  for (int i = 1; i < argc; i++) {
    string k = argv[i]; k = k.substr(0, 2) == "--" ? k.substr(2) : "";
    if (!o.count(k) || i + 1 >= argc) { fprintf(stderr, "usage: search [--width n] [--passes n] [--seed n] [--beta x] [--alpha x] [--samples n] [--want n] [--guide file] [--out file] < start\n"); return 2; }
    o[k] = argv[++i];
  }
  if (!readStart(std::cin)) { fprintf(stderr, "bad start position (need 0..%d once each)\n", M - 1); return 2; }
  BETA = stod(o["beta"]); ALPHA = stod(o["alpha"]); double width = stod(o["width"]); long seed = stol(o["seed"]);
  bool loaded = !o["guide"].empty(); Table g[2] = {Table(at(md + 1)), Table(at(md + 1))}, seen;
  if (loaded) {
    std::ifstream f(o["guide"], std::ios::binary); size_t bytes = g[0].size() * sizeof(float);
    f.read((char*)g[0].data(), bytes); if ((size_t)f.gcount() != bytes || f.peek() != EOF) { fprintf(stderr, "guide does not match this board\n"); return 2; }
    g[1] = g[0];
  }
  printf("%dx%d, md %d, about %.1f GB at this width\n", N, N, md, width * sizeof(State) * (md + 1) / 1e9); fflush(stdout);
  std::set<string> found; std::mt19937_64 rng(seed); vector<Layer> H;
  for (int i = 0; i < stoi(o["passes"]); i++) {
    bool back = i & 1; int reached = 0;
    double e = pass(back, width, seed * 1000 + i, i || loaded ? BETA : 0, g[back], seen, H, reached);
    if (e > 0) for (int j = 0; j < stoi(o["samples"]); j++) { string s = extract(H, back, rng); if (valid(s)) found.insert(s); }
    for (int d = 0; d <= md; d++) if (seen[at(d)] || seen[at(d) + 1]) for (int j = 0; j < M * M; j++) {
      float &x = g[!back][at(d) + j], y = seen[at(d) + j]; x = loaded ? log(.5 * exp(x) + .5 * exp(y)) : y;
    }
    printf("pass %2d %s  depth %d/%d  estimate %.4g  distinct solutions %zu\n", i + 1, back ? "backward" : "forward ", reached, md, e, found.size()); fflush(stdout);
    if (e > 0) { std::ofstream f(o["out"]); for (auto& s : found) f << s << "\n"; }
    if (stol(o["want"]) > 0 && (long)found.size() >= stol(o["want"])) break;
  }
  return found.empty();
}
