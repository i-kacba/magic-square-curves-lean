// ff-census: exhaustive census of rational parametrisations of the surfaces X_A of 3x3 magic
// squares over a prime field F_p, p >= 5.
//
// Setting. Cells are c = (i, j) in {-1,0,1}^2 with value l_c = m + i S + j D. For a set A of
// cells, a parametrisation of root degree d over F_p is a tuple (x_c)_{c in A} of binary forms
// of degree d such that the squares x_c^2 satisfy every linear relation among the forms l_c,
// c in A. Equivalently there are binary forms (m, S, D) of degree 2d with l_c(m, S, D) = x_c^2
// for c in A. The program lists all such tuples with
//   * no common zero of the x_c over the algebraic closure ("base-point free"),
//   * the nine cell forms L_c = l_c(m, S, D) non-zero and pairwise non-proportional
//     ("non-degenerate"; option --all keeps degenerate tuples too),
// up to GL_2(F_p) acting on (s, t), common scaling, signs of the x_c and the board symmetries
// preserving A. A class is printed by its canonical plane map (m, S, D).
//
// Method. An anchor cell w lies on collinear triples of A. x_w runs over representatives of
// PGL_2(F_p)-orbits of projective binary forms of degree d. A "conic step" solves
// alpha X^2 + beta Y^2 = G for two new cells by factoring G over F_p or F_{p^2}
// (X - rY)(X + rY) = G / alpha, r^2 = -beta/alpha. Cells whose square is then a known linear
// combination are tested for squareness. Free cells (needed only when A has few collinear
// triples) are enumerated over all forms.
//
// Usage: census P D CELLS [--all] [--quiet] [--selftest] [--cache DIR] [--skip-planar]
//                         [--anchors bfs|pattern] [--batch K/N]
//   --anchors pattern: anchor representatives from factorisation patterns (DEG <= 7, P > DEG; no
//   bitset over all forms, so large P works); --batch K/N: only anchors with index = K mod N
//   (classes of all N batches together form the census).
//   --skip-planar: for D > 2, count but do not classify non-degenerate tuples whose root forms span
//   at most a plane (these are multiple covers of a conic or a line on X_A).
//   CELLS is a 9-character 0/1 string for the cells in the order
//   (i,j) = (-1,-1) (-1,0) (-1,1) (0,-1) (0,0) (0,1) (1,-1) (1,0) (1,1).
// Output: one "CLASS" line per equivalence class and a "SUMMARY" line.
//
// All arithmetic is exact (prime field and F_{p^2}; P < 256 so that coefficients fit in a byte).

#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <vector>
#include <unistd.h>
using namespace std;

static int P, DEG;   // prime, root degree d
static int NR;       // least quadratic non-residue mod P
static vector<int> INV, ISQ, SQR;  // inverse, is-nonzero-square, a square root (or -1)
static bool ALL = false, QUIET = false, SKIP_PLANAR = false;

static inline int md(long long x) { x %= P; return x < 0 ? (int)(x + P) : (int)x; }

// ---------------------------------------------------------------- F_q, q = P or P^2
// Elements a + b*iota encoded as a + P*b, iota^2 = NR. For q = P only b = 0 occurs.
struct Fq {
  int q;
  bool tables = false;  // multiplication tables only for small q (memory q^2)
  vector<int> mulT, invT;
  static int mulDirect(int x, int y) {
    int a = x % P, b = x / P, c = y % P, e = y / P;
    int re = md((long long)a * c + (long long)b * e % P * NR), im = md((long long)a * e + (long long)b * c);
    return re + P * im;
  }
  static int invDirect(int x) {  // (a + b i)^-1 = (a - b i) / (a^2 - NR b^2)
    int a = x % P, b = x / P;
    int n = md((long long)a * a - (long long)NR * b % P * b);
    int ni = INV[n];
    return (int)((long long)a * ni % P) + P * md(-(long long)b * ni);
  }
  void init(int qq) {
    q = qq; tables = q <= 2048;
    if (!tables) return;
    mulT.assign(q * q, 0); invT.assign(q, 0);
    for (int x = 0; x < q; x++) for (int y = 0; y < q; y++) mulT[x * q + y] = mulDirect(x, y);
    for (int x = 1; x < q; x++) invT[x] = invDirect(x);
  }
  inline int add(int x, int y) const { return (x % P + y % P) % P + P * ((x / P + y / P) % P); }
  inline int sub(int x, int y) const { return (x % P - y % P + P) % P + P * ((x / P - y / P + P) % P); }
  inline int mul(int x, int y) const { return tables ? mulT[x * q + y] : mulDirect(x, y); }
  inline int inv(int x) const { return tables ? invT[x] : invDirect(x); }
  inline int conj(int x) const { return x % P + P * ((P - x / P) % P); }
  inline int proot(int x) const { return q == P ? x : conj(x); }  // inverse Frobenius
};

typedef vector<int> Poly;  // coefficients low -> high, trimmed

static void trim(Poly& a) { while (!a.empty() && a.back() == 0) a.pop_back(); }
static int degp(const Poly& a) { return (int)a.size() - 1; }

static Poly pmul(const Fq& F, const Poly& a, const Poly& b) {
  if (a.empty() || b.empty()) return {};
  Poly c(a.size() + b.size() - 1, 0);
  for (size_t i = 0; i < a.size(); i++) if (a[i])
    for (size_t j = 0; j < b.size(); j++) c[i + j] = F.add(c[i + j], F.mul(a[i], b[j]));
  trim(c); return c;
}
static Poly psub(const Fq& F, Poly a, const Poly& b) {
  if (a.size() < b.size()) a.resize(b.size(), 0);
  for (size_t i = 0; i < b.size(); i++) a[i] = F.sub(a[i], b[i]);
  trim(a); return a;
}
static void pdivmod(const Fq& F, Poly a, const Poly& b, Poly* q, Poly* r) {
  assert(!b.empty());
  int db = degp(b), il = F.inv(b.back());
  Poly qq(a.size() >= b.size() ? a.size() - b.size() + 1 : 0, 0);
  while (!a.empty() && degp(a) >= db) {
    int k = degp(a) - db, c = F.mul(a.back(), il);
    qq[k] = c;
    for (int j = 0; j <= db; j++) a[j + k] = F.sub(a[j + k], F.mul(c, b[j]));
    trim(a);
  }
  trim(qq);
  if (q) *q = qq;
  if (r) *r = a;
}
static Poly pmod(const Fq& F, const Poly& a, const Poly& m) { Poly r; pdivmod(F, a, m, nullptr, &r); return r; }
static Poly pdiv(const Fq& F, const Poly& a, const Poly& m) { Poly q; pdivmod(F, a, m, &q, nullptr); return q; }
static Poly pmonic(const Fq& F, Poly a) {
  if (a.empty()) return a;
  int il = F.inv(a.back());
  for (int& c : a) c = F.mul(c, il);
  return a;
}
static Poly pgcd(const Fq& F, Poly a, Poly b) {
  while (!b.empty()) { Poly r = pmod(F, a, b); a = b; b = r; }
  return pmonic(F, a);
}
static Poly pderiv(const Fq& F, const Poly& a) {
  Poly d;
  for (size_t i = 1; i < a.size(); i++) {
    int c = a[i];
    int k = (int)(i % P);
    int v = 0; for (int t = 0; t < k; t++) v = F.add(v, c);
    d.push_back(v);
  }
  trim(d); return d;
}
static Poly ppowmod(const Fq& F, Poly b, unsigned long long e, const Poly& m) {
  Poly r = {1}; b = pmod(F, b, m);
  while (e) {
    if (e & 1) r = pmod(F, pmul(F, r, b), m);
    b = pmod(F, pmul(F, b, b), m);
    e >>= 1;
  }
  return r;
}

static unsigned long long rng_state = 0x9E3779B97F4A7C15ull;
static unsigned long long rnd() { rng_state ^= rng_state << 13; rng_state ^= rng_state >> 7; rng_state ^= rng_state << 17; return rng_state; }

// Square-free factorisation of a monic polynomial: list of (squarefree factor, multiplicity).
static void sff(const Fq& F, const Poly& f, int mult, vector<pair<Poly, int>>& out) {
  if (degp(f) <= 0) return;
  Poly c = pgcd(F, f, pderiv(F, f));
  Poly w = pdiv(F, f, c);
  int i = 1;
  while (degp(w) > 0) {
    Poly y = pgcd(F, w, c);
    Poly fac = pdiv(F, w, y);
    if (degp(fac) > 0) out.push_back({fac, i * mult});
    w = y; c = pdiv(F, c, y); i++;
  }
  if (degp(c) > 0) {  // c = g(x^P): take the P-th root
    Poly r;
    for (size_t k = 0; k < c.size(); k += P) r.push_back(F.proot(c[k]));
    trim(r);
    sff(F, pmonic(F, r), mult * P, out);
  }
}
// Equal-degree splitting (Cantor-Zassenhaus) of a monic squarefree g whose factors have degree k.
static void edf(const Fq& F, const Poly& g, int k, vector<Poly>& out) {
  if (degp(g) == k) { out.push_back(g); return; }
  while (true) {
    Poly a(degp(g), 0);
    for (int& c : a) c = (int)(rnd() % F.q);
    trim(a);
    if (degp(a) <= 0) continue;
    // a^((q^k - 1)/2) = (a^(1 + q + ... + q^(k-1)))^((q-1)/2)
    Poly t = pmod(F, a, g), acc = t;
    for (int j = 1; j < k; j++) { t = ppowmod(F, t, F.q, g); acc = pmod(F, pmul(F, acc, t), g); }
    Poly b = ppowmod(F, acc, (F.q - 1) / 2, g);
    b = psub(F, b, Poly{1});
    Poly u = pgcd(F, g, b);
    if (degp(u) > 0 && degp(u) < degp(g)) {
      edf(F, u, k, out); edf(F, pdiv(F, g, u), k, out); return;
    }
  }
}
// Full factorisation of a monic polynomial into monic irreducibles with multiplicities.
static vector<pair<Poly, int>> factor(const Fq& F, const Poly& f) {
  vector<pair<Poly, int>> sq, res;
  sff(F, f, 1, sq);
  for (auto& [g0, m] : sq) {
    Poly g = g0; int i = 1;
    Poly h = {0, 1};  // x
    while (degp(g) >= 2 * i) {
      h = ppowmod(F, h, F.q, g);
      Poly u = pgcd(F, g, psub(F, h, Poly{0, 1}));
      if (degp(u) > 0) {
        vector<Poly> parts; edf(F, u, i, parts);
        for (auto& v : parts) res.push_back({v, m});
        g = pdiv(F, g, u); h = pmod(F, h, g);
      }
      i++;
    }
    if (degp(g) > 0) res.push_back({g, m});
  }
  // merge equal factors (possible after p-th root recursion)
  sort(res.begin(), res.end());
  vector<pair<Poly, int>> merged;
  for (auto& e : res) {
    if (!merged.empty() && merged.back().first == e.first) merged.back().second += e.second;
    else merged.push_back(e);
  }
  return merged;
}

static Fq FP, FP2;

// ---------------------------------------------------------------- binary forms over F_P
// A form of formal degree n is stored as coefficients c[k] of s^k t^(n-k), k = 0..n.
typedef array<uint8_t, 32> Form;

static bool isZero(const Form& f, int n) { for (int k = 0; k <= n; k++) if (f[k]) return false; return true; }

static Form fsq(const Form& x) {  // x of degree DEG -> x^2 of degree 2 DEG
  Form y{};
  int acc[32] = {0};
  for (int i = 0; i <= DEG; i++) if (x[i]) for (int j = 0; j <= DEG; j++) acc[i + j] += x[i] * x[j];
  for (int k = 0; k <= 2 * DEG; k++) y[k] = acc[k] % P;
  return y;
}
// Square root of a form of degree 2 DEG; false if not a square of a form over F_P.
static bool fsqrt(const Form& y, Form& x) {
  int n = 2 * DEG, k0 = -1, k1 = -1;
  for (int k = 0; k <= n; k++) if (y[k]) { if (k0 < 0) k0 = k; k1 = k; }
  x.fill(0);
  if (k0 < 0) return true;
  if ((k0 & 1) || ((n - k1) & 1)) return false;
  // cheap tests: values at s = a, t = 1 must be squares or zero
  for (int a = 1; a < P && a <= 4; a++) {
    long long v = 0;
    for (int k = n; k >= 0; k--) v = (v * a + y[k]) % P;
    if (v && !ISQ[v]) return false;
  }
  if (!ISQ[y[k0]]) return false;
  int h = (k1 - k0) / 2;
  int g[32];
  g[0] = SQR[y[k0]];
  int i2 = INV[2 * g[0] % P];
  for (int j = 1; j <= h; j++) {
    long long s = y[k0 + j];
    for (int i = 1; i < j; i++) s -= (long long)g[i] * g[j - i];
    g[j] = (int)(md(s) * (long long)i2 % P);
  }
  for (int j = h + 1; j <= 2 * h; j++) {
    long long s = 0;
    for (int i = j - h; i <= h; i++) s += (long long)g[i] * g[j - i];
    if (md(s) != y[k0 + j]) return false;
  }
  for (int j = 0; j <= h; j++) x[k0 / 2 + j] = (uint8_t)g[j];
  return true;
}
// sign normalisation: first non-zero coefficient in 1..(P-1)/2
static void signNorm(Form& x, int n) {
  for (int k = 0; k <= n; k++) if (x[k]) {
    if (x[k] > (P - 1) / 2) for (int j = 0; j <= n; j++) x[j] = (uint8_t)((P - x[j]) % P);
    return;
  }
}

// ---------------------------------------------------------------- conic solver
// All (X, Y) of degree DEG over F_P with alpha X^2 + beta Y^2 = G (G of degree 2 DEG, non-zero),
// up to the signs of X and Y.
typedef pair<Form, Form> XY;
static long long conicCalls = 0;

static void solveConic(int alpha, int beta, const Form& G, vector<XY>& out) {
  out.clear(); conicCalls++;
  int n = 2 * DEG;
  int rr = md((long long)(P - beta) * INV[alpha]);  // r^2 = -beta/alpha
  bool split = ISQ[rr];
  const Fq& F = split ? FP : FP2;
  int r;
  if (split) r = SQR[rr];
  else { int c2 = md((long long)rr * INV[NR]); assert(ISQ[c2]); r = P * SQR[c2]; }
  Poly g;
  for (int k = 0; k <= n; k++) g.push_back(G[k]);
  trim(g);
  assert(!g.empty());
  int einf = n - degp(g);
  int lc = g.back();
  auto fac = factor(F, pmonic(F, g));
  int nf = (int)fac.size();
  int c0 = md((long long)lc * INV[alpha]);  // U V = G / alpha has leading constant c0
  vector<int> b(nf, 0);
  set<pair<Form, Form>> seen;
  int i2 = INV[2];
  int inv2r = F.inv(F.mul(2, r));
  auto emit = [&](const Poly& U0, const Poly& V0, int binf) {
    // U = u * U0 (formal degree DEG), V = v * V0 with u v = c0 (split) or v = conj(u) (non-split)
    vector<int> units;
    if (split) { for (int u = 1; u < P; u++) units.push_back(u); }
    else { for (int u = 1; u < F.q; u++) if (F.mul(u, F.conj(u)) == c0) units.push_back(u); }
    (void)binf;
    for (int u : units) {
      int v = split ? md((long long)c0 * INV[u]) : F.conj(u);
      Form X{}, Y{};
      bool ok = true;
      for (int k = 0; k <= DEG && ok; k++) {
        int uk = k < (int)U0.size() ? F.mul(u, U0[k]) : 0;
        int vk = k < (int)V0.size() ? F.mul(v, V0[k]) : 0;
        int xk = F.mul(F.add(uk, vk), i2);
        int yk = F.mul(F.sub(vk, uk), inv2r);
        if (xk >= P || yk >= P) ok = false;  // must lie in F_P
        X[k] = (uint8_t)xk; Y[k] = (uint8_t)yk;
      }
      assert(ok);
      signNorm(X, DEG); signNorm(Y, DEG);
      if (seen.insert({X, Y}).second) out.push_back({X, Y});
    }
  };
  if (split) {
    // enumerate exponent vectors 0 <= b_i <= e_i with sum b_i deg_i + b_inf = DEG, 0 <= b_inf <= einf
    function<void(int, int)> rec = [&](int i, int degU) {
      if (degU > DEG) return;
      if (i == nf) {
        int binf = DEG - degU;
        if (binf < 0 || binf > einf) return;
        Poly U0 = {1}, V0 = {1};
        for (int j = 0; j < nf; j++) {
          for (int t = 0; t < b[j]; t++) U0 = pmul(F, U0, fac[j].first);
          for (int t = 0; t < fac[j].second - b[j]; t++) V0 = pmul(F, V0, fac[j].first);
        }
        emit(U0, V0, binf);
        return;
      }
      for (int e = 0; e <= fac[i].second; e++) { b[i] = e; rec(i + 1, degU + e * degp(fac[i].first)); }
    };
    rec(0, 0);
  } else {
    if (einf & 1) return;
    vector<int> partner(nf, -1);
    for (int i = 0; i < nf; i++) {
      Poly cj = fac[i].first; for (int& c : cj) c = F.conj(c);
      for (int j = 0; j < nf; j++) if (fac[j].first == cj) partner[i] = j;
      assert(partner[i] >= 0);
      if (partner[i] == i && (fac[i].second & 1)) return;
    }
    function<void(int)> rec = [&](int i) {
      if (i == nf) {
        Poly U0 = {1}, V0 = {1};
        for (int j = 0; j < nf; j++) {
          for (int t = 0; t < b[j]; t++) U0 = pmul(F, U0, fac[j].first);
          for (int t = 0; t < fac[j].second - b[j]; t++) V0 = pmul(F, V0, fac[j].first);
        }
        emit(U0, V0, einf / 2);
        return;
      }
      int j = partner[i];
      if (j == i) { b[i] = fac[i].second / 2; rec(i + 1); }
      else if (j < i) { b[i] = fac[i].second - b[j]; rec(i + 1); }
      else for (int e = 0; e <= fac[i].second; e++) { b[i] = e; rec(i + 1); }
    };
    rec(0);
  }
}

// ---------------------------------------------------------------- configuration and plan
static const int CI[9] = {-1, -1, -1, 0, 0, 0, 1, 1, 1};
static const int CJ[9] = {-1, 0, 1, -1, 0, 1, -1, 0, 1};
static int cellOf(int i, int j) { return (i + 1) * 3 + (j + 1); }
static bool inA[9];
static vector<int> Acells;

// the eight board symmetries act on the dual grid as the dihedral group of the square
static int symCell(int g, int c) {
  int i = CI[c], j = CJ[c];
  for (int r = 0; r < (g & 3); r++) { int t = i; i = -j; j = t; }
  if (g & 4) j = -j;
  return cellOf(i, j);
}
static vector<int> stabA;  // symmetries g with g(A) = A

// linear algebra mod P on vectors (1, i, j)
typedef array<int, 3> V3;
static V3 vec(int c) { return {1, md(CI[c]), md(CJ[c])}; }
// Express t as a combination of the vectors of cells in `basis` (independent); returns false if impossible.
static bool express(const vector<int>& basis, const V3& t, vector<int>& coef) {
  int k = (int)basis.size();
  // augmented 3 x (k+1)
  vector<array<int, 4>> M(3);
  for (int r = 0; r < 3; r++) { for (int c = 0; c < k; c++) M[r][c] = vec(basis[c])[r]; M[r][k] = t[r]; }
  vector<int> piv;
  int row = 0;
  for (int c = 0; c < k && row < 3; c++) {
    int pr = -1; for (int r = row; r < 3; r++) if (M[r][c]) { pr = r; break; }
    if (pr < 0) continue;
    swap(M[pr], M[row]);
    int iv = INV[M[row][c]];
    for (int cc = 0; cc <= k; cc++) M[row][cc] = (int)((long long)M[row][cc] * iv % P);
    for (int r = 0; r < 3; r++) if (r != row && M[r][c]) {
      int f = M[r][c];
      for (int cc = 0; cc <= k; cc++) M[r][cc] = md(M[r][cc] - (long long)f * M[row][cc]);
    }
    piv.push_back(c); row++;
  }
  for (int r = row; r < 3; r++) if (M[r][k]) return false;
  coef.assign(k, 0);
  for (int r = 0; r < row; r++) coef[piv[r]] = M[r][k];
  return true;
}
static int rankOf(const vector<int>& cells) {
  vector<int> b;
  for (int c : cells) { vector<int> co; if (!express(b, vec(c), co)) b.push_back(c); }
  return (int)b.size();
}
static vector<int> basisOf(const vector<int>& cells) {
  vector<int> b;
  for (int c : cells) { vector<int> co; if (!express(b, vec(c), co)) b.push_back(c); }
  return b;
}

struct Step {
  int type;  // 0 anchor, 1 conic, 2 free, 3 check
  int X = -1, Y = -1, alpha = 0, beta = 0;
  vector<pair<int, int>> G;  // (cell, coefficient): alpha y_X + beta y_Y = sum coef y_cell, or y_X = sum ...
};
static vector<Step> plan;

static int countTriples(int w) {
  int n = 0;
  for (int a = 0; a < 9; a++) for (int b = a + 1; b < 9; b++) {
    if (!inA[a] || !inA[b] || a == w || b == w) continue;
    if (rankOf({w, a, b}) == 2) n++;
  }
  return n;
}

static void makePlan() {
  int best = -1, w = -1;
  for (int c : Acells) { int t = countTriples(c); if (t > best) { best = t; w = c; } }
  vector<int> known = {w};
  plan.push_back({0, w});
  while ((int)known.size() < (int)Acells.size()) {
    vector<int> basis = basisOf(known);
    bool progress = false;
    // check steps
    for (int c : Acells) {
      if (find(known.begin(), known.end(), c) != known.end()) continue;
      vector<int> co;
      if (express(basis, vec(c), co)) {
        Step s{3}; s.X = c;
        for (size_t k = 0; k < basis.size(); k++) if (co[k]) s.G.push_back({basis[k], co[k]});
        plan.push_back(s); known.push_back(c); progress = true; break;
      }
    }
    if (progress) continue;
    // conic step: prefer relations whose right side involves the fewest known cells
    int bx = -1, by = -1, bal = 0, bbe = 0, bsize = 1 << 30; vector<pair<int, int>> bG;
    for (int x : Acells) for (int y : Acells) {
      if (x >= y) continue;
      if (find(known.begin(), known.end(), x) != known.end()) continue;
      if (find(known.begin(), known.end(), y) != known.end()) continue;
      // find alpha, beta with alpha v_x + beta v_y in span(basis): try alpha = 1, beta over F_P^*
      for (int be = 1; be < P; be++) {
        V3 t; V3 vx = vec(x), vy = vec(y);
        for (int r = 0; r < 3; r++) t[r] = md(vx[r] + (long long)be * vy[r]);
        vector<int> co;
        if (express(basis, t, co)) {
          vector<pair<int, int>> G;
          for (size_t k = 0; k < basis.size(); k++) if (co[k]) G.push_back({basis[k], co[k]});
          // prefer right sides built from the earliest known cells (cacheable across the inner
          // loops), then the fewest cells
          int last = 0;
          for (auto& [gc, gco] : G) last = max(last, (int)(find(known.begin(), known.end(), gc) - known.begin()));
          int sz = last * 16 + (int)G.size();
          if (sz < bsize) { bsize = sz; bx = x; by = y; bal = 1; bbe = be; bG = G; }
          break;
        }
      }
    }
    if (bx >= 0) {
      Step s{1}; s.X = bx; s.Y = by; s.alpha = bal; s.beta = bbe; s.G = bG;
      plan.push_back(s); known.push_back(bx); known.push_back(by);
      continue;
    }
    // free step
    for (int c : Acells) if (find(known.begin(), known.end(), c) == known.end()) {
      plan.push_back({2, c}); known.push_back(c); break;
    }
  }
}

// ---------------------------------------------------------------- PGL_2 and canonical forms
static vector<array<int, 4>> PGL;
static vector<vector<uint8_t>> SUB;  // substitution matrices on forms of degree 2 DEG

static void makePGL() {
  for (int a = 1; a < P; a++) for (int b = 0; b < P; b++) PGL.push_back({a, b, 0, 1});
  for (int a = 0; a < P; a++) for (int e = 0; e < P; e++) for (int b = 0; b < P; b++)
    if (md((long long)a * e - b) != 0) PGL.push_back({a, b, 1, e});
  int n = 2 * DEG;
  for (auto& g : PGL) {
    // f(s,t) -> f(a s + b t, c s + e t); column k = coefficients of (a s + b t)^k (c s + e t)^(n-k)
    vector<uint8_t> M((n + 1) * (n + 1));
    for (int k = 0; k <= n; k++) {
      vector<int> poly = {1};  // coefficients in s (t implicit)
      auto mulLin = [&](int u, int v) {  // multiply by (u s + v t)
        vector<int> r(poly.size() + 1, 0);
        for (size_t i = 0; i < poly.size(); i++) { r[i + 1] = md(r[i + 1] + (long long)u * poly[i]); r[i] = md(r[i] + (long long)v * poly[i]); }
        poly = r;
      };
      for (int t = 0; t < k; t++) mulLin(g[0], g[1]);
      for (int t = 0; t < n - k; t++) mulLin(g[2], g[3]);
      for (int i = 0; i <= n; i++) M[i * (n + 1) + k] = (uint8_t)poly[i];
    }
    SUB.push_back(M);
  }
}
static Form applySub(const vector<uint8_t>& M, const Form& f) {
  int n = 2 * DEG; Form r{};
  for (int i = 0; i <= n; i++) {
    int s = 0;
    for (int k = 0; k <= n; k++) if (f[k]) s += M[i * (n + 1) + k] * f[k];
    r[i] = (uint8_t)(s % P);
  }
  return r;
}
typedef array<Form, 3> MSD;
// apply board symmetry g to (m, S, D): new (S', D') = M_g (S, D)
static MSD applySym(int g, const MSD& x) {
  // M_g maps the unit vectors (1,0), (0,1) of the dual grid
  int c10 = symCell(g, cellOf(1, 0)), c01 = symCell(g, cellOf(0, 1));
  int a = CI[c10], c = CJ[c10], b = CI[c01], e = CJ[c01];  // M = [[a, b], [c, e]]
  MSD r{}; r[0] = x[0];
  for (int k = 0; k <= 2 * DEG; k++) {
    r[1][k] = (uint8_t)md((long long)a * x[1][k] + (long long)b * x[2][k]);
    r[2][k] = (uint8_t)md((long long)c * x[1][k] + (long long)e * x[2][k]);
  }
  return r;
}
// scale by a square so that the first non-zero coefficient is 1 or NR
static void scaleNorm(MSD& x) {
  int n = 2 * DEG;
  for (int f = 0; f < 3; f++) for (int k = 0; k <= n; k++) if (x[f][k]) {
    int c = x[f][k];
    int lam = ISQ[c] ? INV[c] : (int)((long long)NR * INV[c] % P);
    for (int ff = 0; ff < 3; ff++) for (int kk = 0; kk <= n; kk++) x[ff][kk] = (uint8_t)((long long)x[ff][kk] * lam % P);
    return;
  }
}
static MSD canon(const MSD& x, int& stab) {
  MSD best; bool have = false; stab = 0;
  for (size_t gi = 0; gi < PGL.size(); gi++) {
    MSD t{}; for (int f = 0; f < 3; f++) t[f] = applySub(SUB[gi], x[f]);
    for (int g : stabA) {
      MSD u = applySym(g, t);
      scaleNorm(u);
      if (!have || u < best) { best = u; have = true; stab = 1; }
      else if (u == best) stab++;
    }
  }
  return best;
}

// ---------------------------------------------------------------- search
static Form XF[9], YF[9];
static bool KNOWN[9];
static vector<int> MSDbasis;          // three independent cells of A
static array<array<int, 3>, 3> MSDinv; // (m, S, D) = MSDinv * (y_b0, y_b1, y_b2)
struct ClassInfo { long long hits = 0; int stab = 0; bool nondeg = false; int span = 0; MSD rep; };
static map<MSD, ClassInfo> classes;
static long long rawSolutions = 0, based = 0, degenerate = 0, nondegRaw = 0, planarRaw = 0;

// rank over F_P of the root forms x_c, c in A
static int spanRank() {
  vector<array<int, 16>> M;
  for (int c : Acells) { array<int, 16> r{}; for (int k = 0; k <= DEG; k++) r[k] = XF[c][k]; M.push_back(r); }
  int rk = 0;
  for (int col = 0; col <= DEG && rk < (int)M.size(); col++) {
    int pr = -1; for (int i = rk; i < (int)M.size(); i++) if (M[i][col]) { pr = i; break; }
    if (pr < 0) continue;
    swap(M[pr], M[rk]);
    int iv = INV[M[rk][col]];
    for (int i = 0; i < (int)M.size(); i++) if (i != rk && M[i][col]) {
      int f = (int)((long long)M[i][col] * iv % P);
      for (int k = 0; k <= DEG; k++) M[i][k] = md(M[i][k] - (long long)f * M[rk][k]);
    }
    rk++;
  }
  return rk;
}

static bool proportional(const Form& a, const Form& b, int n) {
  int ka = -1, kb = -1;
  for (int k = 0; k <= n; k++) { if (ka < 0 && a[k]) ka = k; if (kb < 0 && b[k]) kb = k; }
  if (ka < 0 || kb < 0) return true;
  if (ka != kb) return false;
  long long la = a[ka], lb = b[kb];
  for (int k = 0; k <= n; k++) if (md(a[k] * lb - b[k] * la) != 0) return false;
  return true;
}
static bool commonFactor() {
  // common zero of the x_c (c in A) over the algebraic closure, including (1:0)
  bool allInf = true;
  for (int c : Acells) if (XF[c][DEG]) allInf = false;  // x(1,0) = coefficient of s^DEG
  if (allInf) return true;
  Poly g;
  bool first = true;
  for (int c : Acells) {
    Poly f; for (int k = 0; k <= DEG; k++) f.push_back(XF[c][k]); trim(f);
    if (f.empty()) continue;
    if (first) { g = pmonic(FP, f); first = false; } else g = pgcd(FP, g, f);
    if (degp(g) == 0) return false;
  }
  return first ? true : degp(g) > 0;
}

static void finish() {
  rawSolutions++;
  int n = 2 * DEG;
  MSD x{};
  for (int r = 0; r < 3; r++) for (int k = 0; k <= n; k++) {
    long long s = 0;
    for (int q = 0; q < 3; q++) s += (long long)MSDinv[r][q] * YF[MSDbasis[q]][k];
    x[r][k] = (uint8_t)md(s);
  }
  Form L[9];
  for (int c = 0; c < 9; c++) for (int k = 0; k <= n; k++) L[c][k] = (uint8_t)md(x[0][k] + (long long)CI[c] * x[1][k] + (long long)CJ[c] * x[2][k]);
  for (int c : Acells) for (int k = 0; k <= n; k++) assert(L[c][k] == YF[c][k]);
  if (commonFactor()) { based++; return; }
  bool nondeg = true;
  for (int c = 0; c < 9 && nondeg; c++) if (isZero(L[c], n)) nondeg = false;
  for (int a = 0; a < 9 && nondeg; a++) for (int b = a + 1; b < 9 && nondeg; b++) if (proportional(L[a], L[b], n)) nondeg = false;
  if (!nondeg) {
    degenerate++;
    if (!ALL) return;
    // keep only non-constant maps
    bool nonconst = false;
    for (int a = 0; a < 9 && !nonconst; a++) for (int b = a + 1; b < 9 && !nonconst; b++)
      if (!isZero(L[a], n) && !isZero(L[b], n) && !proportional(L[a], L[b], n)) nonconst = true;
    if (!nonconst) return;
  } else nondegRaw++;
  int span = spanRank();
  // A curve on X_A inside a plane is a conic (four quadrics restricted to a plane share one conic),
  // so for DEG > 2 a span of rank <= 3 means a multiple cover of a conic or a line.
  if (SKIP_PLANAR && nondeg && DEG > 2 && span <= 3) { planarRaw++; return; }
  MSD y = x; scaleNorm(y);
  // cheap pre-dedup on the exact plane map
  static set<MSD> seenExact;
  if (!seenExact.insert(y).second) return;
  int stab;
  MSD cf = canon(x, stab);
  auto& ci = classes[cf];
  ci.hits++; ci.stab = stab; ci.nondeg = nondeg; ci.span = span; ci.rep = cf;
}

static long long freeCount = 0;
static vector<vector<XY>> cacheSol;
static vector<Form> cacheKey;
static vector<bool> cacheValid;

// Prefilter for the last conic step when every later step is a check step: the square class of each
// checked cell is tested at NPTS rational points of P^1 before any form is built.
static size_t fastStep = (size_t)-1;
static int NPTS = 0;
static vector<int> PTA;                      // points (a : 1), and (1 : 0) encoded as -1
static vector<vector<uint8_t>> cacheVals;    // per cached solution: X(P)^2, Y(P)^2 at the points
struct CheckLin { int cx = 0, cy = 0; vector<pair<int, int>> other; };
static vector<CheckLin> checkLin;            // y_c = cx y_X + cy y_Y + sum other, for the checks after fastStep
static long long prefilterPass = 0, prefilterTried = 0;

static int evalForm(const Form& f, int n, int a) {  // value at (a : 1), or at (1 : 0) for a < 0
  if (a < 0) return f[n];
  int v = 0;
  for (int k = n; k >= 0; k--) v = (v * a + f[k]) % P;
  return v;
}
// per cached solution i, point q and check c: W = cx X(P_q)^2 + cy Y(P_q)^2 mod P, laid out [i][q][c]
static void fillVals(const vector<XY>& sol, vector<uint8_t>& vals) {
  size_t nc = checkLin.size();
  vals.assign(sol.size() * NPTS * nc, 0);
  for (size_t i = 0; i < sol.size(); i++)
    for (int q = 0; q < NPTS; q++) {
      int x = evalForm(sol[i].first, DEG, PTA[q]), y = evalForm(sol[i].second, DEG, PTA[q]);
      int x2 = x * x % P, y2 = y * y % P;
      for (size_t c = 0; c < nc; c++)
        vals[(i * NPTS + q) * nc + c] = (uint8_t)((checkLin[c].cx * x2 + checkLin[c].cy * y2) % P);
    }
}
// x and y proportional (or one of them zero)
static bool propForm(const Form& a, const Form& b) { return proportional(a, b, DEG); }

static void rec(size_t si) {
  if (si == plan.size()) { finish(); return; }
  const Step& s = plan[si];
  int n = 2 * DEG;
  if (s.type == 3) {
    Form y{};
    for (int k = 0; k <= n; k++) {
      long long v = 0;
      for (auto& [c, co] : s.G) v += (long long)co * YF[c][k];
      y[k] = (uint8_t)md(v);
    }
    if (!ALL && isZero(y, n)) return;
    Form x;
    if (!fsqrt(y, x)) return;
    XF[s.X] = x; YF[s.X] = y; KNOWN[s.X] = true;
    rec(si + 1);
    KNOWN[s.X] = false;
    return;
  }
  if (s.type == 1) {
    Form G{};
    for (int k = 0; k <= n; k++) {
      long long v = 0;
      for (auto& [c, co] : s.G) v += (long long)co * YF[c][k];
      G[k] = (uint8_t)md(v);
    }
    vector<XY> local;
    vector<XY>* sol = &local;
    if (isZero(G, n)) {
      // alpha y_X + beta y_Y = 0: y_X, y_Y proportional (degenerate) unless both vanish
      if (!ALL) return;
      int rr = md((long long)(P - s.beta) * INV[s.alpha]);
      Form z{};
      local.push_back({z, z});
      if (ISQ[rr]) {
        int r = SQR[rr];
        long long tot = 1; for (int k = 0; k <= DEG; k++) tot *= P;
        for (long long idx = 1; idx < tot; idx++) {
          Form Y{}; long long v = idx;
          for (int k = 0; k <= DEG; k++) { Y[k] = (uint8_t)(v % P); v /= P; }
          Form X{}; for (int k = 0; k <= DEG; k++) X[k] = (uint8_t)((long long)r * Y[k] % P);
          signNorm(X, DEG); signNorm(Y, DEG);
          local.push_back({X, Y});
        }
      }
    } else {
      if (cacheValid[si] && cacheKey[si] == G) sol = &cacheSol[si];
      else {
        solveConic(s.alpha, s.beta, G, cacheSol[si]);
        if (!ALL) {
          // drop solutions that force a degenerate tuple: a zero form, X ~ Y, or X or Y proportional
          // to a cell of the right side G (for the first step: the balanced divisor U ~ x_w). Only
          // the cells of G are used, since the cached list is reused for every tuple with this G.
          vector<XY> kept;
          for (auto& [X, Y] : cacheSol[si]) {
            if (isZero(X, DEG) || isZero(Y, DEG) || propForm(X, Y)) continue;
            bool bad = false;
            for (auto& [c, co] : s.G)
              if (propForm(X, XF[c]) || propForm(Y, XF[c])) bad = true;
            if (!bad) kept.push_back({X, Y});
          }
          cacheSol[si].swap(kept);
        }
        cacheKey[si] = G; cacheValid[si] = true; sol = &cacheSol[si];
        if (si == fastStep) fillVals(cacheSol[si], cacheVals[si]);
      }
    }
    if (si == fastStep && sol == &cacheSol[si]) {
      // pointwise prefilter: every checked cell must take square values (or 0) at the points
      size_t nc = checkLin.size();
      vector<int> S1(NPTS * nc);  // laid out [q][c]
      for (size_t c = 0; c < nc; c++)
        for (int q = 0; q < NPTS; q++) {
          long long v = 0;
          for (auto& [cell, co] : checkLin[c].other) v += (long long)co * evalForm(YF[cell], n, PTA[q]);
          S1[q * nc + c] = md(v);
        }
      const vector<uint8_t>& vals = cacheVals[si];
      const int L = NPTS * (int)nc;
      for (size_t i = 0; i < sol->size(); i++) {
        prefilterTried++;
        const uint8_t* w = &vals[i * L];
        bool ok = true;
        for (int k = 0; k < L; k++) {  // points outer, checked cells inner: early rejection
          int v = S1[k] + w[k];
          if (v >= P) v -= P;
          if (v && !ISQ[v]) { ok = false; break; }
        }
        if (!ok) continue;
        prefilterPass++;
        const auto& [X, Y] = (*sol)[i];
        XF[s.X] = X; YF[s.X] = fsq(X); XF[s.Y] = Y; YF[s.Y] = fsq(Y);
        KNOWN[s.X] = KNOWN[s.Y] = true;
        rec(si + 1);  // only check steps follow: the caches are not touched
        KNOWN[s.X] = KNOWN[s.Y] = false;
      }
      return;
    }
    vector<XY> copy = *sol;  // recursion may overwrite caches of later steps only; copy for safety
    for (auto& [X, Y] : copy) {
      if (!ALL && (isZero(X, DEG) || isZero(Y, DEG))) continue;
      XF[s.X] = X; YF[s.X] = fsq(X); XF[s.Y] = Y; YF[s.Y] = fsq(Y);
      KNOWN[s.X] = KNOWN[s.Y] = true;
      rec(si + 1);
      KNOWN[s.X] = KNOWN[s.Y] = false;
    }
    return;
  }
  if (s.type == 2) {
    long long tot = 1; for (int k = 0; k <= DEG; k++) tot *= P;
    for (long long idx = ALL ? 0 : 1; idx < tot; idx++) {
      Form X{}; long long v = idx;
      for (int k = 0; k <= DEG; k++) { X[k] = (uint8_t)(v % P); v /= P; }
      Form Xn = X; signNorm(Xn, DEG);
      if (Xn != X) continue;
      freeCount++;
      XF[s.X] = X; YF[s.X] = fsq(X); KNOWN[s.X] = true;
      rec(si + 1);
      KNOWN[s.X] = false;
    }
    return;
  }
}

// PGL_2-orbit representatives of projective binary forms of degree DEG (BFS over all forms).
static vector<Form> anchorReps(vector<long long>* orbitSizes) {
  int d = DEG;
  vector<long long> off(d + 2, 0);
  long long pw = 1; vector<long long> powP(d + 2, 1);
  for (int k = 1; k <= d + 1; k++) powP[k] = powP[k - 1] * P;
  for (int k = 0; k <= d; k++) off[k + 1] = off[k] + powP[d - k];
  long long N = off[d + 1];
  (void)pw;
  vector<uint64_t> vis((N + 63) / 64, 0);
  auto norm = [&](Form f) {  // scale so the first non-zero coefficient is 1; return index
    int k0 = 0; while (!f[k0]) k0++;
    int il = INV[f[k0]];
    long long idx = 0;
    for (int j = d; j > k0; j--) idx = idx * P + (long long)f[j] * il % P;
    return off[k0] + idx;
  };
  auto decode = [&](long long idx) {
    int k0 = 0; while (idx >= off[k0 + 1]) k0++;
    long long r = idx - off[k0];
    Form f{}; f[k0] = 1;
    for (int j = k0 + 1; j <= d; j++) { f[j] = (uint8_t)(r % P); r /= P; }
    return f;
  };
  int gen = 2; while (true) { int o = 1, x = gen; while (x != 1) { x = x * gen % P; o++; } if (o == P - 1) break; gen++; }
  // substitution matrices of the generators s -> s + t, s -> gen s, (s, t) -> (t, s) on degree-d forms
  auto substMatrix = [&](int a, int b, int c, int e) {  // column k: (a s + b t)^k (c s + e t)^(d-k)
    vector<int> M((d + 1) * (d + 1), 0);
    for (int k = 0; k <= d; k++) {
      vector<int> poly = {1};
      auto mulLin = [&](int u, int v) {
        vector<int> r(poly.size() + 1, 0);
        for (size_t i = 0; i < poly.size(); i++) { r[i + 1] = (r[i + 1] + u * poly[i]) % P; r[i] = (r[i] + v * poly[i]) % P; }
        poly = r;
      };
      for (int t = 0; t < k; t++) mulLin(a, b);
      for (int t = 0; t < d - k; t++) mulLin(c, e);
      for (int i = 0; i <= d; i++) M[i * (d + 1) + k] = poly[i];
    }
    return M;
  };
  vector<int> GM[3] = {substMatrix(1, 1, 0, 1), substMatrix(gen, 0, 0, 1), substMatrix(0, 1, 1, 0)};
  vector<Form> reps;
  vector<long long> queue;
  long long total = 0;
  for (long long i = 0; i < N; i++) {
    if (vis[i >> 6] >> (i & 63) & 1) continue;
    reps.push_back(decode(i));
    long long sz = 0;
    queue.clear(); queue.push_back(i); vis[i >> 6] |= 1ull << (i & 63);
    while (!queue.empty()) {
      long long j = queue.back(); queue.pop_back(); sz++;
      Form f = decode(j);
      for (int g = 0; g < 3; g++) {
        Form h{};
        const int* M = GM[g].data();
        for (int r = 0; r <= d; r++) {
          int s = 0;
          for (int k = 0; k <= d; k++) s += M[r * (d + 1) + k] * f[k];
          h[r] = (uint8_t)(s % P);
        }
        long long k = norm(h);
        if (!(vis[k >> 6] >> (k & 63) & 1)) { vis[k >> 6] |= 1ull << (k & 63); queue.push_back(k); }
      }
    }
    total += sz;
    if (orbitSizes) orbitSizes->push_back(sz);
  }
  assert(total == N);
  return reps;
}

// Orbit representatives cached on disk (they depend only on P and DEG).
static vector<Form> cachedReps(const string& dir) {
  vector<Form> reps;
  string fn = dir + "/reps_p" + to_string(P) + "_d" + to_string(DEG) + ".bin";
  if (!dir.empty()) {
    FILE* f = fopen(fn.c_str(), "rb");
    if (f) {
      Form x;
      while (fread(x.data(), 1, 32, f) == 32) reps.push_back(x);
      fclose(f);
      return reps;
    }
  }
  reps = anchorReps(nullptr);
  if (!dir.empty()) {
    string tmp = fn + ".tmp" + to_string((long long)getpid());
    FILE* f = fopen(tmp.c_str(), "wb");
    if (f) {
      for (auto& x : reps) fwrite(x.data(), 1, 32, f);
      fclose(f);
      rename(tmp.c_str(), fn.c_str());
    }
  }
  return reps;
}

// Anchor representatives from factorisation patterns, for DEG <= 7, P > DEG, and a first conic step
// that splits over F_P (checked in main; for P = 1 mod 8 both relation types split).
// The first conic step solves X^2 + r^2 Y^2 = c x_w^2 by divisors U of x_w^2; the balanced divisor
// U ~ x_w gives X, Y proportional to x_w (a degenerate tuple). A non-balanced divisor exists only if
// x_w has two distinct irreducible factors with a relation sum e_i deg_i = 0, |e_i| <= multiplicity.
// For DEG <= 7 this forces a rational root, a cubic factor, or two distinct quadratic factors, and
// the three strata below cover these up to PGL_2(F_P) (see PART2.md, Lemma A):
//   R1: a rational root moved to (1 : 0); the cofactor normalised under s -> l s + m t;
//   C3: no rational root, a cubic point moved to a fixed cubic (PGL_2 is transitive on cubic points);
//   QQ: no rational root, one quadratic point moved to s^2 - NR t^2 and a second one to a
//       representative of its orbit under the stabiliser of that quadratic.
static vector<int> fmulv(const vector<int>& a, const vector<int>& b) {
  vector<int> c(a.size() + b.size() - 1, 0);
  for (size_t i = 0; i < a.size(); i++) for (size_t j = 0; j < b.size(); j++) c[i + j] = (c[i + j] + a[i] * b[j]) % P;
  return c;
}
static bool hasRationalRoot(const vector<int>& h) {  // binary form, coefficient k of s^k t^(n-k)
  int n = (int)h.size() - 1;
  if (n == 0) return false;
  if (h[n] == 0) return true;
  for (int a = 0; a < P; a++) {
    int v = 0;
    for (int k = n; k >= 0; k--) v = (v * a + h[k]) % P;
    if (!v) return true;
  }
  return false;
}
static long long stratumCount[3];
static vector<Form> patternReps() {
  int d = DEG;
  assert(d <= 7 && P > d);
  vector<Form> out;
  auto push = [&](const vector<int>& x) { Form f{}; for (int k = 0; k <= d; k++) f[k] = (uint8_t)x[k]; out.push_back(f); };
  int gen = 2; while (true) { int o = 1, x = gen; while (x != 1) { x = x * gen % P; o++; } if (o == P - 1) break; gen++; }
  // R1: x = t * h, h(x, 1) = f of degree e <= d - 1, monic, f_{e-1} = 0, first lower non-zero
  // coefficient in a set of coset representatives of the j-th powers
  int n = d - 1;
  for (int e = 0; e <= n; e++) {
    auto emitF = [&](const vector<int>& f) { vector<int> x(d + 1, 0); for (int k = 0; k <= e; k++) x[k] = f[k]; push(x); stratumCount[0]++; };
    vector<int> f(e + 1, 0); f[e] = 1;
    emitF(f);
    for (int j0 = 2; j0 <= e; j0++) {
      int g = std::gcd(j0, P - 1);
      int rep = 1;
      for (int r = 0; r < g; r++, rep = rep * gen % P) {
        int nfree = e - j0;
        long long tot = 1; for (int k = 0; k < nfree; k++) tot *= P;
        for (long long idx = 0; idx < tot; idx++) {
          vector<int> ff(e + 1, 0); ff[e] = 1; ff[e - j0] = rep;
          long long v = idx;
          for (int k = 0; k < nfree; k++) { ff[k] = (int)(v % P); v /= P; }
          emitF(ff);
        }
      }
    }
  }
  // monic forms of degree m without rational roots
  auto noRootForms = [&](int m) {
    vector<vector<int>> res;
    long long tot = 1; for (int k = 0; k < m; k++) tot *= P;
    for (long long idx = 0; idx < tot; idx++) {
      vector<int> h(m + 1, 0); h[m] = 1;
      long long v = idx;
      for (int k = 0; k < m; k++) { h[k] = (int)(v % P); v /= P; }
      if (!hasRationalRoot(h)) res.push_back(h);
    }
    return res;
  };
  // C3: x = Q3 * h
  if (d >= 3) {
    vector<int> Q3;
    for (int a = 0; a < P && Q3.empty(); a++) for (int b = 1; b < P && Q3.empty(); b++) {
      vector<int> q = {b, a, 0, 1};
      if (!hasRationalRoot(q)) Q3 = q;
    }
    for (auto& h : noRootForms(d - 3)) { push(fmulv(Q3, h)); stratumCount[1]++; }
  }
  // QQ: x = Q0 * Qj * h
  if (d >= 4) {
    vector<int> Q0 = {md(-NR), 0, 1};
    vector<array<int, 4>> stab;
    for (auto& g : PGL) {
      int a = g[0], b = g[1], c = g[2], e = g[3];
      if (md((long long)a * b - (long long)NR * c * e) == 0 &&
          md((long long)b * b - (long long)NR * e * e + (long long)NR * md((long long)a * a - (long long)NR * c * c)) == 0)
        stab.push_back(g);
    }
    // orbit representatives of monic irreducible quadratics s^2 + B s t + C t^2 other than Q0
    set<pair<int, int>> reps;
    for (int B = 0; B < P; B++) for (int C = 0; C < P; C++) {
      if (!ISQ[md((long long)B * B - 4LL * C)] && md((long long)B * B - 4LL * C) != 0) {
        if (B == 0 && C == md(-NR)) continue;
        pair<int, int> best = {P, P};
        for (auto& g : stab) {
          int a = g[0], b = g[1], c = g[2], e = g[3];
          int s2 = md((long long)a * a + (long long)B * a * c + (long long)C * c * c);
          int st = md(2LL * a * b + (long long)B * (md((long long)a * e + (long long)b * c)) + 2LL * C * c * e);
          int t2 = md((long long)b * b + (long long)B * b * e + (long long)C * e * e);
          int iv = INV[s2];
          pair<int, int> key = {(int)((long long)st * iv % P), (int)((long long)t2 * iv % P)};
          best = min(best, key);
        }
        reps.insert(best);
      }
    }
    auto hs = noRootForms(d - 4);
    for (auto& [B, C] : reps) {
      vector<int> Qj = {C, B, 1};
      vector<int> base = fmulv(Q0, Qj);
      for (auto& h : hs) { push(fmulv(base, h)); stratumCount[2]++; }
    }
    if (!QUIET) fprintf(stderr, "pattern: stab(Q0) %zu, quadratic orbit reps %zu\n", stab.size(), reps.size());
  }
  return out;
}

static void selftest() {
  // factorisation round trip over F_P and F_P^2, and solver against brute force for DEG = 1
  for (int trial = 0; trial < 2000; trial++) {
    const Fq& F = (trial & 1) ? FP2 : FP;
    int n = 1 + (int)(rnd() % 12);
    Poly f(n + 1); for (int& c : f) c = (int)(rnd() % F.q); f[n] = 1;
    // make some repeated factors
    if (trial % 3 == 0) f = pmul(F, f, f);
    if (trial % 7 == 0) { Poly g = {(int)(rnd() % F.q), 1}; for (int t = 0; t < P; t++) f = pmul(F, f, g); }
    trim(f); f = pmonic(F, f);
    auto fac = factor(F, f);
    Poly prod = {1};
    for (auto& [g, m] : fac) {
      for (int t = 0; t < m; t++) prod = pmul(F, prod, g);
      // irreducibility test: x^(q^deg) = x mod g and gcd(x^(q^k)-x, g)=1 for k<deg
      Poly h = {0, 1};
      for (int k = 1; k <= degp(g); k++) {
        h = ppowmod(F, h, F.q, g);
        Poly u = pgcd(F, g, psub(F, h, Poly{0, 1}));
        if (k < degp(g)) assert(degp(u) == 0);
        else assert(u == g);
      }
    }
    assert(prod == f);
  }
  fprintf(stderr, "selftest: factorisation ok\n");
  if (P > 13) { fprintf(stderr, "selftest: brute-force solver check skipped for P > 13\n"); return; }
  int saved = DEG; DEG = 2;
  for (int trial = 0; trial < 60; trial++) {
    int alpha = 1 + (int)(rnd() % (P - 1)), beta = 1 + (int)(rnd() % (P - 1));
    Form G{}; for (int k = 0; k <= 2 * DEG; k++) G[k] = (uint8_t)(rnd() % P);
    if (trial % 2) {  // force solvable
      Form X{}, Y{}; for (int k = 0; k <= DEG; k++) { X[k] = (uint8_t)(rnd() % P); Y[k] = (uint8_t)(rnd() % P); }
      Form x2 = fsq(X), y2 = fsq(Y);
      for (int k = 0; k <= 2 * DEG; k++) G[k] = (uint8_t)md((long long)alpha * x2[k] + (long long)beta * y2[k]);
    }
    if (isZero(G, 2 * DEG)) continue;
    vector<XY> sol; solveConic(alpha, beta, G, sol);
    set<XY> brute;
    long long tot = 1; for (int k = 0; k <= DEG; k++) tot *= P;
    for (long long a = 0; a < tot; a++) for (long long b = 0; b < tot; b++) {
      Form X{}, Y{}; long long u = a, v = b;
      for (int k = 0; k <= DEG; k++) { X[k] = (uint8_t)(u % P); u /= P; Y[k] = (uint8_t)(v % P); v /= P; }
      Form x2 = fsq(X), y2 = fsq(Y); bool ok = true;
      for (int k = 0; k <= 2 * DEG; k++) if (md((long long)alpha * x2[k] + (long long)beta * y2[k]) != G[k]) { ok = false; break; }
      if (ok) { signNorm(X, DEG); signNorm(Y, DEG); brute.insert({X, Y}); }
    }
    set<XY> got(sol.begin(), sol.end());
    assert(got == brute);
  }
  DEG = saved;
  fprintf(stderr, "selftest: conic solver ok\n");
}

int main(int argc, char** argv) {
  if (argc < 4) { fprintf(stderr, "usage: census P D CELLS [--all] [--quiet] [--selftest]\n"); return 2; }
  P = atoi(argv[1]); DEG = atoi(argv[2]);
  string cells = argv[3];
  bool st = false, pattern = false;
  int batchK = 0, batchN = 1;
  string cacheDir;
  for (int i = 4; i < argc; i++) {
    if (!strcmp(argv[i], "--all")) ALL = true;
    else if (!strcmp(argv[i], "--anchors") && i + 1 < argc) { string m = argv[++i]; pattern = m == "pattern"; assert(m == "pattern" || m == "bfs"); }
    else if (!strcmp(argv[i], "--batch") && i + 1 < argc) { assert(sscanf(argv[++i], "%d/%d", &batchK, &batchN) == 2 && batchN > 0 && batchK >= 0 && batchK < batchN); }
    else if (!strcmp(argv[i], "--cache") && i + 1 < argc) cacheDir = argv[++i];
    else if (!strcmp(argv[i], "--quiet")) QUIET = true;
    else if (!strcmp(argv[i], "--skip-planar")) SKIP_PLANAR = true;
    else if (!strcmp(argv[i], "--selftest")) st = true;
  }
  assert(P >= 5 && P <= 251 && DEG >= 1 && DEG <= 15 && cells.size() == 9);
  for (int k = 2; k < P; k++) if (P % k == 0) { fprintf(stderr, "P must be prime\n"); return 2; }
  INV.assign(P, 0); ISQ.assign(P, 0); SQR.assign(P, -1);
  for (int a = 1; a < P; a++) for (int b = 1; b < P; b++) if (a * b % P == 1) INV[a] = b;
  for (int a = 1; a < P; a++) { ISQ[a * a % P] = 1; if (SQR[a * a % P] < 0) SQR[a * a % P] = a; }
  SQR[0] = 0;
  NR = 2; while (ISQ[NR]) NR++;
  FP.init(P); FP2.init(P * P);
  if (st) selftest();
  for (int c = 0; c < 9; c++) { inA[c] = cells[c] == '1'; if (inA[c]) Acells.push_back(c); }
  assert(rankOf(Acells) == 3);
  for (int g = 0; g < 8; g++) {
    bool ok = true;
    for (int c = 0; c < 9; c++) if (inA[c] != inA[symCell(g, c)]) ok = false;
    if (ok) stabA.push_back(g);
  }
  makePlan();
  MSDbasis = basisOf(Acells);
  {  // invert the 3x3 matrix of the basis vectors
    array<array<int, 6>, 3> M;
    for (int r = 0; r < 3; r++) { V3 v = vec(MSDbasis[r]); for (int c = 0; c < 3; c++) { M[r][c] = v[c]; M[r][3 + c] = r == c; } }
    for (int c = 0; c < 3; c++) {
      int pr = c; while (!M[pr][c]) pr++;
      swap(M[pr], M[c]);
      int iv = INV[M[c][c]];
      for (int k = 0; k < 6; k++) M[c][k] = (int)((long long)M[c][k] * iv % P);
      for (int r = 0; r < 3; r++) if (r != c && M[r][c]) { int f = M[r][c]; for (int k = 0; k < 6; k++) M[r][k] = md(M[r][k] - (long long)f * M[c][k]); }
    }
    // M (rows v_b) * (m,S,D)^T = y  =>  (m,S,D) = M^{-1} y
    for (int r = 0; r < 3; r++) for (int c = 0; c < 3; c++) MSDinv[r][c] = M[r][3 + c];
  }
  makePGL();
  cacheSol.assign(plan.size(), {}); cacheKey.assign(plan.size(), Form{}); cacheValid.assign(plan.size(), false);
  if (!QUIET) {
    fprintf(stderr, "plan:");
    for (auto& s : plan) fprintf(stderr, " [%d:%d,%d]", s.type, s.X, s.Y);
    fprintf(stderr, "  stab %zu\n", stabA.size());
  }
  // prefilter set-up: the last conic step followed only by check steps
  cacheVals.assign(plan.size(), {});
  if (!ALL) {
    for (size_t i = plan.size(); i-- > 1;) {
      if (plan[i].type == 3) continue;
      if (plan[i].type == 1 && i + 1 < plan.size()) {
        fastStep = i;
        NPTS = min(P + 1, 12);
        PTA.push_back(-1);
        for (int a = 0; (int)PTA.size() < NPTS; a++) PTA.push_back(a);
        for (size_t j = i + 1; j < plan.size(); j++) {
          CheckLin cl;
          for (auto& [c, co] : plan[j].G) {
            if (c == plan[i].X) cl.cx = co;
            else if (c == plan[i].Y) cl.cy = co;
            else cl.other.push_back({c, co});
          }
          checkLin.push_back(cl);
        }
      }
      break;
    }
  }
  int w = plan[0].X;
  vector<Form> reps;
  if (pattern) {
    // the first conic step must involve the anchor only (true for all seven-, eight- and nine-cell sets)
    assert(plan.size() > 1 && plan[1].type == 1 && plan[1].G.size() == 1 && plan[1].G[0].first == w);
    // Lemma A needs the first conic step split over F_P (divisors over F_P, not F_{P^2})
    if (!ISQ[md((long long)(P - plan[1].beta) * INV[plan[1].alpha])]) {
      fprintf(stderr, "pattern anchors need -beta/alpha to be a square mod P (true for P = 1 mod 8)\n");
      return 2;
    }
    reps = patternReps();
  } else reps = cachedReps(cacheDir);
  long long done = 0;
  for (size_t r = 0; r < reps.size(); r++) {
    if ((long long)(r % batchN) != batchK) continue;
    done++;
    XF[w] = reps[r]; YF[w] = fsq(reps[r]); KNOWN[w] = true;
    for (size_t i = 0; i < plan.size(); i++) cacheValid[i] = false;
    rec(1);
  }
  if (!QUIET) fprintf(stderr, "anchors processed %lld (strata %lld %lld %lld); prefilter %lld of %lld passed\n", done,
                      stratumCount[0], stratumCount[1], stratumCount[2], prefilterPass, prefilterTried);
  long long nd = 0;
  for (auto& [k, ci] : classes) {
    if (ci.nondeg) nd++;
    printf("CLASS p=%d d=%d A=%s %s stab=%d span=%d", P, DEG, cells.c_str(), ci.nondeg ? "nondeg" : "degen", ci.stab, ci.span);
    const char* nm[3] = {"m", "S", "D"};
    for (int f = 0; f < 3; f++) { printf(" %s=", nm[f]); for (int k = 0; k <= 2 * DEG; k++) printf("%s%d", k ? "," : "", ci.rep[f][k]); }
    printf("\n");
  }
  printf("SUMMARY p=%d d=%d A=%s anchormode=%s batch=%d/%d anchors=%zu conicCalls=%lld free=%lld raw=%lld based=%lld degenerate=%lld nondegRaw=%lld planarRaw=%lld classes=%zu nondegClasses=%lld\n",
         P, DEG, cells.c_str(), pattern ? "pattern" : "bfs", batchK, batchN, reps.size(), conicCalls, freeCount, rawSolutions, based, degenerate, nondegRaw, planarRaw, classes.size(), nd);
  return 0;
}
