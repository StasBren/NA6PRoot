// Perturbation field of free charges around a grounded wire (dV = 0 on the wire and at rOut), cylindrical coordinates.
// u = ln r:  V_uu + V_phiphi + r^2 V_zz = -r^2 rho/eps0.  FFT in phi and z (periodic in z), tridiagonal solve in u.
#pragma once
#include <fftw3.h>
#include <algorithm>
#include <cmath>
#include <complex>
#include <vector>
struct ScField {                                       // lengths in um, charge in e, field in V/cm
  static constexpr double pi = 3.141592653589793, K = 1.602176634e-19 / 8.8541878e-12 * 1e6;   // e/eps0 [V um]
  int nu, np, nz; double a, u0, du, dp, dz, L; std::vector<double> q, V, Er, Ep, Ez; bool on = false; double maxE = 0; int mi = 0, mj = 0, mk = 0;
  std::vector<std::complex<double>> H, W; fftw_plan f, b; std::vector<double> r;
  ScField(double a_, double rOut, int nu_, int np_, int nz_, double dz_) : nu(nu_), np(np_), nz(nz_), a(a_), u0(std::log(a_)), dz(dz_) {
    du = std::log(rOut / a) / nu; dp = 2 * pi / np; L = nz * dz; const size_t n = size_t(nu + 1) * np * nz; q.assign(n, 0); V = Er = Ep = Ez = q;
    H.resize(size_t(np) * (nz / 2 + 1) * (nu + 1)); W.resize(nu + 1); r.resize(nu + 1); for (int i = 0; i <= nu; ++i) r[i] = std::exp(u0 + i * du);
    int nn[2] = {np, nz}, nc = np * (nz / 2 + 1);
    f = fftw_plan_many_dft_r2c(2, nn, nu + 1, q.data(), nullptr, 1, np * nz, (fftw_complex*)H.data(), nullptr, 1, nc, FFTW_MEASURE);
    b = fftw_plan_many_dft_c2r(2, nn, nu + 1, (fftw_complex*)H.data(), nullptr, 1, nc, V.data(), nullptr, 1, np * nz, FFTW_MEASURE);
  }
  size_t id(int i, int j, int k) const { return (size_t(i) * np + j) * nz + k; }
  bool loc(double x, double y, double z, int& i, int& j, int& k, double& fi, double& fj, double& fk) const {
    const double rr = x * x + y * y; double u = (.5 * std::log(rr) - u0) / du, p = std::atan2(y, x) / dp, w = z / dz + nz / 2;
    if (u < 0 || u >= nu) return false; if (p < 0) p += np; w -= nz * std::floor(w / nz);
    i = int(u); j = int(p); k = int(w); fi = u - i; fj = p - j; fk = w - k; j %= np; k %= nz; return true; }
  void clear() { std::fill(q.begin(), q.end(), 0.); }
  void add(double x, double y, double z, double c) {
    int i, j, k; double fi, fj, fk; if (!loc(x, y, z, i, j, k, fi, fj, fk)) return; const int j1 = (j + 1) % np, k1 = (k + 1) % nz;
    const double A = c * (1 - fi), B = c * fi, c00 = (1 - fj) * (1 - fk), c01 = (1 - fj) * fk, c10 = fj * (1 - fk), c11 = fj * fk;
    q[id(i, j, k)] += A * c00; q[id(i, j, k1)] += A * c01; q[id(i, j1, k)] += A * c10; q[id(i, j1, k1)] += A * c11;
    q[id(i + 1, j, k)] += B * c00; q[id(i + 1, j, k1)] += B * c01; q[id(i + 1, j1, k)] += B * c10; q[id(i + 1, j1, k1)] += B * c11; }
  void solve() {                                       // rho r^2 = q/(du dphi dz) since dVol = r^2 du dphi dz
    fftw_execute(f); const int mz = nz / 2 + 1; const size_t nc = size_t(np) * mz; const double s = K / (du * dp * dz) / (double(np) * nz), h = 1 / (du * du);
    std::vector<double> cp(nu + 1);
    for (int m = 0; m < np; ++m) for (int n = 0; n < mz; ++n) {
      const double km = 2 * std::sin(m * pi / np) / dp, kz = 2 * std::sin(n * pi / nz) / dz; const size_t o = size_t(m) * mz + n;
      std::complex<double> prev = 0; double cprev = 0;
      for (int i = 1; i < nu; ++i) { const double d = 2 * h + km * km + r[i] * r[i] * kz * kz, den = d - h * cprev; cprev = cp[i] = h / den; prev = W[i] = (H[i * nc + o] * s + h * prev) / den; }
      H[nu * nc + o] = 0; H[o] = 0; std::complex<double> v = 0; for (int i = nu - 1; i > 0; --i) { v = W[i] + cp[i] * v; H[i * nc + o] = v; } }
    fftw_execute(b); maxE = 0;
    for (int i = 0; i <= nu; ++i) { const double ir = 1e4 / r[i], iz = 1e4 / (2 * dz);
      for (int j = 0; j < np; ++j) { const int jp = (j + 1) % np, jm = (j + np - 1) % np;
        for (int k = 0; k < nz; ++k) { const size_t c = id(i, j, k); const int kp = k + 1 == nz ? 0 : k + 1, km = k ? k - 1 : nz - 1;
          const double g = i == 0 ? (4 * V[id(1, j, k)] - V[id(2, j, k)]) / (2 * du) : i == nu ? -(4 * V[id(nu - 1, j, k)] - V[id(nu - 2, j, k)]) / (2 * du) : (V[id(i + 1, j, k)] - V[id(i - 1, j, k)]) / (2 * du);
          Er[c] = -g * ir; Ep[c] = -(V[id(i, jp, k)] - V[id(i, jm, k)]) / (2 * dp) * ir; Ez[c] = -(V[id(i, j, kp)] - V[id(i, j, km)]) * iz; if (std::abs(Er[c]) > maxE) { maxE = std::abs(Er[c]); mi = i; mj = j; mk = k; } } } }
    on = true; }
  void field(double x, double y, double z, double& ex, double& ey, double& ez) const {
    int i, j, k; double fi, fj, fk; ex = ey = ez = 0; if (!on || !loc(x, y, z, i, j, k, fi, fj, fk)) return; const int j1 = (j + 1) % np, k1 = (k + 1) % nz;
    double e[3]; const std::vector<double>* F[3] = {&Er, &Ep, &Ez};
    const size_t s[8] = {id(i, j, k), id(i, j, k1), id(i, j1, k), id(i, j1, k1), id(i + 1, j, k), id(i + 1, j, k1), id(i + 1, j1, k), id(i + 1, j1, k1)};
    const double w[8] = {(1 - fi) * (1 - fj) * (1 - fk), (1 - fi) * (1 - fj) * fk, (1 - fi) * fj * (1 - fk), (1 - fi) * fj * fk, fi * (1 - fj) * (1 - fk), fi * (1 - fj) * fk, fi * fj * (1 - fk), fi * fj * fk};
    for (int c = 0; c < 3; ++c) { e[c] = 0; for (int m = 0; m < 8; ++m) e[c] += w[m] * (*F[c])[s[m]]; }
    const double R = std::hypot(x, y), cx = x / R, cy = y / R; ex = e[0] * cx - e[1] * cy; ey = e[0] * cy + e[1] * cx; ez = e[2]; }
};
