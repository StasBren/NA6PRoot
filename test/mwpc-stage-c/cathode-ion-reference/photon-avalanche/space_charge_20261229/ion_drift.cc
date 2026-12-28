// Drift of the ion cloud from the wire to the grid (13.0 mm) with its own field: x y z w (um, e) float32 -> angular profile at the grid.
// Trajectories depend only on field directions (mobility cancels when steps are taken in ln r), so no ion mobility enters. Diffusion of ions neglected, as in the paper.
// usage: ion_drift K FILE SCALE [steps=200]    (SCALE multiplies the ion charge; 0 = no repulsion). Prints: rms/FWHM input is the 72-bin profile.
#include "sc_field.hh"
#include <array>
#include <cstdio>
#include <cstdlib>
int main(int c, char** v) {
  const double K = atof(v[1]) * 1e4, S = atof(v[3]); const int n = c > 4 ? atoi(v[4]) : 200; const double pi = ScField::pi, R1 = 13000; std::vector<std::array<double, 4>> I; float b[4]; FILE* f = fopen(v[2], "rb"); while (fread(b, 4, 4, f) == 4) I.push_back({b[0], b[1], b[2], b[3]});
  ScField G(12.7, R1 * 1.02, 100, 72, 512, 8.), H(12.7, R1 * 1.02, 100, 72, 512, 60.);     // fine z grid while the cloud is near the wire, coarse later
  auto prof = [&](const char* tag) { double h[72] = {0}, w = 0, z = 0, zz = 0; for (auto& p : I) { h[int((atan2(p[1], p[0]) / pi * 180 + 180) / 5) % 72] += p[3]; w += p[3]; z += p[3] * p[2]; zz += p[3] * p[2] * p[2]; } printf("%s %.6g %.1f", tag, w, sqrt(zz / w - z * z / w / w)); for (double x : h) printf(" %.0f", x); printf("\n"); };
  prof("start");
  const double T = 1.0 / n;                                                                // common "time" s = integral mu K dt: r^2 = r0^2 + 2 s; steps follow the inner edge of the cloud in ln r
  double r0 = 1e9; for (auto& p : I) r0 = std::min(r0, hypot(p[0], p[1])); double s2 = r0 * r0; const double end = R1 * R1, q = pow(end / s2, T);
  for (int k = 0; k < n; ++k) { const double ds = s2 * (q - 1) / 2; s2 *= q; double zm = 0; for (auto& p : I) zm = std::max(zm, fabs(p[2])); ScField& F = zm < 1500 && s2 < 1e6 ? G : H;
    F.clear(); for (auto& p : I) F.add(p[0], p[1], p[2], p[3] * S); F.solve();
    for (auto& p : I) { const double R2 = p[0] * p[0] + p[1] * p[1]; if (R2 >= end) continue; double ex, ey, ez; F.field(p[0], p[1], p[2], ex, ey, ez); const double m = ds / K; const double x1 = p[0] + (ex + K * p[0] / R2) * m, y1 = p[1] + (ey + K * p[1] / R2) * m;
      double e2x, e2y, e2z; F.field(x1, y1, p[2] + ez * m, e2x, e2y, e2z); const double Q2 = x1 * x1 + y1 * y1; p[0] += .5 * m * (ex + e2x + K * p[0] / R2 + K * x1 / Q2); p[1] += .5 * m * (ey + e2y + K * p[1] / R2 + K * y1 / Q2); p[2] += .5 * m * (ez + e2z); } }
  prof("grid");
}
