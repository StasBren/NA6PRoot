// Drift of the ion cloud from the wire to the grid (13.0 mm) with its own field: x y z w (um, e) float32 -> angular profile at the grid.
// Trajectories depend only on field directions (mobility cancels when steps are taken in ln r), so no ion mobility enters. Diffusion of ions neglected, as in the paper.
// Same calculation as ion_drift.cc, but also writes NS sampled ion paths and the 72-bin profile every 5 steps as JSON (for the animation).
// usage: ion_trace K FILE SCALE steps NS OUT.json    (SCALE multiplies the ion charge; 0 = no repulsion). Prints: rms/FWHM input is the 72-bin profile.
#include "sc_field.hh"
#include <array>
#include <cstdio>
#include <cstdlib>
#include <string>
int main(int c, char** v) {
  const double K = atof(v[1]) * 1e4, S = atof(v[3]); const int n = c > 4 ? atoi(v[4]) : 200; const double pi = ScField::pi, R1 = 13000; std::vector<std::array<double, 4>> I; float b[4]; FILE* f = fopen(v[2], "rb"); while (fread(b, 4, 4, f) == 4) I.push_back({b[0], b[1], b[2], b[3]});
  ScField G(12.7, R1 * 1.02, 100, 72, 512, 8.), H(12.7, R1 * 1.02, 100, 72, 512, 60.);     // fine z grid while the cloud is near the wire, coarse later
  const int NS = atoi(v[5]); std::vector<size_t> pick; for (int i = 0; i < NS; ++i) pick.push_back(size_t((i + .5) / NS * I.size())); const auto I0 = I; FILE* o = fopen(v[6], "w"); std::vector<std::string> fr;
  auto dump = [&](double two_s, ScField& F) { char b[96]; std::string s; snprintf(b, 96, "{\"s\":%.5g,\"r\":[", two_s); s = b; std::string A, Z, P; double h[72] = {0}, w = 0, z = 0, zz = 0; for (auto& p : I) { h[int((atan2(p[1], p[0]) / pi * 180 + 180) / 5) % 72] += p[3]; w += p[3]; z += p[3] * p[2]; zz += p[3] * p[2] * p[2]; }
    for (int i = 0; i < NS; ++i) { auto& p = I[pick[i]]; const double R = hypot(p[0], p[1]), f = atan2(p[1], p[0]) * 180 / pi; double ex, ey, ez; F.field(p[0], p[1], p[2], ex, ey, ez); const double ep = (-ex * p[1] + ey * p[0]) / R / (K / R); const char* c = i ? "," : ""; snprintf(b, 96, R < 100 ? "%s%.1f" : "%s%.0f", c, R); s += b; snprintf(b, 96, "%s%.1f", c, f); A += b; snprintf(b, 96, "%s%.0f", c, p[2]); Z += b; snprintf(b, 96, "%s%.0f", c, ep * 1e4); P += b; }
    s += "],\"a\":[" + A + "],\"z\":[" + Z + "],\"p\":[" + P + "],\"h\":["; for (int i = 0; i < 72; ++i) { snprintf(b, 96, "%s%.5f", i ? "," : "", h[i] / w); s += b; } snprintf(b, 96, "],\"zr\":%.0f}", sqrt(zz / w - z * z / w / w)); fr.push_back(s + b); };
  auto prof = [&](const char* tag) { double h[72] = {0}, w = 0, z = 0, zz = 0; for (auto& p : I) { h[int((atan2(p[1], p[0]) / pi * 180 + 180) / 5) % 72] += p[3]; w += p[3]; z += p[3] * p[2]; zz += p[3] * p[2] * p[2]; } printf("%s %.6g %.1f", tag, w, sqrt(zz / w - z * z / w / w)); for (double x : h) printf(" %.0f", x); printf("\n"); };
  prof("start");
  const double T = 1.0 / n;                                                                // common "time" s = integral mu K dt: r^2 = r0^2 + 2 s; steps follow the inner edge of the cloud in ln r
  double r0 = 1e9; for (auto& p : I) r0 = std::min(r0, hypot(p[0], p[1])); double s2 = r0 * r0; const double end = R1 * R1, q = pow(end / s2, T);
  for (int k = 0; k < n; ++k) { const double ds = s2 * (q - 1) / 2; s2 *= q; double zm = 0; for (auto& p : I) zm = std::max(zm, fabs(p[2])); ScField& F = zm < 1500 && s2 < 1e6 ? G : H;
    F.clear(); for (auto& p : I) F.add(p[0], p[1], p[2], p[3] * S); F.solve(); if (k % 5 == 0) dump(s2 / q - r0 * r0, F);
    for (auto& p : I) { const double R2 = p[0] * p[0] + p[1] * p[1]; if (R2 >= end) continue; double ex, ey, ez; F.field(p[0], p[1], p[2], ex, ey, ez); const double m = ds / K; const double x1 = p[0] + (ex + K * p[0] / R2) * m, y1 = p[1] + (ey + K * p[1] / R2) * m;
      double e2x, e2y, e2z; F.field(x1, y1, p[2] + ez * m, e2x, e2y, e2z); const double Q2 = x1 * x1 + y1 * y1; p[0] += .5 * m * (ex + e2x + K * p[0] / R2 + K * x1 / Q2); p[1] += .5 * m * (ey + e2y + K * p[1] / R2 + K * y1 / Q2); p[2] += .5 * m * (ez + e2z); } }
  prof("grid"); dump(end - r0 * r0, H);
  double cx = 0, cy = 0; for (auto& p : I0) { const double R = hypot(p[0], p[1]); cx += p[3] * p[0] / R; cy += p[3] * p[1] / R; } const double c0 = atan2(cy, cx); double w[24] = {0}, d[24] = {0}, W = 0; for (size_t i = 0; i < I.size(); ++i) { auto wr = [&](double a) { return std::remainder(a, 2 * pi) * 180 / pi; }; const double a = wr(atan2(I0[i][1], I0[i][0]) - c0), e = wr(atan2(I[i][1], I[i][0]) - atan2(I0[i][1], I0[i][0])); W += I[i][3]; const int b = int(floor((a + 120) / 10)); if (b >= 0 && b < 24) { w[b] += I[i][3]; d[b] += I[i][3] * e; } }
  fprintf(o, "{\"Q\":%.4g,\"c0\":%.1f,\"move\":[", W, c0 * 180 / pi); for (int b = 0; b < 24; ++b) w[b] > W * 2e-4 ? fprintf(o, "%s%.1f", b ? "," : "", d[b] / w[b]) : fprintf(o, "%snull", b ? "," : ""); fprintf(o, "],\"f\":[\n"); for (size_t i = 0; i < fr.size(); ++i) fprintf(o, "%s%s", i ? ",\n" : "", fr[i].c_str()); fprintf(o, "\n]}\n"); fclose(o);
}
