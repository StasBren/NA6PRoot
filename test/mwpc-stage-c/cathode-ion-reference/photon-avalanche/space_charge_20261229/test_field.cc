#include "sc_field.hh"
#include <chrono>
#include <cstdio>
int main() {
  ScField F(12.7, 2000, 96, 72, 256, 8); const double pi = ScField::pi; double ex, ey, ez;
  // 1. uniform shell of radius R, linear density lam: field at the wire from V_shell = lam/(2 pi eps0) ln(R/a) ln(o/R)/ln(o/a)
  const double R = 100, lam = 1000; for (int j = 0; j < 720; ++j) for (int k = 0; k < 256; ++k) F.add(R * cos(j * pi / 360), R * sin(j * pi / 360), (k - 128) * 8., lam * 8 / 720);
  auto t = std::chrono::steady_clock::now(); F.solve(); printf("solve time %.3f s\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count());
  const double c = lam * ScField::K / (2 * pi) * 1e4, f = log(2000 / R) / log(2000 / 12.7);
  for (double r : {13., 40., 200., 800.}) { F.field(r, 0, 3, ex, ey, ez); printf("shell r=%4.0f  Er %.5g  exact %.5g\n", r, ex, r < R ? -c / r * f : c / r * (1 - f)); }
  // 2. point charge 1e5 e at r=60: Coulomb plus image in a grounded PLANE is only a limit; use the exact limit distance << gap to the wire
  ScField G(12.7, 2000, 160, 144, 256, 2); G.clear(); G.add(150, 0, 0, 1e5); G.solve();
  for (double d : {10., 20., 30.}) { G.field(150 + d, 0, 0, ex, ey, ez); double e1 = ex; G.field(150 - d, 0, 0, ex, ey, ez); double e2 = ex; G.field(150, d, 0, ex, ey, ez); double e3 = ey; G.field(150, 0, d, ex, ey, ez);
    printf("point d=%2.0f: +r %.4g -r %.4g phi %.4g z %.4g  free-space %.4g V/cm\n", d, e1, -e2, e3, ez, 1e5 * ScField::K / (4 * pi * d * d) * 1e4); }
}
