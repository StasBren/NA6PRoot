// Induced charge on the pad plane versus time for ions launched from the anode surface at a given angle (ALICE-like cells, Rossegger & Riegler 2010).
// usage: pulse GAP_MM HV MOBILITY[cm2/Vs] TMAX_us OUT.csv     angle 90 deg = towards the drift volume. Two weighting potentials: whole plane; pad 4 mm (inner) or 6 mm (outer) along the wire, ion at pad centre (planar approximation).
#include "Garfield/ComponentAnalyticField.hh"
#include "Garfield/MediumMagboltz.hh"
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
using namespace Garfield;
int main(int, char** v) {
  const double h = std::stod(v[1]) * .1, V = std::stod(v[2]), mu = std::stod(v[3]) * 1e-6, T = std::stod(v[4]), p = .25, pi = 3.141592653589793, rad = .001; MediumMagboltz gas; gas.SetComposition("ne");
  auto wires = [&](ComponentAnalyticField& f, double va, double vg, double vp, double vd) { f.SetMedium(&gas); f.SetPeriodicityX(p); f.AddPlaneY(-h, vp, "pad"); f.AddPlaneY(h + 1.3, vd, "drift"); f.AddWire(0, 0, 2 * rad, va, "anode"); f.AddWire(p / 2, h, .0075, 0., "cathode"); for (int i : {-1, 1}) f.AddWire(i * p / 4, h + .3, .0075, vg, "gate"); };
  ComponentAnalyticField f, w; wires(f, V, -100, 0, -500); wires(w, 0, 0, 1, 0); const double hw = h < .25 ? .2 : .3;
  auto strip = [&](double d) { double s = 0; const double g = 2 * h; for (int k = -20; k <= 20; ++k) { const double y = d + 2 * k * g; s += std::atan(hw / y); } return 2 / pi * s / (1 - d / g); };        // share of the plane signal on a strip of half width hw, ion at height d above it, gap g
  const double dt = .02; std::ofstream o(v[5]); o << "angle,end,tend"; const int N = T / dt; for (int i = 1; i <= N; ++i) o << ",q" << i; for (int i = 1; i <= N; ++i) o << ",s" << i; o << '\n';
  for (int a = 0; a < 72; ++a) { const double A = (a * 5 + 2.5) * pi / 180; double x = 1.3 * rad * cos(A), y = 1.3 * rad * sin(A), t = 0, ex, ey, ez, ph; int st; Medium* m; std::vector<double> q, s; double tend = T; std::string end = "none"; bool alive = true; double Q = 0, S = 0;
    auto pot = [&]() { w.ElectricField(x, y, 0, ex, ey, ez, ph, m, st); return ph; }; const double q0 = pot(), s0 = q0 * strip(h);
    for (int i = 1; i <= N; ++i) { while (alive && t < i * dt - 1e-9) { f.ElectricField(x, y, 0, ex, ey, ez, m, st); const double E = std::hypot(ex, ey), r = std::hypot(x - p * std::round(x / p), y); double d = std::min(i * dt - t, std::min(.02 * r, .002) / (mu * E));
          double xm = x + .5 * d * mu * ex, ym = y + .5 * d * mu * ey; f.ElectricField(xm, ym, 0, ex, ey, ez, m, st); if (st == 0) { x += d * mu * ex; y += d * mu * ey; } t += d;
          const double rc = std::hypot(x - p * (std::floor(x / p) + .5), y - h); if (st != 0 || y < -h + 2e-4) { alive = false; tend = t; if (y < -h + .01) { end = "pad"; Q = 1; S = 1; } else { end = rc < .02 ? "cathode" : "gate_or_top"; Q = 0; S = 0; } } }
        if (alive) { Q = pot(); S = Q * strip(std::max(1e-4, y + h)); if (y + h > 2 * h * .98) S = Q * strip(2 * h * .98); } q.push_back(Q - q0); s.push_back(S - s0); }
    o << a * 5 + 2.5 << ',' << end << ',' << tend; for (double z : q) o << ',' << z; for (double z : s) o << ',' << z; o << '\n'; }
  return 0; }
