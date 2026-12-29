// Angles at which electrons cross given distances from the wire centre, same seeds and tracks as gen.cc; the last circle (5 wire radii) absorbs.
// Gas chosen on the command line. usage: cross_gas K RSTOP_um N SEED OUT.csv co2|ch4 PERCENT   field K/r (K = r*E of the full counter incl. grid); Ar/CH4 90/10, 760 Torr, 293.15 K; no ion repulsion, no photons
#include "Garfield/AvalancheMicroscopic.hh"
#include "Garfield/Component.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"
#include "Garfield/Sensor.hh"
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
using namespace Garfield; constexpr double RW = 12.7e-4, RS = 200e-4, pi = 3.141592653589793;
class Wire : public Component { public: double K, a, b; Medium* m;
  Wire(double k, double i, double o, Medium* md) : Component("Wire"), K(k), a(i), b(o), m(md) { m_ready = true; }
  Medium* GetMedium(const double x, const double y, const double) override { const double r = std::hypot(x, y); return r > a && r < b ? m : nullptr; }
  void ElectricField(const double x, const double y, const double, double& ex, double& ey, double& ez, Medium*& md, int& st) override { const double r2 = x * x + y * y; ex = ey = ez = 0; md = nullptr; st = -6; if (r2 <= a * a || r2 >= b * b) return; md = m; st = 0; ex = K * x / r2; ey = K * y / r2; }
  void ElectricField(const double x, const double y, const double z, double& ex, double& ey, double& ez, double& v, Medium*& md, int& st) override { ElectricField(x, y, z, ex, ey, ez, md, st); v = 0; }
  using Component::ElectricField; bool GetVoltageRange(double& p, double& q) override { p = 0; q = 3000; return true; }
  bool GetBoundingBox(double& p, double& q, double& c, double& d, double& e, double& f) override { p = q = -b; d = e = b; c = -5; f = 5; return true; }
 protected: void Reset() override {} void UpdatePeriodicity() override {} };
int main(int, char** v) {
  const double K = std::stod(v[1]), RQ = std::stod(v[2]) * 1e-4; const int n = std::stoi(v[3]); const long base = std::stol(v[4]); std::ofstream o(v[5]);
  RandomEngineRoot g0(13739); Random::SetEngine(g0); MediumMagboltz gas; const double pc = std::stod(v[7]); gas.SetComposition("ar", 100. - pc, v[6], pc); gas.SetTemperature(293.15); gas.SetPressure(760.); gas.SetMaxElectronEnergy(200.); gas.Initialise(false); gas.EnablePenningTransfer();
  Wire far(K, RS, 1.4, &gas), near(K, RQ, .2, &gas); Sensor s1, s2; s1.AddComponent(&far); s1.SetArea(-1.4, -1.4, -5, 1.4, 1.4, 5); s2.AddComponent(&near); s2.SetArea(-.2, -.2, -5, .2, .2, 5);
  const double rad[4] = {.5, .2, .1, .05}; o << "a5000,a2000,a1000,a500,a200,ncross,primary,all\n";
  for (int i = 0; i < n; ++i) { RandomEngineRoot r(base + 1009L * i); Random::SetEngine(r);
    AvalancheMicroscopic a(&s1); a.EnableDriftLines(); a.AvalancheElectron(1., 0, 0, 0, .1, 0, 0, 0); const auto& es = a.GetElectrons(); const auto& p = es[0].path; size_t j = 0;
    for (double R : rad) { while (j + 1 < p.size() && std::hypot(p[j].x, p[j].y) > R) ++j; o << std::atan2(p[j].y, p[j].x) * 180 / pi << ','; }
    o << std::atan2(p.back().y, p.back().x) * 180 / pi << ',';
    AvalancheMicroscopic b(&s2); b.DisableAvalancheSizeLimit(); int k = 0; for (const auto& e : es) { const auto& q = e.path.back(); const double R = std::hypot(q.x, q.y); if (R > RS * 1.02) continue; const double c = RS * .9999 / R; b.AddElectron(q.x * c, q.y * c, q.z, q.t, q.energy, q.kx, q.ky, q.kz); ++k; }
    if (k) b.ResumeAvalanche(); std::string L; int nc = 0; double p0 = 999; for (const auto& e : b.GetElectrons()) { const auto& q = e.path.back(); if (std::hypot(q.x, q.y) > RQ * 1.05) continue; const double f = std::atan2(q.y, q.x) * 180 / pi; if (!nc++) p0 = f; L += (L.empty() ? "" : " ") + std::to_string(f); }
    o << nc << ',' << p0 << ',' << L << '\n'; Random::SetEngine(g0); }
  return o ? 0 : 4; }
