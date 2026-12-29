// One simulated 55Fe event in the Okuno counter for the animation: 227 electrons from one point 10 mm from the wire.
// Variant: diffusion off during the drift. Each electron is transported as in gen.cc to 0.2 mm (keeping its energy and direction relative to the field),
// then rotated and shifted onto the field line at 0 deg, z = 0. From 0.2 mm on, full microscopic tracking.
// usage: genoff K HV_label N SEED OUT.json   field K/r (K = r*E of the full counter incl. grid); Ar/CH4 90/10, 760 Torr, 293.15 K; no ion repulsion, no photons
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
  const double K = std::stod(v[1]), RQ = 5 * RW; const int n = std::stoi(v[3]); const long base = std::stol(v[4]); std::ofstream o(v[5]);
  RandomEngineRoot g0(13739); Random::SetEngine(g0); MediumMagboltz gas; gas.SetComposition("ar", 90., "ch4", 10.); gas.SetTemperature(293.15); gas.SetPressure(760.); gas.SetMaxElectronEnergy(200.); gas.Initialise(false); if (!gas.EnablePenningTransfer()) return 8;
  Wire far(K, RS, 1.4, &gas), near(K, RW, .2, &gas), five(K, RQ, .2, &gas); Sensor s1, s2, s3; s1.AddComponent(&far); s1.SetArea(-1.4, -1.4, -5, 1.4, 1.4, 5); s2.AddComponent(&near); s2.SetArea(-.2, -.2, -5, .2, .2, 5); s3.AddComponent(&five); s3.SetArea(-.2, -.2, -5, .2, .2, 5);
  o << "[\n";
  for (int i = 0; i < n; ++i) { RandomEngineRoot r(base + 1009L * i); Random::SetEngine(r);
    AvalancheMicroscopic a(&s1); a.AvalancheElectron(1., 0, 0, 0, .1, 0, 0, 0); const auto es = a.GetElectrons(); const auto& p0 = es[0].path.back(); const double f0 = std::atan2(p0.y, p0.x), cf = cos(f0), sf = sin(f0);
    auto add = [&](AvalancheMicroscopic& b) { int k = 0; for (const auto& e : es) { const auto& q = e.path.back(); const double R = std::hypot(q.x, q.y); if (R > RS * 1.02) continue; const double c = RS * .9999 / R; b.AddElectron((q.x * cf + q.y * sf) * c, (q.y * cf - q.x * sf) * c, q.z - p0.z, q.t - p0.t, q.energy, q.kx * cf + q.ky * sf, q.ky * cf - q.kx * sf, q.kz); ++k; } return k; };
    double c5 = 999; { RandomEngineRoot q(base + 700000001L + 1009L * i); Random::SetEngine(q); AvalancheMicroscopic b(&s3); b.DisableAvalancheSizeLimit(); if (add(b)) b.ResumeAvalanche(); for (const auto& e : b.GetElectrons()) { const auto& w = e.path.back(); if (std::hypot(w.x, w.y) < RQ * 1.05) { c5 = std::atan2(w.y, w.x) * 180 / pi; break; } } Random::SetEngine(g0); }
    RandomEngineRoot q(base + 700000001L + 1009L * i); Random::SetEngine(q); AvalancheMicroscopic b(&s2); b.DisableAvalancheSizeLimit(); if (add(b)) b.ResumeAvalanche();
    long h[72] = {0}, N = 0; const auto ions = b.GetIons(); double te = 0; for (const auto& u : ions) { const auto& w = u.path.front(); ++h[(int((std::atan2(w.y, w.x) * 180 / pi + 180) / 5)) % 72]; ++N; te = std::max(te, w.t); }
    o << (i ? ",\n" : "") << "{\"te\":" << std::round(te * 100) / 100 << ",\"n\":" << N << ",\"c\":"; if (c5 < 900) o << std::round(c5 * 10) / 10; else o << "null"; o << ",\"h\":["; for (int m = 0; m < 72; ++m) o << (m ? "," : "") << h[m]; o << "],\"i\":[";
    const int S = std::min<long>(N, 50); for (int m = 0; m < S; ++m) { const auto& w = ions[size_t(RndmUniform() * N) % N].path.front(); o << (m ? "," : "") << std::round(w.x * 1e5) / 10 << ',' << std::round(w.y * 1e5) / 10; } o << "]}"; Random::SetEngine(g0); }
  o << "\n]\n"; return o ? 0 : 4; }
