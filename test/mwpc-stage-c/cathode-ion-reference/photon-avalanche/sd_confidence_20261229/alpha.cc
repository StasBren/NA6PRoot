// Okuno counter, alpha-particle regime (very low gain): ion angles for single electrons started 10 mm away. No resolution, no repulsion, no photons.
// usage: alpha K RWIRE_um CH4_PERCENT N SEED OUT.csv   field K/r (K = r*E of the full counter incl. grid); Ar/CH4 90/10, 760 Torr, 293.15 K; no ion repulsion, no photons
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
using namespace Garfield; double RW = 12.7e-4; constexpr double RS = 200e-4, pi = 3.141592653589793;
class Wire : public Component { public: double K, a, b; Medium* m;
  Wire(double k, double i, double o, Medium* md) : Component("Wire"), K(k), a(i), b(o), m(md) { m_ready = true; }
  Medium* GetMedium(const double x, const double y, const double) override { const double r = std::hypot(x, y); return r > a && r < b ? m : nullptr; }
  void ElectricField(const double x, const double y, const double, double& ex, double& ey, double& ez, Medium*& md, int& st) override { const double r2 = x * x + y * y; ex = ey = ez = 0; md = nullptr; st = -6; if (r2 <= a * a || r2 >= b * b) return; md = m; st = 0; ex = K * x / r2; ey = K * y / r2; }
  void ElectricField(const double x, const double y, const double z, double& ex, double& ey, double& ez, double& v, Medium*& md, int& st) override { ElectricField(x, y, z, ex, ey, ez, md, st); v = 0; }
  using Component::ElectricField; bool GetVoltageRange(double& p, double& q) override { p = 0; q = 3000; return true; }
  bool GetBoundingBox(double& p, double& q, double& c, double& d, double& e, double& f) override { p = q = -b; d = e = b; c = -5; f = 5; return true; }
 protected: void Reset() override {} void UpdatePeriodicity() override {} };
int main(int, char** v) {
  const double K = std::stod(v[1]), pc = std::stod(v[3]); RW = std::stod(v[2]) * 1e-4; const int n = std::stoi(v[4]); const long base = std::stol(v[5]); std::ofstream o(v[6]);
  RandomEngineRoot g0(13739); Random::SetEngine(g0); MediumMagboltz gas; if (pc > 99) gas.SetComposition("ch4"); else gas.SetComposition("ar", 100 - pc, "ch4", pc); gas.SetTemperature(293.15); gas.SetPressure(760.); gas.SetMaxElectronEnergy(200.); gas.Initialise(false); if (pc < 99) gas.EnablePenningTransfer();
  Wire w(K, RW, 1.4, &gas); Sensor s; s.AddComponent(&w); s.SetArea(-1.4, -1.4, -5, 1.4, 1.4, 5); o << "ions"; for (int m = 0; m < 72; ++m) o << ",h" << m; o << "\n";
  for (int i = 0; i < n; ++i) { RandomEngineRoot r(base + 1009L * i); Random::SetEngine(r); AvalancheMicroscopic a(&s); a.DisableAvalancheSizeLimit(); a.AvalancheElectron(1., 0, 0, 0, .1, 0, 0, 0); long h[72] = {0}, N = 0; for (const auto& u : a.GetIons()) { const auto& p = u.path.front(); ++h[(int((std::atan2(p.y, p.x) * 180 / pi + 180) / 5)) % 72]; ++N; }
    o << N; for (long q : h) o << ',' << q; o << "\n"; o.flush(); Random::SetEngine(g0); }
  return 0; }
