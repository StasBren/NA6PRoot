// Own angular width of one avalanche in Ar/CO2 70:30, 30 um wire: sensitivity to assumptions inside Garfield++/Magboltz.
// usage: sens K N SEED OUT.csv RPEN PRESSURE TEMP iso|aniso opal|green|flat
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
using namespace Garfield; constexpr double RW = 15.e-4, RS = 200e-4, pi = 3.141592653589793;
class Wire : public Component { public: double K, a, b; Medium* m;
  Wire(double k, double i, double o, Medium* md) : Component("Wire"), K(k), a(i), b(o), m(md) { m_ready = true; }
  Medium* GetMedium(const double x, const double y, const double) override { const double r = std::hypot(x, y); return r > a && r < b ? m : nullptr; }
  void ElectricField(const double x, const double y, const double, double& ex, double& ey, double& ez, Medium*& md, int& st) override { const double r2 = x * x + y * y; ex = ey = ez = 0; md = nullptr; st = -6; if (r2 <= a * a || r2 >= b * b) return; md = m; st = 0; ex = K * x / r2; ey = K * y / r2; }
  void ElectricField(const double x, const double y, const double z, double& ex, double& ey, double& ez, double& v, Medium*& md, int& st) override { ElectricField(x, y, z, ex, ey, ez, md, st); v = 0; }
  using Component::ElectricField; bool GetVoltageRange(double& p, double& q) override { p = 0; q = 3000; return true; }
  bool GetBoundingBox(double& p, double& q, double& c, double& d, double& e, double& f) override { p = q = -b; d = e = b; c = -5; f = 5; return true; }
 protected: void Reset() override {} void UpdatePeriodicity() override {} };
int main(int, char** v) {
  const double K = std::stod(v[1]), rp = std::stod(v[5]); const int n = std::stoi(v[2]); const long base = std::stol(v[3]); std::ofstream o(v[4]); const std::string an = v[8], sp = v[9];
  RandomEngineRoot g0(13739); Random::SetEngine(g0); MediumMagboltz gas; gas.SetComposition("ar", 70., "co2", 30.); gas.SetTemperature(std::stod(v[7])); gas.SetPressure(std::stod(v[6])); gas.SetMaxElectronEnergy(200.);
  if (an == "iso") gas.EnableAnisotropicScattering(false); if (sp == "green") gas.SetSplittingFunctionGreenSawada(); if (sp == "flat") gas.SetSplittingFunctionFlat(); gas.Initialise(false); if (!gas.EnablePenningTransfer(rp, 0., "ar")) return 8;
  Wire w(K, RW, .2, &gas); Sensor s; s.AddComponent(&w); s.SetArea(-.2, -.2, -5, .2, .2, 5); o << "ions,c,s,c2,s2,r_mean_um,z_sd_um\n";
  for (int i = 0; i < n; ++i) { RandomEngineRoot r(base + 1009L * i); Random::SetEngine(r); AvalancheMicroscopic a(&s); a.DisableAvalancheSizeLimit(); a.AvalancheElectron(.1, 0, 0, 0, .1, 0, 0, 0);
    double c = 0, q = 0, c2 = 0, q2 = 0, R = 0, z = 0, zz = 0; long N = 0; for (const auto& u : a.GetIons()) { const auto& p = u.path.front(); const double f = std::atan2(p.y, p.x); c += cos(f); q += sin(f); c2 += cos(2 * f); q2 += sin(2 * f); R += std::hypot(p.x, p.y); z += p.z; zz += p.z * p.z; ++N; }
    if (N) o << N << ',' << c / N << ',' << q / N << ',' << c2 / N << ',' << q2 / N << ',' << R / N * 1e4 << ',' << std::sqrt(std::max(0., zz / N - z * z / N / N)) * 1e4 << '\n'; else o << "0,0,0,0,0,0,0\n"; o.flush(); Random::SetEngine(g0); }
  return 0; }
