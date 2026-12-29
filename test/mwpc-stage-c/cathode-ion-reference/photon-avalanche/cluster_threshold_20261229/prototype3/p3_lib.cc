// Prototype 3 cell (4 mm wire pitch, 30 um wires, readout cathode at +2 mm, back cathode at -4 mm), Ar/CO2 70:30.
//   p3_lib heed  NTRACK SEED OUT PARTICLE P_GEV THETA_ALONG_DEG THETA_ACROSS_DEG   -> primary electrons of tracks crossing the 6 mm gap: track x y z t
//   p3_lib drift N SEED OUT HV [PRESSURE_TORR TEMP_K]  -> one electron per start point uniform in the cell, followed microscopically (no secondaries needed)
//        to 60 um from a wire: x0 y0 wire dx dy dz t status        (cm, ns; x across wires, y across the gap, z along the wires)
#include "Garfield/AvalancheMicroscopic.hh"
#include "Garfield/ComponentAnalyticField.hh"
#include "Garfield/ComponentConstant.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/TrackHeed.hh"
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
using namespace Garfield; constexpr double RS = 60e-4, P = .4; constexpr int H = 10;
class Cell : public Component {
 public: ComponentAnalyticField& f; Cell(ComponentAnalyticField& g) : Component("Cell"), f(g) { m_ready = true; }
  static bool in(double x, double y) { const double d = x - P * std::clamp(std::round(x / P), -double(H), double(H)); return y > -.4 && y < .2 && std::abs(x) < P * H && d * d + y * y > RS * RS; }
  Medium* GetMedium(const double x, const double y, const double z) override { return in(x, y) ? f.GetMedium(x, y, z) : nullptr; }
  void ElectricField(const double x, const double y, const double z, double& ex, double& ey, double& ez, Medium*& m, int& st) override { if (!in(x, y)) { m = nullptr; st = -6; ex = ey = ez = 0; return; } f.ElectricField(x, y, z, ex, ey, ez, m, st); }
  void ElectricField(const double x, const double y, const double z, double& ex, double& ey, double& ez, double& v, Medium*& m, int& st) override { ElectricField(x, y, z, ex, ey, ez, m, st); v = 0; }
  using Component::ElectricField; bool GetVoltageRange(double& a, double& b) override { a = 0; b = 2000; return true; }
  bool GetBoundingBox(double& a, double& b, double& c, double& d, double& e, double& g) override { a = -P * H; d = P * H; b = -.4; e = .2; c = -5; g = 5; return true; }
 protected: void Reset() override {} void UpdatePeriodicity() override {}
};
int main(int argc, char** a) {
  const std::string mode = a[1]; const int n = std::stoi(a[2]); RandomEngineRoot rng(std::stol(a[3])); Random::SetEngine(rng); if (std::ifstream(a[4])) return 1; std::ofstream o(a[4]); o.precision(7);
  MediumMagboltz gas; gas.SetComposition("ar", 70., "co2", 30.); gas.SetTemperature(mode == "drift" && argc > 7 ? std::stod(a[7]) : 293.15); gas.SetPressure(mode == "drift" && argc > 7 ? std::stod(a[6]) : 760.); gas.SetMaxElectronEnergy(200.); gas.Initialise(false);
  if (mode == "heed") {
    ComponentConstant box; box.SetArea(-4., -.4, -9., 4., .2, 9.); box.SetMedium(&gas); box.SetElectricField(0., 1., 0.); Sensor s; s.AddComponent(&box); s.SetArea(-4., -.4, -9., 4., .2, 9.);
    TrackHeed h; h.SetSensor(&s); h.SetParticle(a[5]); h.SetMomentum(std::stod(a[6]) * 1e9); h.EnableDeltaElectronTransport(); const double tw = std::tan(std::stod(a[7]) * M_PI / 180), tu = std::tan(std::stod(a[8]) * M_PI / 180), L = std::sqrt(1 + tw * tw + tu * tu); double ne = 0;
    for (int i = 0; i < n; ++i) { h.NewTrack(0., .1999, 0., 0., tu / L, -1. / L, tw / L); for (const auto& c : h.GetClusters()) for (const auto& e : c.electrons) if (e.y > -.4 && e.y < .2) { ++ne; o << i << ' ' << e.x << ' ' << e.y << ' ' << e.z << ' ' << e.t << '\n'; } }
    std::cout << "electrons per track " << ne / n << "\n"; return 0; }
  const double hv = std::stod(a[5]); ComponentAnalyticField f; f.SetMedium(&gas); for (int i = -H; i <= H; ++i) f.AddWire(P * i, 0., 30e-4, hv, "a"); f.AddPlaneY(-.4, 0., "b"); f.AddPlaneY(.2, 0., "r"); double ex, ey, ez; Medium* m; int st; f.ElectricField(.01, 0., 0., ex, ey, ez, m, st); std::cout << "K = " << ex * .01 << " V\n";
  Cell c(f); Sensor s; s.AddComponent(&c); s.SetArea(-P * H, -.4, -5, P * H, .2, 5);
  for (int i = 0; i < n; ++i) { double x0, y0; do { x0 = (RndmUniform() - .5) * P; y0 = -.4 + .6 * RndmUniform(); } while (!Cell::in(x0, y0)); AvalancheMicroscopic av(&s); av.EnableAvalancheSizeLimit(50); av.AvalancheElectron(x0, y0, 0., 0., .1, 0, 0, 0);
    const auto& q = av.GetElectrons().front(); const auto& e = q.path.back(); const int w = int(std::round(e.x / P)); o << x0 << ' ' << y0 << ' ' << w << ' ' << e.x - P * w << ' ' << e.y << ' ' << e.z << ' ' << e.t << ' ' << q.status << '\n'; }
}
