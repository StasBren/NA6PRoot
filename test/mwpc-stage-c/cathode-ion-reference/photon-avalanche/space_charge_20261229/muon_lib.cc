// 10 GeV muons perpendicular to the chamber (Heed), NA60+ design cell (9 wires, 3 mm pitch, planes at +-3 mm, 2100 V, Ar/CO2 70:30).
// Every primary electron is tracked microscopically until it comes within 200 um of a wire. Output: arrivals at the CENTRAL wire.
// usage: muon_lib NMUON SEED OUT.txt      columns: muon x y z t E kx ky kz (cm, ns, eV; origin on the central wire; y = across the gap, z = along the wire)
#include "Garfield/AvalancheMicroscopic.hh"
#include "Garfield/ComponentAnalyticField.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/TrackHeed.hh"
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
using namespace Garfield;
constexpr double RSTART = 200e-4;
class Cell : public Component {
 public: ComponentAnalyticField& f; Cell(ComponentAnalyticField& g) : Component("Cell"), f(g) { m_ready = true; }
  static bool in(double x, double y) { const double d = x - .3 * std::clamp(std::round(x / .3), -4., 4.); return std::abs(y) < .3 && std::abs(x) < 1.35 && d * d + y * y > RSTART * RSTART; }
  Medium* GetMedium(const double x, const double y, const double z) override { return in(x, y) ? f.GetMedium(x, y, z) : nullptr; }
  void ElectricField(const double x, const double y, const double z, double& ex, double& ey, double& ez, Medium*& m, int& st) override { if (!in(x, y)) { m = nullptr; st = -6; ex = ey = ez = 0; return; } f.ElectricField(x, y, z, ex, ey, ez, m, st); }
  void ElectricField(const double x, const double y, const double z, double& ex, double& ey, double& ez, double& v, Medium*& m, int& st) override { ElectricField(x, y, z, ex, ey, ez, m, st); v = 0; }
  using Component::ElectricField;
  bool GetVoltageRange(double& a, double& b) override { a = 0; b = 2100; return true; }
  bool GetBoundingBox(double& a, double& b, double& c, double& d, double& e, double& g) override { a = -1.35; d = 1.35; b = -.3; e = .3; c = -5; g = 5; return true; }
 protected: void Reset() override {} void UpdatePeriodicity() override {}
};
int main(int argc, char** argv) {
  if (argc < 4 || std::ifstream(argv[3])) return 1; RandomEngineRoot rng(std::stol(argv[2])); Random::SetEngine(rng);
  MediumMagboltz gas; gas.SetComposition("ar", 70., "co2", 30.); gas.SetTemperature(293.15); gas.SetPressure(760.); gas.SetMaxElectronEnergy(200.); gas.Initialise(false);
  ComponentAnalyticField a; a.SetMedium(&gas); for (int i = -4; i <= 4; ++i) a.AddWire(.3 * i, 0., 30e-4, 2100., "a"); a.AddPlaneY(-.3, 0., "l"); a.AddPlaneY(.3, 0., "u");
  double ex, ey, ez; Medium* m; int st; a.ElectricField(.01, 0., 0., ex, ey, ez, m, st); std::cout << "K = " << ex * .01 << " V\n";
  Cell c(a); Sensor s; s.AddComponent(&c); s.SetArea(-1.35, -.3, -5, 1.35, .3, 5); Sensor sh; sh.AddComponent(&a); sh.SetArea(-1.35, -.3, -5, 1.35, .3, 5);
  TrackHeed tr; tr.SetSensor(&sh); tr.SetParticle("mu-"); tr.SetMomentum(1e10);
  std::ofstream o(argv[3]); o.precision(9); double prim = 0, got = 0;
  for (int i = 0; i < std::stoi(argv[1]); ++i) { const double x0 = (RndmUniform() - .5) * .3; tr.NewTrack(x0, .2999, 0., 0., 0., -1., 0.);
    for (const auto& cl : tr.GetClusters()) for (const auto& e : cl.electrons) { ++prim; AvalancheMicroscopic av(&s); av.AvalancheElectron(e.x, e.y, e.z, e.t, .1, 0, 0, 0);
      for (const auto& q : av.GetElectrons()) { const auto& p = q.path.back(); if (std::hypot(p.x, p.y) < RSTART * 1.02) { ++got; o << i << ' ' << p.x << ' ' << p.y << ' ' << p.z << ' ' << p.t << ' ' << p.energy << ' ' << p.kx << ' ' << p.ky << ' ' << p.kz << '\n'; } } } }
  std::cout << "primaries per muon " << prim / std::stoi(argv[1]) << ", arrivals at central wire " << got / std::stoi(argv[1]) << "\n"; }
