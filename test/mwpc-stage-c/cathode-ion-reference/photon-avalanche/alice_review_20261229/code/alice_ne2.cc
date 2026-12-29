// Single electrons in an ALICE TPC-like wire cell (Rossegger & Riegler, NIM A623 (2010) 927): own angular width of one avalanche.
// Ne/CO2/N2 85.7/9.5/4.8, 760 Torr, 300 K, anode wire 20 um, pitch 2.5 mm, gap GAP mm to the pad plane and to the cathode wires.
// Cathode wires 75 um, 2.5 mm pitch, 0 V, half a pitch away from the anode wires (Fig. 3 of the paper; alice_ne.cc wrongly had them above the anodes); 400 V/cm drift field; gating grid left out. No space charge.
// usage: alice_ne GAP_MM HV RPEN N SEEDBASE OUT.csv     angle 0 = towards the drift volume
#include "Garfield/AvalancheMicroscopic.hh"
#include "Garfield/ComponentAnalyticField.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"
#include "Garfield/Sensor.hh"
#include <chrono>
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
using namespace Garfield;
int main(int argc, char** argv) {
  if (argc < 7) return 1;
  const double gap = std::stod(argv[1]) * .1, hv = std::stod(argv[2]), rp = std::stod(argv[3]); const int n = std::stoi(argv[4]); const long base = std::stol(argv[5]);
  const std::string out = argv[6]; if (std::ifstream(out)) return 5; constexpr double pi = 3.141592653589793, pitch = .25;
  RandomEngineRoot engine(13739); Random::SetEngine(engine);
  MediumMagboltz gas; gas.SetComposition("ne", 85.7, "co2", 9.5, "n2", 4.8); gas.SetTemperature(300.); gas.SetPressure(760.);
  gas.SetMaxElectronEnergy(200.); gas.Initialise(false); if (!gas.EnablePenningTransfer(rp, 0., "ne")) return 8;
  ComponentAnalyticField f; f.SetMedium(&gas); f.SetPeriodicityX(pitch); f.AddPlaneY(-gap, 0., "pad"); f.AddPlaneY(gap + 1., -400., "top");
  f.AddWire(0., 0., 20.e-4, hv, "anode"); f.AddWire(.125, gap, 75.e-4, 0., "cathode");
  Sensor s; s.AddComponent(&f); s.SetArea(-2., -gap, -5., 2., gap + 1., 5.);
  double ex, ey, ez; Medium* m = nullptr; int st = 0; f.ElectricField(.01, 0., 0., ex, ey, ez, m, st); const double E100 = std::hypot(ex, ey) / 1000;
  f.ElectricField(0.05, gap + .6, 0., ex, ey, ez, m, st); std::cout << "E(100um) " << E100 << " kV/cm, drift field " << ey << " V/cm\n";
  std::ofstream o(out); o << "gap_mm,hv,rpen,E100,seed,x0_um,ions,electrons,wires,c1,s1,first_deg,cpu"; for (int b = 0; b < 72; ++b) o << ",h" << b; o << '\n';
  for (int i = 0; i < n; ++i) { const long seed = base + 1009L * i; RandomEngineRoot rng(seed); Random::SetEngine(rng); const auto t0 = std::chrono::steady_clock::now();
    AvalancheMicroscopic av(&s); av.DisableAvalancheSizeLimit(); const double x0 = (Random::Draw() - .5) * pitch;
    av.AvalancheElectron(x0, gap + .3, 0., 0., .1, 0., 0., 0.); int ne = 0, ni = 0; av.GetAvalancheSize(ne, ni);
    long h[72] = {0}, k = 0; double c = 0, q = 0, tf = 1e99, af = -999; int w0 = -99, nw = 0;
    for (const auto& p : av.GetIons()) { const auto& a = p.path.front(); const int w = std::lround(a.x / pitch); if (w != w0) { ++nw; w0 = w; }
      const double phi = std::atan2(a.x - w * pitch, a.y); c += cos(phi); q += sin(phi); ++k; ++h[(int((phi * 180 / pi + 180) / 5) + 72) % 72]; if (a.t < tf) { tf = a.t; af = phi * 180 / pi; } }
    o << gap * 10 << ',' << hv << ',' << rp << ',' << E100 << ',' << seed << ',' << x0 * 1e4 << ',' << ni << ',' << ne << ',' << nw << ',' << (k ? c / k : 0) << ',' << (k ? q / k : 0) << ',' << af << ',' << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    for (long v : h) o << ',' << v; o << '\n'; o.flush(); Random::SetEngine(engine); }
  return o ? 0 : 4; }
