// Benchmark against Okuno, Fischer, Radeka, Walenta, IEEE Trans. Nucl. Sci. 26 (1979) 160 (report BNL-25258).
// Counter: round cathode, 29.2 mm inner diameter, 36 grid wires 1.6 mm in front of it at 500 V, one anode wire, 1 atm.
// Primary electrons start 10 mm from the anode, as in the paper, and are tracked microscopically all the way.
// No space charge, so electrons are independent: an X-ray event is a sum of ~227 of these single-electron avalanches.
// NOT in the paper: grid-wire diameter (GRIDUM, 50 um assumed), pressure and temperature (760 Torr, 293.15 K assumed).
//
// usage: okuno_benchmark MODE WIRE_UM HV CH4_PERCENT N SEEDBASE OUT.csv
//   MODE  A (measured Penning probability, Garfield++ table) | B (Ar de-excitation) | C (B + photon transport)
#include "Garfield/AvalancheMicroscopic.hh"
#include "Garfield/ComponentAnalyticField.hh"
#include "Garfield/GarfieldConstants.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"
#include "Garfield/Sensor.hh"
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
using namespace Garfield;
int main(int argc, char** argv) {
  if (argc < 8) return 1;
  const std::string mode = argv[1], out = argv[7]; const double wire = std::stod(argv[2]), hv = std::stod(argv[3]), ch4 = std::stod(argv[4]);
  const int n = std::stoi(argv[5]); const long base = std::stol(argv[6]); constexpr double pi = 3.141592653589793;
  if (mode != "A" && mode != "B" && mode != "C") return 3;
  if (std::ifstream(out)) { std::cerr << "output exists\n"; return 5; }
  if (mode != "A") { const char* g = std::getenv("GARFIELD_INSTALL");
    for (const char* f : {"OscillatorStrengths_Ar", "TransitionRates_Ar", "RateConstants_Ar_Ar", "RateConstants_Ar_CH4"})
      if (!g || !std::ifstream(std::string(g) + "/share/Garfield/Data/Deexcitation/" + f + ".txt")) { std::cerr << f << " missing\n"; return 7; } }
  RandomEngineRoot engine(13739); Random::SetEngine(engine);
  MediumMagboltz gas; if (ch4 >= 100) gas.SetComposition("ch4", 100.); else gas.SetComposition("ar", 100. - ch4, "ch4", ch4);
  gas.SetTemperature(293.15); gas.SetPressure(760.); gas.SetMaxElectronEnergy(200.); gas.Initialise(false);
  if (ch4 < 100) { if (mode == "A") { if (const char* r = std::getenv("RPEN")) gas.EnablePenningTransfer(std::stod(r), 0., "ar"); else if (!gas.EnablePenningTransfer()) return 8; } else gas.EnableDeexcitation(); }
  const char* gu = std::getenv("GRIDUM"); const double gd = (gu ? std::stod(gu) : 50.) * 1e-4;
  ComponentAnalyticField field; field.SetMedium(&gas); field.AddTube(1.46, 0., 0, "cathode");
  field.AddWire(0., 0., wire * 1e-4, hv, "anode");
  for (int i = 0; i < 36; ++i) field.AddWire(1.30 * cos((i + .5) * pi / 18), 1.30 * sin((i + .5) * pi / 18), gd, 500., "grid");
  Sensor sensor; sensor.AddComponent(&field); sensor.SetArea(-1.46, -1.46, -5., 1.46, 1.46, 5.);
  double ex, ey, ez; Medium* m = nullptr; int st = 0; field.ElectricField(.01, 0., 0., ex, ey, ez, m, st);
  std::cout << "field charge: r*E = " << std::hypot(ex, ey) * .01 << " V at 100 um; surface field " << std::hypot(ex, ey) * .01 / (wire * .5e-4) << " V/cm\n";
  std::ofstream f(out); f << "mode,wire_um,hv,ch4,seed,ok,ions,electrons,photons,photoions,z_mean_um,cpu"; for (int b = 0; b < 72; ++b) f << ",h" << b; f << '\n';
  for (int i = 0; i < n; ++i) {
    const long seed = base + 1009L * i; RandomEngineRoot rng(seed); Random::SetEngine(rng); const auto c0 = std::chrono::steady_clock::now();
    AvalancheMicroscopic av(&sensor); av.DisableAvalancheSizeLimit(); av.EnablePhotonTransport(mode == "C"); long npi = 0;
    av.SetUserHandlePhoton([&](double, double, double, double, double, int type, int, Medium*, std::size_t) { npi += type == ToInt(PhotonCollisionType::Ionisation); });
    const double p0 = 0.;                                             // on the axis through a strip centre (between two grid wires)
    const bool ok = av.AvalancheElectron(std::cos(p0), std::sin(p0), 0., 0., .1, 0., 0., 0.);
    int ne = 0, ni = 0; av.GetAvalancheSize(ne, ni); long h[72] = {0}; double z = 0;
    for (const auto& q : av.GetIons()) { const auto& s = q.path.front(); double a = std::atan2(s.y, s.x) * 180 / pi; int b = int((a + 180) / 5); ++h[(b + 72) % 72]; z += s.z; }
    f << mode << ',' << wire << ',' << hv << ',' << ch4 << ',' << seed << ',' << ok << ',' << ni << ',' << ne << ',' << av.GetNumberOfPhotons() << ',' << npi << ',' << (ni ? z / ni * 1e4 : 0.) << ',' << std::chrono::duration<double>(std::chrono::steady_clock::now() - c0).count();
    for (long k : h) f << ',' << k; f << '\n'; f.flush(); Random::SetEngine(engine);
  }
  return f ? 0 : 4;
}
