// Stage B1, August 2026 Prototype 3 hypothesis: induced currents on the two
// continuous cathode planes (no pixel pattern) and on the anode wires.
// Same gas, Penning, geometry and Heed source as gain.cxx (Stage A).
//
// One Heed track at one voltage per process:
//   tb26_signal --mobility FILE [--pressure TORR] [--temperature K] [--ions N] SEED HV
//   tb26_signal --check
// Electrons: microscopic avalanche with signal calculation (prompt component).
// Ions: up to N ions per avalanche, sampled uniformly from the ion births and
// drifted with DriftLineRKF; their signal is scaled by births / N. The final
// induced charge of each sampled ion follows from the weighting potentials at
// its start and end points (Ramo), independent of the time window.
// All lengths in cm, times in ns, signals in fC/ns, charges in fC.
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
#include "Garfield/AvalancheMicroscopic.hh"
#include "Garfield/ComponentAnalyticField.hh"
#include "Garfield/ComponentConstant.hh"
#include "Garfield/DriftLineRKF.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/TrackHeed.hh"

namespace {
// Geometry identical to gain.cxx.
constexpr double pitch = .4, radius = .0015, back = -.4, readout = .2;
constexpr int half = 10;
constexpr double eFc = 1.602176634e-4;
constexpr double dtNs = 1.;
constexpr std::size_t nBins = 4000;  // 0-4 us: covers the VMM3a peak for Tp <= 200 ns
// Per-avalanche readout current (electrons + ions), 2 ns bins over 0-1.5 us.
constexpr std::size_t avBin = 2, avBins = 750;
constexpr int statusTooManySteps = -2, statusAbandoned = -3, statusAttached = -7;
const std::array<std::string, 3> labels{"readout", "back", "anode"};
double pressureTorr = 760., temperatureK = 293.15;

std::unique_ptr<Garfield::RandomEngineRoot> engine;
void seed(unsigned s) {
  engine = std::make_unique<Garfield::RandomEngineRoot>(s);
  Garfield::Random::SetEngine(*engine);
}
void check(bool ok, const std::string& why) {
  if (!ok) throw std::runtime_error(why);
}
std::ofstream output(const char* name) {
  std::ofstream f;
  f.exceptions(std::ios::failbit | std::ios::badbit);
  f.open(name);
  f << std::setprecision(12);
  return f;
}
struct Point { double x, y, z, t; };
std::vector<Point> births;
void ion(double x, double y, double z, double t, int, int, Garfield::Medium*) {
  births.push_back({x, y, z, t});
}
void geometry(Garfield::MediumMagboltz& gas, Garfield::ComponentAnalyticField& cell,
              Garfield::Sensor& sensor, int hv) {
  cell.SetMedium(&gas);
  for (int k = -half; k <= half; ++k) cell.AddWire(k * pitch, 0., 2 * radius, hv, "anode");
  cell.AddPlaneY(back, 0., "back");
  cell.AddPlaneY(readout, 0., "readout");
  cell.SetMagneticField(0., 0., 0.);
  // Each readout at unit weighting potential, every other conductor grounded.
  for (const auto& l : labels) cell.AddReadout(l);
  sensor.AddComponent(&cell);
  for (const auto& l : labels) sensor.AddElectrode(&cell, l);
  sensor.SetArea(-half * pitch, back, -10., half * pitch, readout, 10.);
  sensor.SetTimeWindow(0., dtNs, nBins);
}
struct Primary { double x, y, z, t; };
std::vector<Primary> heedTrack(Garfield::MediumMagboltz& gas, unsigned key) {
  // Same construction and seeding order as gain.cxx, so the primaries of a
  // given seed are those of the Stage A track with the same seed.
  Garfield::ComponentConstant box;
  box.SetArea(-4., back, -9., 4., readout, 9.);
  box.SetMedium(&gas);
  box.SetElectricField(0., 1., 0.);
  Garfield::Sensor sensor;
  sensor.AddComponent(&box);
  sensor.SetArea(-4., back, -9., 4., readout, 9.);
  Garfield::TrackHeed heed;
  heed.SetSensor(&sensor);
  heed.SetParticle("mu-");
  heed.SetMomentum(20.e9);
  heed.EnableDeltaElectronTransport();
  std::mt19937 gen(key);
  const double x0 = pitch * ((gen() + .5) / 4294967296. - .5);
  seed(key);
  check(heed.NewTrack(x0, back + 1.e-4, 0., 0., 0., 1., 0.), "Heed NewTrack failed");
  std::vector<Primary> out;
  int n = 0;
  double x, y, z, t, energy, extra;
  while (heed.GetCluster(x, y, z, t, n, energy, extra)) {
    for (int i = 0; i < n; ++i) {
      Primary p{};
      double e, dx, dy, dz;
      check(heed.GetElectron(i, p.x, p.y, p.z, p.t, e, dx, dy, dz), "Heed electron failed");
      if (p.y <= back || p.y >= readout) continue;
      if (std::hypot(std::remainder(p.x, pitch), p.y) <= radius) continue;
      out.push_back(p);
    }
  }
  return out;
}
}  // namespace

int main(int argc, char** argv) try {
  std::vector<std::string> args(argv + 1, argv + argc);
  std::string mobility;
  std::size_t maxIons = 500;
  while (args.size() >= 2 && args[0].rfind("--", 0) == 0 && args[0] != "--check") {
    if (args[0] == "--mobility") mobility = args[1];
    else if (args[0] == "--pressure") pressureTorr = std::stod(args[1]);
    else if (args[0] == "--temperature") temperatureK = std::stod(args[1]);
    else if (args[0] == "--ions") maxIons = std::stoul(args[1]);
    else throw std::runtime_error("unknown option " + args[0]);
    args.erase(args.begin(), args.begin() + 2);
  }
  check(pressureTorr > 600. && pressureTorr < 900. && temperatureK > 250. && temperatureK < 330.,
        "pressure (Torr) or temperature (K) outside the accepted range");
  check(maxIons >= 10 && maxIons <= 100000, "--ions outside 10..100000");
  const bool test = args.size() == 1 && args[0] == "--check";
  check(test || args.size() == 2,
        "usage: tb26_signal --mobility FILE [--pressure TORR] [--temperature K] [--ions N] SEED HV | --check");
  seed(17);
  Garfield::MediumMagboltz gas;
  gas.SetComposition("ar", 70., "co2", 30.);
  gas.SetTemperature(temperatureK);
  gas.SetPressure(pressureTorr);
  std::cout << std::setprecision(10) << "CONFIG gas=Ar/CO2 70/30 pressure_Torr=" << pressureTorr
            << " temperature_K=" << temperatureK << " penning_r=0.57 mobility=" << mobility
            << " ions_per_avalanche=" << maxIons << " window_ns=" << dtNs * nBins << '\n';
  if (test) {
    // Weighting potentials: readout + back + anode = 1 everywhere in the gas
    // (superposition); readout = 1 on its plane and, on average around the
    // wire surface, 0 on the wires (thin-wire model: +-E_w a variation).
    Garfield::ComponentAnalyticField cell;
    Garfield::Sensor sensor;
    geometry(gas, cell, sensor, 1800);
    for (auto p : std::vector<std::array<double, 2>>{{.1, .1}, {.2, -.3}, {0., .0016}, {.15, 0.}}) {
      double sum = 0.;
      for (const auto& l : labels) sum += cell.WeightingPotential(p[0], p[1], 0., l);
      std::cout << "WEIGHT x=" << p[0] << " y=" << p[1] << " sum=" << sum
                << " readout=" << cell.WeightingPotential(p[0], p[1], 0., "readout") << '\n';
      check(std::abs(sum - 1.) < 1.e-3, "weighting potentials do not sum to 1");
    }
    check(std::abs(cell.WeightingPotential(0., readout - 1.e-6, 0., "readout") - 1.) < 1.e-3,
          "readout weighting potential is not 1 on its plane");
    double ring = 0.;
    for (int k = 0; k < 16; ++k) {
      const double a = 2 * 3.14159265358979323846 * (k + .5) / 16;
      ring += cell.WeightingPotential(1.0001 * radius * std::cos(a), 1.0001 * radius * std::sin(a),
                                      0., "readout") / 16;
    }
    std::cout << "WEIGHT readout on the wire surface (ring mean) " << ring << '\n';
    check(std::abs(ring) < 1.e-3, "readout weighting potential is not 0 on the wire");
    std::cout << "CHECK passed\n";
    return 0;
  }
  check(!mobility.empty(), "--mobility FILE is required");
  const auto key = std::stoul(args[0]);
  const int hv = std::stoi(args[1]);
  check(key > 0 && key <= 2000000000UL, "invalid seed");
  check(hv >= 1600 && hv <= 1950, "voltage outside 1600..1950 V");
  gas.SetMaxElectronEnergy(200.);
  gas.Initialise(false);
  check(gas.EnablePenningTransfer(.57, 0., "ar"), "Ar Penning transfer failed");
  check(gas.LoadIonMobility(mobility), "cannot load ion mobility " + mobility);

  const auto primaries = heedTrack(gas, key);
  Garfield::ComponentAnalyticField cell;
  Garfield::Sensor sensor;
  geometry(gas, cell, sensor, hv);
  Garfield::DriftLineRKF drift(&sensor);
  drift.EnableSignalCalculation(true);
  drift.UseWeightingPotential(true);
  drift.SetSignalAveragingOrder(2);
  drift.SetMaximumStepSize();

  std::array<std::vector<double>, 3> eSum, iSum;
  for (auto& v : eSum) v.assign(nBins, 0.);
  for (auto& v : iSum) v.assign(nBins, 0.);
  auto per = output("avalanches.csv");
  per << "seed,hv,i,births,sampled,electron_status_attached,"
         "qe_readout,qe_back,qe_anode,qi_window_readout,qi_window_back,qi_window_anode,"
         "qi_ramo_readout,qi_ramo_back,qi_ramo_anode,ions_to_readout,ions_to_back,ions_other,"
         "ion_failures,y0_cm,t0_ns\n";
  auto avCur = output("avalanche_readout.csv");
  avCur << "seed,hv,i";
  for (std::size_t b = 0; b < avBins; ++b) avCur << ",c" << b;
  avCur << '\n';
  std::vector<double> readoutNow(nBins, 0.);
  std::uint64_t totalBirths = 0;
  for (std::size_t i = 0; i < primaries.size(); ++i) {
    const auto& p = primaries[i];
    const double x = std::remainder(p.x, pitch);
    const unsigned rng = 1 + (7919ULL * key + 104729ULL * (i + 1) + 1000003ULL * hv) % 2000000000ULL;
    seed(rng);
    births.clear();
    sensor.ClearSignal();
    Garfield::AvalancheMicroscopic av(&sensor);
    av.DisableAvalancheSizeLimit();
    av.EnableSignalCalculation(true);
    av.SetUserHandleIonisation(ion);
    check(av.AvalancheElectron(x, p.y, p.z, p.t, .1, 0., 0., 0.), "avalanche failed");
    int ne = 0, ni = 0;
    av.GetAvalancheSize(ne, ni);
    check(std::size_t(ni) == births.size(), "ion callback count differs from Garfield");
    std::size_t attached = 0;
    for (std::size_t j = 0; j < av.GetNumberOfElectronEndpoints(); ++j) {
      double x0,y0,z0,t0,e0,x1,y1,z1,t1,e1;
      int status = 0;
      av.GetElectronEndpoint(j,x0,y0,z0,t0,e0,x1,y1,z1,t1,e1,status);
      check(status != statusTooManySteps && status != statusAbandoned, "electron transport failed");
      if (status == statusAttached) ++attached;
    }
    std::array<double, 3> qe{}, qiw{}, qir{};
    for (int k = 0; k < 3; ++k)
      for (std::size_t b = 0; b < nBins; ++b) {
        const double s = sensor.GetElectronSignal(labels[k], b);
        eSum[k][b] += s;
        qe[k] += s * dtNs;
        if (k == 0) readoutNow[b] = s;
      }
    // Uniform sample of the ion births (all of them if there are few).
    std::vector<Point> sample;
    std::mt19937_64 pick(rng);
    if (births.size() <= maxIons) {
      sample = births;
    } else {
      sample.assign(births.begin(), births.begin() + maxIons);
      for (std::size_t j = maxIons; j < births.size(); ++j) {
        const std::size_t r = std::uniform_int_distribution<std::size_t>(0, j)(pick);
        if (r < maxIons) sample[r] = births[j];
      }
    }
    const double scale = sample.empty() ? 0. : double(births.size()) / sample.size();
    sensor.ClearSignal();
    std::size_t toReadout = 0, toBack = 0, other = 0, failures = 0;
    for (const auto& b : sample) {
      std::array<double, 3> phi0{};
      for (int k = 0; k < 3; ++k) phi0[k] = cell.WeightingPotential(b.x, b.y, b.z, labels[k]);
      if (!drift.DriftIon(b.x, b.y, b.z, b.t)) ++failures;
      double xe, ye, ze, te;
      int st = 0;
      drift.GetEndPoint(xe, ye, ze, te, st);
      for (int k = 0; k < 3; ++k)
        qir[k] += scale * eFc * (cell.WeightingPotential(xe, ye, ze, labels[k]) - phi0[k]);
      if (ye >= readout - 1.e-3) ++toReadout;
      else if (ye <= back + 1.e-3) ++toBack;
      else ++other;
    }
    for (int k = 0; k < 3; ++k)
      for (std::size_t b = 0; b < nBins; ++b) {
        const double s = scale * sensor.GetIonSignal(labels[k], b);
        iSum[k][b] += s;
        qiw[k] += s * dtNs;
        if (k == 0) readoutNow[b] += s;
      }
    avCur << key << ',' << hv << ',' << i;
    for (std::size_t b = 0; b < avBins; ++b) {
      double c = 0.;
      for (std::size_t j = 0; j < avBin; ++j) c += readoutNow[b * avBin + j];
      avCur << ',' << c / avBin;
    }
    avCur << '\n';
    totalBirths += births.size();
    per << key << ',' << hv << ',' << i << ',' << births.size() << ',' << sample.size() << ','
        << attached;
    for (auto q : qe) per << ',' << q;
    for (auto q : qiw) per << ',' << q;
    for (auto q : qir) per << ',' << q;
    per << ',' << toReadout << ',' << toBack << ',' << other << ',' << failures << ','
        << p.y << ',' << p.t << '\n';
  }
  per.close();
  avCur.close();
  auto wave = output("signal.csv");
  wave << "t_ns";
  for (const auto& l : labels) wave << ",electron_" << l << ",ion_" << l;
  wave << '\n';
  for (std::size_t b = 0; b < nBins; ++b) {
    wave << (b + .5) * dtNs;
    for (int k = 0; k < 3; ++k) wave << ',' << eSum[k][b] << ',' << iSum[k][b];
    wave << '\n';
  }
  wave.close();
  auto meta = output("track.csv");
  meta << "seed,hv,primaries,births\n" << key << ',' << hv << ',' << primaries.size() << ','
       << totalBirths << '\n';
  meta.close();
  return 0;
} catch (const std::exception& e) {
  std::cerr << "tb26_signal: " << e.what() << '\n';
  return 1;
}
