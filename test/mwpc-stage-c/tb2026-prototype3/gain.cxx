// August 2026 prototype hypothesis. All lengths in Garfield are cm.
// One Heed track per process. Every requested voltage sees the same primaries.
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
#include "Garfield/AvalancheMicroscopic.hh"
#include "Garfield/ComponentAnalyticField.hh"
#include "Garfield/ComponentConstant.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/TrackHeed.hh"

namespace {
constexpr double pitch = .4, radius = .0015, back = -.4, readout = .2;
constexpr double pi = 3.14159265358979323846;
constexpr int half = 10, bins = 36;
using Count = std::uint64_t;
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
  f << std::setprecision(17);
  return f;
}
struct Primary { double x, y, z, t; int cluster; };
struct Births {
  Count n = 0, plus = 0, minus = 0, edge = 0;
  std::array<Count, bins> angle{};
};
Births births;
void ion(double x, double y, double, double, int, int, Garfield::Medium*) {
  const double wire = std::round(x / pitch);
  if (std::abs(wire) >= half) ++births.edge;
  const double a = std::atan2(y, x - pitch * wire);
  const int j = int((a + pi) * bins / (2 * pi)) % bins;
  ++births.angle.at(j);
  ++births.n;
  if (y > 0) ++births.plus;
  if (y < 0) ++births.minus;
}
void geometry(Garfield::MediumMagboltz& gas, Garfield::ComponentAnalyticField& cell,
              Garfield::Sensor& sensor, int hv) {
  cell.SetMedium(&gas);
  for (int k = -half; k <= half; ++k)
    cell.AddWire(k * pitch, 0., 2 * radius, hv, "anode");
  cell.AddPlaneY(back, 0., "back");
  cell.AddPlaneY(readout, 0., "readout");
  cell.SetMagneticField(0., 0., 0.);
  sensor.AddComponent(&cell);
  sensor.SetArea(-half * pitch, back, -10., half * pitch, readout, 10.);
  for (double y : {-.35, .15}) {
    double ex = 0, ey = 0, ez = 0;
    Garfield::Medium* medium = nullptr;
    int status = 0;
    cell.ElectricField(0., y, 0., ex, ey, ez, medium, status);
    check(status == 0 && medium == &gas && std::isfinite(ey) && y * ey > 0.,
          "bad field at cathode side");
  }
}
std::vector<Primary> track(Garfield::MediumMagboltz& gas, unsigned key) {
  // A field-independent box prevents HV-dependent primary selection.
  Garfield::ComponentConstant box;
  box.SetArea(-4., back, -9., 4., readout, 9.);
  box.SetMedium(&gas);
  box.SetElectricField(0., 1., 0.);
  Garfield::Sensor sensor;
  sensor.AddComponent(&box);
  sensor.SetArea(-4., back, -9., 4., readout, 9.);
  std::mt19937 gen(key);
  const double x0 = pitch * ((gen() + .5) / 4294967296. - .5);
  seed(key);
  Garfield::TrackHeed heed;
  heed.SetSensor(&sensor);
  heed.SetParticle("mu-");
  heed.SetMomentum(20.e9);
  heed.EnableDeltaElectronTransport();
  check(heed.NewTrack(x0, back + 1.e-4, 0., 0., 0., 1., 0.), "Heed NewTrack failed");
  auto out = output("primaries.csv");
  out << "i,cluster,x_cm,y_cm,z_cm,t_ns\n";
  std::vector<Primary> primaries;
  int clusters = 0, n = 0, outside = 0, metal = 0;
  double x, y, z, t, energy, extra;
  while (heed.GetCluster(x, y, z, t, n, energy, extra)) {
    ++clusters;
    for (int i = 0; i < n; ++i) {
      Primary p{};
      double e, dx, dy, dz;
      check(heed.GetElectron(i, p.x, p.y, p.z, p.t, e, dx, dy, dz), "Heed electron failed");
      check(std::isfinite(p.x+p.y+p.z+p.t), "invalid primary");
      if (p.y <= back || p.y >= readout) { ++outside; continue; }
      if (std::hypot(std::remainder(p.x, pitch), p.y) <= radius) { ++metal; continue; }
      check(std::abs(p.z) < 9. && std::abs(p.x) < 4., "primary outside source box");
      p.cluster = clusters;
      out << primaries.size() << ',' << clusters << ',' << p.x << ',' << p.y << ','
          << p.z << ',' << p.t << '\n';
      primaries.push_back(p);
    }
  }
  out.close();
  auto meta = output("track.csv");
  meta << "seed,x0_cm,clusters,primaries,outside,in_wire\n"
       << key << ',' << x0 << ',' << clusters << ',' << primaries.size()
       << ',' << outside << ',' << metal << '\n';
  meta.close();
  return primaries;
}
void simulate(Garfield::MediumMagboltz& gas, const std::vector<Primary>& primaries,
              unsigned key, int hv, std::ostream& out) {
  Garfield::ComponentAnalyticField cell;
  Garfield::Sensor sensor;
  geometry(gas, cell, sensor, hv);
  for (std::size_t i = 0; i < primaries.size(); ++i) {
    const auto& p = primaries[i];
    // Translate each seed by an integer number of pitches into the interior.
    // Valid for the gain-only bulk model. Keep original positions on disk.
    const double x = std::remainder(p.x, pitch);
    const unsigned rng = 1 + (Count(key) + 104729ULL * (i + 1) + 1000003ULL * hv) % 2000000000ULL;
    seed(rng);
    Garfield::AvalancheMicroscopic av(&sensor);
    av.DisableAvalancheSizeLimit();
    av.EnableSignalCalculation(false);
    births = Births{};
    av.SetUserHandleIonisation(ion);
    check(av.AvalancheElectron(x, p.y, p.z, p.t, .1, 0., 0., 0.), "avalanche failed");
    int ne = 0, ni = 0;
    av.GetAvalancheSize(ne, ni);
    check(ne >= 0 && ni >= 0 && !births.edge && (ni == 0 || births.n > 0),
          "bad counters, missing callback or edge avalanche");
    Count collected = 0, attached = 0, other = 0;
    const auto ends = av.GetNumberOfElectronEndpoints();
    for (std::size_t j = 0; j < ends; ++j) {
      double x0,y0,z0,t0,e0,x1,y1,z1,t1,e1;
      int status = 0;
      av.GetElectronEndpoint(j,x0,y0,z0,t0,e0,x1,y1,z1,t1,e1,status);
      check(std::isfinite(x1+y1+z1) && std::abs(x1) < (half-.5)*pitch &&
            std::abs(z1) < 10., "invalid or lateral boundary endpoint");
      if (status == -7) ++attached;
      else if (std::hypot(std::remainder(x1, pitch), y1) < 1.5*radius) ++collected;
      else ++other;
    }
    out << hv << ',' << i << ',' << rng << ',' << births.n << ',' << ni << ',' << ne
        << ',' << ends << ',' << collected << ',' << attached << ',' << other
        << ',' << births.plus << ',' << births.minus;
    for (auto c : births.angle) out << ',' << c;
    out << '\n';
  }
}
} // namespace

int main(int argc, char** argv) try {
  const bool test = argc == 2 && std::string(argv[1]) == "--check";
  check(test || argc >= 3, "usage: tb26_gain SEED HV [HV...] in a fresh working directory");
  seed(17);
  Garfield::MediumMagboltz gas;
  gas.SetComposition("ar", 70., "co2", 30.);
  gas.SetTemperature(293.15);
  gas.SetPressure(760.);
  if (test) {
    Garfield::ComponentAnalyticField field;
    Garfield::Sensor sensor;
    geometry(gas, field, sensor, 1800);
    ion(0., .002, 0, 0, 0, 0, &gas);
    ion(pitch, -.002, 0, 0, 0, 0, &gas);
    check(births.plus == 1 && births.minus == 1 && births.angle[27] == 1 &&
          births.angle[9] == 1, "angle convention failed");
    return 0;
  }
  const auto key = std::stoul(argv[1]);
  check(key > 0 && key <= 2000000000UL, "invalid seed");
  std::set<int> voltages;
  for (int a = 2; a < argc; ++a) {
    const int hv = std::stoi(argv[a]);
    check(hv >= 1600 && hv <= 1950 && voltages.insert(hv).second, "bad voltage");
  }
  gas.SetMaxElectronEnergy(200.);
  gas.Initialise(false);
  check(gas.EnablePenningTransfer(.57, 0., "ar"), "Ar Penning transfer failed");
  const auto primaries = track(gas, key);
  auto out = output("avalanches.csv");
  out << "hv,i,rng,births,ni,ne,endpoints,collected,attached,other,plus,minus";
  for (int j = 0; j < bins; ++j) out << ",a" << j;
  out << '\n';
  for (int hv : voltages) simulate(gas, primaries, key, hv, out);
  out.close();
  return 0;
} catch (const std::exception& e) {
  std::cerr << "tb26_gain: " << e.what() << '\n';
  return 1;
}
