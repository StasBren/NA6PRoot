// August 2026 prototype hypothesis. All lengths in Garfield are cm.
// One Heed track per process. Every requested voltage sees the same primaries.
//
// Usage:
//   tb26_gain [--pressure TORR] [--temperature K] SEED HV [HV...]
//   tb26_gain [--pressure TORR] [--temperature K] --primaries FIRST COUNT
//   tb26_gain --check
// Defaults: 760 Torr, 293.15 K (assumptions, not the beam-test conditions).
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
// Garfield drift-line status codes (GarfieldConstants.hh), spelled out so the
// program also builds against releases without the named constants.
constexpr int statusTooManySteps = -2, statusAbandoned = -3, statusAttached = -7;
double pressureTorr = 760., temperatureK = 293.15;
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
// periodic = true: one wire with x periodicity (infinite grid), used only to
// check that the 21-wire cell reproduces the infinite-grid field at the centre.
void geometry(Garfield::MediumMagboltz& gas, Garfield::ComponentAnalyticField& cell,
              Garfield::Sensor& sensor, int hv, bool periodic = false) {
  cell.SetMedium(&gas);
  if (periodic) {
    cell.AddWire(0., 0., 2 * radius, hv, "anode");
    cell.SetPeriodicityX(pitch);
  } else {
    for (int k = -half; k <= half; ++k)
      cell.AddWire(k * pitch, 0., 2 * radius, hv, "anode");
  }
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
// Mean |E| on a circle of radius r around the wire at x = 0.
double ringField(Garfield::ComponentAnalyticField& cell, double r) {
  double sum = 0.;
  constexpr int n = 32;
  for (int k = 0; k < n; ++k) {
    const double phi = 2 * pi * (k + .5) / n;
    double ex = 0, ey = 0, ez = 0;
    Garfield::Medium* medium = nullptr;
    int status = 0;
    cell.ElectricField(r * std::cos(phi), r * std::sin(phi), 0., ex, ey, ez, medium, status);
    check(status == 0 && std::isfinite(ex + ey), "bad field near the wire");
    sum += std::hypot(ex, ey);
  }
  return sum / n;
}
// Field check against the infinite periodic grid and the textbook capacitance
// of a wire grid between two grounded planes, C = 2 pi eps0 / K with
// K = pi l / s - ln(2 pi a / s), l = 2 d1 d2 / (d1 + d2). For this geometry
// K = 5.842; an image-series solution of the same cell gives 5.841.
void fieldCheck(Garfield::MediumMagboltz& gas) {
  auto out = output("field_check.csv");
  out << "hv_V,r_over_a,E_finite_V_cm,E_periodic_V_cm,E_analytic_V_cm,"
         "E_toward_readout_V_cm,E_toward_back_V_cm\n";
  const double d1 = -back, d2 = readout, l = 2 * d1 * d2 / (d1 + d2);
  const double K = pi * l / pitch - std::log(2 * pi * radius / pitch);
  for (int hv : {1600, 1800, 1950}) {
    Garfield::ComponentAnalyticField finite, periodic;
    Garfield::Sensor s1, s2;
    geometry(gas, finite, s1, hv);
    geometry(gas, periodic, s2, hv, true);
    for (double m : {1.001, 2., 5., 10., 20., 50., 100.}) {
      const double r = m * radius;
      const double ef = ringField(finite, r), ep = ringField(periodic, r);
      const double ea = hv / (K * r);
      double ex = 0, eyUp = 0, eyDown = 0, ez = 0;
      Garfield::Medium* medium = nullptr;
      int status = 0;
      finite.ElectricField(0., r, 0., ex, eyUp, ez, medium, status);
      finite.ElectricField(0., -r, 0., ex, eyDown, ez, medium, status);
      out << hv << ',' << m << ',' << ef << ',' << ep << ',' << ea << ','
          << eyUp << ',' << -eyDown << '\n';
      if (m < 1.01) {
        std::cout << "FIELD hv=" << hv << " E_surface finite=" << ef
                  << " periodic=" << ep << " analytic=" << ea << " V/cm\n";
        check(std::abs(ef / ep - 1.) < 2.e-3, "21-wire cell differs from the infinite grid");
        check(std::abs(ep / ea - 1.) < 1.e-2, "surface field differs from the analytic grid value");
      }
    }
  }
}
// Heed source in a field-independent constant-field gas box, which prevents
// HV-dependent primary selection. One object can generate many tracks; TrackHeed
// then computes its cross-sections once.
struct HeedSource {
  Garfield::ComponentConstant box;
  Garfield::Sensor sensor;
  Garfield::TrackHeed heed;
  explicit HeedSource(Garfield::MediumMagboltz& gas) {
    box.SetArea(-4., back, -9., 4., readout, 9.);
    box.SetMedium(&gas);
    box.SetElectricField(0., 1., 0.);
    sensor.AddComponent(&box);
    sensor.SetArea(-4., back, -9., 4., readout, 9.);
    heed.SetSensor(&sensor);
    heed.SetParticle("mu-");
    heed.SetMomentum(20.e9);
    heed.EnableDeltaElectronTransport();
  }
};
std::vector<Primary> track(HeedSource& source, unsigned key, bool write,
                           int& clusters, int& outside, int& metal, double& deposit) {
  std::mt19937 gen(key);
  const double x0 = pitch * ((gen() + .5) / 4294967296. - .5);
  seed(key);
  auto& heed = source.heed;
  check(heed.NewTrack(x0, back + 1.e-4, 0., 0., 0., 1., 0.), "Heed NewTrack failed");
  std::ofstream out;
  if (write) {
    out = output("primaries.csv");
    out << "i,cluster,x_cm,y_cm,z_cm,t_ns\n";
  }
  std::vector<Primary> primaries;
  int n = 0;
  clusters = outside = metal = 0;
  deposit = 0.;
  double x, y, z, t, energy, extra;
  while (heed.GetCluster(x, y, z, t, n, energy, extra)) {
    ++clusters;
    deposit += energy;
    for (int i = 0; i < n; ++i) {
      Primary p{};
      double e, dx, dy, dz;
      check(heed.GetElectron(i, p.x, p.y, p.z, p.t, e, dx, dy, dz), "Heed electron failed");
      check(std::isfinite(p.x+p.y+p.z+p.t), "invalid primary");
      if (p.y <= back || p.y >= readout) { ++outside; continue; }
      if (std::hypot(std::remainder(p.x, pitch), p.y) <= radius) { ++metal; continue; }
      check(std::abs(p.z) < 9. && std::abs(p.x) < 4., "primary outside source box");
      p.cluster = clusters;
      if (write)
        out << primaries.size() << ',' << clusters << ',' << p.x << ',' << p.y << ','
            << p.z << ',' << p.t << '\n';
      primaries.push_back(p);
    }
  }
  if (write) {
    out.close();
    auto meta = output("track.csv");
    meta << "seed,x0_cm,clusters,primaries,outside,in_wire\n"
         << key << ',' << x0 << ',' << clusters << ',' << primaries.size()
         << ',' << outside << ',' << metal << '\n';
    meta.close();
  }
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
    // Classify every drift-line end point: transport failure stops the run;
    // attached; on an anode (within 1.5 radii); on a cathode plane; other.
    Count collected = 0, attached = 0, plane = 0, other = 0;
    const auto ends = av.GetNumberOfElectronEndpoints();
    for (std::size_t j = 0; j < ends; ++j) {
      double x0,y0,z0,t0,e0,x1,y1,z1,t1,e1;
      int status = 0;
      av.GetElectronEndpoint(j,x0,y0,z0,t0,e0,x1,y1,z1,t1,e1,status);
      check(std::isfinite(x1+y1+z1) && std::abs(x1) < (half-.5)*pitch &&
            std::abs(z1) < 10., "invalid or lateral boundary endpoint");
      check(status != statusTooManySteps && status != statusAbandoned,
            "electron transport failed");
      if (status == statusAttached) ++attached;
      else if (std::hypot(std::remainder(x1, pitch), y1) < 1.5*radius) ++collected;
      else if (y1 <= back + 1.e-4 || y1 >= readout - 1.e-4) ++plane;
      else ++other;
    }
    out << hv << ',' << i << ',' << rng << ',' << births.n << ',' << ni << ',' << ne
        << ',' << ends << ',' << collected << ',' << attached << ',' << other
        << ',' << births.plus << ',' << births.minus;
    for (auto c : births.angle) out << ',' << c;
    out << ',' << plane << '\n';
  }
}
} // namespace

int main(int argc, char** argv) try {
  std::vector<std::string> args(argv + 1, argv + argc);
  // Leading options: environmental conditions of the gas.
  while (args.size() >= 2 && (args[0] == "--pressure" || args[0] == "--temperature")) {
    const double v = std::stod(args[1]);
    if (args[0] == "--pressure") pressureTorr = v; else temperatureK = v;
    args.erase(args.begin(), args.begin() + 2);
  }
  check(pressureTorr > 600. && pressureTorr < 900. && temperatureK > 250. && temperatureK < 330.,
        "pressure (Torr) or temperature (K) outside the accepted range");
  const bool test = args.size() == 1 && args[0] == "--check";
  const bool heedOnly = args.size() == 3 && args[0] == "--primaries";
  check(test || heedOnly || args.size() >= 2,
        "usage: tb26_gain [--pressure TORR] [--temperature K] SEED HV [HV...] | --primaries FIRST COUNT | --check");
  seed(17);
  Garfield::MediumMagboltz gas;
  gas.SetComposition("ar", 70., "co2", 30.);
  gas.SetTemperature(temperatureK);
  gas.SetPressure(pressureTorr);
  std::cout << std::setprecision(10) << "CONFIG gas=Ar/CO2 70/30 pressure_Torr=" << pressureTorr
            << " temperature_K=" << temperatureK << " penning_r=0.57 lambda_cm=0"
            << " pitch_cm=" << pitch << " wire_diameter_cm=" << 2 * radius
            << " back_cm=" << back << " readout_cm=" << readout << " wires=" << 2 * half + 1 << '\n';
  if (test) {
    Garfield::ComponentAnalyticField field;
    Garfield::Sensor sensor;
    geometry(gas, field, sensor, 1800);
    ion(0., .002, 0, 0, 0, 0, &gas);
    ion(pitch, -.002, 0, 0, 0, 0, &gas);
    check(births.plus == 1 && births.minus == 1 && births.angle[27] == 1 &&
          births.angle[9] == 1, "angle convention failed");
    fieldCheck(gas);
    std::cout << "CHECK passed\n";
    return 0;
  }
  if (heedOnly) {
    // Primary ionisation statistics only (no field, no avalanche): seeds FIRST..FIRST+COUNT-1,
    // the same Heed set-up and seeds as the gain runs.
    const auto first = std::stoul(args[1]), count = std::stoul(args[2]);
    check(first > 0 && count > 0 && count <= 1000000 && first + count <= 2000000001UL, "invalid range");
    auto out = output("heed_primaries.csv");
    out << "seed,clusters,electrons,outside,in_wire,deposit_eV,electrons_readout_gap,electrons_back_gap\n";
    HeedSource source(gas);
    for (unsigned long key = first; key < first + count; ++key) {
      int clusters = 0, outside = 0, metal = 0;
      double deposit = 0.;
      const auto p = track(source, key, false, clusters, outside, metal, deposit);
      std::size_t top = 0;
      for (const auto& q : p) top += q.y > 0.;
      out << key << ',' << clusters << ',' << p.size() << ',' << outside << ','
          << metal << ',' << deposit << ',' << top << ',' << p.size() - top << '\n';
    }
    out.close();
    return 0;
  }
  const auto key = std::stoul(args[0]);
  check(key > 0 && key <= 2000000000UL, "invalid seed");
  std::set<int> voltages;
  for (std::size_t a = 1; a < args.size(); ++a) {
    const int hv = std::stoi(args[a]);
    check(hv >= 1600 && hv <= 1950 && voltages.insert(hv).second, "bad voltage");
  }
  gas.SetMaxElectronEnergy(200.);
  gas.Initialise(false);
  check(gas.EnablePenningTransfer(.57, 0., "ar"), "Ar Penning transfer failed");
  int clusters = 0, outside = 0, metal = 0;
  double deposit = 0.;
  HeedSource source(gas);
  const auto primaries = track(source, key, true, clusters, outside, metal, deposit);
  auto out = output("avalanches.csv");
  out << "hv,i,rng,births,ni,ne,endpoints,collected,attached,other,plus,minus";
  for (int j = 0; j < bins; ++j) out << ",a" << j;
  out << ",plane\n";
  for (int hv : voltages) simulate(gas, primaries, key, hv, out);
  out.close();
  return 0;
} catch (const std::exception& e) {
  std::cerr << "tb26_gain: " << e.what() << '\n';
  return 1;
}
