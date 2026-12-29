// NA60+ MWPC: single-electron avalanches with a complete ionisation census and photon ancestry.
//
// Same gas, field, seeds and call order as photon_pilot_gn65afh1/probe.cc. The added callbacks only
// read, they draw no random numbers, so the trajectories are those of the pilot.
//
// Census: Garfield++ reports electron-impact and Penning ionisation through SetUserHandleIonisation.
// Photoionisation creates an electron-ion pair WITHOUT calling it; it is reported by SetUserHandlePhoton
// (type = Ionisation). Both are recorded here in one time-ordered list of pair creations.
//
// Ancestry: single-threaded transport is first-in first-out, so pair creation c yields ion c and the next
// one or more electrons (more than one for Auger emission, i.e. a multiply charged ion that Garfield++
// counts as ONE ion; column extra_e). Electron 0 is the primary, and GetNumberOfElectronEndpoints() inside a callback is the
// index of the electron being transported, i.e. the parent. Checked against stored positions for every
// ion and electron; any mismatch makes the event invalid (check != 0).
//
// Environment: NA60_HV = anode voltage in V (default 2100); NA60_GEOM = design (3+3 mm gap, 3 mm pitch, default) or
// p3 (Prototype 3: 4 mm pitch, back plane at -4 mm, readout plane at +2 mm).
//
// Photons can create an ionisation in two ways, and only the first is missing from the ionisation callback:
//   kind 2  photoionisation of CO2 at the absorption point (callback NOT called: the "missing" ions)
//   kind 3  resonance radiation reabsorbed by a ground-state Ar atom, which then ionises CO2 by Penning
//           transfer (callback called, indistinguishable there from local Penning, kind 1)
// Garfield++ enables this reabsorption ("radiation trapping") by default. Displacement = distance from the
// first emission point of the photon chain to the new pair. A new branch is opened when it exceeds DCUT.
//
// usage: photon_ancestry MODE DESIGN N OUTPREFIX [dumpseed,dumpseed,...|all|none] [seedbase] [first last]
//   MODE    reference (A) | cascade (B) | photons (C, resonance reabsorption on = default) | notrap (C without it; stopped at 1e6 electrons)
//           | D:KEEP:YIELD  C with every Penning electron kept with probability KEEP (sets the effective transfer to the
//             measured one) and YIELD x the CO2-ionising photons (>13.6 eV) emitted after electron impact
//   DESIGN  pilot | text file with lines "u_mm v_mm"
#include "Garfield/AvalancheMicroscopic.hh"
#include "Garfield/ComponentAnalyticField.hh"
#include "Garfield/GarfieldConstants.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"
#include "Garfield/Sensor.hh"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <string>
#include <vector>
using namespace Garfield;
static double pitch = .3, yLow = -.3, yHigh = .3;   // cm; design cell, see NA60_GEOM
constexpr double pi = 3.141592653589793, rw = .0015, DCUT = 10.;  // cm, cm, um

struct Pair { double x, y, z, t; int kind; int parent; int photon; };  
struct Shape { long n = 0; double sd = NAN, a50 = NAN, a68 = NAN, a90 = NAN, a95 = NAN, a99 = NAN, mean = NAN, R2 = NAN, A = NAN, ALR = NAN; };

int wireOf(double x) { return std::max(-4, std::min(4, int(std::lround(x / pitch)))); }
double arc(const std::vector<double>& a, double f) {
  size_t n = a.size(), k = size_t(std::ceil(f * n)); double span = 360;
  for (size_t i = 0; i < n; ++i) { size_t j = i + k - 1; span = std::min(span, a[j % n] + (j >= n ? 360. : 0.) - a[i]); }
  return span;
}
Shape shape(std::vector<double> a) {
  Shape s; s.n = a.size(); if (a.empty()) return s;
  std::sort(a.begin(), a.end());
  double c = 0, q = 0, c2 = 0, q2 = 0, h = 0, l = 0;
  for (double z : a) { const double p = z * pi / 180; c += cos(p); q += sin(p); c2 += cos(2 * p); q2 += sin(2 * p); h += (z > 0) - (z < 0); l += cos(p) > 0 ? 1 : -1; }
  const double R = std::min(1., std::hypot(c, q) / a.size());
  s.sd = std::sqrt(-2 * std::log(R)) * 180 / pi; s.mean = std::atan2(q, c) * 180 / pi; s.R2 = std::hypot(c2, q2) / a.size();
  s.A = h / a.size(); s.ALR = l / a.size();
  s.a50 = arc(a, .5); s.a68 = arc(a, .68); s.a90 = arc(a, .9); s.a95 = arc(a, .95); s.a99 = arc(a, .99);
  return s;
}
// Smallest distance of a straight segment from any wire axis, in the (x,y) plane.
double clearance(double x0, double y0, double x1, double y1) {
  double best = 1e9;
  for (int w = -4; w <= 4; ++w) {
    const double ax = w * pitch - x0, ay = -y0, dx = x1 - x0, dy = y1 - y0, d2 = dx * dx + dy * dy;
    const double s = d2 > 0 ? std::max(0., std::min(1., (ax * dx + ay * dy) / d2)) : 0;
    best = std::min(best, std::hypot(ax - s * dx, ay - s * dy));
  }
  return best;
}

int main(int argc, char** argv) {
  if (argc < 5) { std::cerr << "usage: photon_ancestry MODE DESIGN N OUTPREFIX [dump] [seedbase] [first last]\n"; return 1; }
  const std::string mode = argv[1], design = argv[2], prefix = argv[4], dump = argc > 5 ? argv[5] : "none";
  const int n = std::stoi(argv[3]); const long seedbase = argc > 6 ? std::stol(argv[6]) : 19873;
  const long first = argc > 8 ? std::stol(argv[7]) : 0, last = argc > 8 ? std::stol(argv[8]) : 1L << 40;
  std::set<long> dumps; if (dump != "all" && dump != "none") { std::stringstream s(dump); for (std::string w; std::getline(s, w, ',');) dumps.insert(std::stol(w)); }
  std::vector<std::pair<double, double>> pts;
  if (design == "pilot") { for (double u : {0., .75, 1.45}) for (double v : {1.5, -1.5}) pts.push_back({u, v}); }
  else { std::ifstream f(design); double u, v; while (f >> u >> v) pts.push_back({u, v}); if (pts.empty()) return 2; }
  if (std::ifstream(prefix + "_events.csv")) { std::cerr << "output exists, refusing to overwrite\n"; return 5; }
  std::ofstream ev(prefix + "_events.csv"), ph(prefix + "_photoionisations.csv"), pc(prefix + "_photons.csv");
  if (!ev || !ph || !pc) return 2;
  ev.precision(9); ph.precision(9); pc.precision(9);
  ev << "mode,u_mm,v_mm,rep,seed,ok,check,electrons,ions,photons,callbacks,photoion,photo_penning,n_far,penning,impact,attached,failed,wire,wire_ions,other_wire_ions,sd,arc50,arc68,arc90,arc95,arc99,mean,R2,A,A_lr,"
        "direct_ions,direct_sd,direct_arc90,photon_frac,far_photoion_frac,far_transfer_frac,n_branches_gt1pc,max_photon_gen,r_mean_um,z_rms_um,t_first_ns,t_rms_ns,crossed_wire,out_of_gas,ph_absorbed,ph_boundary,ph_other,extra_e,exc_high,pen_direct,direct_A,cpu_s\n";
  ph << "mode,seed,u_mm,v_mm,photon,kind,displacement_um,energy_eV,flight_um,r0_um,phi0,r1_um,phi1,wire1,t_ns,e_energy_eV,gen,sub_ions,own_ions,own_mean_phi,own_sd,event_ions,inside_metal\n";
  pc << "mode,seed,energy_eV,flight_um,r0_um,r1_um,status,type,clearance_um\n";

  // Without its data files Garfield++ switches de-excitation off with a warning and carries on: refuse instead.
  double penKeep = 1., yield = 1.; long nAsked = 0, nKept = 0; const bool isD = mode.rfind("D:", 0) == 0;
  if (isD && (std::sscanf(mode.c_str(), "D:%lf:%lf", &penKeep, &yield) != 2 || penKeep < 0 || penKeep > 1 || yield < 0)) return 3;
  const bool photons = isD || mode == "photons" || mode == "notrap";
  if (mode != "reference") {
    const char* g = std::getenv("GARFIELD_INSTALL");
    for (const char* f : {"OscillatorStrengths_Ar", "TransitionRates_Ar", "RateConstants_Ar_Ar", "RateConstants_Ar_CO2"})
      if (!g || !std::ifstream(std::string(g) + "/share/Garfield/Data/Deexcitation/" + f + ".txt")) { std::cerr << "GARFIELD_INSTALL not set or " << f << " missing: de-excitation would be silently disabled\n"; return 7; }
  }
  RandomEngineRoot engine(13739); Random::SetEngine(engine);
  MediumMagboltz gas; gas.SetComposition("ar", 70., "co2", 30.);
  const char *envP = std::getenv("NA60_P"), *envT = std::getenv("NA60_T"); const double pTorr = envP ? std::stod(envP) : 760., tK = envT ? std::stod(envT) : 293.15;   // gas conditions [Torr], [K]
  if (!(pTorr > 500. && pTorr < 1000. && tK > 250. && tK < 330.)) return 11;
  std::cout << "gas at " << pTorr << " Torr, " << tK << " K\n";
  gas.SetTemperature(tK); gas.SetPressure(pTorr); gas.SetMaxElectronEnergy(200.);
  gas.Initialise(false);
  if (mode == "reference") { const char* r = std::getenv("NA60_RPEN"); const double rp = r ? std::stod(r) : .57; std::cout << "Penning probability " << rp << "\n"; gas.EnablePenningTransfer(rp, 0., "ar"); }
  else if (mode == "cascade" || photons) { gas.EnableDeexcitation(); if (mode == "notrap") gas.DisableRadiationTrapping(); }
  else return 3;
  const char* envhv = std::getenv("NA60_HV"); const double hv = envhv ? std::stod(envhv) : 2100.;   // anode voltage [V]
  if (!(hv > 500. && hv < 4000.)) return 9;
  const char* geom = std::getenv("NA60_GEOM");
  if (geom && std::string(geom) == "p3") { pitch = .4; yLow = -.4; yHigh = .2; } else if (geom && std::string(geom) != "design") return 10;
  std::cout << "geometry " << (geom ? geom : "design") << ": pitch " << pitch << " cm, cathodes " << yLow << " and " << yHigh << " cm\n";
  std::cout << "anode voltage " << hv << " V\n";
  ComponentAnalyticField field; field.SetMedium(&gas);
  for (int i = -4; i <= 4; ++i) field.AddWire(i * pitch, 0., .003, hv, "anode");
  field.AddPlaneY(yLow, 0., "cathode_minus"); field.AddPlaneY(yHigh, 0., "cathode_plus");
  field.SetMagneticField(0., 0., 0.); Sensor sensor; sensor.AddComponent(&field);
  sensor.SetArea(-4.5 * pitch, yLow, -5., 4.5 * pitch, yHigh, 5.);

  long j = 0, bad = 0;
  for (const auto& p : pts) for (int rep = 0; rep < n; ++rep) {
    ++j; if (j - 1 < first || j - 1 >= last) continue;
    const double u = p.first, v = p.second; const unsigned seed = seedbase + 1009 * j;
    const auto c0 = std::chrono::steady_clock::now();
    RandomEngineRoot rng(seed); Random::SetEngine(rng);
    AvalancheMicroscopic av(&sensor); av.DisableAvalancheSizeLimit(); if (mode == "notrap") av.EnableAvalancheSizeLimit(1000000);  // this control runs away: stop at 1e6 electrons
    const bool keep = dump == "all" || dumps.count(seed); if (keep) av.EnableDriftLines(true);  // storage only, no random numbers
    std::vector<Pair> pairs; std::vector<std::array<double, 3>> phend; std::vector<int> phtype, phpar; long callbacks = 0;
    av.EnablePhotonTransport(photons);
    // Called at every excitation (before the products are used) and at every reabsorption of a resonance photon.
    long nexc = 0, nloc = 0;                                          // Ar excitations above the CO2 threshold; their Penning electrons
    av.SetUserHandleDeexcitation([&](double x, double y, double z, double, int level, Medium*, double, std::vector<Medium::Secondary>& sec) {
      const bool re = !phend.empty() && phpar.back() == int(av.GetNumberOfElectronEndpoints()) && phtype.back() == ToInt(PhotonCollisionType::Excitation) && phend.back()[0] == x && phend.back()[1] == y && phend.back()[2] == z;
      if (isD) {
        std::vector<Medium::Secondary> o;
        for (const auto& p : sec) {
          if (p.type == Particle::Electron) { ++nAsked; if (RndmUniform() < penKeep) { ++nKept; o.push_back(p); } }
          else if (p.type == Particle::Photon && !re && p.energy > 13.6) { int k = int(yield); k += RndmUniform() < yield - k; while (k-- > 0) o.push_back(p); }
          else o.push_back(p);
        }
        sec.swap(o);
      }
      if (re) return;
      static std::vector<int> hi;                                     // level table: 1 = Ar excitation above 13.6 eV
      if (level >= int(hi.size())) hi.resize(level + 1, -1);
      if (hi[level] < 0) { int ig, ty; std::string d; double e; hi[level] = gas.GetLevel(level, ig, ty, d, e) && ig == 0 && e > 13.6; }
      if (hi[level]) { ++nexc; for (const auto& p : sec) nloc += p.type == Particle::Electron; } });
    av.SetUserHandleIonisation([&](double x, double y, double z, double t, int type, int, Medium*) {
      ++callbacks; const int par = av.GetNumberOfElectronEndpoints(); int kind = type == ElectronCollisionTypeExcitation ? 1 : 0, ip = -1;
      if (kind == 1 && !phend.empty() && phpar.back() == par && phtype.back() == ToInt(PhotonCollisionType::Excitation) && phend.back()[0] == x && phend.back()[1] == y && phend.back()[2] == z) { kind = 3; ip = int(phend.size()) - 1; }
      pairs.push_back({x, y, z, t, kind, par, ip}); });
    av.SetUserHandlePhoton([&](double x, double y, double z, double t, double, int type, int, Medium*, std::size_t) {
      if (type == ToInt(PhotonCollisionType::Ionisation)) pairs.push_back({x, y, z, t, 2, int(av.GetNumberOfElectronEndpoints()), int(phend.size())});
      phend.push_back({x, y, z}); phtype.push_back(type); phpar.push_back(av.GetNumberOfElectronEndpoints()); });
    av.SetUserHandlePhotonBoundaryCrossing([&](double x, double y, double z, double, double, double, double, double, int, std::vector<Medium::Secondary>&) {
      phend.push_back({x, y, z}); phtype.push_back(-1); phpar.push_back(av.GetNumberOfElectronEndpoints()); });
    const bool ok = av.AvalancheElectron(.1 * u, .1 * v, 0., 0., .1, 0., 0., 0.);
    int ne = 0, ni = 0; av.GetAvalancheSize(ne, ni);
    const auto& el = av.GetElectrons(); const auto& ion = av.GetIons(); const size_t np = pairs.size();

    // --- consistency: bit 1 counts, 2 ion positions, 4 electron positions, 8 photon list, 16 parent order
    int check = 0;
    std::vector<int> firstE(np, -1), from(el.size(), -1); size_t ie = 1;
    if (ion.size() != np || size_t(ni) != np) check |= 1;
    else for (size_t c = 0; c < np; ++c) {
      const auto& a = pairs[c]; const auto& b = ion[c].path.front(); 
      if (a.x != b.x || a.y != b.y || a.z != b.z) check |= 2;
      while (ie < el.size() && el[ie].path.front().x == a.x && el[ie].path.front().y == a.y && el[ie].path.front().z == a.z) { if (firstE[c] < 0) firstE[c] = ie; from[ie++] = c; }
      if (firstE[c] < 0) check |= 4;
      else if (a.parent >= firstE[c]) check |= 16;
    }
    if (ie != el.size()) check |= 4;
    const size_t nph = av.GetNumberOfPhotons(); std::vector<std::array<double, 10>> rec(nph); std::vector<std::array<double, 3>> org(nph);
    if (nph != phend.size()) check |= 8;
    long crossed = 0, outgas = 0, nabs = 0, nbound = 0, nother = 0;
    for (size_t i = 0; i < nph; ++i) {
      double e, x0, y0, z0, t0, x1, y1, z1, t1; int st; av.GetPhoton(i, e, x0, y0, z0, t0, x1, y1, z1, t1, st);
      if (i < phend.size() && (phend[i][0] != x1 || phend[i][1] != y1 || phend[i][2] != z1)) check |= 8;
      org[i] = {x0, y0, z0};                                          // follow absorption/re-emission chains back to the first photon
      for (size_t k = i; k-- > 0 && i - k < 200 && phpar[k] == phpar[i];) if (phend[k][0] == x0 && phend[k][1] == y0 && phend[k][2] == z0) { org[i] = org[k]; break; }
      const double d = clearance(x0, y0, x1, y1), L = std::sqrt((x1 - x0) * (x1 - x0) + (y1 - y0) * (y1 - y0) + (z1 - z0) * (z1 - z0));
      if (d < rw - 1e-7 && st == StatusPhotonAbsorbed) ++crossed;     // absorbed photon whose path is > 1 nm inside the metal
      if ((y1 > yHigh + 1e-7 || y1 < yLow - 1e-7 || std::abs(x1) > 4.5 * pitch + 1e-7) && st == StatusPhotonAbsorbed) ++outgas;
      if (st == StatusPhotonAbsorbed) ++nabs; else if (st == StatusLeftDriftMedium || st == StatusHitPlane || st == StatusLeftDriftArea) ++nbound; else ++nother;
      const int w0 = wireOf(x0), w1 = wireOf(x1);
      rec[i] = {e, L * 1e4, std::hypot(x0 - w0 * pitch, y0) * 1e4, std::atan2(y0, x0 - w0 * pitch) * 180 / pi, std::hypot(x1 - w1 * pitch, y1) * 1e4,
                std::atan2(y1, x1 - w1 * pitch) * 180 / pi, double(w1), t1, d, double(st)};
      pc << mode << ',' << seed << ',' << e << ',' << L * 1e4 << ',' << rec[i][2] << ',' << rec[i][4] << ',' << st << ',' << (i < phtype.size() ? phtype[i] : -9) << ',' << d * 1e4 << '\n';
    }
    // --- branches: 0 = descends from the primary by electron impact/Penning only; k = own ions of photoelectron k
    std::vector<int> roots{-1}, up{-1}; std::vector<double> disp(np, 0.);
    std::vector<std::vector<double>> phi(1); std::vector<int> brion(np), gion(np);
    std::array<long, 9> cnt{}; long npen = 0, nimp = 0, npi = 0, npp = 0;
    if (!(check & 23)) for (size_t c = 0; c < np; ++c) {
      const int q = from[pairs[c].parent], pb = q < 0 ? 0 : brion[q], pg = q < 0 ? 0 : gion[q]; brion[c] = pb; gion[c] = pg;
      if (pairs[c].photon >= 0) { const auto& o = org[pairs[c].photon]; disp[c] = 1e4 * std::sqrt(std::pow(pairs[c].x - o[0], 2) + std::pow(pairs[c].y - o[1], 2) + std::pow(pairs[c].z - o[2], 2)); }
      if (disp[c] > DCUT) { brion[c] = roots.size(); gion[c] = pg + 1; up.push_back(pb); roots.push_back(c); phi.emplace_back(); }
      npen += pairs[c].kind == 1; nimp += pairs[c].kind == 0; npi += pairs[c].kind == 2; npp += pairs[c].kind == 3;
      ++cnt[wireOf(pairs[c].x) + 4];
    }
    const int W = int(std::max_element(cnt.begin(), cnt.end()) - cnt.begin()) - 4;
    std::vector<double> all; double sr = 0, sz = 0, szz = 0, st = 0, stt = 0, tf = 1e30; int mg = 0;
    if (!(check & 23)) for (size_t c = 0; c < np; ++c) {
      const auto& a = pairs[c]; const int w = wireOf(a.x); const double f = std::atan2(a.y, a.x - w * pitch) * 180 / pi;
      mg = std::max(mg, gion[c]); tf = std::min(tf, a.t);
      if (w != W) continue;
      all.push_back(f); phi[brion[c]].push_back(f);
      sr += std::hypot(a.x - w * pitch, a.y) * 1e4; sz += a.z; szz += a.z * a.z; st += a.t; stt += a.t * a.t;
    }
    const Shape s = shape(all), d = shape(phi[0]); const double m = std::max<double>(1, all.size());
    std::vector<long> own(roots.size()), sub(roots.size());
    for (int b : brion) ++own[b];
    sub = own; for (size_t k = roots.size(); k-- > 1;) sub[up[k]] += sub[k];
    long farI = 0, farT = 0; for (size_t k = 1; k < own.size(); ++k) (pairs[roots[k]].kind == 2 ? farI : farT) += own[k];
    int big = 0; for (size_t k = 1; k < own.size(); ++k) big += own[k] > .01 * np;
    long att = 0, fail = 0; for (const auto& e : el) { att += e.status == StatusAttached; fail += TransportFailed(e.status); }
    for (size_t k = 1; k < roots.size(); ++k) {
      const auto& r = rec[pairs[roots[k]].photon]; const Shape o = shape(phi[k]);
      ph << mode << ',' << seed << ',' << u << ',' << v << ',' << pairs[roots[k]].photon << ',' << pairs[roots[k]].kind << ',' << disp[roots[k]];
      for (int q = 0; q < 8; ++q) ph << ',' << r[q];
      ph << ',' << el[firstE[roots[k]]].path.front().energy << ',' << gion[roots[k]] << ',' << sub[k] << ',' << own[k] << ',' << o.mean << ',' << o.sd << ',' << np << ',' << (r[8] < rw - 1e-7) << '\n';
    }
    const double cpu = std::chrono::duration<double>(std::chrono::steady_clock::now() - c0).count();
    ev << mode << ',' << u << ',' << v << ',' << rep << ',' << seed << ',' << ok << ',' << check << ',' << ne << ',' << ni << ',' << nph << ',' << callbacks << ',' << npi << ',' << npp << ',' << roots.size() - 1 << ',' << npen << ',' << nimp
       << ',' << att << ',' << fail << ',' << (np ? W : -99) << ',' << s.n << ',' << long(np) - s.n << ',' << s.sd << ',' << s.a50 << ',' << s.a68 << ',' << s.a90 << ',' << s.a95 << ',' << s.a99 << ',' << s.mean << ',' << s.R2 << ',' << s.A << ',' << s.ALR
       << ',' << own[0] << ',' << d.sd << ',' << d.a90 << ',' << (np ? 1. - double(own[0]) / np : 0.) << ',' << (np ? double(farI) / np : 0.) << ',' << (np ? double(farT) / np : 0.) << ',' << big << ',' << mg << ',' << sr / m << ',' << std::sqrt(std::max(0., szz / m - sz * sz / m / m)) * 1e4
       << ',' << (np ? tf : NAN) << ',' << std::sqrt(std::max(0., stt / m - st * st / m / m)) << ',' << crossed << ',' << outgas << ',' << nabs << ',' << nbound << ',' << nother << ',' << long(el.size()) - long(np) - 1 << ',' << nexc << ',' << nloc << ',' << d.A << ',' << cpu << '\n';
    ev.flush(); ph.flush(); pc.flush();
    if (mode == "notrap" && ne >= 1000000) std::cerr << "RUNAWAY (stopped at 1e6 electrons, census void) seed " << seed << '\n';
    else if (check || !ok || fail || callbacks + npi != ni) { ++bad; std::cerr << "CENSUS PROBLEM seed " << seed << " check " << check << " ok " << ok << " failed " << fail << '\n'; }
    if (keep) {   // float32 rows: x_um y_um z_um t_ns branch gen kind parent_pair  (x relative to wire W; parent -1 = primary)
      std::ofstream o(prefix + "_ions_" + std::to_string(seed) + ".f32", std::ios::binary);
      for (size_t c = 0; c < np; ++c) { const auto& a = pairs[c]; const float r[8] = {float((a.x - W * pitch) * 1e4), float(a.y * 1e4), float(a.z * 1e4), float(a.t), float(brion[c]), float(gion[c]), float(a.kind), float(from[a.parent])}; o.write((const char*)r, sizeof r); }
      std::ofstream k(prefix + "_paths_" + std::to_string(seed) + ".csv"); k << "branch,t_ns,x_um,y_um,z_um\n"; k.precision(8);   // primary (branch 0) and the photon-born electrons
      for (size_t b = 0; b < roots.size(); ++b) for (const auto& P : el[b ? firstE[roots[b]] : 0].path) k << b << ',' << P.t << ',' << (P.x - W * pitch) * 1e4 << ',' << P.y * 1e4 << ',' << P.z * 1e4 << '\n';
      std::ofstream q(prefix + "_tracks_" + std::to_string(seed) + ".csv"); q.precision(8);
      q << "photon,energy_eV,x0_um,y0_um,z0_um,t0,x1_um,y1_um,z1_um,t1,status,type\n";
      for (size_t i = 0; i < nph; ++i) { double e, x0, y0, z0, t0, x1, y1, z1, t1; int S; av.GetPhoton(i, e, x0, y0, z0, t0, x1, y1, z1, t1, S);
        q << i << ',' << e << ',' << (x0 - W * pitch) * 1e4 << ',' << y0 * 1e4 << ',' << z0 * 1e4 << ',' << t0 << ',' << (x1 - W * pitch) * 1e4 << ',' << y1 * 1e4 << ',' << z1 * 1e4 << ',' << t1 << ',' << S << ',' << phtype[i] << '\n'; }
    }
    Random::SetEngine(engine);
  }
  if (isD) {                                                          // the thinning must have happened as requested (5 sigma)
    const double f = nAsked ? double(nKept) / nAsked : 0., s = nAsked ? std::sqrt(penKeep * (1 - penKeep) / nAsked) : 0.;
    std::cout << "Penning electrons kept: " << nKept << " / " << nAsked << " = " << f << " (requested " << penKeep << ")\n";
    if (!nAsked || std::abs(f - penKeep) > 5 * s + 1e-12) { std::cerr << "THINNING CHECK FAILED\n"; return 8; }
  }
  std::cout << mode << ": done, events with a census problem: " << bad << std::endl;
  return !ev || !ph ? 4 : bad ? 6 : 0;
}
