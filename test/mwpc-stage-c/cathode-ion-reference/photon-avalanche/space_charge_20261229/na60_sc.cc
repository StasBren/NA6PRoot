// NA60+ design cell near one wire (30 um, field K/r, valid within ~0.5 mm), Ar/CO2 70:30. Derived from okuno_sc.cc: see there.
// Okuno counter (BNL-25258) with self-consistent space charge: all electrons of an X-ray event together, microscopic
// tracking (Garfield++) in time steps DT, 3D perturbation field of all free electrons and ions recomputed after every step.
//
// 1. `lib`  : single electrons from 10 mm to r = 200 um with the full transport; arrival points stored.
// 2. `run`  : NPRIM arrivals drawn from the library form one event; avalanche with field feedback until no electron is left.
// The counter field is K/r with K = r*E of the full counter including the grid (okuno_benchmark.cc log), exact within ~1 cm.
// Population control: when more than CAP electrons are alive, each is kept with probability 1/2 and its weight doubled.
// Penning: Garfield++ de-excitation cascade, each Penning electron kept with probability KEEP (gain matching only).
//
// okuno_sc lib K N SEED OUT.txt
// okuno_sc run K LIB NPRIM NEVENTS SEED OUT.csv  KEEP PHOTONS(0/1) SC(0/1) [DT_ns=0.02] [CAP=15000] [DZ_um=8] [NZ=512] [NP=72] [IONMOB=1]
#include "Garfield/AvalancheMicroscopic.hh"
#include "Garfield/Component.hh"
#include "Garfield/GarfieldConstants.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"
#include "Garfield/Sensor.hh"
#include "sc_field.hh"
#include <chrono>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <memory>
#include <string>
using namespace Garfield;
constexpr double RW = 15e-4, RSTART = 200e-4;      // cm
class Wire : public Component {
 public:
  double K, rin, rout; Medium* m; const ScField* sc = nullptr;
  Wire(double k, double i, double o, Medium* md) : Component("Wire"), K(k), rin(i), rout(o), m(md) { m_ready = true; }
  Medium* GetMedium(const double x, const double y, const double) override { const double r = x * x + y * y; return r > rin * rin && r < rout * rout ? m : nullptr; }
  void ElectricField(const double x, const double y, const double z, double& ex, double& ey, double& ez, Medium*& md, int& st) override {
    const double r2 = x * x + y * y; md = nullptr; st = -6; ex = ey = ez = 0; if (r2 <= rin * rin || r2 >= rout * rout) return;
    md = m; st = 0; if (sc) sc->field(x * 1e4, y * 1e4, z * 1e4, ex, ey, ez); ex += K * x / r2; ey += K * y / r2; }
  void ElectricField(const double x, const double y, const double z, double& ex, double& ey, double& ez, double& v, Medium*& md, int& st) override { ElectricField(x, y, z, ex, ey, ez, md, st); v = 0; }
  using Component::ElectricField;
  bool GetVoltageRange(double& a, double& b) override { a = 0; b = 3000; return true; }
  bool GetBoundingBox(double& a, double& b, double& c, double& d, double& e, double& f) override { a = b = -rout; d = e = rout; c = -5; f = 5; return true; }
 protected:
  void Reset() override {} void UpdatePeriodicity() override {}
};
int main(int argc, char** argv) {
  const std::string cmd = argc > 1 ? argv[1] : ""; const double K = argc > 2 ? std::stod(argv[2]) : 0; if (!(K > 50 && K < 500)) return 1;
  const char* g = std::getenv("GARFIELD_INSTALL"); if (!g || !std::ifstream(std::string(g) + "/share/Garfield/Data/Deexcitation/RateConstants_Ar_CO2.txt")) return 7;
  RandomEngineRoot rng(13739); Random::SetEngine(rng);
  MediumMagboltz gas; gas.SetComposition("ar", 70., "co2", 30.); gas.SetTemperature(293.15); gas.SetPressure(760.); gas.SetMaxElectronEnergy(200.); gas.Initialise(false); gas.EnableDeexcitation();
  if (cmd == "lib") {
    Wire w(K, RSTART, 1.4, &gas); Sensor s; s.AddComponent(&w); s.SetArea(-1.4, -1.4, -5, 1.4, 1.4, 5); std::ofstream f(argv[5]); f.precision(9); const int n = std::stoi(argv[3]);
    for (int i = 0; i < n; ++i) { RandomEngineRoot r(std::stol(argv[4]) + 1009L * i); Random::SetEngine(r); AvalancheMicroscopic av(&s); av.AvalancheElectron(1., 0, 0, 0, .1, 0, 0, 0);
      for (const auto& e : av.GetElectrons()) { const auto& p = e.path.back(); if (std::hypot(p.x, p.y) < RSTART * 1.02) f << i << ' ' << p.x << ' ' << p.y << ' ' << p.z << ' ' << p.t << ' ' << p.energy << ' ' << p.kx << ' ' << p.ky << ' ' << p.kz << '\n'; } Random::SetEngine(rng); }
    return 0; }
  if (cmd != "run" || argc < 11) return 1;
  std::vector<std::vector<std::array<double, 8>>> lib; { std::ifstream f(argv[3]); int i, last = -1; std::array<double, 8> a; while (f >> i) { for (auto& v : a) f >> v; if (i != last) { lib.emplace_back(); last = i; } lib.back().push_back(a); } } if (lib.empty()) return 2;
  const int nprim = std::stoi(argv[4]), nev = std::stoi(argv[5]); const long seed = std::stol(argv[6]); const std::string out = argv[7]; const double keep = std::stod(argv[8]); const bool ph = std::stoi(argv[9]), sc = std::stoi(argv[10]);
  auto opt = [&](int i, double d) { return argc > i ? std::stod(argv[i]) : d; }; const double DT = opt(11, .02), CAP = opt(12, 15000), DZ = opt(13, 8); const int NZ = opt(14, 512), NP = opt(15, 72); const double mob = opt(16, 1);
  if (std::ifstream(out)) return 5; std::ofstream f(out); f << "K,keep,photons,sc,nprim,event,seed,ions,photoions,maxEsc_kVcm,t_first,t_end,dt_min,cpu"; for (int b = 0; b < 72; ++b) f << ",h" << b; f << '\n';
  std::vector<std::pair<double, double>> mu; { std::ifstream m(std::string(getenv("MOBFILE"))); std::string l; while (std::getline(m, l)) { double a, b; if (std::sscanf(l.c_str(), "%lf %lf", &a, &b) == 2) mu.push_back({a, b}); } } if (mu.size() < 5) return 8;
  const double N0 = 2.6867774e19, N = 760. / 760 * 273.15 / 293.15 * N0;
  auto vion = [&](double E) { const double td = E / N * 1e17; size_t i = 1; while (i + 1 < mu.size() && mu[i].first < td) ++i; const double t = std::clamp((td - mu[i - 1].first) / (mu[i].first - mu[i - 1].first), 0., 1.); return mob * (mu[i - 1].second + t * (mu[i].second - mu[i - 1].second)) * N0 / N * E * 1e4 * 1e-9; };  // um/ns
  Wire w(K, RW, .15, &gas); Sensor s; s.AddComponent(&w); s.SetArea(-.15, -.15, -5, .15, .15, 5);
  ScField F(15., 1500, 96, NP, NZ, DZ);
  struct Ion { double x, y, z, w; }; const double pi = ScField::pi;
  for (int ev = 0; ev < nev; ++ev) {
    const long sd = seed + 1009L * ev; RandomEngineRoot r(sd); Random::SetEngine(r); const auto c0 = std::chrono::steady_clock::now();
    struct El { double x, y, z, t, e, kx, ky, kz; size_t w; }; std::vector<El> wait, al; std::vector<Ion> ions; double wIon = 1, h[72] = {0}, tot = 0, npi = 0, maxE = 0;
    for (int i = 0; i < nprim; ++i) { const auto& v = lib[std::min(lib.size() - 1, size_t(RndmUniform() * lib.size()))]; const double my = RndmUniform() < .5 ? -1 : 1, mz = RndmUniform() < .5 ? -1 : 1;
      for (const auto& a : v) { const double k = RSTART * .9999 / std::hypot(a[0], a[1]); wait.push_back({a[0] * k, a[1] * my * k, a[2] * mz, a[3], a[4], a[5], a[6] * my, a[7] * mz, 1}); } }
    std::sort(wait.begin(), wait.end(), [](const El& a, const El& b) { return a.t > b.t; }); const double tf = wait.back().t; double t = tf, dtNow = DT, tIon = tf, dtMin = DT; long steps = 0; std::vector<double> ne(F.q.size());
    F.on = false; w.sc = sc ? &F : nullptr;
    while (!wait.empty() || !al.empty()) {
      if (al.empty() && wait.back().t > t + dtNow) { const double tn = wait.back().t; for (auto& p : ions) { for (int q = 0; q < 4; ++q) { const double R = std::hypot(p.x, p.y), v = vion(K / (R * 1e-4)) * (tn - t) / 4 / R; p.x += p.x * v; p.y += p.y * v; } } t = tn; tIon = tn; }
      const double t1 = t + dtNow; dtMin = std::min(dtMin, dtNow); AvalancheMicroscopic av(&s); av.DisableAvalancheSizeLimit(); av.EnablePhotonTransport(ph); av.SetTimeWindow(0., t1);
      std::vector<std::array<double, 4>> last;
      av.SetUserHandlePhoton([&](double x, double y, double z, double tt, double, int type, int, Medium*, std::size_t pw) { last = {{x, y, z, tt}}; if (type == ToInt(PhotonCollisionType::Ionisation)) npi += pw; });
      av.SetUserHandleDeexcitation([&](double, double, double, double, int, Medium*, double, std::vector<Medium::Secondary>& sec) {
        std::vector<Medium::Secondary> o; for (const auto& p : sec) if (p.type != Particle::Electron || RndmUniform() < keep) o.push_back(p); sec.swap(o); });
      while (!wait.empty() && wait.back().t <= t1) { al.push_back(wait.back()); wait.pop_back(); }
      for (const auto& e : al) av.AddElectron(e.x, e.y, e.z, e.t, e.e, e.kx, e.ky, e.kz, e.w);
      av.ResumeAvalanche(); al.clear();
      for (const auto& e : av.GetElectrons()) if (e.status == StatusOutsideTimeWindow) { const auto& p = e.path.back(); al.push_back({p.x, p.y, p.z, p.t, p.energy, p.kx, p.ky, p.kz, e.weight}); }
      const double dI = t1 - tIon; if (dI >= .1) tIon = t1; if (dI >= .1) for (auto& p : ions) { double ex, ey, ez; F.field(p.x, p.y, p.z, ex, ey, ez); const double R2 = p.x * p.x + p.y * p.y; ex += K * 1e4 * p.x / R2; ey += K * 1e4 * p.y / R2; const double E = std::sqrt(ex * ex + ey * ey + ez * ez), v = vion(E) * dI / E; p.x += ex * v; p.y += ey * v; p.z += ez * v; }
      for (const auto& q : av.GetIons()) { const auto& p = q.path.front(); ions.push_back({p.x * 1e4, p.y * 1e4, p.z * 1e4, double(q.weight)}); if (ions.back().w < wIon) { if (RndmUniform() * wIon < ions.back().w) ions.back().w = wIon; else ions.pop_back(); } h[int((std::atan2(p.y, p.x) / pi * 180 + 180) / 5) % 72] += q.weight; tot += q.weight; }
      while (ions.size() > 200000) { wIon *= 2; std::vector<Ion> k; k.reserve(ions.size()); for (auto& p : ions) if (p.w >= wIon) k.push_back(p); else if (RndmUniform() * wIon < p.w) { p.w = wIon; k.push_back(p); } ions.swap(k); }  // field sources only: all lighter ions raised to one common weight, unbiased; h and tot use every ion
      while (al.size() > CAP) { std::vector<El> k; k.reserve(al.size() / 2 + 200); for (auto& e : al) if (RndmUniform() < .5) { e.w *= 2; k.push_back(e); } al.swap(k); }
      if (sc && tot > 2000) { F.clear(); for (const auto& p : ions) F.add(p.x, p.y, p.z, p.w); 
        double nm = 0; { std::vector<size_t> touched; int a, b, c; double fa, fb, fc; for (const auto& e : al) if (F.loc(e.x * 1e4, e.y * 1e4, e.z * 1e4, a, b, c, fa, fb, fc)) { const size_t o = F.id(a, b, c); if (ne[o] == 0) touched.push_back(o); ne[o] += e.w; }
          for (size_t o : touched) { const double R = F.r[o / (size_t(NP) * NZ)]; if (ne[o] > 3 * double(al[0].w)) nm = std::max(nm, ne[o] / (R * R * F.du * F.dp * F.dz) * 1e12); ne[o] = 0; } }
        dtNow = nm > 0 ? std::clamp(.25 * 8.854e-14 / (1.602e-19 * 100 * nm) * 1e9, .0005, DT) : DT;
        for (const auto& e : al) F.add(e.x * 1e4, e.y * 1e4, e.z * 1e4, -double(e.w)); F.solve(); maxE = std::max(maxE, F.maxE); }
      t = t1; ++steps; { double wm = 0, ws = 0; if (getenv("TRACE") && steps % 500 == 0) { for (auto& p : ions) { wm = std::max(wm, p.w); ws += p.w; } std::fprintf(stderr, "ions %zu maxweight %.0f sum/total %.4f\n", ions.size(), wm, ws / tot); } double W = 0; for (const auto& e : al) W += e.w; if (getenv("TRACE") && steps % 50 == 0) std::fprintf(stderr, "dt %.4f t %.3f alive %zu W %.3g tot %.3g maxEsc %.1f kV/cm maxw %zu | at r %.1f phi %.0f z %.0f Er %.0f, q cell %.0f, outer-plane\n", dtNow, t - tf, al.size(), W, tot, F.maxE / 1e3, al.empty() ? size_t(0) : al[0].w, F.r[F.mi], F.mj * 360. / NP, (F.mk - NZ / 2) * DZ, F.Er[F.id(F.mi, F.mj, F.mk)] / 1e3, F.q[F.id(F.mi, F.mj, F.mk)]);
        if (W > 5e6 || tot > 2e8) { std::cerr << "RUNAWAY at " << t - tf << " ns, total " << tot << "\n"; tot = -tot; break; } }
    }
    { std::ofstream d(out + ".ions" + std::to_string(ev) + ".f32", std::ios::binary); for (const auto& p : ions) { const float v[4] = {float(p.x), float(p.y), float(p.z), float(p.w)}; d.write((const char*)v, sizeof v); } }
    f << K << ',' << keep << ',' << ph << ',' << sc << ',' << nprim << ',' << ev << ',' << sd << ',' << tot << ',' << npi << ',' << maxE / 1e3 << ',' << tf << ',' << t << ',' << dtMin << ',' << std::chrono::duration<double>(std::chrono::steady_clock::now() - c0).count(); for (double b : h) f << ',' << b; f << '\n'; f.flush(); Random::SetEngine(rng);
  }
  return 0;
}
