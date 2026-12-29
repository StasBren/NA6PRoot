// Complete 10 GeV muons at the central wire of the NA60+ design cell, with and without ion/electron repulsion, read out at 200 ns.
// Input: muon_lib.cc. Same physics as na60_sc.cc (Garfield++ microscopic + 3D field of all free charge).
// Every ion is moved twice: (x,y,z) with the full field, (X,Y,Z) with the wire field alone. Same births, so the ion-drift comparison is exact.
// Observable: charge induced on the two cathode PLANES by ion + electron, thin-wire weighting potentials
//   w_U,L = A ln(r/a) +- (1 - a^2/r^2) v / (2 h),  A = 1/(2 L),  L = pi h/p - ln(2 sinh(pi a/p)).
// usage: na60_muon LIB FIRST N SEED OUT.csv KEEP SC(0/1) [CAP=15000] [DT_ns=0.05] [NZ=256]      (photon transport always on)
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
  if (argc < 8) return 1; const double K = 316.94;
  const char* g = std::getenv("GARFIELD_INSTALL"); if (!g || !std::ifstream(std::string(g) + "/share/Garfield/Data/Deexcitation/RateConstants_Ar_CO2.txt")) return 7;
  RandomEngineRoot rng(13739); Random::SetEngine(rng);
  MediumMagboltz gas; gas.SetComposition("ar", 70., "co2", 30.); gas.SetTemperature(293.15); gas.SetPressure(760.); gas.SetMaxElectronEnergy(200.); gas.Initialise(false); gas.EnableDeexcitation();
  std::vector<std::vector<std::array<double, 8>>> lib; { std::ifstream f(argv[1]); int i, last = -1; std::array<double, 8> a; while (f >> i) { for (auto& v : a) f >> v; if (i != last) { lib.emplace_back(); last = i; } lib.back().push_back(a); } } if (lib.empty()) return 2;
  const int first = std::stoi(argv[2]), nev = std::stoi(argv[3]); const long seed = std::stol(argv[4]); const std::string out = argv[5]; const double keep = std::stod(argv[6]); const bool sc = std::stoi(argv[7]), ph = true;
  const double CAP = argc > 8 ? std::stod(argv[8]) : 15000, DT = argc > 9 ? std::stod(argv[9]) : .05, mob = 1; const int NZ = argc > 10 ? std::stoi(argv[10]) : 256, NP = 72; const double DZ = 1280. / NZ;
  if (std::ifstream(out)) return 5; std::ofstream f(out); f << "muon,seed,keep,sc,electrons,ions,maxEsc_kVcm,dt_min,cpu,QU100,QL100,QU100n,QL100n,QU200,QL200,QU200n,QL200n,z200,z200n,zrms200,zrms200n,r200,r200n"; for (int b = 0; b < 72; ++b) f << ",h" << b; f << '\n';
  std::vector<std::pair<double, double>> mu; { std::ifstream m(std::string(getenv("MOBFILE"))); std::string l; while (std::getline(m, l)) { double a, b; if (std::sscanf(l.c_str(), "%lf %lf", &a, &b) == 2) mu.push_back({a, b}); } } if (mu.size() < 5) return 8;
  const double N0 = 2.6867774e19, N = 760. / 760 * 273.15 / 293.15 * N0;
  auto vion = [&](double E) { const double td = E / N * 1e17; size_t i = 1; while (i + 1 < mu.size() && mu[i].first < td) ++i; const double t = std::clamp((td - mu[i - 1].first) / (mu[i].first - mu[i - 1].first), 0., 1.); return mob * (mu[i - 1].second + t * (mu[i].second - mu[i - 1].second)) * N0 / N * E * 1e4 * 1e-9; };  // um/ns
  Wire w(K, RW, .15, &gas); Sensor s; s.AddComponent(&w); s.SetArea(-.15, -.15, -5, .15, .15, 5);
  ScField F(15., 1500, 96, NP, NZ, DZ);
  struct Ion { double x, y, z, w, X, Y, Z; }; const double pi = ScField::pi;
  for (int ev = 0; ev < nev; ++ev) {
    const long sd = seed + 1009L * (first + ev); RandomEngineRoot r(sd); Random::SetEngine(r); const auto c0 = std::chrono::steady_clock::now();
    struct El { double x, y, z, t, e, kx, ky, kz; size_t w; }; std::vector<El> wait, al; std::vector<Ion> ions; double wIon = 1, h[72] = {0}, tot = 0, npi = 0, maxE = 0;
    if (first + ev >= int(lib.size())) break; for (const auto& a : lib[first + ev]) { const double k = RSTART * .9999 / std::hypot(a[0], a[1]); wait.push_back({a[0] * k, a[1] * k, a[2], a[3], a[4], a[5], a[6], a[7], 1}); } const size_t nel = wait.size();
    std::sort(wait.begin(), wait.end(), [](const El& a, const El& b) { return a.t > b.t; }); const double tf = wait.back().t; double t = tf, dtNow = DT, tIon = tf, dtMin = DT; long steps = 0; std::vector<double> ne(F.q.size());
    F.on = false; w.sc = sc ? &F : nullptr;
    auto move = [&](double dt) { for (auto& p : ions) { double ex, ey, ez; F.field(p.x, p.y, p.z, ex, ey, ez); const double R2 = p.x * p.x + p.y * p.y; ex += K * 1e4 * p.x / R2; ey += K * 1e4 * p.y / R2; const double E = std::sqrt(ex * ex + ey * ey + ez * ez), v = vion(E) * dt / E; p.x += ex * v; p.y += ey * v; p.z += ez * v;
        const double R = std::hypot(p.X, p.Y), u = vion(K * 1e4 / R) * dt / R; p.X += p.X * u; p.Y += p.Y * u; } };
    auto refield = [&] { if (!sc || tot <= 2000) return; F.clear(); for (const auto& p : ions) F.add(p.x, p.y, p.z, p.w); F.solve(); };
    const double Lw = pi - std::log(2 * std::sinh(pi * .015 / 3)); double q100[4] = {0}, q200[4] = {0}; bool d100 = false;
    auto read = [&](double* q) { double W = 0; for (int i = 0; i < 4; ++i) q[i] = 0; for (const auto& p : ions) for (int m = 0; m < 2; ++m) { const double x = m ? p.X : p.x, y = m ? p.Y : p.y, R = std::hypot(x, y), l = std::log(std::max(1., R / 15.)) / (2 * Lw), d = (1 - 225. / (R * R)) * y / 6000.; q[2 * m] += p.w * (l + d); q[2 * m + 1] += p.w * (l - d); } for (const auto& p : ions) W += p.w; for (int i = 0; i < 4; ++i) q[i] *= tot / W; };
    while (!wait.empty() || !al.empty()) {
      if (al.empty() && wait.back().t > t + dtNow) { const double tn = wait.back().t; while (t < tn) { const double d = std::min(.5, tn - t); move(d); t += d; refield(); } tIon = t; }
      const double t1 = t + dtNow; dtMin = std::min(dtMin, dtNow); AvalancheMicroscopic av(&s); av.DisableAvalancheSizeLimit(); av.EnablePhotonTransport(ph); av.SetTimeWindow(0., t1);
      std::vector<std::array<double, 4>> last;
      av.SetUserHandlePhoton([&](double x, double y, double z, double tt, double, int type, int, Medium*, std::size_t pw) { last = {{x, y, z, tt}}; if (type == ToInt(PhotonCollisionType::Ionisation)) npi += pw; });
      av.SetUserHandleDeexcitation([&](double, double, double, double, int, Medium*, double, std::vector<Medium::Secondary>& sec) {
        std::vector<Medium::Secondary> o; for (const auto& p : sec) if (p.type != Particle::Electron || RndmUniform() < keep) o.push_back(p); sec.swap(o); });
      while (!wait.empty() && wait.back().t <= t1) { al.push_back(wait.back()); wait.pop_back(); }
      for (const auto& e : al) av.AddElectron(e.x, e.y, e.z, e.t, e.e, e.kx, e.ky, e.kz, e.w);
      av.ResumeAvalanche(); al.clear();
      for (const auto& e : av.GetElectrons()) if (e.status == StatusOutsideTimeWindow) { const auto& p = e.path.back(); al.push_back({p.x, p.y, p.z, p.t, p.energy, p.kx, p.ky, p.kz, e.weight}); }
      const double dI = t1 - tIon; if (dI >= .1) tIon = t1; if (dI >= .1) move(dI);
      for (const auto& q : av.GetIons()) { const auto& p = q.path.front(); ions.push_back({p.x * 1e4, p.y * 1e4, p.z * 1e4, double(q.weight), p.x * 1e4, p.y * 1e4, p.z * 1e4}); if (ions.back().w < wIon) { if (RndmUniform() * wIon < ions.back().w) ions.back().w = wIon; else ions.pop_back(); } h[int((std::atan2(p.y, p.x) / pi * 180 + 180) / 5) % 72] += q.weight; tot += q.weight; }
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
    if (tot < 0) { std::cerr << "event " << first + ev << " lost\n"; continue; }
    refield(); while (t < tf + 200 - 1e-9) { if (!d100 && t >= tf + 100 - 1e-9) { read(q100); d100 = true; } const double d = std::min(.5, (d100 ? tf + 200 : tf + 100) - t); move(d); t += d; refield(); } read(q200);
    double W = 0, z[2] = {0}, zz[2] = {0}, rr[2] = {0}; for (const auto& p : ions) { W += p.w; z[0] += p.w * p.z; z[1] += p.w * p.Z; zz[0] += p.w * p.z * p.z; zz[1] += p.w * p.Z * p.Z; rr[0] += p.w * std::hypot(p.x, p.y); rr[1] += p.w * std::hypot(p.X, p.Y); } for (int m = 0; m < 2; ++m) { z[m] /= W; zz[m] = std::sqrt(zz[m] / W - z[m] * z[m]); rr[m] /= W; }
    f << first + ev << ',' << sd << ',' << keep << ',' << sc << ',' << nel << ',' << tot << ',' << maxE / 1e3 << ',' << dtMin << ',' << std::chrono::duration<double>(std::chrono::steady_clock::now() - c0).count(); for (double q : q100) f << ',' << q; for (double q : q200) f << ',' << q; f << ',' << z[0] << ',' << z[1] << ',' << zz[0] << ',' << zz[1] << ',' << rr[0] << ',' << rr[1]; for (double b : h) f << ',' << b; f << '\n'; f.flush(); Random::SetEngine(rng);
  }
  return 0;
}
