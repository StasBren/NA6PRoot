// Per-primary avalanche records for the 2100 V primary LUT (pure C++17, no ROOT; unit-tested synthetically).
//
// One archived Heed primary electron = one joint sample of "electron transport + avalanche" given its start point.
// This header turns (primaries, ion births, muon frame) into one row per (primary, cloud), plus one row with
// n_clouds = 0 for a primary that produced no ions (attached / lost). Every cloud quantity comes from
// BirthMoments::Compute UNCHANGED (the code that made the K2A inputs that were validated against S0); this file only adds
// what relates a cloud to its primary's start:
//   k0      = rint(u0_mm / 3)              start wire (nearest anode to the primary start, same rule as the cloud wire)
//   du0_mm  = u0_mm - 3 k0, v0_mm          start position relative to the start wire
//   dk      = cloud wire - k0
//   dw_mm   = 10 (wbar_cm - w0_cm)         wbar = charge-weighted mean ion w of the cloud (same weights q as Compute)
//   delay_ns= cloud t_ns - t0_ns           t_ns = T1 (primary's weight-mean birth time), t0 = Heed primary creation time
// Consistency enforced: D_U_mm(Compute) == 10 (wbar + w_in - tan * patch_shift - pitch * base_U) within 1e-9 mm, and
// the summed weight per primary equals its exact ion count. Units: cm in, mm/ns/fC/um out (as BirthMoments).
#pragma once
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <map>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

#include "BirthMoments.hh"

namespace PrimaryRecords {
constexpr const char* kVersion = "primary-records v1";

struct Primary {
  int index = 0, cluster = -1;
  double u_cm = 0, v_cm = 0, w_cm = 0, t_ns = 0;   // u_patch_cm, v_absolute_cm, w_relative_cm, t_primary_ns
  long long n_exact = 0, collected = 0;           // ion_births_exact, collected_electrons
};

struct Row {
  int primary = 0, cluster = -1, n_clouds = 0, cloud_rank = -1, k0 = 0;
  double u0_mm = 0, du0_mm = 0, v0_mm = 0, w0_mm = 0, t0_ns = 0;
  long long n_exact = 0, collected = 0;
  // cloud part (NaN / 0 when n_clouds == 0)
  int wire = 0, dk = 0;
  double dw_mm = NAN, delay_ns = NAN, t_ns = NAN, N_fC = 0, r_eff_um = NAN, D_U_mm = NAN, D_V_mm = NAN;
  double C1 = NAN, S1 = NAN, C2 = NAN, S2 = NAN, A = NAN, min_clearance_um = NAN, t_rms_ns = NAN, t_raw_rms_ns = NAN;
  long long rows = 0;
};

struct Output { std::vector<Row> rows; BirthMoments::Result moments; };

inline int StartWire(double u_mm) { return int(std::nearbyint(u_mm / 3)); }   // numpy rint, as BirthMoments

inline Output Build(const std::vector<Primary>& prims, const std::vector<BirthMoments::Birth>& births,
                    const BirthMoments::Frame& f, const BirthMoments::StripGeometry& g = BirthMoments::StripGeometry{}) {
  using BirthMoments::Require;
  Output out;
  out.moments = BirthMoments::Compute(births, f, g);
  const auto& res = out.moments;
  // charge-weighted mean w per (primary, wire) with exactly the weights and grouping of Compute
  std::map<std::pair<int, int>, std::pair<double, double>> wsum;   // -> (sum q w, sum q)
  std::map<int, double> wtot;                                      // primary -> sum of weights (census check)
  for (const auto& b : births) {
    const double u = 10 * b.u_cm;
    const int k = int(std::nearbyint(u / 3));
    const double q = b.weight * BirthMoments::kEfC;
    auto& a = wsum[{b.primary, k}];
    a.first += q * b.w_cm; a.second += q;
    wtot[b.primary] += b.weight;
  }
  std::map<int, const Primary*> byIndex;
  for (const auto& p : prims) {
    Require(byIndex.emplace(p.index, &p).second, "duplicate primary index");
    Require(std::isfinite(p.u_cm) && std::isfinite(p.v_cm) && std::isfinite(p.w_cm) && std::isfinite(p.t_ns),
            "non-finite primary start");
    const auto it = wtot.find(p.index);
    const double w = it == wtot.end() ? 0. : it->second;
    Require(std::abs(w - double(p.n_exact)) <= 1e-6 * std::max(1., double(p.n_exact)),
            "summed ion weight of a primary differs from its exact ion count");
  }
  for (const auto& [pi, w] : wtot) Require(byIndex.count(pi) == 1, "ion births of an unknown primary");
  std::map<int, std::vector<const BirthMoments::Cloud*>> cl;
  for (const auto& c : res.clouds) cl[c.primary].push_back(&c);
  const double wIn = .1 * f.w_in_mm;
  for (const auto& p : prims) {
    Row base;
    base.primary = p.index; base.cluster = p.cluster;
    base.u0_mm = 10 * p.u_cm; base.v0_mm = 10 * p.v_cm; base.w0_mm = 10 * p.w_cm; base.t0_ns = p.t_ns;
    base.k0 = StartWire(base.u0_mm); base.du0_mm = base.u0_mm - 3 * base.k0;
    base.n_exact = p.n_exact; base.collected = p.collected;
    auto it = cl.find(p.index);
    if (it == cl.end()) { base.n_clouds = 0; out.rows.push_back(base); continue; }
    auto v = it->second;
    std::stable_sort(v.begin(), v.end(), [](const BirthMoments::Cloud* a, const BirthMoments::Cloud* b) { return a->N_fC > b->N_fC; });
    for (std::size_t r = 0; r < v.size(); ++r) {
      const auto& c = *v[r];
      Row row = base;
      row.n_clouds = int(v.size()); row.cloud_rank = int(r);
      row.wire = c.wire; row.dk = c.wire - base.k0;
      const auto& a = wsum.at({c.primary, c.wire});
      const double wbar = a.first / a.second;
      row.dw_mm = 10 * (wbar - p.w_cm);
      const double dU = 10. * (wbar + wIn - g.stereo_tan * f.patch_shift_cm - g.pitch_cm * res.base_U);
      const double dV = 10. * (wbar + wIn + g.stereo_tan * f.patch_shift_cm - g.pitch_cm * res.base_V);
      Require(std::abs(dU - c.D_U_mm) < 1e-9 && std::abs(dV - c.D_V_mm) < 1e-9, "strip-frame reconstruction of D_U/D_V failed");
      row.t_ns = c.t_ns; row.delay_ns = c.t_ns - p.t_ns; row.N_fC = c.N_fC; row.r_eff_um = c.r_eff_um;
      row.D_U_mm = c.D_U_mm; row.D_V_mm = c.D_V_mm;
      row.C1 = c.C1; row.S1 = c.S1; row.C2 = c.C2; row.S2 = c.S2; row.A = c.A;
      row.min_clearance_um = c.min_clearance_um; row.t_rms_ns = c.t_rms_ns; row.t_raw_rms_ns = c.t_raw_rms_ns; row.rows = c.rows;
      out.rows.push_back(row);
    }
  }
  return out;
}

inline const char* Header() {
  return "primary,cluster,n_clouds,cloud_rank,k0,u0_mm,du0_mm,v0_mm,w0_mm,t0_ns,n_exact,collected,"
         "wire,dk,dw_mm,delay_ns,t_ns,N_fC,r_eff_um,D_U_mm,D_V_mm,C1,S1,C2,S2,A,min_clearance_um,t_rms_ns,t_raw_rms_ns,rows";
}

inline void Write(std::ostream& o, const Output& out) {
  o << std::setprecision(17) << Header() << "\n";
  for (const auto& r : out.rows)
    o << r.primary << ',' << r.cluster << ',' << r.n_clouds << ',' << r.cloud_rank << ',' << r.k0 << ',' << r.u0_mm << ','
      << r.du0_mm << ',' << r.v0_mm << ',' << r.w0_mm << ',' << r.t0_ns << ',' << r.n_exact << ',' << r.collected << ','
      << r.wire << ',' << r.dk << ',' << r.dw_mm << ',' << r.delay_ns << ',' << r.t_ns << ',' << r.N_fC << ',' << r.r_eff_um << ','
      << r.D_U_mm << ',' << r.D_V_mm << ',' << r.C1 << ',' << r.S1 << ',' << r.C2 << ',' << r.S2 << ',' << r.A << ','
      << r.min_clearance_um << ',' << r.t_rms_ns << ',' << r.t_raw_rms_ns << ',' << r.rows << '\n';
}
}  // namespace PrimaryRecords
