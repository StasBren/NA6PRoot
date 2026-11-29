// SYNTHETIC unit test of PrimaryRecords.hh (no ROOT): hand-made primaries and births, not physics.
//   g++ -std=c++17 -O2 -I.. -I../../spatial-ablation primary_records_t0.cc -o t0 && ./t0
#include <cassert>
#include <cmath>
#include <iostream>
#include <sstream>

#include "PrimaryRecords.hh"

namespace {
int fails = 0;
void Check(bool ok, const char* what) {
  std::cout << (ok ? "PASS " : "FAIL ") << what << "\n";
  if (!ok) ++fails;
}
bool Near(double a, double b, double tol = 1e-12) { return std::abs(a - b) <= tol * std::max(1., std::abs(b)); }
}  // namespace

int main() {
  const BirthMoments::Frame fr{16.2, 161.85436248799999, -332.79998779300001};
  std::vector<PrimaryRecords::Primary> prims(4);
  // primary 0: starts above wire 0, cloud on wire 0 (two ions on top)
  prims[0] = {0, 0, .03, .08, .5, 2.0, 30, 31};
  // primary 1: starts near the middle between wires 0 and 1 (u0 = 1.45 mm -> k0 = 0), collected on wire 1
  prims[1] = {1, 1, .145, -.05, .52, 3.0, 20, 21};
  // primary 2: no ions (attached)
  prims[2] = {2, 1, -.1, .2, .4, 4.0, 0, 0};
  // primary 3: split over wire 0 (mostly) and wire -1 (a little)
  prims[3] = {3, 2, -.15, .01, .45, 5.0, 12, 12};
  std::vector<BirthMoments::Birth> b;
  auto ion = [&](int p, double u_mm, double v_mm, double w_cm, double t, double wt) { b.push_back({p, .1 * u_mm, .1 * v_mm, w_cm, t, wt}); };
  ion(0, 0.005, 0.017, .51, 40.0, 10); ion(0, -0.004, 0.0175, .50, 40.1, 20);
  ion(1, 3.0 - 0.017, 0.002, .53, 61.0, 20);
  ion(3, 0.0, -0.018, .44, 30.0, 10); ion(3, -3.0 + 0.017, 0.001, .46, 31.0, 2);
  const auto out = PrimaryRecords::Build(prims, b, fr);
  Check(out.rows.size() == 5, "one row per (primary, cloud) plus one row for the ion-less primary");
  const auto& r0 = out.rows[0];
  Check(r0.primary == 0 && r0.n_clouds == 1 && r0.k0 == 0 && r0.dk == 0, "primary 0: start wire 0, cloud on wire 0");
  Check(Near(r0.u0_mm, .3) && Near(r0.du0_mm, .3) && Near(r0.v0_mm, .8) && Near(r0.w0_mm, 5.0), "start position in mm, relative to start wire");
  Check(Near(r0.dw_mm, 10 * ((10 * .51 + 20 * .50) / 30 - .5)), "dw = 10 (charge-weighted ion w - w0)");
  Check(Near(r0.delay_ns, (10 * 40.0 + 20 * 40.1) / 30 - 2.0), "delay = T1 - t0");
  const auto& r1 = out.rows[1];
  Check(r1.k0 == 0 && r1.wire == 1 && r1.dk == 1, "primary 1: starts nearer wire 0, collected on wire 1 (dk = +1)");
  const auto& r2 = out.rows[2];
  Check(r2.primary == 2 && r2.n_clouds == 0 && r2.cloud_rank == -1 && std::isnan(r2.dw_mm) && r2.N_fC == 0, "ion-less primary kept, n_clouds = 0");
  const auto& r3a = out.rows[3]; const auto& r3b = out.rows[4];
  Check(r3a.n_clouds == 2 && r3a.cloud_rank == 0 && r3a.wire == 0 && r3b.cloud_rank == 1 && r3b.wire == -1 && r3a.N_fC > r3b.N_fC,
        "two-wire primary: two rows, dominant cloud first");
  Check(Near(r3a.delay_ns, r3b.delay_ns), "both clouds of a primary share T1");
  // the event moments are exactly BirthMoments::Compute
  const auto ref = BirthMoments::Compute(b, fr);
  std::ostringstream s1, s2; BirthMoments::Write(s1, ref); BirthMoments::Write(s2, out.moments);
  Check(s1.str() == s2.str(), "event moments identical to BirthMoments::Compute");
  // census mismatch and unknown primary are refused
  auto bad = prims; bad[0].n_exact = 31;
  bool threw = false; try { PrimaryRecords::Build(bad, b, fr); } catch (const std::exception&) { threw = true; }
  Check(threw, "census mismatch (sum of weights != n_exact) refused");
  auto b2 = b; b2.push_back({9, 0, .002, .5, 1, 1});
  threw = false; try { PrimaryRecords::Build(prims, b2, fr); } catch (const std::exception&) { threw = true; }
  Check(threw, "ion birth of an unknown primary refused");
  std::ostringstream s3; PrimaryRecords::Write(s3, out);
  Check(s3.str().rfind(PrimaryRecords::Header(), 0) == 0, "CSV header");
  std::cout << (fails ? "FAIL" : "PASS") << " primary_records_t0 (" << fails << " failures)\n";
  return fails ? 1 : 0;
}
