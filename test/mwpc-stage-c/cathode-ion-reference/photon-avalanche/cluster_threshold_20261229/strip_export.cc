// Per-strip charges of the UNCHANGED frozen central33 evaluator (all primaries and wires already summed on each physical strip).
// usage: strip_export KERNEL_DIR KERNEL_ID IN.bin OUT.bin HALF_STRIPS OMIT_ABS_fC OMIT_REL
// IN : same format as angular_replay_20261229/replay.cc (int32 nev; per event int32 n, base_U, base_V; n x 12 float64)
// OUT: per event int32 usable, status, nU, nV; then for every U strip, then every V strip: int32 label, float32 ion[4], electron[4]
//      (signed integrals in fC from t = 0 to 50, 100, 200, 500 ns, rectangular), float32 peak of the nominal VMM3a response (Tp = 200 ns, fC-equivalent), float32 peak time (ns)
#include "../../primary-lut/K2AStripEvaluatorCentral33Bounded.hh"
#include <complex>
#include <cstdio>
#include <iostream>
// nominal VMM3a shaper (ATLAS coefficients, unit peak), integral of the impulse response from 0 to t
static double F(double t, double Tp) { if (t <= 0) return 0; const double x = 1.5 * t / Tp, n = Tp / (1.5 * 0.16824815448009262); const std::complex<double> l(-1.149, 0.786), a(-1.584, -0.230);
  return n * (1.584 * std::expm1(-1.263 * x) / -1.263 + std::real(a * (std::exp(l * x) - 1.) / l)); }
int main(int, char** v) { try {
  const auto k = K2AStrip::KernelTable::Open(v[1], v[2], true, true); K2AStrip::Config c; c.model = "K2A"; c.half_strips = atoi(v[5]); c.window_ns = 1000.; c.dt_ns = 10.; c.omit_abs_fC = atof(v[6]); c.omit_rel = atof(v[7]);
  K2AStrip::Evaluator ev(*k, c); FILE* f = fopen(v[3], "rb"); FILE* o = fopen(v[4], "wbx"); if (!f || !o) throw std::runtime_error("file"); int nev; if (fread(&nev, 4, 1, f) != 1) throw std::runtime_error("header"); long bad = 0;
  const int nb = 100, no = 200; std::vector<double> B(no + 1); for (int m = 0; m <= no; ++m) B[m] = (F(5. * m, 200.) - F(5. * m - 10., 200.)) / 10.;   // response at 5 ns steps to 1 fC spread over one 10 ns bin
  for (int i = 0; i < nev; ++i) { int h[3]; if (fread(h, 4, 3, f) != 3) throw std::runtime_error("short"); std::vector<double> d(12 * h[0]); if (fread(d.data(), 8, d.size(), f) != d.size()) throw std::runtime_error("short");
    K2AInline::Event e; e.base_U = h[1]; e.base_V = h[2]; for (int j = 0; j < h[0]; ++j) { const double* x = &d[12 * j]; K2AInline::Cloud q; q.primary = int(x[0]); q.wire = int(x[1]); q.t_ns = x[2]; q.N_fC = x[3]; q.r_eff_um = x[4]; q.D_U_mm = x[5]; q.D_V_mm = x[6]; q.C1 = x[7]; q.S1 = x[8]; q.C2 = x[9]; q.S2 = x[10]; q.A = x[11]; e.clouds.push_back(q); }
    const auto r = ev.Evaluate(e); int H[4] = {r.usable, int(r.status), r.usable ? int(r.U.strips.size()) : 0, r.usable ? int(r.V.strips.size()) : 0}; if (!r.usable) ++bad; fwrite(H, 4, 4, o); if (!r.usable) continue;
    for (const auto* p : {&r.U, &r.V}) for (size_t s = 0; s < p->strips.size(); ++s) { const int lab = p->strips[s]; float z[10] = {0}; double a = 0, b = 0; std::vector<double> q(nb); const int T[4] = {5, 10, 20, 50}; int w = 0;
        for (int t = 0; t < nb; ++t) { const double i0 = p->ion[s * r.nbins + t] * r.dt_ns, e0 = p->electron[s * r.nbins + t] * r.dt_ns; a += i0; b += e0; q[t] = i0 + e0; if (w < 4 && t + 1 == T[w]) { z[w] = a; z[4 + w] = b; ++w; } }
        double best = -1e300; int bm = 0; for (int m = 1; m <= no; ++m) { double y = 0; for (int t = 0; t < nb && 2 * t < m; ++t) y += q[t] * B[m - 2 * t]; if (y > best) { best = y; bm = m; } } z[8] = best; z[9] = 5 * bm; fwrite(&lab, 4, 1, o); fwrite(z, 4, 10, o); } }
  fclose(o); std::cout << nev << " events, not usable " << bad << ", kernel " << k->kernel_id << "\n"; } catch (const std::exception& e) { std::cerr << "ERROR " << e.what() << "\n"; return 2; } }
