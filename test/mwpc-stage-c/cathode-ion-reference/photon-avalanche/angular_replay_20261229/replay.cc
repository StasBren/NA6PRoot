// Angular replay: the UNCHANGED frozen central33 evaluator on modified cloud moments, integrated strip charges only.
// usage: replay KERNEL_DIR KERNEL_ID IN.bin OUT.bin
// IN : int32 nev; per event int32 n, base_U, base_V; n x 12 float64 (primary wire t_ns N_fC r_eff D_U D_V C1 S1 C2 S2 A)
// OUT: per event float64: usable, status, then for t = 100, 200, 500 ns and plane U, V: Q_ion, Q_electron, centroid (all strips, ion + prompt
//      electron, in strip labels), lead label, 3-strip centroid, 5-strip centroid. No threshold, noise or electronics.
#include "../../primary-lut/K2AStripEvaluatorCentral33Bounded.hh"
#include <cstdio>
#include <iostream>
int main(int, char** v) { try {
  const auto k = K2AStrip::KernelTable::Open(v[1], v[2], true, true); K2AStrip::Config c; c.model = "K2A"; c.half_strips = 5; c.window_ns = 500.; c.dt_ns = 10.; c.omit_abs_fC = .001; c.omit_rel = 1e-6;
  K2AStrip::Evaluator ev(*k, c); FILE* f = fopen(v[3], "rb"); FILE* o = fopen(v[4], "wbx"); if (!f || !o) throw std::runtime_error("file"); int nev; if (fread(&nev, 4, 1, f) != 1) throw std::runtime_error("header"); long bad = 0;
  for (int i = 0; i < nev; ++i) { int h[3]; if (fread(h, 4, 3, f) != 3) throw std::runtime_error("short"); std::vector<double> d(12 * h[0]); if (fread(d.data(), 8, d.size(), f) != d.size()) throw std::runtime_error("short");
    K2AInline::Event e; e.base_U = h[1]; e.base_V = h[2]; for (int j = 0; j < h[0]; ++j) { const double* x = &d[12 * j]; K2AInline::Cloud q; q.primary = int(x[0]); q.wire = int(x[1]); q.t_ns = x[2]; q.N_fC = x[3]; q.r_eff_um = x[4]; q.D_U_mm = x[5]; q.D_V_mm = x[6]; q.C1 = x[7]; q.S1 = x[8]; q.C2 = x[9]; q.S2 = x[10]; q.A = x[11]; e.clouds.push_back(q); }
    const auto r = ev.Evaluate(e); std::vector<double> out = {double(r.usable), double(r.status)}; if (!r.usable) { ++bad; out.resize(2 + 36, NAN); } else for (int T : {10, 20, 50}) for (const auto* p : {&r.U, &r.V}) { const size_t n = p->strips.size(); std::vector<double> q(n); double qi = 0, qe = 0, m = 0;
        for (size_t s = 0; s < n; ++s) { double a = 0, b = 0; for (int t = 0; t < T; ++t) { a += p->ion[s * r.nbins + t] * r.dt_ns; b += p->electron[s * r.nbins + t] * r.dt_ns; } qi += a; qe += b; q[s] = a + b; m += q[s] * p->strips[s]; }
        const size_t L = std::max_element(q.begin(), q.end()) - q.begin(); double w[2]; for (int z = 0; z < 2; ++z) { double A = 0, B = 0; for (size_t s = 0; s < n; ++s) if (std::abs(p->strips[s] - p->strips[L]) <= z + 1) { A += q[s] * p->strips[s]; B += q[s]; } w[z] = A / B; }
        for (double x : {qi, qe, m / (qi + qe), double(p->strips[L]), w[0], w[1]}) out.push_back(x); }
    fwrite(out.data(), 8, out.size(), o); }
  fclose(o); std::cout << nev << " events, not usable " << bad << ", kernel " << k->kernel_id << "\n"; } catch (const std::exception& e) { std::cerr << "ERROR " << e.what() << "\n"; return 2; } }
