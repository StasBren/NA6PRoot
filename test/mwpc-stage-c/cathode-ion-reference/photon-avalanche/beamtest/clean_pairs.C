// Second pass over a vmm-sdat file: which x-y pairs are unambiguous?
// clusters_detector holds every x-y combination inside the time window, so most entries are accidental in a busy beam.
// A pair is "unique" here if its plane-0 cluster and its plane-1 cluster each occur in exactly one pair.
// Reads only; writes text files. root -l -b -q 'clean_pairs.C+O("input.root","outdir",70000)'
#include "TFile.h"
#include "TRandom3.h"
#include "TTree.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>
static bool box0(double p) { return p > 115 && p < 250; }   // area used by K. Borisova, slide 2 of 13 Sep 2026
static bool box1(double p) { return p > 140 && p < 185; }
static void bump(std::vector<unsigned short>& v, size_t i) { if (i >= v.size()) v.resize(std::max(i + 1, 2 * v.size())); if (v[i] < 65535) ++v[i]; }
void clean_pairs(const char* in, const char* out, long target = 70000) {
  TFile f(in, "READ");
  if (f.IsZombie()) { std::fprintf(stderr, "cannot open %s\n", in); std::exit(2); }
  const std::string o = std::string(out) + "/";
  FILE* inv = std::fopen((o + "clean_summary.txt").c_str(), "wx");
  FILE* h = std::fopen((o + "clean_spectra.csv").c_str(), "wx");
  if (!inv || !h) { std::fprintf(stderr, "output exists\n"); std::exit(3); }
  std::fprintf(h, "kind,low_edge,n\n");
  constexpr int W = 16; constexpr size_t NB = 131072 / W;
  auto dump = [&](const char* k, const std::vector<long>& v, int w) { for (size_t i = 0; i < v.size(); ++i) if (v[i]) std::fprintf(h, "%s,%zu,%ld\n", k, i * w, v[i]); };
  bool ok = true;
  // --- 1. single-plane clusters: no pairing involved
  auto* tp = (TTree*)f.Get("clusters_plane"); auto* td = (TTree*)f.Get("clusters_detector");
  if (!tp || !td) { std::fprintf(stderr, "trees missing\n"); std::exit(4); }
  {
    TTreeReader r(tp);
    TTreeReaderValue<uint8_t> pl(r, "plane"); TTreeReaderValue<uint16_t> sz(r, "size"), adc(r, "adc"); TTreeReaderValue<double> pos(r, "pos");
    std::vector<std::vector<long>> all(2, std::vector<long>(NB)), box(2, std::vector<long>(NB)), size(2, std::vector<long>(65)); long np[3] = {0, 0, 0}, n = 0;
    while (r.Next()) {
      ++n; const int p = *pl; if (p > 1) { ++np[2]; continue; } ++np[p];
      ++all[p][*adc / W]; if (p ? box1(*pos) : box0(*pos)) { ++box[p][*adc / W]; ++size[p][std::min<int>(*sz, 64)]; }
    }
    ok = ok && n == tp->GetEntries();
    std::fprintf(inv, "plane clusters: %ld (plane 0 %ld, plane 1 %ld, other %ld)\n", n, np[0], np[1], np[2]);
    for (int p = 0; p < 2; ++p) { char k[32]; std::snprintf(k, 32, "plane%d_all", p); dump(k, all[p], W); std::snprintf(k, 32, "plane%d_box", p); dump(k, box[p], W); std::snprintf(k, 32, "plane%d_box_size", p); dump(k, size[p], 1); }
  }
  // --- 2. how often is each plane cluster used?
  std::vector<unsigned short> c0(1 << 23), c1(1 << 23); long n = 0;
  { TTreeReader r(td); TTreeReaderValue<uint32_t> i0(r, "id0"), i1(r, "id1"); while (r.Next()) { ++n; bump(c0, *i0); bump(c1, *i1); } ok = ok && n == td->GetEntries(); }
  long u0 = 0, u1 = 0; std::vector<long> m0(201), m1(201);
  for (auto c : c0) if (c) { ++u0; ++m0[std::min<int>(c, 200)]; }
  for (auto c : c1) if (c) { ++u1; ++m1[std::min<int>(c, 200)]; }
  dump("pairs_per_plane0_cluster", m0, 1); dump("pairs_per_plane1_cluster", m1, 1);
  std::fprintf(inv, "pairs: %ld; distinct plane-0 clusters used %ld, plane-1 %ld; at most %.4f of the pairs can be true\n", n, u0, u1, n ? double(std::min(u0, u1)) / n : 0.);
  // --- 3. unique pairs
  TTreeReader r(td);
  TTreeReaderValue<uint32_t> i0(r, "id0"), i1(r, "id1"); TTreeReaderValue<uint16_t> s0(r, "size0"), s1(r, "size1"), a0(r, "adc0"), a1(r, "adc1");
  TTreeReaderValue<double> p0(r, "pos0"), p1(r, "pos1"), t0(r, "time0"), t1(r, "time1"); TTreeReaderValue<std::vector<double>> v0(r, "adcs0"), v1(r, "adcs1");
  std::vector<long> sum(NB), sumb(NB), allb(NB), as(201), asb(201); long nu = 0, nb = 0, nall = 0, kept = 0, inFile = 0; int nf = 0;
  long expect = 0; { TTreeReader q(td); TTreeReaderValue<uint32_t> a(q, "id0"), b(q, "id1"); while (q.Next()) expect += c0[*a] == 1 && c1[*b] == 1; }
  const double p = expect ? std::min(1., double(target) / expect) : 0.; TRandom3 rnd(97); FILE* sk = nullptr;
  while (r.Next()) {
    const int S = int(*a0) + int(*a1); const bool b = box0(*p0) && box1(*p1); if (b) { ++allb[S / W]; ++nall; }
    if (c0[*i0] != 1 || c1[*i1] != 1) continue;
    ++nu; ++sum[S / W]; const int k = S ? int(std::lround(100. * (double(*a0) - double(*a1)) / S)) + 100 : 100; ++as[k]; if (b) { ++nb; ++sumb[S / W]; ++asb[k]; }
    if (rnd.Rndm() >= p) continue;
    if (!sk || inFile > 400000) {
      if (sk) std::fclose(sk);
      char nm[40]; std::snprintf(nm, sizeof nm, "unique_%02d.csv", nf++); sk = std::fopen((o + nm).c_str(), "wx"); if (!sk) std::exit(3);
      inFile = std::fprintf(sk, "pos0,pos1,size0,size1,adc0,adc1,dt_ns,strips0,strips1\n");
    }
    inFile += std::fprintf(sk, "%.2f,%.2f,%d,%d,%d,%d,%.0f,", *p0, *p1, int(*s0), int(*s1), int(*a0), int(*a1), *t1 - *t0);
    for (size_t q = 0; q < v0->size(); ++q) inFile += std::fprintf(sk, q ? " %.0f" : "%.0f", (*v0)[q]);
    inFile += std::fprintf(sk, ",");
    for (size_t q = 0; q < v1->size(); ++q) inFile += std::fprintf(sk, q ? " %.0f" : "%.0f", (*v1)[q]);
    inFile += std::fprintf(sk, "\n"); ++kept;
  }
  if (sk) std::fclose(sk);
  ok = ok && nu == expect;
  dump("sum_unique_all", sum, W); dump("sum_unique_box", sumb, W); dump("sum_allpairs_box", allb, W);
  dump("asym100plus100_unique_all", as, 1); dump("asym100plus100_unique_box", asb, 1);
  std::fprintf(inv, "unique pairs: %ld, in the box %ld (all pairs in the box %ld); written %ld\n%s\n", nu, nb, nall, kept, ok ? "OK" : "INCOMPLETE");
  std::fclose(inv); std::fclose(h);
  std::printf("\n%s: %ld pairs, %ld unique, %ld written\n", ok ? "OK" : "INCOMPLETE", n, nu, kept); std::fflush(stdout);
  if (!ok) std::exit(5);
}
