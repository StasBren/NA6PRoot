// Reduce a vmm-sdat ROOT file to small text files. Reads only; the input is never changed.
// root -l -b -q 'reduce_run.C+O("input.root","outdir",70000)'
#include "TBranch.h"
#include "TFile.h"
#include "TKey.h"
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
static void listBranches(FILE* f, TObjArray* a, int depth) {
  for (int i = 0; i < a->GetEntriesFast(); ++i) {
    auto* b = (TBranch*)a->At(i);
    std::fprintf(f, "%*s%s  %s\n", 2 * depth, "", b->GetName(), b->GetTitle());
    listBranches(f, b->GetListOfBranches(), depth + 1);
  }
}
void reduce_run(const char* in, const char* out, long target = 70000) {
  TFile f(in, "READ");
  if (f.IsZombie()) { std::fprintf(stderr, "cannot open %s\n", in); std::exit(2); }
  const std::string o = std::string(out) + "/";
  FILE* inv = std::fopen((o + "inventory.txt").c_str(), "wx");
  if (!inv) { std::fprintf(stderr, "output exists\n"); std::exit(3); }
  std::fprintf(inv, "file %s\nbytes %lld\n", in, (long long)f.GetSize());
  TIter nk(f.GetListOfKeys());
  while (auto* k = (TKey*)nk()) {
    std::fprintf(inv, "key %s;%d  %s  %s\n", k->GetName(), k->GetCycle(), k->GetClassName(), k->GetTitle());
    if (std::string(k->GetClassName()) == "TTree") {
      auto* t = (TTree*)f.Get(k->GetName());
      std::fprintf(inv, "  entries %lld\n", (long long)t->GetEntries());
      listBranches(inv, t->GetListOfBranches(), 1);
    }
  }
  auto* t = (TTree*)f.Get("clusters_detector");
  if (!t) { std::fclose(inv); std::fprintf(stderr, "no clusters_detector tree, see inventory.txt\n"); std::exit(4); }
  const long long n = t->GetEntries();
  const double p = n > 0 ? std::min(1., double(target) / n) : 0;
  TTreeReader r(t);
  TTreeReaderValue<uint8_t> det(r, "det");
  TTreeReaderValue<uint16_t> s0(r, "size0"), s1(r, "size1"), a0(r, "adc0"), a1(r, "adc1");
  TTreeReaderValue<double> p0(r, "pos0"), p1(r, "pos1"), t0(r, "time0"), t1(r, "time1");
  TTreeReaderValue<std::vector<double>> v0(r, "adcs0"), v1(r, "adcs1");
  constexpr int NP = 256, W = 16;
  std::vector<long> map(NP * NP), perDet(256);
  std::vector<std::vector<long>> spec(3, std::vector<long>(131072 / W)), strip(2, std::vector<long>(1100)), size(2, std::vector<long>(65));
  TRandom3 rnd(96);
  FILE* sk = nullptr;
  int nf = 0;
  long inFile = 0, kept = 0, seen = 0, outside = 0;
  double tmin = 1e300, tmax = -1e300;
  while (r.Next()) {
    ++seen; ++perDet[*det];
    const double x = *p0, y = *p1;
    tmin = std::min(tmin, *t0); tmax = std::max(tmax, *t0);
    const int i = int(std::floor(x + .5)), j = int(std::floor(y + .5));
    if (i >= 0 && i < NP && j >= 0 && j < NP) ++map[i * NP + j]; else ++outside;
    ++spec[0][*a0 / W]; ++spec[1][*a1 / W]; ++spec[2][(int(*a0) + int(*a1)) / W];
    ++size[0][std::min<int>(*s0, 64)]; ++size[1][std::min<int>(*s1, 64)];
    for (double a : *v0) ++strip[0][std::max(0, std::min(1099, int(a)))];
    for (double a : *v1) ++strip[1][std::max(0, std::min(1099, int(a)))];
    if (rnd.Rndm() >= p) continue;
    if (!sk || inFile > 400000) {   // chunks small enough to be read remotely
      if (sk) std::fclose(sk);
      char nm[40]; std::snprintf(nm, sizeof nm, "clusters_%02d.csv", nf++);
      sk = std::fopen((o + nm).c_str(), "wx");
      if (!sk) std::exit(3);
      inFile = std::fprintf(sk, "det,pos0,pos1,size0,size1,adc0,adc1,dt_ns,strips0,strips1\n");
    }
    inFile += std::fprintf(sk, "%d,%.2f,%.2f,%d,%d,%d,%d,%.0f,", int(*det), x, y, int(*s0), int(*s1), int(*a0), int(*a1), *t1 - *t0);
    for (size_t q = 0; q < v0->size(); ++q) inFile += std::fprintf(sk, q ? " %.0f" : "%.0f", (*v0)[q]);
    inFile += std::fprintf(sk, ",");
    for (size_t q = 0; q < v1->size(); ++q) inFile += std::fprintf(sk, q ? " %.0f" : "%.0f", (*v1)[q]);
    inFile += std::fprintf(sk, "\n");
    ++kept;
  }
  if (sk) std::fclose(sk);
  const int st = r.GetEntryStatus();
  const bool ok = n > 0 && seen == n;
  std::fprintf(inv, "clusters read %ld of %lld, kept %ld (random, probability %.6g), outside map %ld\ntime0 range %.17g %.17g ns\nreader status %d -> %s\n",
               seen, n, kept, p, outside, tmin, tmax, st, ok ? "OK" : "INCOMPLETE");
  for (int d = 0; d < 256; ++d) if (perDet[d]) std::fprintf(inv, "det %d: %ld clusters\n", d, perDet[d]);
  std::fclose(inv);
  FILE* m = std::fopen((o + "hitmap.csv").c_str(), "wx");
  std::fprintf(m, "pos0,pos1,n\n");
  for (int i = 0; i < NP * NP; ++i) if (map[i]) std::fprintf(m, "%d,%d,%ld\n", i / NP, i % NP, map[i]);
  std::fclose(m);
  FILE* h = std::fopen((o + "spectra.csv").c_str(), "wx");
  std::fprintf(h, "kind,low_edge,n\n");   // complete tails, no overflow bin
  const char* nm[3] = {"adc0", "adc1", "sum"};
  for (int k = 0; k < 3; ++k) for (size_t i = 0; i < spec[k].size(); ++i) if (spec[k][i]) std::fprintf(h, "%s,%zu,%ld\n", nm[k], i * W, spec[k][i]);
  for (int k = 0; k < 2; ++k) {
    for (int i = 0; i < 1100; ++i) if (strip[k][i]) std::fprintf(h, "strip%d,%d,%ld\n", k, i, strip[k][i]);
    for (int i = 0; i < 65; ++i) if (size[k][i]) std::fprintf(h, "size%d,%d,%ld\n", k, i, size[k][i]);
  }
  std::fclose(h);
  std::printf("\n%s: %ld clusters read, %ld kept\n", ok ? "OK" : "INCOMPLETE", seen, kept);
  std::fflush(stdout);
  if (!ok) std::exit(5);
}
