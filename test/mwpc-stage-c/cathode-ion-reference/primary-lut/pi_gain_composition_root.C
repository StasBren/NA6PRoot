// NA60+ 2100 V: how the avalanche ion charge per muon is built from the number of Heed primary electrons and the
// single-electron Garfield++ gain. Reads an EXISTING mip_chain_c33.py analysis directory (CSV only: no Geant4, Heed,
// Garfield++, K2A or archive access). PNG per figure plus one ROOT file with every drawn object (no PDF).
//
//   root -l -b -q 'pi_gain_composition_root.C("ANALYSIS_DIR","NEW_OUT_DIR")'
//
// Inputs (written by mip_chain_c33.py analyze):
//   mip_events.csv     per muon: electrons (Heed primary electrons N), ion_charge_fC (avalanche ion charge Q)
//   electron_gain.csv  per primary electron: ions (Garfield++ avalanche ions, zeros included)
// Per muon Q = e (g_1 + ... + g_N): a SUM of N single-electron gains, i.e. N times the muon's mean gain <g>.
// Figures (numbering continues pi_waveform_atlas_root.C 11-26):
//   27  mean avalanche ions per primary electron, per muon (<g> = Q / (e N)), measured and resampled
//   28  <g> / (overall mean gain) versus N, with the independent-gain expectation +-(RMS_g / mean_g) / sqrt(N)
//   29  avalanche ion charge per muon: measured, N x mean gain (no gain fluctuation), and N from Heed with gains drawn
//       independently from the pooled single-electron distribution (resampling, fixed seed)
// The resampling keeps each muon's own N and draws its gains with replacement from all 51,550 measured avalanches:
// it tests whether independent gains plus the Heed electron count reproduce the measured charge distribution.
// Arithmetic mean and RMS (about the mean) only.
#include <TCanvas.h>
#include <TFile.h>
#include <TGaxis.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TNamed.h>
#include <TRandom3.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace PIGainComp {
const char* kSubtitle = "MWPC | +2100 V | Ar/CO_{2} (70:30) | B = 0";
const double kE_fC = 1.602176634e-4;   // elementary charge in fC
const int kReplicas = 20;              // resampled copies of the 977-muon sample (histograms scaled by 1/kReplicas)
const unsigned kSeed = 20261205;

std::vector<std::string> CsvFields(const std::string& s) {
  std::vector<std::string> cells;
  std::string cur;
  bool quoted = false;
  for (std::size_t i = 0; i < s.size(); ++i) {
    const char c = s[i];
    if (c == '"') {
      if (quoted && i + 1 < s.size() && s[i + 1] == '"') { cur.push_back('"'); ++i; }
      else quoted = !quoted;
    } else if (c == ',' && !quoted) { cells.push_back(cur); cur.clear(); }
    else cur.push_back(c);
  }
  if (quoted) throw std::runtime_error("Unclosed quote in CSV row");
  cells.push_back(cur);
  return cells;
}

struct Csv {
  std::string file;
  std::map<std::string, std::size_t> index;
  std::vector<std::vector<std::string>> rows;
  explicit Csv(const std::string& path) : file(path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Cannot open input CSV: " + path);
    std::string line;
    if (!std::getline(in, line)) throw std::runtime_error("Empty CSV: " + path);
    if (!line.empty() && line.back() == '\r') line.pop_back();
    const auto h = CsvFields(line);
    for (std::size_t k = 0; k < h.size(); ++k)
      if (!index.emplace(h[k], k).second) throw std::runtime_error("Duplicate column " + h[k] + " in " + path);
    while (std::getline(in, line)) {
      if (!line.empty() && line.back() == '\r') line.pop_back();
      if (line.empty()) continue;
      auto f = CsvFields(line);
      if (f.size() != h.size()) throw std::runtime_error(path + ": column count mismatch");
      rows.push_back(f);
    }
  }
  double D(std::size_t r, const std::string& c) const {
    auto it = index.find(c);
    if (it == index.end()) throw std::runtime_error(file + " missing column " + c);
    const std::string& v = rows.at(r).at(it->second);
    std::size_t done = 0;
    double d = 0.;
    try { d = std::stod(v, &done); } catch (...) { done = 0; }
    if (v.empty() || done != v.size() || !std::isfinite(d))
      throw std::runtime_error(file + " row " + std::to_string(r + 2) + ": invalid " + c + "='" + v + "'");
    return d;
  }
  std::size_t N() const { return rows.size(); }
};

double Mean(const std::vector<double>& x) {
  if (x.empty()) throw std::runtime_error("Mean of empty data");
  return std::accumulate(x.begin(), x.end(), 0.0) / x.size();
}
double Rms(const std::vector<double>& x) {
  const double m = Mean(x);
  double v = 0.;
  for (double z : x) v += (z - m) * (z - m);
  return std::sqrt(v / x.size());
}
double Quantile(std::vector<double> x, double p) {
  if (x.empty()) throw std::runtime_error("Empty data for display range");
  std::sort(x.begin(), x.end());
  const double pos = p * (x.size() - 1), fr = pos - std::floor(pos);
  const std::size_t i = static_cast<std::size_t>(std::floor(pos));
  return x[i] * (1. - fr) + x[std::min(i + 1, x.size() - 1)] * fr;
}

void Style() {
  gROOT->SetBatch(kTRUE);
  gStyle->SetOptTitle(0); gStyle->SetOptStat(0); gStyle->SetOptFit(0);
  gStyle->SetCanvasColor(kWhite); gStyle->SetPadColor(kWhite); gStyle->SetFrameFillColor(kWhite);
  gStyle->SetFrameBorderMode(0); gStyle->SetPadBorderMode(0);
  gStyle->SetLineWidth(2); gStyle->SetHistLineWidth(3);
  gStyle->SetPadTickX(1); gStyle->SetPadTickY(1);
  gStyle->SetTitleFont(42, "XYZ"); gStyle->SetLabelFont(42, "XYZ");
  gStyle->SetTitleSize(.047, "XYZ"); gStyle->SetLabelSize(.042, "XYZ");
  gStyle->SetTitleOffset(1.35, "Y"); gStyle->SetTitleOffset(1.14, "X");
  gStyle->SetEndErrorSize(0);
  TGaxis::SetMaxDigits(4);
}
void CanvasStyle(TCanvas& c) {
  c.SetFillColor(kWhite);
  c.SetLeftMargin(.15); c.SetRightMargin(.055); c.SetTopMargin(.075); c.SetBottomMargin(.135);
  c.SetTicks(1, 1); c.SetGrid(0, 0);
}
void Header(const std::string& line) {
  TLatex h;
  h.SetNDC(); h.SetTextColor(kBlack);
  h.SetTextFont(62); h.SetTextSize(.043); h.DrawLatex(.19, .89, "NA60+");
  h.SetTextFont(42); h.SetTextSize(.038); h.DrawLatex(.338, .89, "Simulation");
  h.SetTextSize(.029); h.DrawLatex(.19, .847, kSubtitle);
  h.SetTextSize(.027); h.DrawLatex(.19, .808, line.c_str());
}
void Save(TCanvas& c, const std::string& dir, const std::string& stem) {
  c.RedrawAxis();
  c.SaveAs((dir + "/" + stem + ".png").c_str());
}
TLegend* Legend(double x1, double y1, double x2, double y2, double size = .028) {
  auto* l = new TLegend(x1, y1, x2, y2);
  l->SetBorderSize(0); l->SetFillStyle(0); l->SetTextFont(42); l->SetTextSize(size);
  return l;
}
void Note(double x, double y, const std::string& s, double size = .027, int color = kBlack) {
  TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(size); a.SetTextColor(color);
  a.DrawLatex(x, y, s.c_str());
}
std::unique_ptr<TH1D> Hist(const std::string& name, double lo, double hi, int nb, int color, int style,
                           const std::string& xt, const std::string& yt) {
  auto h = std::unique_ptr<TH1D>(new TH1D(name.c_str(), "", nb, lo, hi));
  h->SetDirectory(nullptr); h->Sumw2();
  h->SetLineColor(color); h->SetLineWidth(3); h->SetLineStyle(style); h->SetFillStyle(0);
  h->GetXaxis()->SetTitle(xt.c_str()); h->GetYaxis()->SetTitle(yt.c_str());
  h->GetXaxis()->SetNdivisions(510); h->GetYaxis()->SetNdivisions(505);
  return h;
}
void Fill(TH1D& h, const std::vector<double>& x, double w = 1.) { for (double z : x) h.Fill(z, w); }
}  // namespace PIGainComp

void pi_gain_composition_root(const char* analysis_dir, const char* outdir) {
  using namespace PIGainComp;
  const std::string in(analysis_dir), out(outdir);
  if (gSystem->AccessPathName(out.c_str())) throw std::runtime_error("Output directory does not exist: " + out);
  if (!gSystem->AccessPathName((out + "/gain_composition.root").c_str()))
    throw std::runtime_error("Existing ROOT output: refusing to overwrite " + out + "/gain_composition.root");
  Style();

  // ---- inputs
  Csv ev(in + "/mip_events.csv");
  Csv eg(in + "/electron_gain.csv");
  std::vector<double> nE, q, g, nG;       // per muon: N, Q [fC]; <g> = Q/(e N) and its N, for muons with N >= 1
  std::vector<int> nInt;
  long long nSum = 0;
  std::size_t noElectron = 0;
  for (std::size_t r = 0; r < ev.N(); ++r) {
    const double n = ev.D(r, "electrons"), Q = ev.D(r, "ion_charge_fC");
    if (n < 0. || std::abs(n - std::round(n)) > 1e-9)
      throw std::runtime_error("mip_events.csv row " + std::to_string(r + 2) + ": electrons must be a non-negative integer");
    if (n < .5 && Q != 0.)
      throw std::runtime_error("mip_events.csv row " + std::to_string(r + 2) + ": ion charge without primary electrons");
    nE.push_back(n); q.push_back(Q); nInt.push_back(static_cast<int>(std::lround(n)));
    if (nInt.back() > 0) { g.push_back(Q / (kE_fC * n) / 1000.); nG.push_back(n); }
    else ++noElectron;
    nSum += nInt.back();
  }
  if (noElectron) std::cout << "Muons without Heed electrons (kept in figure 29 at Q = 0, not in 27-28): " << noElectron << "\n";
  std::vector<double> pool;               // single-electron gains, ions (zeros included)
  for (std::size_t r = 0; r < eg.N(); ++r) pool.push_back(eg.D(r, "ions"));
  if (static_cast<long long>(pool.size()) != nSum)
    throw std::runtime_error("electron_gain.csv has " + std::to_string(pool.size()) + " electrons but mip_events.csv sums to " +
                             std::to_string(nSum) + ": not the same analysis");
  const double gm = Mean(pool), gs = Rms(pool);          // single electron, zeros included [ions]
  const double qe = gm * kE_fC, qs = gs * kE_fC;         // single electron [fC]
  std::size_t zeros = 0; for (double z : pool) if (z <= 0.) ++zeros;
  const double nm = Mean(nE), ns = Rms(nE), Qm = Mean(q), Qs = Rms(q);
  const double varGain = nm * qs * qs, varN = qe * qe * ns * ns;  // compound-sum variance terms [fC^2]

  // ---- resampling: each muon keeps its N; its N gains are drawn from the pooled measured avalanches
  TRandom3 rng(kSeed);
  std::vector<double> qToy, gToy, qScale;
  for (int rep = 0; rep < kReplicas; ++rep)
    for (std::size_t i = 0; i < nInt.size(); ++i) {
      double s = 0.;
      for (int k = 0; k < nInt[i]; ++k) s += pool[static_cast<std::size_t>(rng.Integer(pool.size()))];
      qToy.push_back(s * kE_fC);
      if (nInt[i] > 0) gToy.push_back(s / nInt[i] / 1000.);
    }
  for (double n : nE) qScale.push_back(n * qe);           // N x mean gain: no gain fluctuation at all

  std::unique_ptr<TFile> file(TFile::Open((out + "/gain_composition.root").c_str(), "CREATE"));
  if (!file || file->IsZombie()) throw std::runtime_error("Could not open ROOT output in " + out);
  TNamed prov("provenance", ("Analysis: " + in + "; CSV inputs only; resampling seed " + std::to_string(kSeed) + ", " +
                             std::to_string(kReplicas) + " replicas").c_str());
  prov.Write();
  const double w = 1. / kReplicas;

  // ---- 27: mean gain per muon
  {
    const double hi = std::max(Quantile(g, .995), Quantile(gToy, .995)) * 1.1;
    auto hm = Hist("h27_measured", 0., hi, 60, kBlack, 1, "Mean avalanche ions per Heed electron, per muon (thousands)",
                   "Muons / bin");
    auto ht = Hist("h27_resampled", 0., hi, 60, kBlue + 1, 2, "", "");
    Fill(*hm, g); Fill(*ht, gToy, w);
    TCanvas c("c27", "", 1000, 730); CanvasStyle(c);
    hm->SetMaximum(std::max(hm->GetMaximum(), ht->GetMaximum()) * 1.55); hm->SetMinimum(0.);
    hm->Draw("HIST"); ht->Draw("HIST SAME");
    auto* leg = Legend(.50, .58, .93, .77, .027);
    leg->AddEntry(hm.get(), Form("Measured: mean %.1f, RMS %.1f", Mean(g), Rms(g)), "l");
    leg->AddEntry(ht.get(), Form("Independent gains, own N: mean %.1f, RMS %.1f", Mean(gToy), Rms(gToy)), "l");
    leg->Draw();
    Note(.50, .53, Form("Single electron: mean %.1f, RMS %.1f (10^{3}, %.1f%% zeros)", gm / 1000., gs / 1000.,
                        100. * zeros / pool.size()), .025);
    Note(.50, .49, Form("RMS/mean per electron %.2f #rightarrow %.2f / #sqrt{N}", gs / gm, gs / gm), .025);
    Header(Form("<g> = Q / (e N), zero-ion avalanches included; %zu muons; display to 1.1 #times p99.5", nG.size()));
    file->cd(); hm->Write(); ht->Write();
    Save(c, out, "27_mean_gain_per_muon");
  }
  // ---- 28: <g>/mean versus N with the 1/sqrt(N) band
  {
    std::vector<double> x, y;
    for (std::size_t i = 0; i < nG.size(); ++i) { x.push_back(nG[i]); y.push_back(g[i] * 1000. / gm); }
    const double xmax = Quantile(nG, .995) * 1.1;
    TGraph pts(static_cast<int>(x.size()), x.data(), y.data());
    pts.SetName("g28_ratio_vs_N");
    pts.SetMarkerStyle(20); pts.SetMarkerSize(.6); pts.SetMarkerColor(kBlack);
    std::vector<double> bx, up, dn;
    for (int k = 0; k <= 200; ++k) {
      const double n = 1. + (xmax - 1.) * k / 200.;
      bx.push_back(n); up.push_back(1. + gs / gm / std::sqrt(n)); dn.push_back(std::max(0., 1. - gs / gm / std::sqrt(n)));
    }
    TGraph gu(static_cast<int>(bx.size()), bx.data(), up.data()), gd(static_cast<int>(bx.size()), bx.data(), dn.data());
    gu.SetName("g28_plus_1sigma"); gd.SetName("g28_minus_1sigma");
    for (TGraph* t : {&gu, &gd}) { t->SetLineColor(kBlue + 1); t->SetLineWidth(3); t->SetLineStyle(2); }
    TCanvas c("c28", "", 1000, 730); CanvasStyle(c);
    TH1D frame("h28_frame", "", 10, 0., xmax);
    frame.SetDirectory(nullptr);
    frame.GetXaxis()->SetTitle("Heed primary electrons per muon, N");
    frame.GetYaxis()->SetTitle("<g> per muon / mean single-electron gain");
    frame.SetMinimum(0.); frame.SetMaximum(3.2);
    frame.GetXaxis()->SetNdivisions(510); frame.GetYaxis()->SetNdivisions(505);
    frame.Draw("AXIS");
    TLine one(0., 1., xmax, 1.); one.SetLineStyle(3); one.SetLineColor(kGray + 2); one.Draw();
    pts.Draw("P SAME"); gu.Draw("L SAME"); gd.Draw("L SAME");
    std::size_t inside = 0;
    for (std::size_t i = 0; i < x.size(); ++i) if (std::abs(y[i] - 1.) <= gs / gm / std::sqrt(x[i])) ++inside;
    auto* leg = Legend(.50, .64, .93, .77, .027);
    leg->AddEntry(&pts, "Archived muons", "p");
    leg->AddEntry(&gu, Form("1 #pm %.2f / #sqrt{N} (independent gains)", gs / gm), "l");
    leg->Draw();
    Note(.50, .59, Form("Inside the band: %.1f%% of muons", 100. * inside / x.size()), .026);
    Header(Form("Each muon averages its N gains; %zu muons; display to 1.1 #times p99.5 in N", nG.size()));
    file->cd(); pts.Write(); gu.Write(); gd.Write();
    Save(c, out, "28_mean_gain_ratio_vs_electrons");
  }
  // ---- 29: avalanche ion charge per muon, measured vs composed
  {
    const double hi = std::max(Quantile(q, .99), Quantile(qToy, .99)) * 1.05;
    auto hm = Hist("h29_measured", 0., hi, 60, kBlack, 1, "Avalanche ion charge per muon [fC]", "Muons / bin");
    auto hs = Hist("h29_N_times_mean_gain", 0., hi, 60, kRed + 1, 7, "", "");
    auto ht = Hist("h29_resampled", 0., hi, 60, kBlue + 1, 2, "", "");
    Fill(*hm, q); Fill(*hs, qScale); Fill(*ht, qToy, w);
    TCanvas c("c29", "", 1000, 730); CanvasStyle(c);
    hm->SetMaximum(std::max({hm->GetMaximum(), hs->GetMaximum(), ht->GetMaximum()}) * 1.55); hm->SetMinimum(0.);
    hm->Draw("HIST"); hs->Draw("HIST SAME"); ht->Draw("HIST SAME");
    auto* leg = Legend(.42, .57, .93, .77, .026);
    leg->AddEntry(hm.get(), Form("Measured (Heed + Garfield++): mean %.0f, RMS %.0f fC", Qm, Qs), "l");
    leg->AddEntry(hs.get(), Form("N #times mean gain (%.2f fC/e^{-}): mean %.0f, RMS %.0f", qe, Mean(qScale), Rms(qScale)), "l");
    leg->AddEntry(ht.get(), Form("Own N, independent gains: mean %.0f, RMS %.0f", Mean(qToy), Rms(qToy)), "l");
    leg->Draw();
    const double tot = varGain + varN;
    Note(.42, .52, Form("RMS^{2} #approx #LTN#GT#upoint#sigma_{q}^{2} + #LTq#GT^{2}#upoint#sigma_{N}^{2} = (%.0f fC)^{2}", std::sqrt(tot)), .025);
    Note(.42, .48, Form("gain part %.1f%%, electron-count part %.1f%%", 100. * varGain / tot, 100. * varN / tot), .025);
    Header(Form("Q = e (g_{1} + ... + g_{N}); %zu muons; display to 1.05 #times p99", nE.size()));
    file->cd(); hm->Write(); hs->Write(); ht->Write();
    Save(c, out, "29_ion_charge_composition");
  }
  file->Write();
  file->Close();
  std::cout << "PASS gain composition: muons " << nE.size() << ", electrons " << pool.size() << "\n"
            << "  N: mean " << nm << " RMS " << ns << "\n"
            << "  single electron (zeros incl.): mean " << gm << " RMS " << gs << " ions = " << qe << " +- " << qs << " fC; zeros "
            << 100. * zeros / pool.size() << "%\n"
            << "  <g> per muon [1e3 ions]: measured mean " << Mean(g) << " RMS " << Rms(g) << "; resampled mean " << Mean(gToy)
            << " RMS " << Rms(gToy) << "\n"
            << "  Q [fC]: measured mean " << Qm << " RMS " << Qs << "; N x mean gain mean " << Mean(qScale) << " RMS "
            << Rms(qScale) << "; resampled mean " << Mean(qToy) << " RMS " << Rms(qToy) << "\n"
            << "  variance terms [fC^2]: gain " << varGain << ", electron count " << varN << " -> RMS " << std::sqrt(varGain + varN)
            << "\n  output " << out << "\n";
}
