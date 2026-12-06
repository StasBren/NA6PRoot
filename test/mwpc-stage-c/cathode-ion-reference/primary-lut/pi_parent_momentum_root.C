// NA60+ 2100 V: does the archived microscopic-muon sample have the parent-muon momentum and gas-path spectrum of the
// full 6M-parent Geant4 bank? Reads an EXISTING pi_edep_2m_reference.py v2 output (histograms.csv with log10_p_GeV and
// the "archive" population, written with --archive-events). No Geant4, Heed, Garfield++ or K2A access.
//
//   root -l -b -q 'pi_parent_momentum_root.C("EDEP2M_V2_DIR","NEW_OUT_DIR")'
//
// Figures (numbering continues 27-34):
//   35  muon momentum at gas entry, log10(p / GeV/c): archived muons vs the bank (one eligible crossing per parent)
//   36  gas path length, same populations
// The archived sample was selected with equal J/psi, phi, omega shares, so its expectation is the EQUAL-SHARE mixture of
// the three channels' normalised one-per-parent spectra (solid blue); the parent-weighted pooled bank is drawn dashed.
// Agreement: binned two-sample KS distance to the equal-share mixture (bank statistics treated as exact), arithmetic
// mean and RMS only. PNG per figure plus one ROOT file with every drawn histogram.
#include <TCanvas.h>
#include <TFile.h>
#include <TGaxis.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TNamed.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>

#include <cmath>
#include <fstream>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace PIParentMom {
const char* kSubtitle = "Ar/CO_{2} 70/30, 2100 V, 6 mm gap, Geant4 6M-parent bank";
const char* kChannels[3] = {"Jpsi", "Phi", "Omega"};

struct Row { std::string ch, pop, var; double lo, hi; double n; };

std::vector<Row> ReadCsv(const std::string& path) {
  std::ifstream f(path);
  if (!f) throw std::runtime_error("cannot open " + path);
  std::string line;
  std::getline(f, line);
  if (line != "channel,population,variable,lo,hi,count") throw std::runtime_error("unexpected header in " + path);
  std::vector<Row> rows;
  while (std::getline(f, line)) {
    std::stringstream s(line);
    Row r; std::string lo, hi, n;
    std::getline(s, r.ch, ','); std::getline(s, r.pop, ','); std::getline(s, r.var, ',');
    std::getline(s, lo, ','); std::getline(s, hi, ','); std::getline(s, n, ',');
    if (hi == "inf") continue;                                     // overflow row
    r.lo = std::stod(lo); r.hi = std::stod(hi); r.n = std::stod(n);
    rows.push_back(r);
  }
  return rows;
}

void Style() {
  gROOT->SetBatch(kTRUE);
  gStyle->SetOptTitle(0); gStyle->SetOptStat(0);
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
void Header(const std::string& line) {
  TLatex h; h.SetNDC();
  h.SetTextFont(62); h.SetTextSize(.043); h.DrawLatex(.19, .89, "NA60+");
  h.SetTextFont(42); h.SetTextSize(.038); h.DrawLatex(.338, .89, "Simulation");
  h.SetTextSize(.029); h.DrawLatex(.19, .847, kSubtitle);
  h.SetTextSize(.027); h.DrawLatex(.19, .808, line.c_str());
}
void Note(double x, double y, const std::string& s, double size = .026) {
  TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(size); a.DrawLatex(x, y, s.c_str());
}
std::string Fmt(const char* f, double a, double b = 0, double c = 0) {
  char buf[256]; snprintf(buf, sizeof buf, f, a, b, c); return buf;
}

// histogram of one (channel, population, variable), rebinned by `group`
std::unique_ptr<TH1D> Get(const std::vector<Row>& rows, const std::string& ch, const std::string& pop,
                          const std::string& var, int group, const std::string& name) {
  std::vector<double> lo, n;
  for (const auto& r : rows)
    if (r.ch == ch && r.pop == pop && r.var == var) { lo.push_back(r.lo); n.push_back(r.n); }
  if (lo.empty()) return nullptr;
  double x0 = lo.front(), dx = lo.size() > 1 ? lo[1] - lo[0] : 1.;
  int nb = static_cast<int>(lo.size()) / group;
  auto h = std::unique_ptr<TH1D>(new TH1D(name.c_str(), "", nb, x0, x0 + nb * group * dx));
  h->SetDirectory(nullptr); h->Sumw2();
  for (std::size_t k = 0; k < lo.size(); ++k) {
    const int b = static_cast<int>(k) / group + 1;
    if (b > nb) break;
    h->SetBinContent(b, h->GetBinContent(b) + n[k]);
    h->SetBinError(b, std::sqrt(h->GetBinContent(b)));
  }
  return h;
}
double Mean(const TH1D& h) { double s = 0, n = 0; for (int b = 1; b <= h.GetNbinsX(); ++b) { s += h.GetBinContent(b) * h.GetBinCenter(b); n += h.GetBinContent(b); } return n ? s / n : 0; }
double Rms(const TH1D& h) { double m = Mean(h), s = 0, n = 0; for (int b = 1; b <= h.GetNbinsX(); ++b) { s += h.GetBinContent(b) * std::pow(h.GetBinCenter(b) - m, 2); n += h.GetBinContent(b); } return n ? std::sqrt(s / n) : 0; }

// binned KS distance between a sample histogram (n entries) and an exact reference shape; asymptotic p-value
void Ks(const TH1D& a, const TH1D& ref, double& d, double& p) {
  const double na = a.Integral(), nr = ref.Integral();
  double ca = 0, cr = 0; d = 0;
  for (int b = 1; b <= a.GetNbinsX(); ++b) { ca += a.GetBinContent(b) / na; cr += ref.GetBinContent(b) / nr; d = std::max(d, std::fabs(ca - cr)); }
  const double lam = (std::sqrt(na) + .12 + .11 / std::sqrt(na)) * d;
  p = 0; for (int j = 1; j <= 100; ++j) p += 2 * (j % 2 ? 1 : -1) * std::exp(-2. * j * j * lam * lam);
  p = std::min(1., std::max(0., p));
}

void Figure(const std::vector<Row>& rows, const std::string& var, int group, const std::string& xt,
            const std::string& stem, const std::string& out, TFile& rf, bool logx_label) {
  auto arch = Get(rows, "ARCHIVE", "archive", var, group, ("h_" + var + "_archive").c_str());
  if (!arch || arch->Integral() <= 0) throw std::runtime_error("no archive population for " + var + " (rerun v2 with --archive-events)");
  std::unique_ptr<TH1D> chan[3], pooled, mix;
  for (int c = 0; c < 3; ++c) {
    chan[c] = Get(rows, kChannels[c], "one_per_parent", var, group, ("h_" + var + "_" + kChannels[c]).c_str());
    if (!chan[c]) throw std::runtime_error(std::string("missing channel ") + kChannels[c]);
    if (!pooled) { pooled.reset(static_cast<TH1D*>(chan[c]->Clone(("h_" + var + "_pooled").c_str()))); pooled->SetDirectory(nullptr); }
    else pooled->Add(chan[c].get());
  }
  mix.reset(static_cast<TH1D*>(chan[0]->Clone(("h_" + var + "_equal_share").c_str()))); mix->SetDirectory(nullptr); mix->Reset();
  for (int c = 0; c < 3; ++c) mix->Add(chan[c].get(), 1. / chan[c]->Integral());
  double d, p; Ks(*arch, *mix, d, p);
  const double na = arch->Integral();
  // normalise everything to unit area for display; archive keeps Poisson errors
  for (auto* h : {arch.get(), pooled.get(), mix.get(), chan[0].get(), chan[1].get(), chan[2].get()}) h->Scale(1. / h->Integral());
  TCanvas cv(("c_" + stem).c_str(), "", 900, 760);
  cv.SetLeftMargin(.15); cv.SetRightMargin(.055); cv.SetTopMargin(.075); cv.SetBottomMargin(.135);
  mix->SetLineColor(kAzure + 2); mix->SetLineWidth(3);
  pooled->SetLineColor(kAzure + 2); pooled->SetLineStyle(2); pooled->SetLineWidth(2);
  const int cc[3] = {kRed + 1, kGreen + 2, kOrange + 7};
  for (int c = 0; c < 3; ++c) { chan[c]->SetLineColor(cc[c]); chan[c]->SetLineStyle(3); chan[c]->SetLineWidth(2); }
  arch->SetLineColor(kBlack); arch->SetMarkerColor(kBlack); arch->SetMarkerStyle(20); arch->SetMarkerSize(.9);
  double ymax = 0;
  for (auto* h : {arch.get(), mix.get(), pooled.get(), chan[0].get(), chan[1].get(), chan[2].get()}) ymax = std::max(ymax, h->GetMaximum());
  mix->SetMaximum(ymax * 1.75); mix->SetMinimum(0);
  mix->GetXaxis()->SetTitle(xt.c_str()); mix->GetYaxis()->SetTitle("fraction of crossings per bin");
  mix->Draw("hist");
  pooled->Draw("hist same");
  for (int c = 0; c < 3; ++c) chan[c]->Draw("hist same");
  arch->Draw("e1p same");
  Header("Archived microscopic muons vs one eligible crossing per parent");
  TLegend lg(.56, .52, .93, .78); lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextFont(42); lg.SetTextSize(.026);
  lg.AddEntry(arch.get(), Fmt("archived muons (N = %.0f)", na).c_str(), "ep");
  lg.AddEntry(mix.get(), "bank, equal J/#psi:#phi:#omega shares", "l");
  lg.AddEntry(pooled.get(), "bank, parent-weighted", "l");
  lg.AddEntry(chan[0].get(), "J/#psi   #phi   #omega  (dotted)", "l");
  lg.Draw();
  Note(.19, .765, Fmt("archive mean %.3f, RMS %.3f", Mean(*arch), Rms(*arch)));
  Note(.19, .730, Fmt("equal-share bank mean %.3f, RMS %.3f", Mean(*mix), Rms(*mix)));
  Note(.19, .695, Fmt("binned KS distance %.3f, p = %.2g", d, p));
  if (logx_label) Note(.19, .660, Fmt("geometric-mean p: archive %.2f, bank %.2f GeV/c", std::pow(10., Mean(*arch)), std::pow(10., Mean(*mix))));
  cv.RedrawAxis();
  cv.SaveAs((out + "/" + stem + ".png").c_str());
  rf.cd();
  for (auto* h : {arch.get(), mix.get(), pooled.get(), chan[0].get(), chan[1].get(), chan[2].get()}) h->Write();
  TNamed(("ks_" + var).c_str(), Fmt("D=%.6f p=%.6g N_archive=%.0f", d, p, na).c_str()).Write();
  std::printf("%s: archive N %.0f mean %.4f RMS %.4f | equal-share bank mean %.4f RMS %.4f | KS D %.4f p %.3g\n",
              var.c_str(), na, Mean(*arch), Rms(*arch), Mean(*mix), Rms(*mix), d, p);
}
}  // namespace PIParentMom

void pi_parent_momentum_root(const char* edep2m_dir, const char* outdir) {
  using namespace PIParentMom;
  Style();
  const std::string out = outdir;
  if (!gSystem->AccessPathName(out.c_str())) throw std::runtime_error(out + " exists (refusing overwrite)");
  const auto rows = ReadCsv(std::string(edep2m_dir) + "/histograms.csv");
  gSystem->mkdir(out.c_str(), kTRUE);
  TFile rf((out + "/parent_momentum.root").c_str(), "RECREATE");
  Figure(rows, "log10_p_GeV", 5, "log_{10}( p / GeV/c )  at gas entry", "35_parent_momentum", out, rf, true);
  Figure(rows, "path_mm", 4, "gas path length (mm)", "36_gas_path", out, rf, false);
  rf.Close();
  std::printf("PASS parent momentum figures -> %s\n", out.c_str());
}
