// NA60+ 2100 V: figures for the PI's presentation questions, from EXISTING pi_questions.py outputs and the matched
// 977-muon table. Landau and Landau (x) Gauss fits are done here; every other figure shows means with their standard
// errors (and the per-bin RMS in the CSV). PNG per figure plus one ROOT file with every drawn object.
//
//   root -l -b -q 'pi_questions_root.C("Q_DIR","MATCHED_EVENTS_CSV","EDEP2M_DIR","NEW_OUT_DIR")'
//
//   Q_DIR/strips/profiles.csv  Q_DIR/dedx/profiles.csv  Q_DIR/hits/hits_per_station.csv  (each optional)
//   MATCHED_EVENTS_CSV         pi_c33_977_vN/match/matched_events.csv (edep_keV, electrons, ion_charge_fC, UV_ion_t100_fC)
//   EDEP2M_DIR                 pi_edep_2m_vN (histograms.csv, one_per_parent edep_keV), or "" to skip
// Figures: 40-44 Landau fits, 45 dE/dx vs beta*gamma, 46 chambers per muon per station, 47-63 strip response, 64-65 parallax.
#include <TCanvas.h>
#include <TF1.h>
#include <TFile.h>
#include <TGaxis.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TMath.h>
#include <TMultiGraph.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace PIQ {
const char* kSub = "Ar/CO_{2} 70/30, 2100 V, 6 mm gap";
using Table = std::vector<std::map<std::string, std::string>>;

Table ReadCsv(const std::string& path) {
  std::ifstream f(path);
  Table t;
  if (!f) return t;
  std::string line;
  std::getline(f, line);
  std::vector<std::string> head;
  { std::stringstream s(line); std::string c; while (std::getline(s, c, ',')) head.push_back(c); }
  while (std::getline(f, line)) {
    std::stringstream s(line); std::string c; std::map<std::string, std::string> r; std::size_t k = 0;
    while (std::getline(s, c, ',') && k < head.size()) r[head[k++]] = c;
    t.push_back(r);
  }
  return t;
}
double D(const std::map<std::string, std::string>& r, const std::string& k) {
  auto it = r.find(k);
  if (it == r.end() || it->second.empty() || it->second == "nan") return NAN;
  return std::stod(it->second);
}
void Style() {
  gROOT->SetBatch(kTRUE);
  gStyle->SetOptTitle(0); gStyle->SetOptStat(0); gStyle->SetOptFit(0);
  gStyle->SetCanvasColor(kWhite); gStyle->SetPadColor(kWhite); gStyle->SetFrameFillColor(kWhite);
  gStyle->SetFrameBorderMode(0); gStyle->SetPadBorderMode(0); gStyle->SetLineWidth(2); gStyle->SetHistLineWidth(3);
  gStyle->SetPadTickX(1); gStyle->SetPadTickY(1);
  gStyle->SetTitleFont(42, "XYZ"); gStyle->SetLabelFont(42, "XYZ");
  gStyle->SetTitleSize(.047, "XYZ"); gStyle->SetLabelSize(.042, "XYZ");
  gStyle->SetTitleOffset(1.35, "Y"); gStyle->SetTitleOffset(1.14, "X"); gStyle->SetEndErrorSize(0);
  TGaxis::SetMaxDigits(4);
}
std::unique_ptr<TCanvas> Canvas(const std::string& n) {
  auto c = std::unique_ptr<TCanvas>(new TCanvas(n.c_str(), "", 900, 760));
  c->SetLeftMargin(.15); c->SetRightMargin(.055); c->SetTopMargin(.075); c->SetBottomMargin(.135);
  return c;
}
void Header(const std::string& line) {
  TLatex h; h.SetNDC();
  h.SetTextFont(62); h.SetTextSize(.043); h.DrawLatex(.19, .89, "NA60+");
  h.SetTextFont(42); h.SetTextSize(.038); h.DrawLatex(.338, .89, "Simulation");
  h.SetTextSize(.029); h.DrawLatex(.19, .847, kSub);
  h.SetTextSize(.027); h.DrawLatex(.19, .808, line.c_str());
}
void Note(double x, double y, const std::string& s, double size = .025) {
  TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(size); a.DrawLatex(x, y, s.c_str());
}
std::string Fmt(const char* f, double a, double b = 0, double c = 0, double d = 0) {
  char buf[300]; snprintf(buf, sizeof buf, f, a, b, c, d); return buf;
}
void Save(TCanvas& c, const std::string& out, const std::string& stem, TFile& rf) {
  c.RedrawAxis(); c.SaveAs((out + "/" + stem + ".png").c_str()); rf.cd(); c.Write(stem.c_str());
}

// ---- Landau (x) Gauss, the standard ROOT langaus convolution. p: [0] Landau width, [1] MPV, [2] area, [3] Gauss sigma
double LanGaus(double* x, double* p) {
  const double mpshift = -0.22278298, np = 100., sc = 5.;
  const double mpc = p[1] - mpshift * p[0];
  const double xlow = x[0] - sc * p[3], xupp = x[0] + sc * p[3], step = (xupp - xlow) / np;
  double sum = 0;
  for (double i = 1.0; i <= np / 2; ++i) {
    double xx = xlow + (i - .5) * step;
    sum += TMath::Landau(xx, mpc, p[0]) / p[0] * TMath::Gaus(x[0], xx, p[3]);
    xx = xupp - (i - .5) * step;
    sum += TMath::Landau(xx, mpc, p[0]) / p[0] * TMath::Gaus(x[0], xx, p[3]);
  }
  return p[2] * step * sum * 0.3989422804 / p[3];
}

// Fit a histogram with Landau and with Landau (x) Gauss (binned likelihood) up to the 99th percentile
void FitLandau(TH1D& h, const std::string& xt, const std::string& stem, const std::string& what, const std::string& out,
               TFile& rf) {
  if (h.Integral() <= 0) return;
  double q[1], pr[1] = {.99}; h.GetQuantiles(1, q, pr);
  const double lo = h.GetXaxis()->GetXmin(), hi = q[0];
  const double peak = h.GetBinCenter(h.GetMaximumBin()), rms = h.GetRMS();
  TF1 fl(("fl_" + stem).c_str(), "landau", lo, hi);
  fl.SetParameters(h.GetMaximum() * 4, peak, std::max(rms / 4, h.GetBinWidth(1)));
  h.Fit(&fl, "LQRN");
  TF1 fg(("fg_" + stem).c_str(), LanGaus, lo, hi, 4);
  fg.SetParameters(std::max(rms / 6, h.GetBinWidth(1)), peak, h.Integral("width"), std::max(rms / 6, h.GetBinWidth(1)));
  fg.SetParLimits(0, 1e-6 * rms + 1e-12, 10 * rms); fg.SetParLimits(3, 1e-6 * rms + 1e-12, 10 * rms);
  h.Fit(&fg, "LQRN");
  auto c = Canvas("c_" + stem);
  h.SetLineColor(kBlack); h.SetMarkerStyle(20); h.SetMarkerSize(.7);
  h.GetXaxis()->SetTitle(xt.c_str()); h.GetYaxis()->SetTitle("entries per bin");
  h.SetMaximum(h.GetMaximum() * 1.6); h.Draw("e1p");
  fl.SetLineColor(kRed + 1); fl.SetLineWidth(3); fl.Draw("same");
  fg.SetLineColor(kAzure + 2); fg.SetLineWidth(3); fg.SetLineStyle(2); fg.Draw("same");
  Header(what);
  TLegend lg(.60, .44, .93, .60); lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextFont(42); lg.SetTextSize(.026);
  lg.AddEntry(&h, Fmt("simulation (N = %.0f)", h.Integral()).c_str(), "ep");
  lg.AddEntry(&fl, "Landau fit", "l"); lg.AddEntry(&fg, "Landau #otimes Gauss fit", "l"); lg.Draw();
  Note(.19, .765, Fmt("mean %.3g, RMS %.3g", h.GetMean(), h.GetRMS()));
  Note(.19, .730, Fmt("Landau: MPV %.3g, width %.3g, #chi^{2}/ndf %.1f/%.0f", fl.GetMaximumX(lo, hi), fl.GetParameter(2),
                      fl.GetChisquare(), double(fl.GetNDF())));
  Note(.19, .695, Fmt("L#otimesG: MPV %.3g, width %.3g, #sigma %.3g", fg.GetMaximumX(lo, hi), fg.GetParameter(0), fg.GetParameter(3)));
  Note(.19, .660, Fmt("L#otimesG #chi^{2}/ndf %.1f/%.0f; fit up to the 99th percentile %.3g", fg.GetChisquare(), double(fg.GetNDF()), hi));
  Save(*c, out, stem, rf);
  rf.cd(); h.Write(("h_" + stem).c_str()); fl.Write(); fg.Write();
  std::printf("%s: N %.0f mean %.4g | Landau MPV %.4g width %.4g chi2/ndf %.1f/%d | LxG MPV %.4g width %.4g sigma %.4g chi2/ndf %.1f/%d\n",
              stem.c_str(), h.Integral(), h.GetMean(), fl.GetMaximumX(lo, hi), fl.GetParameter(2), fl.GetChisquare(),
              fl.GetNDF(), fg.GetMaximumX(lo, hi), fg.GetParameter(0), fg.GetParameter(3), fg.GetChisquare(), fg.GetNDF());
}

// generic profile figure from profiles.csv: one graph per series (mean +- standard error)
void Profiles(const Table& t, const std::string& fig, const std::string& xt, const std::string& yt,
              const std::string& stem, const std::string& what, const std::string& out, TFile& rf, bool logy = false) {
  std::map<std::string, std::vector<std::array<double, 3>>> s;
  std::vector<std::string> order;
  for (const auto& r : t) {
    if (r.at("figure") != fig) continue;
    if (!s.count(r.at("series"))) order.push_back(r.at("series"));
    s[r.at("series")].push_back({D(r, "x_mean"), D(r, "mean"), D(r, "sem")});
  }
  if (s.empty()) return;
  auto c = Canvas("c_" + stem);
  TMultiGraph mg; TLegend lg(.56, .60, .93, .79); lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextFont(42); lg.SetTextSize(.024);
  const int col[8] = {kBlack, kRed + 1, kAzure + 2, kGreen + 2, kOrange + 7, kMagenta + 1, kCyan + 2, kGray + 2};
  double ymin = 1e300, ymax = -1e300;
  int k = 0;
  for (const auto& name : order) {
    const auto& v = s[name];
    auto* g = new TGraphErrors(v.size());
    for (std::size_t i = 0; i < v.size(); ++i) { g->SetPoint(i, v[i][0], v[i][1]); g->SetPointError(i, 0, v[i][2]);
      ymin = std::min(ymin, v[i][1] - v[i][2]); ymax = std::max(ymax, v[i][1] + v[i][2]); }
    g->SetName((stem + "_" + std::to_string(k)).c_str());
    g->SetLineColor(col[k % 8]); g->SetMarkerColor(col[k % 8]); g->SetMarkerStyle(20 + k % 4); g->SetLineWidth(2);
    mg.Add(g, "lp"); lg.AddEntry(g, name.c_str(), "lp"); ++k;
  }
  if (logy) c->SetLogy();
  mg.Draw("a");
  mg.GetXaxis()->SetTitle(xt.c_str()); mg.GetYaxis()->SetTitle(yt.c_str());
  const double span = ymax - ymin > 0 ? ymax - ymin : 1.;
  if (logy) { mg.SetMinimum(std::max(ymin, 1e-3) / 1.5); mg.SetMaximum(ymax * 30.); }
  else { mg.SetMinimum(ymin - .05 * span); mg.SetMaximum(ymax + .85 * span); }
  lg.Draw(); Header(what);
  Save(*c, out, stem, rf);
}
}  // namespace PIQ

void pi_questions_root(const char* qdir, const char* matched_csv, const char* edep2m_dir, const char* outdir) {
  using namespace PIQ;
  Style();
  const std::string out = outdir, Q = qdir;
  if (!gSystem->AccessPathName(out.c_str())) throw std::runtime_error(out + " exists (refusing overwrite)");
  if (ReadCsv(matched_csv).empty() && std::string(edep2m_dir).empty() && ReadCsv(Q + "/dedx/profiles.csv").empty() &&
      ReadCsv(Q + "/hits/hits_per_station.csv").empty() && ReadCsv(Q + "/strips/profiles.csv").empty())
    throw std::runtime_error("no input found under " + Q + " (nothing to plot)");
  gSystem->mkdir(out.c_str(), kTRUE);
  TFile rf((out + "/pi_questions.root").c_str(), "RECREATE");

  // ---- 40-44 Landau fits
  const Table m = ReadCsv(matched_csv);
  if (!m.empty()) {
    TH1D he("edep", "", 100, 0, 6), hn("electrons", "", 100, 0, 250), hq("ion", "", 100, 0, 1500), hu("q100", "", 100, 0, 150);
    for (auto* h : {&he, &hn, &hq, &hu}) { h->SetDirectory(nullptr); h->Sumw2(); }
    for (const auto& r : m) {
      he.Fill(D(r, "edep_keV")); hn.Fill(D(r, "electrons")); hq.Fill(D(r, "ion_charge_fC"));
      if (r.at("k2a_usable") == "True" || r.at("k2a_usable") == "true") hu.Fill(D(r, "UV_ion_t100_fC"));
    }
    FitLandau(he, "Geant4 energy deposit (keV)", "40_landau_geant4_edep_977", "977 archived muons: Geant4 energy deposit", out, rf);
    FitLandau(hn, "Heed primary electrons per muon", "41_landau_heed_electrons", "977 archived muons: Heed primary electrons", out, rf);
    FitLandau(hq, "Garfield++ avalanche ion charge (fC)", "42_landau_ion_charge", "977 archived muons: avalanche ion charge", out, rf);
    FitLandau(hu, "U+V ion charge at 100 ns (fC)", "43_landau_q100", "K2A-accepted muons: induced U+V charge at 100 ns", out, rf);
  }
  if (std::string(edep2m_dir).size()) {
    const Table h2 = ReadCsv(std::string(edep2m_dir) + "/histograms.csv");
    TH1D hb("edep2m", "", 60, 0, 6); hb.SetDirectory(nullptr); hb.Sumw2();
    for (const auto& r : h2)
      if (r.at("population") == "one_per_parent" && r.at("variable") == "edep_keV" && r.at("hi") != "inf" && r.at("channel") != "ARCHIVE")
        hb.Fill(.5 * (D(r, "lo") + D(r, "hi")), D(r, "count"));
    for (int b = 1; b <= hb.GetNbinsX(); ++b) hb.SetBinError(b, std::sqrt(hb.GetBinContent(b)));
    FitLandau(hb, "Geant4 energy deposit (keV)", "44_landau_geant4_edep_2M", "Geant4 bank: one eligible crossing per parent", out, rf);
  }
  // ---- 45 dE/dx
  const Table dx = ReadCsv(Q + "/dedx/profiles.csv");
  Profiles(dx, "dedx_vs_bg", "log_{10}(#beta#gamma) at gas entry", "mean Geant4 dE/dx (keV/mm)", "45_dedx_vs_betagamma",
           "147-collision native bank, by particle species", out, rf, true);
  // ---- 46 chambers per muon per station
  const Table hs = ReadCsv(Q + "/hits/hits_per_station.csv");
  if (!hs.empty()) {
    Table t;
    for (const auto& r : hs) t.push_back({{"figure", "hits"}, {"series", r.at("sample")}, {"x_mean", r.at("station")},
                                          {"mean", r.at("mean_chambers")}, {"sem", "0"}});
    Profiles(t, "hits", "station", "chambers crossed per muon (given #geq 1)", "46_chambers_per_station",
             "muon chamber crossings per station", out, rf);
  }
  // ---- 47-58 strip response versus incidence
  const Table st = ReadCsv(Q + "/strips/profiles.csv");
  Profiles(st, "profile_vs_theta_w", "strip offset from track (strips)", "fraction of plane charge at 100 ns", "47_strip_profile_vs_theta_w",
           "strip charge around the track, by |#theta_{w}|", out, rf);
  Profiles(st, "profile_vs_anode", "strip offset from track (strips)", "fraction of plane charge at 100 ns", "48_strip_profile_vs_anode",
           "strip charge around the track, by distance to anode", out, rf);
  Profiles(st, "width_vs_theta_w", "|#theta_{w}| (deg)", "charge RMS width (strips)", "49_width_vs_theta_w",
           "cluster width versus angle along the wires", out, rf);
  Profiles(st, "charge_vs_anode", "track distance to nearest anode at mid-gap (mm)", "plane charge (fC)", "50_charge_vs_anode",
           "plane charge versus distance to the anode", out, rf);
  Profiles(st, "charge_vs_theta_u", "#theta_{u} (deg)", "plane charge (fC)", "51_charge_vs_theta_u",
           "plane charge versus angle across the wires", out, rf);
  Profiles(st, "fraction_vs_anode", "track distance to nearest anode at mid-gap (mm)", "plane charge / avalanche ion charge",
           "56_fraction_vs_anode", "induced fraction versus distance to the anode", out, rf);
  Profiles(st, "fraction_vs_theta_u", "#theta_{u} (deg)", "plane charge / avalanche ion charge", "57_fraction_vs_theta_u",
           "induced fraction versus angle across the wires", out, rf);
  Profiles(st, "asym_vs_anode", "track distance to nearest anode at mid-gap (mm)", "(Q_{U}-Q_{V})/(Q_{U}+Q_{V})", "52_asym_vs_anode",
           "U/V charge asymmetry versus distance to the anode", out, rf);
  Profiles(st, "asym_vs_theta_u", "#theta_{u} (deg)", "(Q_{U}-Q_{V})/(Q_{U}+Q_{V})", "53_asym_vs_theta_u",
           "U/V charge asymmetry versus angle across the wires", out, rf);
  Profiles(st, "residual_vs_anode", "track distance to nearest anode at mid-gap (mm)", "centroid - track (strips)", "54_residual_vs_anode",
           "strip centroid residual versus distance to the anode", out, rf);
  Profiles(st, "lead_vs_strip_phase", "track position inside its strip (strips)", "lead-strip charge fraction", "55_lead_vs_strip_phase",
           "charge sharing between strips", out, rf);
  Profiles(st, "profile_vs_theta_u", "strip offset from track (strips)", "fraction of plane charge at 100 ns", "58_strip_profile_vs_theta_u",
           "strip charge around the track, by #theta_{u}", out, rf);
  Profiles(st, "resolution_vs_theta_w", "|#theta_{w}| (deg)", "RMS of centroid - track (strips)", "59_resolution_vs_theta_w",
           "intrinsic centroid spread versus angle along the wires", out, rf);
  Profiles(st, "resolution_vs_theta_u", "#theta_{u} (deg)", "RMS of centroid - track (strips)", "60_resolution_vs_theta_u",
           "intrinsic centroid spread versus angle across the wires", out, rf);
  Profiles(st, "nstrips_vs_theta_w", "|#theta_{w}| (deg)", "strips with > 5% of the plane charge", "61_nstrips_vs_theta_w",
           "cluster size versus angle along the wires", out, rf);
  Profiles(st, "lead_vs_theta_w", "|#theta_{w}| (deg)", "lead-strip charge fraction", "62_lead_vs_theta_w",
           "lead-strip fraction versus angle along the wires", out, rf);
  Profiles(st, "width_vs_theta_u", "#theta_{u} (deg)", "charge RMS width (strips)", "63_width_vs_theta_u",
           "cluster width versus angle across the wires", out, rf);
  Profiles(st, "residual_vs_theta_w_signed", "signed #theta_{w} = atan(dw/dv) (deg)", "centroid - track at mid-gap (strips)",
           "64_parallax_residual_vs_signed_theta_w", "parallax: each cathode sees the nearer half-track", out, rf);
  Profiles(st, "resolution_corr_vs_theta_w", "|#theta_{w}| (deg)", "RMS of centroid - track at v_{eff} (strips)",
           "65_resolution_after_parallax_vs_theta_w", "centroid spread after the per-plane parallax correction", out, rf);
  rf.Close();
  std::printf("PASS PI question figures -> %s\n", out.c_str());
}
