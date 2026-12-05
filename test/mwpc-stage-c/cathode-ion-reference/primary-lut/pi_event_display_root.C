// NA60+ 2100 V: event display of ONE archived (non-sealed) microscopic muon: the Geant4 chord through the 6 mm gap,
// the Heed primary electrons, and the Garfield++ ion-birth clouds around the anode wire. Reads the muon's archive
// directory read-only (CSV only: no Geant4, Heed, Garfield++ or K2A run). PNG per figure plus one ROOT file.
//
//   root -l -b -q 'pi_event_display_root.C("MUON_ARCHIVE_DIR","NEW_OUT_DIR","muon_0587")'
//
// Inputs in MUON_ARCHIVE_DIR (written by the overnight 2100 V microscopic campaign):
//   input.csv                          Geant4 chord: u/v/w in and out [mm], angles, momentum, Edep
//   microscopic_heed_primaries.csv     Heed primary electrons: u_rel_cm, w_rel_cm (relative to the entry point),
//                                      v_abs_cm, cluster_index
//   microscopic_wire_seed.csv          per primary and wire: wire_u_global_mm, ion_births, mean_t_birth_ns,
//                                      mean_w_birth_global_mm, sigma_w_birth_mm
//   microscopic_ion_birth_sample.csv   256 sampled ion births per primary: u_mm, v_mm relative to the collecting wire,
//                                      w_mm relative to the entry point, reservoir_weight (ions per sampled point)
// Figures (numbering continues pi_gain_composition_root.C 27-29):
//   30  cross-section perpendicular to the wires (u, v): cathode planes, wires, muon chord, primary electrons coloured
//       by the birth time of their avalanche (= electron drift time), open markers for electrons without avalanche
//   31  zoom on the collecting wire: sampled ion-birth points of every avalanche (the "clouds"), same colours
//   32  side view along the wire (w, v): the chord's 10-degree tilt and where along the wire each avalanche sits
//   33  angle of the ion births around the wire, weighted by ions (what the K2A cloud moments C1, S1, C2, S2, A compress)
// Electron drift lines are NOT drawn: the archive keeps start and end points only. The wire is drawn to scale in 31 only.
#include <TCanvas.h>
#include <TEllipse.h>
#include <TFile.h>
#include <TGaxis.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMarker.h>
#include <TNamed.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace PIEventDisplay {
const char* kSubtitle = "MWPC | +2100 V | Ar/CO_{2} (70:30) | B = 0";
const double kPitch = 3.0, kHalfGap = 3.0;   // mm
const int kNClass = 4;
const double kEdges[kNClass + 1] = {0., 11., 14., 20., 1e9};   // avalanche birth time classes [ns]
const int kClassColor[kNClass] = {kBlue + 1, kGreen + 2, kOrange + 7, kRed + 1};
const char* kClassLabel[kNClass] = {"t_{birth} < 11 ns", "11 #leq t_{birth} < 14 ns", "14 #leq t_{birth} < 20 ns",
                                    "t_{birth} #geq 20 ns"};

std::vector<std::string> Split(const std::string& s) {
  std::vector<std::string> out;
  std::string cur;
  for (char c : s) {
    if (c == ',') { out.push_back(cur); cur.clear(); }
    else if (c != '\r') cur.push_back(c);
  }
  out.push_back(cur);
  return out;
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
    const auto h = Split(line);
    for (std::size_t k = 0; k < h.size(); ++k)
      if (!index.emplace(h[k], k).second) throw std::runtime_error("Duplicate column " + h[k] + " in " + path);
    while (std::getline(in, line)) {
      if (line.empty() || line == "\r") continue;
      auto f = Split(line);
      if (f.size() != h.size()) throw std::runtime_error(path + ": column count mismatch");
      rows.push_back(f);
    }
    if (rows.empty()) throw std::runtime_error(path + ": no data rows");
  }
  const std::string& S(std::size_t r, const std::string& c) const {
    auto it = index.find(c);
    if (it == index.end()) throw std::runtime_error(file + " missing column " + c);
    return rows.at(r).at(it->second);
  }
  // strict number; `ok` = false (instead of an exception) for empty / nan cells when the caller allows it
  double D(std::size_t r, const std::string& c, bool* ok = nullptr) const {
    const std::string& v = S(r, c);
    std::size_t done = 0;
    double d = 0.;
    try { d = std::stod(v, &done); } catch (...) { done = 0; }
    const bool good = !v.empty() && done == v.size() && std::isfinite(d);
    if (ok) { *ok = good; return good ? d : 0.; }
    if (!good) throw std::runtime_error(file + " row " + std::to_string(r + 2) + ": invalid " + c + "='" + v + "'");
    return d;
  }
  std::size_t N() const { return rows.size(); }
};

void Style() {
  gROOT->SetBatch(kTRUE);
  gStyle->SetOptTitle(0); gStyle->SetOptStat(0);
  gStyle->SetCanvasColor(kWhite); gStyle->SetPadColor(kWhite); gStyle->SetFrameFillColor(kWhite);
  gStyle->SetFrameBorderMode(0); gStyle->SetPadBorderMode(0);
  gStyle->SetLineWidth(2); gStyle->SetHistLineWidth(3);
  gStyle->SetPadTickX(1); gStyle->SetPadTickY(1);
  gStyle->SetTitleFont(42, "XYZ"); gStyle->SetLabelFont(42, "XYZ");
  gStyle->SetTitleSize(.045, "XYZ"); gStyle->SetLabelSize(.040, "XYZ");
  gStyle->SetTitleOffset(1.35, "Y"); gStyle->SetTitleOffset(1.14, "X");
  TGaxis::SetMaxDigits(5);
}
void CanvasStyle(TCanvas& c) {
  c.SetFillColor(kWhite);
  c.SetLeftMargin(.14); c.SetRightMargin(.05); c.SetTopMargin(.19); c.SetBottomMargin(.10);
  c.SetTicks(1, 1);
}
// canvas height giving equal mm (or um) per pixel on both axes, for the margins above and a 900 px width
int EqualAspectHeight(double xrange, double yrange) {
  return static_cast<int>(std::lround(900. * (1. - .14 - .05) * (yrange / xrange) / (1. - .19 - .10)));
}
// header above the frame (event displays fill the frame, so the header sits in the top margin)
void Header(const std::string& line1, const std::string& line2) {
  TLatex h;
  h.SetNDC(); h.SetTextColor(kBlack);
  h.SetTextFont(62); h.SetTextSize(.034); h.DrawLatex(.14, .955, "NA60+");
  h.SetTextFont(42); h.SetTextSize(.031); h.DrawLatex(.245, .955, "Simulation");
  h.SetTextSize(.024); h.DrawLatex(.14, .922, kSubtitle);
  h.SetTextSize(.022); h.DrawLatex(.14, .892, line1.c_str());
  h.DrawLatex(.14, .864, line2.c_str());
}
TLegend* Legend(double x1, double y1, double x2, double y2, double size = .025) {
  auto* l = new TLegend(x1, y1, x2, y2);
  l->SetBorderSize(0); l->SetFillStyle(0); l->SetTextFont(42); l->SetTextSize(size);
  return l;
}
std::unique_ptr<TH1D> Frame(const std::string& name, double x1, double x2, double y1, double y2, const std::string& xt,
                            const std::string& yt) {
  auto h = std::unique_ptr<TH1D>(new TH1D(name.c_str(), "", 10, x1, x2));
  h->SetDirectory(nullptr);
  h->SetMinimum(y1); h->SetMaximum(y2);
  h->GetXaxis()->SetTitle(xt.c_str()); h->GetYaxis()->SetTitle(yt.c_str());
  h->GetXaxis()->SetNdivisions(508); h->GetYaxis()->SetNdivisions(508);
  return h;
}
int Class(double t) {
  for (int k = 0; k < kNClass; ++k) if (t >= kEdges[k] && t < kEdges[k + 1]) return k;
  return kNClass - 1;
}

struct Primary {
  int index = -1, cluster = -1;
  double u = 0., v = 0., w = 0.;          // absolute [mm]
  bool avalanche = false;
  double wireU = 0., ions = 0., tBirth = 0., wBirth = 0., wSigma = 0.;
};
}  // namespace PIEventDisplay

void pi_event_display_root(const char* muon_dir, const char* outdir, const char* label = "muon") {
  using namespace PIEventDisplay;
  const std::string in(muon_dir), out(outdir), tag(label);
  if (gSystem->AccessPathName(out.c_str())) throw std::runtime_error("Output directory does not exist: " + out);
  if (!gSystem->AccessPathName((out + "/event_display.root").c_str()))
    throw std::runtime_error("Existing ROOT output: refusing to overwrite " + out + "/event_display.root");
  Style();

  // ---- chord
  Csv inp(in + "/input.csv");
  const double uIn = inp.D(0, "u_in_mm"), vIn = inp.D(0, "v_in_mm"), wIn = inp.D(0, "w_in_mm");
  const double uOut = inp.D(0, "u_out_mm"), vOut = inp.D(0, "v_out_mm"), wOut = inp.D(0, "w_out_mm");
  const double thU = inp.D(0, "theta_u_in_deg"), thW = inp.D(0, "theta_w_in_deg"), p = inp.D(0, "momentum_GeV");
  const double edep = inp.D(0, "edep_eV"), path = inp.D(0, "path_length_mm");
  if (std::abs(vOut - vIn) < 1.) throw std::runtime_error("Chord does not cross the gap in v");

  // ---- primaries
  Csv hp(in + "/microscopic_heed_primaries.csv");
  std::map<int, Primary> prim;
  std::set<int> clusters;
  for (std::size_t r = 0; r < hp.N(); ++r) {
    Primary q;
    q.index = static_cast<int>(hp.D(r, "primary_index"));
    q.cluster = static_cast<int>(hp.D(r, "cluster_index"));
    q.u = uIn + 10. * hp.D(r, "u_rel_cm");
    q.v = 10. * hp.D(r, "v_abs_cm");
    q.w = wIn + 10. * hp.D(r, "w_rel_cm");
    if (!prim.emplace(q.index, q).second) throw std::runtime_error("Duplicate primary_index in heed primaries");
    clusters.insert(q.cluster);
  }
  double worst = 0.;   // distance of each primary from the straight chord in u at its v [mm]
  for (auto& kv : prim) {
    const double f = (kv.second.v - vIn) / (vOut - vIn);
    worst = std::max(worst, std::abs(kv.second.u - (uIn + f * (uOut - uIn))));
  }
  if (worst > 0.5) throw std::runtime_error("Primary electrons up to " + std::to_string(worst) +
                                            " mm from the chord in u: coordinate convention not as assumed");

  // ---- avalanche per primary (largest wire if several)
  Csv ws(in + "/microscopic_wire_seed.csv");
  std::set<double> wiresHit;
  for (std::size_t r = 0; r < ws.N(); ++r) {
    const int i = static_cast<int>(ws.D(r, "primary_index"));
    if (i < 0) continue;   // the per-muon summary row
    auto it = prim.find(i);
    if (it == prim.end()) throw std::runtime_error("wire_seed primary " + std::to_string(i) + " not in heed primaries");
    const double ions = ws.D(r, "ion_births");
    bool okT = false, okW = false, okS = false;
    const double t = ws.D(r, "mean_t_birth_ns", &okT), wb = ws.D(r, "mean_w_birth_global_mm", &okW),
                 sw = ws.D(r, "sigma_w_birth_mm", &okS);
    if (ions > it->second.ions && okT && okW) {
      it->second.avalanche = ions > 0.;
      it->second.ions = ions; it->second.tBirth = t; it->second.wBirth = wb; it->second.wSigma = okS ? sw : 0.;
      it->second.wireU = ws.D(r, "wire_u_global_mm");
    }
  }
  for (auto& kv : prim) if (kv.second.avalanche) wiresHit.insert(kv.second.wireU);
  std::size_t nAval = 0; double totIons = 0.;
  for (auto& kv : prim) if (kv.second.avalanche) { ++nAval; totIons += kv.second.ions; }
  if (!nAval) throw std::runtime_error("No avalanche in this muon");
  const double wireU = prim.begin()->second.avalanche ? prim.begin()->second.wireU : *wiresHit.begin();

  // ---- sampled ion births
  Csv ib(in + "/microscopic_ion_birth_sample.csv");
  struct Ion { int primary; double du, dv, w, weight; };
  std::vector<Ion> ions;
  std::size_t inside = 0, far = 0;
  for (std::size_t r = 0; r < ib.N(); ++r) {
    Ion x{static_cast<int>(ib.D(r, "primary_index")), ib.D(r, "u_mm"), ib.D(r, "v_mm"), wIn + ib.D(r, "w_mm"),
          ib.D(r, "reservoir_weight")};
    const double rad = std::hypot(x.du, x.dv) * 1000.;
    if (rad < 14.) ++inside;
    if (rad > 500.) ++far;
    if (!prim.count(x.primary) || !prim[x.primary].avalanche)
      throw std::runtime_error("Ion sample row " + std::to_string(r + 2) + " for a primary without avalanche");
    ions.push_back(x);
  }
  if (inside > ions.size() / 100 || far > ions.size() / 100)
    throw std::runtime_error("Ion births not within 14-500 um of the wire centre: u_mm/v_mm convention not as assumed");

  std::unique_ptr<TFile> file(TFile::Open((out + "/event_display.root").c_str(), "CREATE"));
  if (!file || file->IsZombie()) throw std::runtime_error("Could not open ROOT output in " + out);
  TNamed prov("provenance", ("Muon archive: " + in + "; CSV inputs only; " + tag).c_str());
  prov.Write();
  const std::string line1 = Form("%s: p = %.2f GeV/c, #theta_{u} = %.2f#circ, #theta_{w} = %.1f#circ, path %.2f mm, "
                                 "Geant4 E_{dep} = %.0f eV", tag.c_str(), p, thU, thW, path, edep);
  const std::string line2 = Form("Heed: %zu primary electrons in %zu clusters; %zu avalanches, %.2f #times 10^{6} ions "
                                 "(%.0f fC)", prim.size(), clusters.size(), nAval, totIons / 1e6, totIons * 1.602176634e-4);

  // ---- 30: cross-section (u, v)
  {
    const double uc = wireU;
    TCanvas c("c30", "", 900, EqualAspectHeight(2.5 * kPitch, 2. * kHalfGap + .8)); CanvasStyle(c);
    auto fr = Frame("h30_frame", uc - 1.25 * kPitch, uc + 1.25 * kPitch, -kHalfGap - .4, kHalfGap + .4,
                    "u, across the wires [mm]", "v, across the gap [mm]");
    fr->Draw("AXIS");
    for (double s : {-kHalfGap, kHalfGap}) {
      TLine* l = new TLine(uc - 1.25 * kPitch, s, uc + 1.25 * kPitch, s);
      l->SetLineColor(kGray + 2); l->SetLineWidth(6); l->Draw();
    }
    for (int k = -1; k <= 1; ++k) {
      TMarker* m = new TMarker(uc + k * kPitch, 0., 20);
      m->SetMarkerColor(kBlack); m->SetMarkerSize(1.1); m->Draw();
      TLine* b = new TLine(uc + (k + .5) * kPitch, -kHalfGap, uc + (k + .5) * kPitch, kHalfGap);
      b->SetLineStyle(3); b->SetLineColor(kGray + 1); b->SetLineWidth(1); b->Draw();
    }
    TLine chord(uIn, vIn, uOut, vOut);
    chord.SetLineColor(kBlack); chord.SetLineWidth(2); chord.SetLineStyle(2); chord.Draw();
    std::vector<std::unique_ptr<TGraph>> cls(kNClass);
    std::vector<double> zu, zv;
    for (int k = 0; k < kNClass; ++k) {
      std::vector<double> x, y;
      for (auto& kv : prim)
        if (kv.second.avalanche && Class(kv.second.tBirth) == k) { x.push_back(kv.second.u); y.push_back(kv.second.v); }
      if (x.empty()) continue;
      cls[k].reset(new TGraph(static_cast<int>(x.size()), x.data(), y.data()));
      cls[k]->SetName(Form("g30_primaries_class%d", k));
      cls[k]->SetMarkerStyle(20); cls[k]->SetMarkerSize(1.3); cls[k]->SetMarkerColor(kClassColor[k]);
      cls[k]->Draw("P SAME");
    }
    for (auto& kv : prim) if (!kv.second.avalanche) { zu.push_back(kv.second.u); zv.push_back(kv.second.v); }
    std::unique_ptr<TGraph> gz;
    if (!zu.empty()) {
      gz.reset(new TGraph(static_cast<int>(zu.size()), zu.data(), zv.data()));
      gz->SetName("g30_primaries_no_avalanche");
      gz->SetMarkerStyle(24); gz->SetMarkerSize(1.5); gz->SetMarkerColor(kBlack); gz->Draw("P SAME");
    }
    auto* leg = Legend(.565, .50, .945, .72, .024);
    leg->AddEntry(&chord, "Geant4 muon chord", "l");
    for (int k = 0; k < kNClass; ++k) if (cls[k]) leg->AddEntry(cls[k].get(), kClassLabel[k], "p");
    if (gz) leg->AddEntry(gz.get(), Form("no avalanche ions (%zu)", zu.size()), "p");
    leg->Draw();
    TLatex a; a.SetTextFont(42); a.SetTextSize(.024); a.SetTextColor(kGray + 3);
    a.DrawLatex(uc - 1.2 * kPitch, kHalfGap + .12, "cathode strip plane");
    a.DrawLatex(uc - 1.2 * kPitch, -kHalfGap - .30, "cathode strip plane");
    a.DrawLatex(uc + .12, .22, "collecting wire");
    a.SetTextSize(.021);
    a.DrawLatex(uc - 1.2 * kPitch, -2.55, "dotted: cell boundaries; wires not to scale");
    a.DrawLatex(uc - 1.2 * kPitch, -2.80, "markers: where Heed created each electron");
    Header(line1, line2);
    c.RedrawAxis();
    file->cd(); chord.Write("l30_chord");
    for (auto& g : cls) if (g) g->Write();
    if (gz) gz->Write();
    c.SaveAs((out + "/30_event_display_cross_section.png").c_str());
  }
  // ---- 31: ion clouds at the wire (um), wire to scale
  {
    const double lim = 60.;
    TCanvas c("c31", "", 900, EqualAspectHeight(2. * lim, 2. * lim)); CanvasStyle(c);
    auto fr = Frame("h31_frame", -lim, lim, -lim, lim, "u #minus u_{wire} [#mum]", "v [#mum]");
    fr->Draw("AXIS");
    TEllipse wire(0., 0., 15., 15.);
    wire.SetFillColor(kGray); wire.SetLineColor(kGray + 2); wire.Draw();
    std::vector<std::unique_ptr<TGraph>> cls(kNClass);
    for (int k = 0; k < kNClass; ++k) {
      std::vector<double> x, y;
      for (auto& q : ions)
        if (Class(prim[q.primary].tBirth) == k && std::abs(prim[q.primary].wireU - wireU) < 1e-6) {
          x.push_back(1000. * q.du); y.push_back(1000. * q.dv);
        }
      if (x.empty()) continue;
      cls[k].reset(new TGraph(static_cast<int>(x.size()), x.data(), y.data()));
      cls[k]->SetName(Form("g31_ion_births_class%d", k));
      cls[k]->SetMarkerStyle(20); cls[k]->SetMarkerSize(.35); cls[k]->SetMarkerColor(kClassColor[k]);
      cls[k]->Draw("P SAME");
    }
    auto* leg = Legend(.62, .64, .945, .775, .024);
    for (int k = 0; k < kNClass; ++k) if (cls[k]) leg->AddEntry(cls[k].get(), kClassLabel[k], "p");
    leg->Draw();
    TLatex a; a.SetTextFont(42); a.SetTextSize(.023); a.SetTextColor(kGray + 3);
    a.DrawLatex(-lim + 4., -lim + 10., "grey disc: 30 #mum wire, to scale");
    a.DrawLatex(-lim + 4., -lim + 4., Form("256 sampled ion births per avalanche (%zu points)", ions.size()));
    Header(line1, "Ion clouds: where Garfield++ avalanche ions are born, around the collecting wire");
    c.RedrawAxis();
    file->cd(); for (auto& g : cls) if (g) g->Write();
    c.SaveAs((out + "/31_ion_clouds_at_wire.png").c_str());
  }
  // ---- 32: side view (w, v)
  {
    double wlo = std::min(wIn, wOut), whi = std::max(wIn, wOut);
    for (auto& kv : prim) { wlo = std::min(wlo, kv.second.w); whi = std::max(whi, kv.second.w);
      if (kv.second.avalanche) { wlo = std::min(wlo, kv.second.wBirth - kv.second.wSigma);
                                 whi = std::max(whi, kv.second.wBirth + kv.second.wSigma); } }
    const double pad = .35 * (whi - wlo) + .2;
    TCanvas c("c32", "", 900, 880); CanvasStyle(c);
    auto fr = Frame("h32_frame", wlo - pad, whi + pad, -kHalfGap - .4, kHalfGap + .4, "w, along the wires [mm]",
                    "v, across the gap [mm]");
    fr->Draw("AXIS");
    for (double s : {-kHalfGap, kHalfGap}) {
      TLine* l = new TLine(wlo - pad, s, whi + pad, s); l->SetLineColor(kGray + 2); l->SetLineWidth(6); l->Draw();
    }
    TLine wl(wlo - pad, 0., whi + pad, 0.); wl.SetLineColor(kGray + 1); wl.SetLineWidth(2); wl.Draw();
    TLine chord(wIn, vIn, wOut, vOut); chord.SetLineWidth(2); chord.SetLineStyle(2); chord.Draw();
    std::vector<std::unique_ptr<TGraph>> pts, births;
    for (int k = 0; k < kNClass; ++k) {
      std::vector<double> x, y, bx, by;
      for (auto& kv : prim)
        if (kv.second.avalanche && Class(kv.second.tBirth) == k) {
          x.push_back(kv.second.w); y.push_back(kv.second.v);
          bx.push_back(kv.second.wBirth); by.push_back(0.);
          TLine* link = new TLine(kv.second.w, kv.second.v, kv.second.wBirth, 0.);
          link->SetLineColor(kClassColor[k]); link->SetLineWidth(1); link->SetLineStyle(3); link->Draw();
        }
      if (x.empty()) continue;
      pts.emplace_back(new TGraph(static_cast<int>(x.size()), x.data(), y.data()));
      pts.back()->SetName(Form("g32_primaries_class%d", k));
      pts.back()->SetMarkerStyle(20); pts.back()->SetMarkerSize(1.3); pts.back()->SetMarkerColor(kClassColor[k]);
      pts.back()->Draw("P SAME");
      births.emplace_back(new TGraph(static_cast<int>(bx.size()), bx.data(), by.data()));
      births.back()->SetName(Form("g32_avalanche_w_class%d", k));
      births.back()->SetMarkerStyle(33); births.back()->SetMarkerSize(1.8); births.back()->SetMarkerColor(kClassColor[k]);
      births.back()->Draw("P SAME");
    }
    auto* leg = Legend(.16, .60, .54, .76, .024);
    leg->AddEntry(&chord, "Geant4 muon chord", "l");
    if (!pts.empty()) leg->AddEntry(pts.front().get(), "primary electron (start)", "p");
    if (!births.empty()) leg->AddEntry(births.front().get(), "its avalanche on the wire (mean w)", "p");
    leg->Draw();
    TLatex a; a.SetTextFont(42); a.SetTextSize(.021); a.SetTextColor(kGray + 3);
    a.SetTextAlign(31);
    a.DrawLatex(whi + pad - .05, -2.30, "grey line: wire plane");
    a.DrawLatex(whi + pad - .05, -2.55, "dotted: start to avalanche, not the drift path");
    a.DrawLatex(whi + pad - .05, -2.80, "colours: avalanche birth time (as in the cross-section)");
    Header(line1, "Side view along the wire: electrons drift to the wire almost at constant w");
    c.RedrawAxis();
    file->cd(); chord.Write("l32_chord");
    for (auto& g : pts) g->Write();
    for (auto& g : births) g->Write();
    c.SaveAs((out + "/32_event_display_side_view.png").c_str());
  }
  // ---- 33: ion-birth angle around the wire, weighted by ions
  {
    auto h = std::unique_ptr<TH1D>(new TH1D("h33_theta", "", 72, -180., 180.));
    h->SetDirectory(nullptr); h->Sumw2();
    double sw = 0., c1 = 0., s1 = 0., c2 = 0., s2 = 0., a = 0.;
    for (auto& q : ions) {
      if (std::abs(prim[q.primary].wireU - wireU) > 1e-6) continue;
      const double th = std::atan2(q.dv, q.du);
      h->Fill(th * 180. / M_PI, q.weight);
      sw += q.weight; c1 += q.weight * std::cos(th); s1 += q.weight * std::sin(th);
      c2 += q.weight * std::cos(2. * th); s2 += q.weight * std::sin(2. * th);
      a += q.weight * (std::sin(th) > 0. ? 1. : (std::sin(th) < 0. ? -1. : 0.));
    }
    if (sw <= 0.) throw std::runtime_error("No weighted ion births for figure 33");
    h->Scale(1. / sw);
    h->SetLineColor(kBlack); h->SetLineWidth(3);
    h->GetXaxis()->SetTitle("Ion birth angle around the wire #theta [deg]  (0 = +u, 90 = +v)");
    h->GetYaxis()->SetTitle("Fraction of ions / 5#circ");
    h->GetXaxis()->SetNdivisions(512); h->GetYaxis()->SetNdivisions(505);
    h->SetMinimum(0.); h->SetMaximum(h->GetMaximum() * 1.6);
    TCanvas c("c33", "", 1000, 730);
    c.SetFillColor(kWhite); c.SetLeftMargin(.15); c.SetRightMargin(.055); c.SetTopMargin(.075); c.SetBottomMargin(.135);
    h->Draw("HIST");
    TLatex t; t.SetNDC(); t.SetTextColor(kBlack);
    t.SetTextFont(62); t.SetTextSize(.043); t.DrawLatex(.19, .89, "NA60+");
    t.SetTextFont(42); t.SetTextSize(.038); t.DrawLatex(.338, .89, "Simulation");
    t.SetTextSize(.029); t.DrawLatex(.19, .847, kSubtitle);
    t.SetTextSize(.027); t.DrawLatex(.19, .808, Form("%s, all avalanches on the collecting wire, weighted by ions", tag.c_str()));
    t.SetTextSize(.027);
    t.DrawLatex(.55, .74, Form("C_{1} = %.2f   S_{1} = %.2f", c1 / sw, s1 / sw));
    t.DrawLatex(.55, .70, Form("C_{2} = %.2f   S_{2} = %.2f", c2 / sw, s2 / sw));
    t.DrawLatex(.55, .66, Form("A = #LTsgn sin#theta#GT = %.2f", a / sw));
    c.RedrawAxis();
    file->cd(); h->Write();
    c.SaveAs((out + "/33_ion_birth_angle.png").c_str());
    std::cout << "  muon-level angular moments (ion weighted): C1 " << c1 / sw << " S1 " << s1 / sw << " C2 " << c2 / sw
              << " S2 " << s2 / sw << " A " << a / sw << "\n";
  }
  file->Write();
  file->Close();
  std::cout << "PASS event display " << tag << ": " << prim.size() << " primaries, " << clusters.size() << " clusters, "
            << nAval << " avalanches, " << ions.size() << " sampled ion births, wires hit " << wiresHit.size()
            << ", max primary distance from chord in u " << worst << " mm\n  output " << out << "\n";
}
