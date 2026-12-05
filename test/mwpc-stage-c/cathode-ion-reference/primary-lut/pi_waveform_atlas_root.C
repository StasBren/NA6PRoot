// NA60+ 2100 V: ATLAS/ROOT-style PI waveform figures from an EXISTING mip_chain_c33.py analysis directory
// (central33 v2 bounded K2A replay of the 977 archived microscopic muons). Reads CSV tables only: no Geant4, Heed,
// Garfield++, K2A or archive access. PNG per figure plus one ROOT file with every drawn object (no PDF).
//
//   root -l -b -q 'pi_waveform_atlas_root.C("ANALYSIS_DIR","NEW_OUT_DIR"[,"MATCH_DIR"[,"EDEP2M_DIR"]])'
//   MATCH_DIR: pi_landau_match.py output on the same mip_events.csv (Geant4 Edep join; enables figure 26)
//   EDEP2M_DIR: pi_edep_2m_reference.py output (optional 2M-parent Geant4 Edep reference curve in figure 26)
//
// Inputs (all written by mip_chain_c33.py analyze):
//   mip_events.csv, electron_gain.csv, frozen_vs_central33.csv, [seven_wire_vs_central33_q100.csv]
//   root_inputs/{fraction_vs_time,peak_vs_tp,examples_meta,examples_waveforms,examples_shaped}.csv
// Figures (numbering continues pi_landau_atlas_root.C 01-10):
//   11-13  example muon(s): induced current, integrated charge and CR-RC^3 stand-in output per plane
//   14     U, V, U+V ion signal and prompt-electron signal / avalanche ion charge vs integration time
//   15     CR-RC^3 stand-in plane-sum and lead-strip peak / avalanche ion charge vs peaking time
//   16     induced U+V charge per muon at 100 ns, 500 ns and 7 us
//   17     CR-RC^3 stand-in plane-sum peak per muon (Tp = 100 ns), U and V
//   18     central33 v2 vs frozen K2A, same muons: relative difference of the induced charge
//   19     central33 v2 vs seven-wire v2b, 100 ns (only if the comparison table exists)
//   20     ions per Heed primary electron (single-electron gain), all 977 muons
//   21     U+V ion fraction vs time: frozen K2A on its muons, central33 on the same muons (model change), central33 on
//          all its accepted muons and on the recovered ones (selection change)
//   22-23  avalanche ion charge and Heed electrons per muon (K2A-independent) for all 977, frozen-accepted,
//          central33-accepted, recovered and blocked: what each kernel's acceptance selects
//   24     stand-in peak / ion charge vs Tp for the same populations as 21
//   25     the "30-40%": the same integrals under five explicit definitions (numerator, denominator, planes)
//   26     Geant4 Edep of the matched archived muons and, if given, the 2M-parent reference (equal channel weights)
//   34     all long-tailed per-muon distributions of the chain divided by their own means (Edep if MATCH_DIR is given,
//          Heed electrons, avalanche ions, induced U+V charge at 100 ns and 7 us, stand-in peak), with the per-muon
//          spread of each later factor; also 11b/11c (log-time and log-log current) and 16b (charge vs log time)
// Arithmetic mean and RMS (about the mean) only. The amplifier is a CR-RC^3 stand-in, not the VMM3a response.
#include <TCanvas.h>
#include <TColor.h>
#include <TFile.h>
#include <TGaxis.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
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
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace PIWaveRoot {
const char* kSubtitle = "MWPC | +2100 V | Ar/CO_{2} (70:30) | B = 0";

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
  bool Has(const std::string& c) const { return index.count(c) > 0; }
  const std::string& S(std::size_t r, const std::string& c) const {
    auto it = index.find(c);
    if (it == index.end()) throw std::runtime_error(file + " missing column " + c);
    return rows.at(r).at(it->second);
  }
  double D(std::size_t r, const std::string& c) const {
    const std::string& v = S(r, c);
    std::size_t done = 0;
    double d = 0.;
    try { d = std::stod(v, &done); } catch (...) { done = 0; }
    if (v.empty() || done != v.size() || !std::isfinite(d))
      throw std::runtime_error(file + " row " + std::to_string(r + 2) + ": invalid " + c + "='" + v + "'");
    return d;
  }
  std::size_t N() const { return rows.size(); }
};

bool True(const std::string& s) {
  if (s == "True" || s == "true") return true;
  if (s == "False" || s == "false") return false;
  throw std::runtime_error("Unexpected boolean '" + s + "'");
}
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
  TGaxis::SetMaxDigits(4);   // no x10^3 exponents on time (ns) and count axes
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
TLegend* Legend(double x1, double y1, double x2, double y2, double size = .030) {
  auto* l = new TLegend(x1, y1, x2, y2);
  l->SetBorderSize(0); l->SetFillStyle(0); l->SetTextFont(42); l->SetTextSize(size);
  return l;
}
void Note(double x, double y, const std::string& s, double size = .027, int color = kBlack) {
  TLatex a; a.SetNDC(); a.SetTextFont(42); a.SetTextSize(size); a.SetTextColor(color);
  a.DrawLatex(x, y, s.c_str());
}
std::unique_ptr<TH1D> Hist(const std::string& name, const std::vector<double>& x, double lo, double hi, int nb,
                           int color, int style, const std::string& xt, const std::string& yt) {
  auto h = std::unique_ptr<TH1D>(new TH1D(name.c_str(), "", nb, lo, hi));
  h->SetDirectory(nullptr); h->Sumw2();
  for (double z : x) h->Fill(z);
  h->SetLineColor(color); h->SetLineWidth(3); h->SetLineStyle(style); h->SetFillStyle(0);
  h->GetXaxis()->SetTitle(xt.c_str()); h->GetYaxis()->SetTitle(yt.c_str());
  h->GetXaxis()->SetNdivisions(510); h->GetYaxis()->SetNdivisions(505);
  return h;
}
const int kColors[] = {kBlue + 1, kOrange + 7, kGreen + 2, kMagenta + 1, kCyan + 2, kRed + 1};
const char* PlaneName(const std::string& p) { return p == "U" ? "U plane" : "V plane"; }

// ------------------------------------------------------------------------------------------------ example muons
struct Example {
  std::string event, cls;
  double ion = 0.;
  int electrons = 0;
  bool frozen = false;
  std::map<std::string, int> lead;
};
void PlotExamples(const std::string& in, const std::string& dir, TFile& root) {
  Csv meta(in + "/root_inputs/examples_meta.csv");
  Csv wf(in + "/root_inputs/examples_waveforms.csv");
  Csv sh(in + "/root_inputs/examples_shaped.csv");
  for (std::size_t r = 0; r < meta.N(); ++r) {
    Example e;
    e.event = meta.S(r, "event"); e.cls = meta.S(r, "k2a_class"); e.ion = meta.D(r, "ion_charge_fC");
    e.electrons = int(meta.D(r, "electrons")); e.frozen = True(meta.S(r, "frozen_k2a_usable"));
    e.lead["U"] = int(meta.D(r, "U_lead_strip")); e.lead["V"] = int(meta.D(r, "V_lead_strip"));
    const std::string tag = e.event + ": " + std::to_string(e.electrons) + " Heed e^{-}, " +
                            Form("%.0f", e.ion) + " fC ions; " + (e.frozen ? "" : "recovered, ") + e.cls;
    for (const std::string p : {"U", "V"}) {
      // strip -> per-bin current (ion + prompt electron), fC/ns on 10 ns bins
      std::map<int, std::vector<std::pair<double, double>>> cur;
      for (std::size_t k = 0; k < wf.N(); ++k) {
        if (wf.S(k, "event") != e.event || wf.S(k, "plane") != p) continue;
        cur[int(wf.D(k, "strip"))].push_back({wf.D(k, "t_ns"), wf.D(k, "ion_fC_ns") + wf.D(k, "electron_fC_ns")});
      }
      if (cur.empty()) throw std::runtime_error("No example waveform for " + e.event + " " + p);
      const std::size_t nb = cur.begin()->second.size();
      std::vector<double> sum(nb, 0.), tc(nb, 0.);
      for (auto& kv : cur) {
        if (kv.second.size() != nb) throw std::runtime_error("Ragged example waveform");
        for (std::size_t b = 0; b < nb; ++b) { sum[b] += kv.second[b].second; tc[b] = kv.second[b].first; }
      }
      const int L = e.lead[p];
      std::vector<int> show;
      for (int s = L - 2; s <= L + 2; ++s) if (cur.count(s)) show.push_back(s);
      // ---- 11 current
      {
        TCanvas c(("c11_" + e.event + p).c_str(), "", 1000, 730); CanvasStyle(c);
        double ymax = *std::max_element(sum.begin(), sum.end()), ymin = 0.;
        for (int s : show) for (auto& q : cur[s]) ymin = std::min(ymin, q.second);
        auto* fr = c.DrawFrame(0., ymin * 1.15, 1000., ymax * 1.55, ";Time [ns];Induced current [fC/ns]");
        fr->GetYaxis()->SetTitleOffset(1.38);
        auto* leg = Legend(.62, .46, .92, .73, .028);
        std::vector<double> t1, y1;
        for (std::size_t b = 0; b < nb && tc[b] <= 1000.; ++b) { t1.push_back(tc[b]); y1.push_back(sum[b]); }
        auto* gs = new TGraph(t1.size(), t1.data(), y1.data());
        gs->SetLineColor(kBlack); gs->SetLineWidth(4); gs->Draw("L SAME");
        leg->AddEntry(gs, "Sum of strips", "l");
        root.cd(); gs->Write(("g_current_sum_" + e.event + "_" + p).c_str());
        int ci = 0;
        for (int s : show) {
          std::vector<double> t, y;
          for (auto& q : cur[s]) if (q.first <= 1000.) { t.push_back(q.first); y.push_back(q.second); }
          auto* g = new TGraph(t.size(), t.data(), y.data());
          g->SetLineColor(kColors[ci++ % 6]); g->SetLineWidth(2); g->SetLineStyle(s == L ? 1 : 2);
          g->Draw("L SAME");
          leg->AddEntry(g, Form("Strip %d%s", s, s == L ? " (lead)" : ""), "l");
          g->Write(Form("g_current_%s_%s_strip%d", e.event.c_str(), p.c_str(), s));
        }
        leg->Draw();
        Header(std::string(PlaneName(p)) + "; ion + prompt-electron current, 10 ns bins");
        Note(.19, .77, tag, .025, kGray + 2);
        Save(c, dir, "11_" + e.event + "_" + p + "_current");
      }
      // ---- 11b the same current on a log time axis, full 7 us (linear current axis: strip currents change sign)
      {
        TCanvas c(("c11b_" + e.event + p).c_str(), "", 1000, 730); CanvasStyle(c); c.SetLogx(1);
        double ymax = *std::max_element(sum.begin(), sum.end()), ymin = 0.;
        for (int s : show) for (auto& q : cur[s]) ymin = std::min(ymin, q.second);
        auto* fr = c.DrawFrame(5., ymin * 1.15, 7000., ymax * 1.55, ";Time [ns];Induced current [fC/ns]");
        fr->GetYaxis()->SetTitleOffset(1.38);
        auto* leg = Legend(.62, .46, .92, .73, .028);
        std::vector<double> t1, y1;
        for (std::size_t b = 0; b < nb; ++b) if (tc[b] > 0.) { t1.push_back(tc[b]); y1.push_back(sum[b]); }
        auto* gs = new TGraph(t1.size(), t1.data(), y1.data());
        gs->SetLineColor(kBlack); gs->SetLineWidth(4); gs->Draw("L SAME");
        leg->AddEntry(gs, "Sum of strips", "l");
        root.cd(); gs->Write(("g_current_logt_sum_" + e.event + "_" + p).c_str());
        int ci = 0;
        for (int s : show) {
          std::vector<double> t, y;
          for (auto& q : cur[s]) if (q.first > 0.) { t.push_back(q.first); y.push_back(q.second); }
          auto* g = new TGraph(t.size(), t.data(), y.data());
          g->SetLineColor(kColors[ci++ % 6]); g->SetLineWidth(2); g->SetLineStyle(s == L ? 1 : 2);
          g->Draw("L SAME");
          leg->AddEntry(g, Form("Strip %d%s", s, s == L ? " (lead)" : ""), "l");
        }
        leg->Draw();
        Header(std::string(PlaneName(p)) + "; ion + prompt-electron current, 10 ns bins, log time");
        Note(.19, .77, tag, .025, kGray + 2);
        Save(c, dir, "11b_" + e.event + "_" + p + "_current_logt");
      }
      // ---- 11c plane-sum current on log-log axes with a 1/t guide (positive bins only)
      {
        std::vector<double> t1, y1;
        for (std::size_t b = 0; b < nb; ++b) if (tc[b] > 0. && sum[b] > 0.) { t1.push_back(tc[b]); y1.push_back(sum[b]); }
        if (t1.size() >= 2) {
          TCanvas c(("c11c_" + e.event + p).c_str(), "", 1000, 730); CanvasStyle(c); c.SetLogx(1); c.SetLogy(1);
          const double ymax = *std::max_element(y1.begin(), y1.end()), ymin = *std::min_element(y1.begin(), y1.end());
          auto* fr = c.DrawFrame(5., std::max(ymin * .5, ymax * 1e-5), 7000., ymax * 30.,
                                 ";Time [ns];Plane-sum induced current [fC/ns]");
          fr->GetYaxis()->SetTitleOffset(1.38);
          auto* gs = new TGraph(t1.size(), t1.data(), y1.data());
          gs->SetLineColor(kBlack); gs->SetLineWidth(4); gs->Draw("L SAME");
          // 1/t guide through the sum at the bin nearest 100 ns (a slope reference, not a fit)
          std::size_t k100 = 0;
          for (std::size_t b = 0; b < t1.size(); ++b) if (std::abs(t1[b] - 100.) < std::abs(t1[k100] - 100.)) k100 = b;
          const double a = y1[k100] * t1[k100];
          auto* guide = new TGraph(2);
          guide->SetPoint(0, 20., a / 20.); guide->SetPoint(1, 7000., a / 7000.);
          guide->SetLineColor(kRed + 1); guide->SetLineWidth(2); guide->SetLineStyle(7); guide->Draw("L SAME");
          auto* leg = Legend(.55, .62, .92, .73, .028);
          leg->AddEntry(gs, "Sum of strips", "l");
          leg->AddEntry(guide, "#propto 1/t through 100 ns (guide)", "l");
          leg->Draw();
          Header(std::string(PlaneName(p)) + "; plane sum, bins with positive current only");
          Note(.19, .77, tag, .025, kGray + 2);
          root.cd(); gs->Write(("g_current_loglog_sum_" + e.event + "_" + p).c_str());
          guide->Write(("g_current_inv_t_guide_" + e.event + "_" + p).c_str());
          Save(c, dir, "11c_" + e.event + "_" + p + "_current_loglog");
        }
      }
      // ---- 12 integrated charge (log time)
      {
        TCanvas c(("c12_" + e.event + p).c_str(), "", 1000, 730); CanvasStyle(c); c.SetLogx(1);
        std::vector<double> te, qs(nb, 0.);
        double acc = 0.;
        for (std::size_t b = 0; b < nb; ++b) { acc += sum[b] * 10.; qs[b] = acc; te.push_back(tc[b] + 5.); }
        double ymin = 0.;
        std::map<int, std::vector<double>> qstrip;
        for (int s : show) {
          double a = 0.;
          for (auto& q : cur[s]) { a += q.second * 10.; qstrip[s].push_back(a); ymin = std::min(ymin, a); }
        }
        auto* fr = c.DrawFrame(10., ymin * 1.2, 7000., acc * 1.6, ";Integration time [ns];Induced charge [fC]");
        fr->GetYaxis()->SetTitleOffset(1.38);
        auto* leg = Legend(.19, .48, .50, .74, .028);
        auto* gs = new TGraph(nb, te.data(), qs.data());
        gs->SetLineColor(kBlack); gs->SetLineWidth(4); gs->Draw("L SAME");
        leg->AddEntry(gs, Form("Sum of strips (%.1f fC at 7 #mus)", acc), "l");
        root.cd(); gs->Write(("g_charge_sum_" + e.event + "_" + p).c_str());
        int ci = 0;
        for (int s : show) {
          auto* g = new TGraph(nb, te.data(), qstrip[s].data());
          g->SetLineColor(kColors[ci++ % 6]); g->SetLineWidth(2); g->SetLineStyle(s == L ? 1 : 2); g->Draw("L SAME");
          leg->AddEntry(g, Form("Strip %d%s", s, s == L ? " (lead)" : ""), "l");
          g->Write(Form("g_charge_%s_%s_strip%d", e.event.c_str(), p.c_str(), s));
        }
        leg->Draw();
        Header(std::string(PlaneName(p)) + "; charge at the end of each 10 ns bin");
        Note(.19, .77, tag, .025, kGray + 2);
        Save(c, dir, "12_" + e.event + "_" + p + "_charge");
      }
      // ---- 13 CR-RC^3 stand-in output of the plane sum
      {
        std::map<double, std::pair<std::vector<double>, std::vector<double>>> y;
        for (std::size_t k = 0; k < sh.N(); ++k) {
          if (sh.S(k, "event") != e.event || sh.S(k, "plane") != p) continue;
          auto& v = y[sh.D(k, "tp_ns")];
          v.first.push_back(sh.D(k, "t_ns")); v.second.push_back(sh.D(k, "sum_out_fC"));
        }
        if (y.empty()) throw std::runtime_error("No shaped example for " + e.event + " " + p);
        double ymax = 0.;
        for (auto& kv : y) ymax = std::max(ymax, *std::max_element(kv.second.second.begin(), kv.second.second.end()));
        TCanvas c(("c13_" + e.event + p).c_str(), "", 1000, 730); CanvasStyle(c);
        auto* fr = c.DrawFrame(0., 0., 1500., ymax * 1.55, ";Time [ns];CR-RC^{3} stand-in output [fC-equiv.]");
        fr->GetYaxis()->SetTitleOffset(1.38);
        auto* leg = Legend(.60, .50, .92, .73, .028);
        int ci = 0;
        root.cd();
        for (auto& kv : y) {
          auto* g = new TGraph(kv.second.first.size(), kv.second.first.data(), kv.second.second.data());
          g->SetLineColor(kColors[ci++ % 6]); g->SetLineWidth(3); g->Draw("L SAME");
          const double pk = *std::max_element(kv.second.second.begin(), kv.second.second.end());
          leg->AddEntry(g, Form("T_{p} = %.0f ns: peak %.1f", kv.first, pk), "l");
          g->Write(Form("g_shaped_%s_%s_tp%.0f", e.event.c_str(), p.c_str(), kv.first));
        }
        leg->Draw();
        Header(std::string(PlaneName(p)) + " sum; not the VMM3a response");
        Note(.19, .77, tag, .025, kGray + 2);
        Save(c, dir, "13_" + e.event + "_" + p + "_amplifier");
      }
    }
  }
}

// ---------------------------------------------------------------------------------------------- ensemble figures
TGraphErrors* Series(const Csv& f, const std::string& sample, const std::string& xcol, const std::string& m,
                     const std::string& r, const std::string& plane = "") {
  std::vector<double> x, y, ey;
  for (std::size_t k = 0; k < f.N(); ++k) {
    if (f.S(k, "sample") != sample) continue;
    if (!plane.empty() && f.S(k, "plane") != plane) continue;
    x.push_back(f.D(k, xcol)); y.push_back(f.D(k, m)); ey.push_back(r.empty() ? 0. : f.D(k, r));
  }
  if (x.empty()) return nullptr;
  std::vector<double> ex(x.size(), 0.);
  return new TGraphErrors(x.size(), x.data(), y.data(), ex.data(), ey.data());
}
int SampleN(const Csv& f, const std::string& sample) {
  for (std::size_t k = 0; k < f.N(); ++k) if (f.S(k, "sample") == sample) return int(f.D(k, "n"));
  return 0;
}
void Mark(TGraphErrors* g, int color, int marker, int style = 1) {
  g->SetLineColor(color); g->SetMarkerColor(color); g->SetMarkerStyle(marker); g->SetMarkerSize(1.3);
  g->SetLineWidth(3); g->SetLineStyle(style);
}

void PlotFraction(const std::string& in, const std::string& dir, TFile& root) {
  Csv f(in + "/root_inputs/fraction_vs_time.csv");
  const int n = SampleN(f, "accepted"), nf = SampleN(f, "frozen_k2a");
  auto* uv = Series(f, "accepted", "t_ns", "UV_mean", "UV_rms");
  auto* u = Series(f, "accepted", "t_ns", "U_mean", "");
  auto* v = Series(f, "accepted", "t_ns", "V_mean", "");
  auto* el = Series(f, "accepted", "t_ns", "eUV_mean", "");
  auto* old = Series(f, "frozen_k2a", "t_ns", "UV_mean", "");
  if (!uv || !u || !v || !el) throw std::runtime_error("fraction_vs_time.csv lacks the accepted sample");
  double ymax = 0.;
  for (int i = 0; i < uv->GetN(); ++i) ymax = std::max(ymax, uv->GetY()[i] + uv->GetEY()[i]);
  TCanvas c("c14", "", 1000, 730); CanvasStyle(c); c.SetLogx(1);
  auto* fr = c.DrawFrame(18., 0., 9500., std::max(60., ymax * 1.45),
                         ";Integration time [ns];Induced signal / avalanche ion charge [%]");
  fr->GetYaxis()->SetTitleOffset(1.38);
  for (double y : {30., 40.}) {
    auto* l = new TLine(18., y, 9500., y); l->SetLineColor(kGray + 1); l->SetLineStyle(3); l->SetLineWidth(2); l->Draw();
  }
  Mark(uv, kBlack, 20); Mark(u, kBlue + 1, 21, 2); Mark(v, kOrange + 7, 22, 2); Mark(el, kGreen + 2, 33, 1);
  uv->Draw("LP SAME"); u->Draw("LP SAME"); v->Draw("LP SAME"); el->Draw("LP SAME");
  auto* leg = Legend(.19, .52, .55, .78, .028);
  leg->AddEntry(uv, "U+V ions, mean #pm RMS", "lep");
  leg->AddEntry(u, "U ions, mean", "lp");
  leg->AddEntry(v, "V ions, mean", "lp");
  leg->AddEntry(el, "U+V prompt electrons, mean", "lp");
  if (old) {
    Mark(old, kRed + 1, 24, 7); old->Draw("P SAME");
    leg->AddEntry(old, Form("U+V ions, frozen K2A (N = %d)", nf), "p");
  }
  leg->Draw();
  Note(.66, .25, "dotted: 30% and 40%", .026, kGray + 2);
  Header(Form("central33 v2 K2A, N = %d muons; charge summed over the first t / 10 ns bins", n));
  root.cd();
  uv->Write("g_UV_ion_fraction"); u->Write("g_U_ion_fraction"); v->Write("g_V_ion_fraction");
  el->Write("g_UV_electron_fraction"); if (old) old->Write("g_UV_ion_fraction_frozen_k2a");
  Save(c, dir, "14_signal_fraction_vs_time");
  std::cout << "U+V ion fraction (mean +- RMS) [%]:";
  for (int i = 0; i < uv->GetN(); ++i) std::cout << " " << uv->GetX()[i] << "ns " << uv->GetY()[i] << "+-" << uv->GetEY()[i];
  std::cout << "\n";
}

void PlotPeakVsTp(const std::string& in, const std::string& dir, TFile& root) {
  Csv f(in + "/root_inputs/peak_vs_tp.csv");
  const int n = SampleN(f, "accepted");
  TCanvas c("c15", "", 1000, 730); CanvasStyle(c);
  double ymax = 0.;
  for (std::size_t k = 0; k < f.N(); ++k) ymax = std::max(ymax, f.D(k, "sum_mean") + f.D(k, "sum_rms"));
  auto* fr = c.DrawFrame(0., 0., 225., ymax * 1.6, ";Peaking time T_{p} [ns];Stand-in peak / avalanche ion charge [%]");
  fr->GetYaxis()->SetTitleOffset(1.38);
  auto* leg = Legend(.19, .50, .62, .78, .027);
  root.cd();
  const int col[2] = {kBlue + 1, kOrange + 7};
  int i = 0;
  for (const std::string p : {"U", "V"}) {
    auto* s = Series(f, "accepted", "tp_ns", "sum_mean", "sum_rms", p);
    auto* l = Series(f, "accepted", "tp_ns", "lead_mean", "", p);
    auto* o = Series(f, "frozen_k2a", "tp_ns", "sum_mean", "", p);
    if (!s || !l) throw std::runtime_error("peak_vs_tp.csv lacks the accepted sample");
    for (int k = 0; k < s->GetN(); ++k) s->SetPoint(k, s->GetX()[k] + (i ? 2. : -2.), s->GetY()[k]);
    Mark(s, col[i], i ? 22 : 20); Mark(l, col[i], i ? 26 : 24, 2);
    s->Draw("LP SAME"); l->Draw("LP SAME");
    leg->AddEntry(s, Form("%s sum, mean #pm RMS", p.c_str()), "lep");
    leg->AddEntry(l, Form("%s lead strip, mean", p.c_str()), "lp");
    s->Write(("g_" + p + "_sum_peak_fraction").c_str()); l->Write(("g_" + p + "_lead_peak_fraction").c_str());
    if (o) {
      Mark(o, kRed + 1, i ? 32 : 25, 7); o->Draw("P SAME");
      leg->AddEntry(o, Form("%s sum, frozen K2A", p.c_str()), "p");
      o->Write(("g_" + p + "_sum_peak_fraction_frozen_k2a").c_str());
    }
    ++i;
  }
  leg->Draw();
  Header(Form("CR-RC^{3} stand-in (not VMM3a) on ion + prompt-electron current; N = %d", n));
  Save(c, dir, "15_amplifier_peak_vs_peaking_time");
}

const int kTimes[] = {25, 50, 100, 200, 500, 1000, 2000, 5000, 7000};   // integration times in mip_events.csv [ns]
struct Accepted {
  std::map<std::string, std::vector<double>> v;
  int n = 0;
};
Accepted ReadAccepted(const std::string& in) {
  Csv f(in + "/mip_events.csv");
  Accepted a;
  const std::vector<std::string> cols = {"ion_charge_fC", "U_tp100_sum_peak_fC", "V_tp100_sum_peak_fC",
                                         "U_tp100_lead_peak_fC", "V_tp100_lead_peak_fC"};
  for (std::size_t r = 0; r < f.N(); ++r) {
    if (!True(f.S(r, "k2a_usable"))) continue;
    ++a.n;
    for (auto& c : cols) a.v[c].push_back(f.D(r, c));
    for (int t : kTimes) {
      const std::string s = std::to_string(t);
      a.v["UV_t" + s].push_back(f.D(r, "U_ion_fC_t" + s) + f.D(r, "V_ion_fC_t" + s) + f.D(r, "U_electron_fC_t" + s) +
                                f.D(r, "V_electron_fC_t" + s));
    }
  }
  if (!a.n) throw std::runtime_error("No accepted muons in mip_events.csv");
  return a;
}

void PlotDistributions(const Accepted& a, const std::string& dir, TFile& root) {
  // 16 induced U+V charge (ions + prompt electrons) at three integration times
  {
    const std::vector<std::pair<std::string, std::string>> k = {
        {"UV_t100", "100 ns"}, {"UV_t500", "500 ns"}, {"UV_t7000", "7 #mus"}};
    const double hi = Quantile(a.v.at("UV_t7000"), .99) * 1.05;
    std::vector<std::unique_ptr<TH1D>> h;
    for (std::size_t i = 0; i < k.size(); ++i)
      h.push_back(Hist("h16_" + k[i].first, a.v.at(k[i].first), 0., hi, 60, kColors[i], 1,
                       "Induced U+V charge per muon [fC]", "Muons / bin"));
    double ymax = 0.; for (auto& x : h) ymax = std::max(ymax, x->GetMaximum());
    TCanvas c("c16", "", 1000, 730); CanvasStyle(c);
    h[0]->SetMaximum(ymax * 1.5); h[0]->SetMinimum(0.); h[0]->Draw("HIST");
    for (std::size_t i = 1; i < h.size(); ++i) h[i]->Draw("HIST SAME");
    auto* leg = Legend(.52, .55, .93, .77, .027);
    root.cd();
    for (std::size_t i = 0; i < k.size(); ++i) {
      const auto& x = a.v.at(k[i].first);
      leg->AddEntry(h[i].get(), Form("t = %s: mean %.1f, RMS %.1f fC", k[i].second.c_str(), Mean(x), Rms(x)), "l");
      h[i]->Write();
    }
    leg->Draw();
    Header(Form("Ions + prompt electrons; N = %d; display to 1.05 #times p99 (7 #mus)", a.n));
    Save(c, dir, "16_induced_charge_UV_distribution");
  }
  // 16b the same U+V charge versus integration time on a log time axis: every muon (faint), mean and RMS
  {
    const int nt = sizeof(kTimes) / sizeof(kTimes[0]);
    std::vector<double> t, m, r, ex(nt, 0.);
    double top = 0.;
    for (int i = 0; i < nt; ++i) {
      const auto& x = a.v.at("UV_t" + std::to_string(kTimes[i]));
      t.push_back(kTimes[i]); m.push_back(Mean(x)); r.push_back(Rms(x));
    }
    top = Quantile(a.v.at("UV_t7000"), .99) * 1.1;
    TCanvas c("c16b", "", 1000, 730); CanvasStyle(c); c.SetLogx(1);
    auto* fr = c.DrawFrame(18., 0., 9000., top, ";Integration time [ns];Induced U+V charge per muon [fC]");
    fr->GetYaxis()->SetTitleOffset(1.38);
    const std::size_t nmu = a.v.at("UV_t7000").size();
    TGraph* one = nullptr;
    for (std::size_t k = 0; k < nmu; ++k) {
      std::vector<double> y;
      for (int i = 0; i < nt; ++i) y.push_back(a.v.at("UV_t" + std::to_string(kTimes[i]))[k]);
      auto* g = new TGraph(nt, t.data(), y.data());
      g->SetLineColorAlpha(kGray + 1, .12); g->SetLineWidth(1); g->Draw("L SAME");
      if (!one) one = g;
    }
    auto* gm = new TGraphErrors(nt, t.data(), m.data(), ex.data(), r.data());
    gm->SetLineColor(kBlack); gm->SetLineWidth(3); gm->SetMarkerStyle(20); gm->SetMarkerSize(1.3);
    gm->Draw("LP SAME");
    auto* leg = Legend(.19, .60, .62, .74, .028);
    leg->AddEntry(gm, Form("Mean of %zu muons, bars: RMS", nmu), "lp");
    auto* sample = new TGraph(1);   // legend sample only: the faint per-muon lines are invisible at legend size
    sample->SetLineColor(kGray + 1); sample->SetLineWidth(2);
    if (one) leg->AddEntry(sample, "Individual muons", "l");
    leg->Draw();
    for (int i = 0; i < nt; ++i)
      if (kTimes[i] == 100 || kTimes[i] == 500 || kTimes[i] == 7000) {
        TLatex l; l.SetTextFont(42); l.SetTextSize(.026);
        if (kTimes[i] == 7000) l.SetTextAlign(31);
        l.DrawLatex(kTimes[i] == 7000 ? t[i] / 1.08 : t[i] * 1.08, m[i] + .04 * top, Form("%.1f", m[i]));
      }
    Header(Form("Ions + prompt electrons; N = %d; display to 1.1 #times p99 (7 #mus)", a.n));
    root.cd(); gm->Write("g16b_UV_charge_mean_rms_vs_time");
    Save(c, dir, "16b_induced_charge_UV_vs_time_logt");
  }
  // 17 stand-in plane-sum peak, Tp = 100 ns
  {
    const auto& u = a.v.at("U_tp100_sum_peak_fC");
    const auto& v = a.v.at("V_tp100_sum_peak_fC");
    const double hi = std::max(Quantile(u, .99), Quantile(v, .99)) * 1.05;
    auto hu = Hist("h17_U", u, 0., hi, 60, kBlue + 1, 1, "CR-RC^{3} stand-in peak, T_{p} = 100 ns [fC-equiv.]", "Muons / bin");
    auto hv = Hist("h17_V", v, 0., hi, 60, kOrange + 7, 2, "", "");
    TCanvas c("c17", "", 1000, 730); CanvasStyle(c);
    hu->SetMaximum(std::max(hu->GetMaximum(), hv->GetMaximum()) * 1.5); hu->SetMinimum(0.);
    hu->Draw("HIST"); hv->Draw("HIST SAME");
    auto* leg = Legend(.50, .62, .93, .77, .028);
    leg->AddEntry(hu.get(), Form("U sum: mean %.1f, RMS %.1f", Mean(u), Rms(u)), "l");
    leg->AddEntry(hv.get(), Form("V sum: mean %.1f, RMS %.1f", Mean(v), Rms(v)), "l");
    leg->Draw();
    Header(Form("Plane sum of strips; not the VMM3a response; N = %d", a.n));
    root.cd(); hu->Write(); hv->Write();
    Save(c, dir, "17_amplifier_peak_distribution_tp100");
  }
}

void PlotRelative(const std::string& path, const std::string& dir, TFile& root, const std::string& stem,
                  const std::vector<std::pair<std::string, std::string>>& cols, const std::string& xtitle,
                  const std::string& header) {
  Csv f(path);
  std::vector<std::vector<double>> x(cols.size());
  for (std::size_t r = 0; r < f.N(); ++r)
    for (std::size_t i = 0; i < cols.size(); ++i)
      if (!f.S(r, cols[i].first).empty()) x[i].push_back(100. * f.D(r, cols[i].first));
  double lim = 0.;
  for (auto& z : x) {
    if (z.empty()) throw std::runtime_error(path + ": empty comparison column");
    std::vector<double> a; for (double q : z) a.push_back(std::abs(q));
    lim = std::max(lim, Quantile(a, .99));
  }
  lim = std::max(lim * 1.2, 1e-4);
  // very small differences: show them in units of 10^-6 (ppm) instead of percent, so no axis exponent is needed
  const bool ppm = lim < 0.1;
  std::string xt = xtitle;
  if (ppm) {
    for (auto& z : x) for (auto& q : z) q *= 1.e4;
    lim *= 1.e4;
    const auto k = xt.rfind("[%]");
    if (k != std::string::npos) xt.replace(k, 3, "[10^{-6}]");
  }
  std::vector<std::unique_ptr<TH1D>> h;
  for (std::size_t i = 0; i < cols.size(); ++i)
    h.push_back(Hist("h_" + stem + "_" + cols[i].first, x[i], -lim, lim, 60, kColors[i], i % 2 ? 2 : 1, xt, "Muons / bin"));
  double ymax = 0.; for (auto& q : h) ymax = std::max(ymax, q->GetMaximum());
  TCanvas c(("c_" + stem).c_str(), "", 1000, 730); CanvasStyle(c);
  h[0]->SetMaximum(ymax * 1.6); h[0]->SetMinimum(0.); h[0]->Draw("HIST");
  for (std::size_t i = 1; i < h.size(); ++i) h[i]->Draw("HIST SAME");
  auto* leg = Legend(.19, .55, .93, .77, .026);
  root.cd();
  for (std::size_t i = 0; i < cols.size(); ++i) {
    leg->AddEntry(h[i].get(), ppm ? Form("%s: mean %+.0f, RMS %.0f (10^{-6}), N = %zu", cols[i].second.c_str(), Mean(x[i]),
                                         Rms(x[i]), x[i].size())
                                  : Form("%s: mean %+.3f%%, RMS %.3f%%, N = %zu", cols[i].second.c_str(), Mean(x[i]), Rms(x[i]),
                                         x[i].size()), "l");
    h[i]->Write();
  }
  leg->Draw();
  Header(header);
  Save(c, dir, stem);
}

void PlotGain(const std::string& in, const std::string& dir, TFile& root) {
  Csv f(in + "/electron_gain.csv");
  std::vector<double> nz;
  std::size_t zero = 0;
  for (std::size_t r = 0; r < f.N(); ++r) {
    const double g = f.D(r, "ions");
    if (g > 0.) nz.push_back(g / 1000.); else ++zero;
  }
  if (nz.size() < 3) throw std::runtime_error("Too few electrons with avalanche ions");
  const double m = Mean(nz), s = Rms(nz), theta = m * m / (s * s) - 1.;
  auto h = Hist("h20_gain", nz, 0., Quantile(nz, .99) * 1.05, 70, kBlue + 1, 1,
                "Avalanche ions per Heed primary electron (thousands)", "Primary electrons / bin");
  TCanvas c("c20", "", 1000, 730); CanvasStyle(c);
  h->SetMaximum(h->GetMaximum() * 1.5); h->SetMinimum(0.); h->Draw("HIST");
  Note(.55, .72, Form("Electrons: %zu", f.N()), .029);
  Note(.55, .68, Form("No avalanche ions: %.1f%%", 100. * zero / f.N()), .029);
  Note(.55, .64, Form("Non-zero: mean %.1f, RMS %.1f (10^{3})", m, s), .029);
  Note(.55, .60, Form("#theta = mean^{2}/RMS^{2} - 1 = %.2f", theta), .029);
  Header("Garfield++ archive, all 977 non-sealed muons; display to 1.05 #times p99");
  root.cd(); h->Write();
  Save(c, dir, "20_single_electron_gain");
}
// ----------------------------------------------------------------------------- population and definition figures
struct Pop { const char* sample; const char* label; int color, marker, style; double dx; };
const Pop kPops[] = {{"frozen_k2a", "Frozen K2A, its accepted muons", kRed + 1, 24, 7, 0.92},
                     {"frozen_common", "central33, same muons", kBlue + 1, 21, 2, 0.97},
                     {"accepted", "central33, all its accepted muons", kBlack, 20, 1, 1.0},
                     {"recovered", "central33, recovered muons only", kOrange + 7, 22, 3, 1.06}};

void PlotPopulations(const std::string& in, const std::string& dir, TFile& root) {
  Csv f(in + "/root_inputs/fraction_vs_time.csv");
  TCanvas c("c21", "", 1000, 730); CanvasStyle(c); c.SetLogx(1);
  auto* fr = c.DrawFrame(18., 0., 9500., 85., ";Integration time [ns];U+V ion signal / avalanche ion charge [%]");
  fr->GetYaxis()->SetTitleOffset(1.38);
  auto* leg = Legend(.19, .56, .62, .78, .027);
  root.cd();
  for (const auto& p : kPops) {
    const bool err = std::string(p.sample) == "accepted";
    auto* g = Series(f, p.sample, "t_ns", "UV_mean", err ? "UV_rms" : "");
    if (!g) continue;
    for (int k = 0; k < g->GetN(); ++k) g->SetPoint(k, g->GetX()[k] * p.dx, g->GetY()[k]);
    Mark(g, p.color, p.marker, p.style);
    g->Draw(err ? "LP SAME" : "LP SAME");
    leg->AddEntry(g, Form("%s (N = %d)%s", p.label, SampleN(f, p.sample), err ? ", #pm RMS" : ""), err ? "lep" : "lp");
    g->Write((std::string("g_UV_fraction_") + p.sample).c_str());
  }
  leg->Draw();
  Note(.60, .22, "points shifted in time for visibility", .024, kGray + 2);
  Header("Common population (model change) and expanded population (selection change)");
  Save(c, dir, "21_fraction_by_population");
}

void PlotPeakByPopulation(const std::string& in, const std::string& dir, TFile& root) {
  Csv f(in + "/root_inputs/peak_vs_tp.csv");
  TCanvas c("c24", "", 1000, 730); CanvasStyle(c);
  double ymax = 0.;
  for (std::size_t k = 0; k < f.N(); ++k) ymax = std::max(ymax, f.D(k, "sum_mean"));
  auto* fr = c.DrawFrame(0., 0., 225., ymax * 1.7, ";Peaking time T_{p} [ns];Plane-sum peak / avalanche ion charge [%]");
  fr->GetYaxis()->SetTitleOffset(1.38);
  auto* leg = Legend(.19, .58, .70, .78, .027);
  root.cd();
  for (const auto& p : kPops) {
    std::map<double, std::vector<double>> by;   // Tp -> per-plane means (average of U and V)
    int n = 0;
    for (std::size_t k = 0; k < f.N(); ++k)
      if (f.S(k, "sample") == p.sample) { by[f.D(k, "tp_ns")].push_back(f.D(k, "sum_mean")); n = int(f.D(k, "n")); }
    if (by.empty()) continue;
    std::vector<double> x, y;
    for (auto& kv : by) { x.push_back(kv.first + 4. * (p.dx - 1.) * 10.); y.push_back(Mean(kv.second)); }
    auto* g = new TGraphErrors(x.size(), x.data(), y.data(), std::vector<double>(x.size(), 0.).data(),
                               std::vector<double>(x.size(), 0.).data());
    Mark(g, p.color, p.marker, p.style); g->Draw("LP SAME");
    leg->AddEntry(g, Form("%s (N = %d)", p.label, n), "lp");
    g->Write((std::string("g_peak_fraction_") + p.sample).c_str());
  }
  leg->Draw();
  Header("CR-RC^{3} stand-in (not VMM3a); mean of the U and V plane-sum peaks");
  Save(c, dir, "24_amplifier_peak_by_population");
}

void PlotSelection(const std::string& in, const std::string& dir, TFile& root) {
  Csv f(in + "/mip_events.csv");
  struct Q { std::vector<double> all, frozen, c33, rec, blk; };
  std::map<std::string, Q> q;
  for (std::size_t r = 0; r < f.N(); ++r) {
    const bool a = True(f.S(r, "k2a_usable")), o = True(f.S(r, "frozen_k2a_usable"));
    for (const std::string v : {"ion_charge_fC", "electrons"}) {
      const double x = f.D(r, v);
      auto& z = q[v];
      z.all.push_back(x);
      if (o) z.frozen.push_back(x);
      if (a) z.c33.push_back(x);
      if (a && !o) z.rec.push_back(x);
      if (!a) z.blk.push_back(x);
    }
  }
  const std::vector<std::pair<std::string, std::string>> vars = {
      {"ion_charge_fC", "Avalanche ion charge per muon [fC]"}, {"electrons", "Heed primary electrons per muon"}};
  int fig = 22;
  for (const auto& v : vars) {
    const auto& z = q.at(v.first);
    const double hi = Quantile(z.all, .99) * 1.05;
    auto ha = Hist("h" + std::to_string(fig) + "_all", z.all, 0., hi, 50, kGray + 2, 1, v.second, "Muons / bin");
    auto ho = Hist("h" + std::to_string(fig) + "_frozen", z.frozen, 0., hi, 50, kRed + 1, 7, "", "");
    auto hc = Hist("h" + std::to_string(fig) + "_central33", z.c33, 0., hi, 50, kBlack, 1, "", "");
    auto hr = Hist("h" + std::to_string(fig) + "_recovered", z.rec, 0., hi, 50, kOrange + 7, 1, "", "");
    ha->SetFillColor(kGray); ha->SetFillStyle(1001); ha->SetLineWidth(1);
    hr->SetFillColor(kOrange - 9); hr->SetFillStyle(1001);
    TCanvas c(("c" + std::to_string(fig)).c_str(), "", 1000, 730); CanvasStyle(c);
    ha->SetMaximum(ha->GetMaximum() * 1.6); ha->SetMinimum(0.);
    ha->Draw("HIST"); ho->Draw("HIST SAME"); hc->Draw("HIST SAME"); if (!z.rec.empty()) hr->Draw("HIST SAME");
    auto* leg = Legend(.42, .53, .92, .78, .024);
    auto lab = [](const char* s, const std::vector<double>& x) {
      return x.empty() ? Form("%s (N = 0)", s) : Form("%s (N = %zu): mean %.1f, RMS %.1f", s, x.size(), Mean(x), Rms(x));
    };
    leg->AddEntry(ha.get(), lab("All archived", z.all), "f");
    leg->AddEntry(ho.get(), lab("Frozen K2A acc.", z.frozen), "l");
    leg->AddEntry(hc.get(), lab("central33 acc.", z.c33), "l");
    if (!z.rec.empty()) leg->AddEntry(hr.get(), lab("Recovered", z.rec), "f");
    leg->AddEntry((TObject*)nullptr, lab("Blocked by central33", z.blk), "");
    leg->Draw();
    Header("K2A-independent quantities: which muons each kernel can evaluate");
    root.cd(); ha->Write(); ho->Write(); hc->Write(); hr->Write();
    Save(c, dir, std::to_string(fig) + (fig == 22 ? "_ion_charge_by_population" : "_electrons_by_population"));
    ++fig;
  }
}

void PlotDefinitions(const std::string& in, const std::string& dir, TFile& root) {
  Csv f(in + "/root_inputs/fraction_definitions.csv");
  const std::vector<std::pair<std::string, std::string>> defs = {
      {"D1_UV_ion_over_birth_mean", "D1  U+V ions / avalanche ions (mean of ratios)"},
      {"D2_UV_ion_over_birth_ratio_of_sums", "D2  U+V ions / avalanche ions (ratio of sums)"},
      {"D3_one_plane_ion_over_birth_mean", "D3  one plane, ions / avalanche ions"},
      {"D4_UV_signal_over_birth_mean", "D4  U+V ions + prompt e^{-} / avalanche ions"},
      {"D5_UV_ion_over_UV_ion_7us_mean", "D5  U+V ions(t) / U+V ions(7 #mus)"}};
  TCanvas c("c25", "", 1000, 730); CanvasStyle(c); c.SetLogx(1);
  auto* fr = c.DrawFrame(18., 0., 9500., 150., ";Integration time [ns];Fraction [%]");
  fr->GetYaxis()->SetTitleOffset(1.38);
  for (double y : {30., 40.}) {
    auto* l = new TLine(18., y, 9500., y); l->SetLineColor(kGray + 1); l->SetLineStyle(3); l->SetLineWidth(2); l->Draw();
  }
  auto* leg = Legend(.19, .55, .70, .78, .026);
  root.cd();
  int i = 0, n = 0;
  for (const auto& d : defs) {
    std::vector<double> x, y;
    for (std::size_t k = 0; k < f.N(); ++k)
      if (f.S(k, "sample") == "accepted" && f.S(k, "definition") == d.first) {
        x.push_back(f.D(k, "t_ns")); y.push_back(f.D(k, "mean_pct")); n = int(f.D(k, "n"));
      }
    if (x.empty()) throw std::runtime_error("fraction_definitions.csv lacks " + d.first);
    auto* g = new TGraphErrors(x.size(), x.data(), y.data(), std::vector<double>(x.size(), 0.).data(),
                               std::vector<double>(x.size(), 0.).data());
    Mark(g, kColors[i % 6], 20 + i, i ? 2 : 1); g->Draw("LP SAME");
    leg->AddEntry(g, d.second.c_str(), "lp");
    g->Write(("g_" + d.first).c_str());
    ++i;
  }
  leg->Draw();
  Note(.66, .30, "dotted: 30% and 40%", .025, kGray + 2);
  Header(Form("Which number is \"30-40%%\"? Same integrals, five definitions; central33, N = %d", n));
  Save(c, dir, "25_fraction_definitions");
}

void PlotEdep(const std::string& in, const std::string& match, const std::string& edep2m, const std::string& dir,
              TFile& root) {
  Csv m(match + "/matched_events.csv");
  Csv ev(in + "/mip_events.csv");
  std::map<std::string, bool> frozen;
  for (std::size_t r = 0; r < ev.N(); ++r) frozen[ev.S(r, "event")] = True(ev.S(r, "frozen_k2a_usable"));
  std::vector<double> all, c33, old;
  double sumE = 0., sumN = 0.;
  for (std::size_t r = 0; r < m.N(); ++r) {
    const double e = m.D(r, "edep_keV");
    all.push_back(e); sumE += 1000. * e; sumN += m.D(r, "electrons");
    if (True(m.S(r, "k2a_usable"))) c33.push_back(e);
    auto it = frozen.find(m.S(r, "event"));
    if (it == frozen.end()) throw std::runtime_error("matched event not in mip_events: " + m.S(r, "event"));
    if (it->second) old.push_back(e);
  }
  const double hi = Quantile(all, .99) * 1.1;
  const int nb = 40;
  auto norm = [&](TH1D& h, double n) { h.Scale(1. / (n * h.GetXaxis()->GetBinWidth(1))); };
  auto ha = Hist("h26_matched_all", all, 0., hi, nb, kGray + 2, 1, "Geant4 energy deposit in the gas per crossing [keV]",
                 "Probability density [1/keV]");
  auto hc = Hist("h26_matched_central33", c33, 0., hi, nb, kBlack, 1, "", "");
  auto ho = Hist("h26_matched_frozen", old, 0., hi, nb, kRed + 1, 7, "", "");
  norm(*ha, all.size()); norm(*hc, c33.size()); norm(*ho, old.size());
  ha->SetFillColor(kGray); ha->SetFillStyle(1001); ha->SetLineWidth(1);
  TGraph* g2m = nullptr;
  long n2m = 0;
  if (!edep2m.empty()) {
    Csv h(edep2m + "/histograms.csv");
    std::map<std::string, std::map<double, double>> cnt;
    std::map<std::string, double> tot;
    double w = 0.;
    for (std::size_t r = 0; r < h.N(); ++r) {
      if (h.S(r, "population") != "one_per_parent" || h.S(r, "variable") != "edep_keV") continue;
      const double c = h.D(r, "count");
      tot[h.S(r, "channel")] += c;
      n2m += long(c);
      if (h.S(r, "hi") == "inf") continue;
      const double lo = h.D(r, "lo"), up = h.D(r, "hi");
      w = up - lo;
      cnt[h.S(r, "channel")][.5 * (lo + up)] += c;
    }
    if (cnt.empty()) throw std::runtime_error("2M histograms lack one_per_parent edep_keV");
    std::map<double, double> mix;   // equal channel weights, like the frozen 1000 selection
    for (auto& ch : cnt)
      for (auto& kv : ch.second) mix[kv.first] += kv.second / (tot[ch.first] * w) / cnt.size();
    std::vector<double> x, y;
    for (auto& kv : mix) if (kv.first <= hi) { x.push_back(kv.first); y.push_back(kv.second); }
    g2m = new TGraph(x.size(), x.data(), y.data());
    g2m->SetLineColor(kBlue + 1); g2m->SetLineWidth(3);
  }
  TCanvas c("c26", "", 1000, 730); CanvasStyle(c);
  double ymax = std::max(ha->GetMaximum(), hc->GetMaximum());
  if (g2m) for (int k = 0; k < g2m->GetN(); ++k) ymax = std::max(ymax, g2m->GetY()[k]);
  ha->SetMaximum(ymax * 1.55); ha->SetMinimum(0.);
  ha->Draw("HIST"); ho->Draw("HIST SAME"); hc->Draw("HIST SAME");
  if (g2m) g2m->Draw("L SAME");
  auto* leg = Legend(.45, .55, .93, .78, .025);
  leg->AddEntry(ha.get(), Form("977 archived muons: mean %.2f, RMS %.2f keV", Mean(all), Rms(all)), "f");
  leg->AddEntry(ho.get(), Form("Frozen K2A accepted (N = %zu): mean %.2f", old.size(), Mean(old)), "l");
  leg->AddEntry(hc.get(), Form("central33 accepted (N = %zu): mean %.2f", c33.size(), Mean(c33)), "l");
  if (g2m) leg->AddEntry(g2m, Form("2M-parent Geant4 reference (N = %ld)", n2m), "l");
  leg->Draw();
  Note(.45, .50, Form("Mean Edep per Heed electron: %.1f eV", sumE / sumN), .026);
  Header("Geant4 Edep; Heed primary ionisation is generated independently of it");
  root.cd(); ha->Write(); hc->Write(); ho->Write(); if (g2m) g2m->Write("g_edep_2M_one_per_parent_equal_channels");
  Save(c, dir, "26_geant4_edep_reference");
}
}  // namespace PIWaveRoot

namespace PIWaveRoot {
// 34 every long-tailed distribution of the chain on one scaled axis (x / mean), and why they share one shape
void PlotLandauFamily(const std::string& in, const std::string& match, const std::string& dir, TFile& root) {
  Csv ev(in + "/mip_events.csv");
  std::vector<double> n, q, q100, q7, pk, rq, r100, rpk;
  for (std::size_t r = 0; r < ev.N(); ++r) {
    if (!True(ev.S(r, "k2a_usable"))) continue;
    const double N = ev.D(r, "electrons"), Q = ev.D(r, "ion_charge_fC");
    double a = 0., b = 0.;
    for (const char* p : {"U", "V"}) {
      a += ev.D(r, std::string(p) + "_ion_fC_t100") + ev.D(r, std::string(p) + "_electron_fC_t100");
      b += ev.D(r, std::string(p) + "_ion_fC_t7000") + ev.D(r, std::string(p) + "_electron_fC_t7000");
    }
    const double P = ev.D(r, "U_tp100_sum_peak_fC") + ev.D(r, "V_tp100_sum_peak_fC");
    n.push_back(N); q.push_back(Q); q100.push_back(a); q7.push_back(b); pk.push_back(P);
    if (N > 0. && Q > 0.) { rq.push_back(Q / N); r100.push_back(a / Q); rpk.push_back(P / Q); }
  }
  if (n.empty() || rq.empty()) throw std::runtime_error("No accepted muons for figure 34");
  std::vector<double> edep;
  if (!match.empty()) { Csv m(match + "/matched_events.csv"); for (std::size_t r = 0; r < m.N(); ++r) edep.push_back(m.D(r, "edep_keV")); }
  struct S { const std::vector<double>* x; const char* name; const char* unit; int color, style; };
  std::vector<S> ser;
  if (!edep.empty()) ser.push_back({&edep, "Geant4 E_{dep}", "keV", kGray + 1, 1});
  ser.push_back({&n, "Heed electrons", "", kBlue + 1, 1});
  ser.push_back({&q, "Avalanche ions", "fC", kBlack, 1});
  ser.push_back({&q100, "U+V charge, 100 ns", "fC", kGreen + 2, 2});
  ser.push_back({&q7, "U+V charge, 7 #mus", "fC", kOrange + 7, 7});
  ser.push_back({&pk, "U+V peak, T_{p} 100 ns", "fC-eq.", kMagenta + 1, 9});
  const double hi = 5.;
  const int nb = 50;
  std::vector<std::unique_ptr<TH1D>> h;
  double ymax = 0.;
  for (std::size_t i = 0; i < ser.size(); ++i) {
    const double m = Mean(*ser[i].x);
    std::vector<double> sc; for (double z : *ser[i].x) sc.push_back(z / m);
    h.push_back(Hist(Form("h34_%zu", i), sc, 0., hi, nb, ser[i].color, ser[i].style, "Value / its mean",
                     "Probability density"));
    h.back()->Scale(1. / (sc.size() * h.back()->GetXaxis()->GetBinWidth(1)));
    if (i == 0 && !edep.empty()) { h.back()->SetFillColor(kGray); h.back()->SetFillStyle(1001); h.back()->SetLineWidth(1); }
    ymax = std::max(ymax, h.back()->GetMaximum());
  }
  TCanvas c("c34", "", 1000, 730); CanvasStyle(c);
  h[0]->SetMaximum(ymax * 1.75); h[0]->SetMinimum(0.); h[0]->Draw("HIST");
  for (std::size_t i = 1; i < h.size(); ++i) h[i]->Draw("HIST SAME");
  auto* leg = Legend(.50, .47, .93, .77, .024);
  root.cd();
  for (std::size_t i = 0; i < ser.size(); ++i) {
    const double m = Mean(*ser[i].x), r = Rms(*ser[i].x);
    leg->AddEntry(h[i].get(), Form("%s (%.3g %s): RMS/mean %.2f", ser[i].name, m, ser[i].unit, r / m), "l");
    h[i]->Write();
  }
  leg->Draw();
  Note(.50, .42, Form("Per-muon factors, RMS/mean: Q/N %.2f, Q_{100}/Q %.3f, peak/Q %.3f",
                      Rms(rq) / Mean(rq), Rms(r100) / Mean(r100), Rms(rpk) / Mean(rpk)), .023);
  Note(.50, .385, Form("all far narrower than N itself (%.2f): same shape as N", Rms(n) / Mean(n)), .023);
  Header(Form("Accepted muons N = %zu; each distribution divided by its own mean; display to 5 #times mean", n.size()));
  Save(c, dir, "34_charge_chain_shapes_scaled");
}
}  // namespace PIWaveRoot

void pi_waveform_atlas_root(const char* analysis_dir, const char* outdir, const char* match_dir = "",
                            const char* edep2m_dir = "") {
  using namespace PIWaveRoot;
  const std::string in(analysis_dir), out(outdir), match(match_dir), edep2m(edep2m_dir);
  if (gSystem->AccessPathName(out.c_str())) throw std::runtime_error("Output directory does not exist: " + out);
  if (!gSystem->AccessPathName((out + "/waveforms.root").c_str()))
    throw std::runtime_error("Existing ROOT output: refusing to overwrite " + out + "/waveforms.root");
  Style();
  std::unique_ptr<TFile> file(TFile::Open((out + "/waveforms.root").c_str(), "CREATE"));
  if (!file || file->IsZombie()) throw std::runtime_error("Could not open ROOT output in " + out);
  TNamed prov("provenance", ("Analysis: " + in + "; central33 v2 bounded K2A replay of archived microscopic muons; "
                             "CR-RC^3 stand-in, not VMM3a; CSV inputs only").c_str());
  prov.Write();
  PlotExamples(in, out, *file);
  PlotFraction(in, out, *file);
  PlotPeakVsTp(in, out, *file);
  const auto acc = ReadAccepted(in);
  PlotDistributions(acc, out, *file);
  PlotRelative(in + "/frozen_vs_central33.csv", out, *file, "18_central33_vs_frozen_k2a",
               {{"U_Q100_rel", "U, 100 ns"}, {"V_Q100_rel", "V, 100 ns"}, {"U_Q7000_rel", "U, 7 #mus"},
                {"V_Q7000_rel", "V, 7 #mus"}},
               "(central33 #minus frozen K2A) / frozen K2A, ion charge [%]",
               "Same archived muons, accepted by both; frozen K2A = previous 929-muon chain");
  const std::string seven = in + "/seven_wire_vs_central33_q100.csv";
  if (!gSystem->AccessPathName(seven.c_str()))
    PlotRelative(seven, out, *file, "19_central33_vs_seven_wire_q100", {{"U_rel", "U"}, {"V_rel", "V"}},
                 "(central33 #minus seven-wire v2b) / seven-wire v2b, ion charge at 100 ns [%]",
                 "Same archived muons, accepted by both models");
  else
    std::cout << "No seven-wire comparison table; figure 19 skipped\n";
  PlotGain(in, out, *file);
  PlotPopulations(in, out, *file);
  PlotSelection(in, out, *file);
  PlotPeakByPopulation(in, out, *file);
  PlotDefinitions(in, out, *file);
  if (!match.empty()) PlotEdep(in, match, edep2m, out, *file);
  else std::cout << "No Geant4 match directory; figure 26 skipped\n";
  PlotLandauFamily(in, match, out, *file);
  file->Write();
  file->Close();
  std::cout << "PASS NA60+ waveform figures: accepted muons " << acc.n << "; output " << out << "\n";
}
