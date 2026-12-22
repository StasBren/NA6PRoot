// ROOT conversion and key figures for vmm_performance_c33.py analyze outputs (ATLAS-like minimal style).
//   root -l -b -q 'vmm_performance_root.C("ANALYZE_DIR")'
// Reads ANALYZE_DIR/root_inputs/*.txt (TTree::ReadFile descriptor on the first line), writes
// ANALYZE_DIR/root/vmm_performance.root with TTrees per_event, per_config, curves, min_gain and three canvases.
#include <TFile.h>
#include <TTree.h>
#include <TCanvas.h>
#include <TGraph.h>
#include <TGraphAsymmErrors.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TAxis.h>
#include <TString.h>
#include <vector>

static void Style() {
  gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetFrameLineWidth(1);
  gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetLegendBorderSize(0); gStyle->SetLegendFillColor(0);
  gStyle->SetTextFont(42); gStyle->SetLabelFont(42, "xyz"); gStyle->SetTitleFont(42, "xyz");
  gStyle->SetPadLeftMargin(0.13); gStyle->SetPadBottomMargin(0.13);
}

static void Label(const char* sub) {
  TLatex l; l.SetNDC(); l.SetTextFont(72); l.SetTextSize(0.042); l.DrawLatex(0.16, 0.88, "NA60+ MWPC");
  l.SetTextFont(42); l.DrawLatex(0.33, 0.88, "simulation"); l.SetTextSize(0.032); l.DrawLatex(0.16, 0.83, sub);
}

static TTree* Read(const TString& dir, const char* name) {
  auto* t = new TTree(name, name);
  if (t->ReadFile(dir + "/root_inputs/" + name + ".txt") <= 0) { Printf("ERROR: cannot read %s", name); return nullptr; }
  return t;
}

void vmm_performance_root(const char* adir) {
  Style();
  TString dir(adir), odir = dir + "/root";
  if (!gSystem->AccessPathName(odir)) { Printf("ERROR: %s exists (never overwritten)", odir.Data()); return; }
  gSystem->mkdir(odir, true);
  TFile f(odir + "/vmm_performance.root", "CREATE");
  TTree* ev = Read(dir, "per_event"); TTree* pc = Read(dir, "per_config");
  TTree* cu = Read(dir, "curves");    TTree* mg = Read(dir, "min_gain");
  if (!ev || !pc || !cu || !mg) return;
  const char* sub = "linear VMM3a, T_{p} = 200 ns, no noise";
  // 1) detection fraction vs Q_cut (triggered strips only)
  {
    TCanvas c("c_det", "detection", 700, 520); c.SetLogx();
    const char* col[4] = {"U", "V", "either", "both"}; int colr[4] = {kRed + 1, kBlue + 1, kGray + 1, kBlack};
    TLegend lg(0.16, 0.25, 0.4, 0.45); std::vector<TGraphAsymmErrors*> keep;
    for (int k = 0; k < 4; ++k) {
      Long64_t n = cu->Draw(Form("Q_cut_fC:%s_frac:%s_lo68:%s_hi68", col[k], col[k], col[k]), "neighbours==0", "goff");
      auto* g = new TGraphAsymmErrors(n);
      for (Long64_t i = 0; i < n; ++i) {
        double x = cu->GetVal(0)[i], y = cu->GetVal(1)[i];
        g->SetPoint(i, x, y); g->SetPointError(i, 0, 0, y - cu->GetVal(2)[i], cu->GetVal(3)[i] - y);
      }
      g->SetLineColor(colr[k]); g->SetFillColorAlpha(colr[k], 0.2); g->SetLineWidth(2);
      g->Draw(k == 0 ? "A3L" : "3L SAME"); keep.push_back(g); lg.AddEntry(g, col[k], "lf");
      if (k == 0) { g->GetXaxis()->SetTitle("effective threshold Q_{cut} (fC-equivalent)"); g->GetYaxis()->SetTitle("detection fraction");
                    g->GetYaxis()->SetRangeUser(0, 1.08); }
    }
    for (double v : {40., 60., 80.}) { TLine* l = new TLine(v / 3, 0, v / 3, 1.0); l->SetLineStyle(2); l->SetLineColor(kGray + 2); l->Draw(); }
    lg.Draw(); Label(sub); c.Write(); c.SaveAs(odir + "/detection_vs_qcut.pdf");
  }
  // 2) resolution sigma68 vs Q_cut
  for (const char* crd : {"u", "w"}) {
    TCanvas c(Form("c_res_%s", crd), "resolution", 700, 520); c.SetLogx();
    TLegend lg(0.16, 0.6, 0.5, 0.78);
    int i = 0;
    for (int nb = 0; nb < 2; ++nb) {
      Long64_t n = cu->Draw(Form("Q_cut_fC:%s_sigma68", crd), Form("neighbours==%d && %s_sigma68>-998", nb, crd), "goff");
      auto* g = new TGraph(n, cu->GetV1(), cu->GetV2());
      g->SetLineWidth(2); g->SetLineStyle(nb ? 2 : 1);
      g->Draw(i++ ? "L SAME" : "AL");
      if (nb == 0) { g->GetXaxis()->SetTitle("effective threshold Q_{cut} (fC-equivalent)");
                     g->GetYaxis()->SetTitle(Form("#sigma_{68} of %s residual (mm)", crd)); }
      lg.AddEntry(g, nb ? "+ immediate neighbours" : "triggered strips only", "l");
    }
    lg.Draw(); Label(sub); c.Write(); c.SaveAs(odir + Form("/resolution_%s_vs_qcut.pdf", crd));
  }
  ev->Write(); pc->Write(); cu->Write(); mg->Write();
  f.Close();
  Printf("PASS vmm_performance_root -> %s", (odir + "/vmm_performance.root").Data());
}
