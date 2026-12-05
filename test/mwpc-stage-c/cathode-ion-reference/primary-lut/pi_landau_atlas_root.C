// NA60+ 2100 V: ATLAS/ROOT-style plots from already matched (read-only) PI data.
// Inputs come from pi_landau_match.py --no-plots. No Geant4, Garfield, K2A or
// sealed archive opens. Results: PDF, PNG, ROOT histogram file; one figure/idea.
//
// ROOT interpreted call:
//   root -l -b -q 'pi_landau_atlas_root.C("matched_events.csv", "p3_wiretruth_1000_selection.csv", "new_out_dir")'
//
// Do NOT call with a directory containing previous results. See run_pi_landau_atlas_root.sh.
#include <TCanvas.h>
#include <TFile.h>
#include <TF1.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TFitResultPtr.h>
#include <TGaxis.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TNamed.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TString.h>
#include <TSystem.h>
#include <TColor.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace PILandauRoot {
struct Row {
  double edep=0., electrons=0., ion=0., u500=0., v500=0., uv500=0., uv100=0.;
  bool accepted=false;
  double gainIonsPerElectron=std::numeric_limits<double>::quiet_NaN();
  std::array<double,4> ionFractionUV{{0.,0.,0.,0.}};
};
std::vector<std::string> CsvFields(const std::string& s) {
  std::vector<std::string> cells;
  std::string cur;
  bool quoted=false;
  for (std::size_t i=0;i<s.size();++i) {
    const char c=s[i];
    if (c=='"') {
      if (quoted && i+1<s.size() && s[i+1]=='"') {cur.push_back('"');++i;}
      else quoted=!quoted;
    } else if (c==',' && !quoted) {
      cells.push_back(cur); cur.clear();
    } else cur.push_back(c);
  }
  if (quoted) throw std::runtime_error("Unclosed quote in CSV row");
  cells.push_back(cur);
  return cells;
}
struct CsvReader {
  std::ifstream stream;
  std::map<std::string,std::size_t> index;
  std::string file;
  int line=1;
  explicit CsvReader(const std::string& path):stream(path),file(path) {
    if (!stream) throw std::runtime_error("Cannot open source CSV: "+path);
    std::string header;
    if (!std::getline(stream,header)) throw std::runtime_error("Empty source CSV: "+path);
    if (!header.empty() && header.back()=='\r') header.pop_back();
    auto fields=CsvFields(header);
    for(std::size_t k=0;k<fields.size();++k)
      if (!index.emplace(fields[k],k).second)
        throw std::runtime_error("Duplicate CSV column "+fields[k]);
  }
  bool Read(std::vector<std::string>& fields) {
    std::string s;
    if (!std::getline(stream,s)) return false;
    ++line;
    if (!s.empty() && s.back()=='\r') s.pop_back();
    fields=CsvFields(s);
    if (fields.size()!=index.size())
      throw std::runtime_error(file+":"+std::to_string(line)+": CSV column count mismatch");
    return true;
  }
  std::string Get(const std::vector<std::string>& r,const std::string& col) const {
    auto it=index.find(col);
    if(it==index.end()) throw std::runtime_error(file+" missing required column "+col);
    return r.at(it->second);
  }
  double Numeric(const std::vector<std::string>& r,const std::string& col) const {
    auto v=Get(r,col);
    try {
      std::size_t done=0;
      double d=std::stod(v,&done);
      if (done!=v.size() || !std::isfinite(d))
        throw std::runtime_error("Non-finite or malformed number");
      return d;
    } catch(...) {
      throw std::runtime_error(file+":"+std::to_string(line)+": invalid "+col+"="+v);
    }
  }
};
std::vector<Row> ReadMatched(const std::string& csv) {
  CsvReader f(csv);
  std::vector<Row> rows;
  std::vector<std::string> r;
  while(f.Read(r)) {
    Row z;
    const std::string usable=f.Get(r,"k2a_usable");
    if(usable!="True" && usable!="False" && usable!="true" && usable!="false")
      throw std::runtime_error("Unexpected k2a_usable boolean in matched CSV");
    z.accepted=(usable=="True" || usable=="true");
    z.edep=f.Numeric(r,"edep_keV");
    z.electrons=f.Numeric(r,"electrons");
    z.ion=f.Numeric(r,"ion_charge_fC");
    // This is ion production per retained Heed primary, NOT collected
    // avalanche electrons per primary. Primary attachment can make them differ.
    constexpr double elementaryChargeFC=1.602176634e-4;
    if(z.electrons>0.)
      z.gainIonsPerElectron=z.ion/(z.electrons*elementaryChargeFC);
    if(z.accepted) {
      const std::array<int,4> windows{{100,200,500,1000}};
      for(std::size_t i=0;i<windows.size();++i) {
        const std::string t=std::to_string(windows[i]);
        const double u=f.Numeric(r,"U_ion_t"+t+"_fC");
        const double v=f.Numeric(r,"V_ion_t"+t+"_fC");
        z.ionFractionUV[i]=(z.ion>0.) ? 100.*(u+v)/z.ion : 0.;
      }
      z.uv100=f.Numeric(r,"UV_ion_t100_fC");
      const double u100=f.Numeric(r,"U_ion_t100_fC");
      const double v100=f.Numeric(r,"V_ion_t100_fC");
      if(std::abs(z.uv100-u100-v100)>1e-7*std::max(1.,std::abs(z.uv100)))
        throw std::runtime_error("U+V induced charge mismatch at 100 ns");
      z.u500=f.Numeric(r,"U_ion_t500_fC");
      z.v500=f.Numeric(r,"V_ion_t500_fC");
      z.uv500=f.Numeric(r,"UV_ion_t500_fC");
      if(std::abs(z.uv500-z.u500-z.v500)>1e-7*std::max(1.,std::abs(z.uv500)))
        throw std::runtime_error("U+V integrated charge mismatch in matched CSV row");
    }
    if(z.edep<0 || z.electrons<0 || z.ion<0)
      throw std::runtime_error("Negative deposited energy/electron multiplicity/ion charge");
    rows.push_back(z);
  }
  if(rows.empty()) throw std::runtime_error("No matched Geant4/Garfield events");
  return rows;
}
std::vector<double> ReadOriginalEdep(const std::string& csv) {
  CsvReader f(csv);
  std::vector<std::string> r;
  std::vector<double> xs;
  while(f.Read(r)) {
    auto q=f.Numeric(r,"edep_eV")/1000.;
    if(q<0) throw std::runtime_error("Negative original Geant4 energy deposition");
    xs.push_back(q);
  }
  if(xs.size()!=1000)
    throw std::runtime_error("Expected exactly 1000 frozen Geant4 source selections");
  return xs;
}
std::vector<double> Pick(const std::vector<Row>& rows,int col,bool acceptedOnly=true) {
  std::vector<double> xs;
  for(const auto& r:rows) {
    if(acceptedOnly && !r.accepted) continue;
    double v=0;
    switch(col) {
      case 0:v=r.edep;break;
      case 1:v=r.electrons;break;
      case 2:v=r.ion;break;
      case 3:v=r.uv500;break;
      case 4:v=r.u500;break;
      case 5:v=r.v500;break;
      default:throw std::runtime_error("Unexpected observable");
    }
    xs.push_back(v);
  }
  return xs;
}
double Quantile(std::vector<double> xs,double p) {
  if(xs.empty()) throw std::runtime_error("Empty data for quantile");
  std::sort(xs.begin(),xs.end());
  const double pos=p*(xs.size()-1),fr=pos-std::floor(pos);
  const std::size_t i=static_cast<std::size_t>(std::floor(pos));
  return xs[i]*(1.-fr)+xs[std::min(i+1,xs.size()-1)]*fr;
}
double Mean(const std::vector<double>& xs) {
  if(xs.empty()) throw std::runtime_error("Mean of empty data");
  return std::accumulate(xs.begin(),xs.end(),0.0)/xs.size();
}
void Style() {
  gROOT->SetBatch(kTRUE);
  gStyle->SetOptTitle(0);
  gStyle->SetOptStat(0);
  gStyle->SetOptFit(0);
  gStyle->SetCanvasColor(kWhite);
  gStyle->SetPadColor(kWhite);
  gStyle->SetFrameFillColor(kWhite);
  gStyle->SetFrameBorderMode(0);
  gStyle->SetPadBorderMode(0);
  gStyle->SetLineWidth(2);
  gStyle->SetHistLineWidth(3);
  gStyle->SetPadTickX(1);
  gStyle->SetPadTickY(1);
  gStyle->SetTitleFont(42,"XYZ");
  gStyle->SetLabelFont(42,"XYZ");
  gStyle->SetTitleSize(.047,"XYZ");
  gStyle->SetLabelSize(.042,"XYZ");
  gStyle->SetTitleOffset(1.35,"Y");
  gStyle->SetTitleOffset(1.14,"X");
  gStyle->SetEndErrorSize(0);
  TGaxis::SetMaxDigits(4);
}
void CanvasStyle(TCanvas& c) {
  c.SetFillColor(kWhite);
  c.SetLeftMargin(.15);
  c.SetRightMargin(.055);
  c.SetTopMargin(.075);
  c.SetBottomMargin(.135);
  c.SetTicks(1,1);
  c.SetGrid(0,0);
}
void Header(const std::string& line) {
  TLatex h;
  h.SetNDC();h.SetTextColor(kBlack);
  h.SetTextFont(62);h.SetTextSize(.043);
  h.DrawLatex(.19,.89,"NA60+");
  h.SetTextFont(42);h.SetTextSize(.038);
  h.DrawLatex(.338,.89,"Simulation");
  h.SetTextSize(.029);
  h.DrawLatex(.19,.847,"MWPC | +2100 V | Ar/CO_{2} (70:30) | B = 0");
  h.SetTextSize(.027);
  h.DrawLatex(.19,.808,line.c_str());
}
void Save(TCanvas& c,const std::string& dir,const std::string& stem) {
  c.RedrawAxis();
  c.SaveAs((dir+"/"+stem+".png").c_str());
}
void SetHist(TH1D& h,int color,const std::string& xtitle,const std::string& ytitle) {
  h.SetDirectory(nullptr);
  h.SetLineColor(color);
  h.SetLineWidth(3);
  h.SetFillStyle(0);
  h.GetXaxis()->SetTitle(xtitle.c_str());
  h.GetYaxis()->SetTitle(ytitle.c_str());
  h.GetXaxis()->SetNdivisions(510);
  h.GetYaxis()->SetNdivisions(505);
}
std::unique_ptr<TH1D> MakeHist(const std::string& name,const std::vector<double>& xs,
                              double xmax,int nbins=55) {
  if(!(xmax>0)) throw std::runtime_error("Nonpositive histogram maximum");
  auto h=std::unique_ptr<TH1D>(new TH1D(name.c_str(),"",nbins,0.,xmax));
  h->SetDirectory(nullptr);
  h->Sumw2();
  for(double x:xs) {
    if(!std::isfinite(x)) throw std::runtime_error("Non-finite histogram entry");
    h->Fill(x);
  }
  return h;
}
void SaveSingle(const std::string& dir,const std::string& stem,
                const std::vector<double>& xs,const std::string& xtitle,
                int color,TFile& root,int n) {
  const double p99=Quantile(xs,.99), avg=Mean(xs);
  const double zoom=std::max(p99*1.05,avg*1.1+1e-6);
  const double xmax=std::max(zoom*1.01,*std::max_element(xs.begin(),xs.end())*1.001);
  auto hz=MakeHist("h_"+stem+"_zoom",xs,zoom);
  auto hf=MakeHist("h_"+stem+"_full",xs,xmax,180);
  SetHist(*hz,color,xtitle,"Muons / bin");
  SetHist(*hf,color,xtitle,"Muons / bin");
  root.cd();hz->Write();hf->Write();
  TCanvas c(("c_"+stem).c_str(),stem.c_str(),1000,730);
  CanvasStyle(c);
  hz->SetMaximum(std::max(1.,hz->GetMaximum()*1.43));
  hz->SetMinimum(0.);
  hz->Draw("HIST");
  Header("Same K2A-usable crossings, N = "+std::to_string(n));
  TLatex a; a.SetNDC(); a.SetTextFont(42);a.SetTextSize(.03);
  a.DrawLatex(.57,.73,Form("Mean = %.3g",Mean(xs)));
  double rms=0.;
  for(const double x:xs) rms+=(x-avg)*(x-avg);
  rms=std::sqrt(rms/xs.size());
  a.DrawLatex(.57,.685,Form("RMS = %.3g",rms));
  a.DrawLatex(.57,.64,Form("99th pct. = %.3g",p99));
  a.SetTextSize(.024);a.SetTextColor(kGray+2);
  a.DrawLatex(.19,.76,"Display through 1.05 #times p99; full tail kept in ROOT file");
  Save(c,dir,stem);
}
void PlotShapes(const std::string& dir,const std::vector<Row>& rows,TFile& root) {
  const char* names[4]={"Geant4 E_{dep}","Heed N_{e}","Garfield++ ion charge",
                         "K2A U+V, 500 ns"};
  const int colors[4]={kBlack,kOrange+7,kBlue+1,kGreen+2};
  std::vector<std::unique_ptr<TH1D>> hist;
  for(int i=0;i<4;++i) {
    auto x=Pick(rows,i);
    const double avg=Mean(x);
    if(!(avg>0.)) throw std::runtime_error("Nonpositive mean in normalized shape comparison");
    for(double& z:x) z/=avg;
    auto h=MakeHist("h_shape_mean_"+std::to_string(i),x,8.,80);
    SetHist(*h,colors[i],"Observable / sample mean","Probability density");
    const double binwidth=h->GetXaxis()->GetBinWidth(1);
    h->Scale(1./(x.size()*binwidth)); // normalize to ALL muons, including overflow
    root.cd();h->Write();
    hist.push_back(std::move(h));
  }
  TCanvas c("c_pi_shapes","Mean-normalized stage comparison",1000,730);
  CanvasStyle(c);
  double hmax=0;for(auto& h:hist) hmax=std::max(hmax,h->GetMaximum());
  hist[0]->SetMaximum(hmax*1.5);
  hist[0]->SetMinimum(0.);
  hist[0]->Draw("HIST");
  for(int i=1;i<4;++i)hist[i]->Draw("HIST SAME");
  Header("All stages use identical K2A-usable muons");
  TLegend leg(.52,.55,.91,.74);
  leg.SetFillStyle(0);leg.SetBorderSize(0);leg.SetTextFont(42);leg.SetTextSize(.032);
  for(int i=0;i<4;++i)leg.AddEntry(hist[i].get(),names[i],"l");
  leg.Draw();
  TLatex note;note.SetNDC();note.SetTextColor(kGray+2);
  note.SetTextSize(.027);note.DrawLatex(.19,.765,"Each curve scaled by its own mean; upper tails in ROOT");
  Save(c,dir,"05_mean_normalized_shapes");
}
// Two-stage shape check at the PI's proposed 100 ns time window.
// This compares the same crossing selection, but Geant4 and Heed ionizations
// are separate stochastic realizations, not a causal Edep -> Q100 mapping.
void PlotGeant4K2A100(const std::string& dir,
                      const std::vector<Row>& rows,TFile& root) {
  std::vector<double> edep, induced;
  for(const auto& r:rows) {
    if(!r.accepted) continue;
    edep.push_back(r.edep);
    induced.push_back(r.uv100);
  }
  if(edep.size()!=induced.size() || edep.empty())
    throw std::runtime_error("Invalid common Geant4/K2A 100 ns sample");
  const double eMean=Mean(edep),qMean=Mean(induced);
  if(!(eMean>0.) || !(qMean>0.))
    throw std::runtime_error("Invalid Geant4 Edep or 100 ns induced-charge mean");
  const std::size_t n=edep.size();
  for(auto& x:edep)x/=eMean;
  for(auto& x:induced)x/=qMean;
  const double xMax=8.;
  auto hE=MakeHist("h_geant4_k2a100_Edep_over_mean",edep,xMax,80);
  auto hQ=MakeHist("h_geant4_k2a100_UV_ion_over_mean",induced,xMax,80);
  SetHist(*hE,kBlack,"Observable / arithmetic mean","Probability density");
  SetHist(*hQ,kGreen+2,"Observable / arithmetic mean","Probability density");
  // Normalize to ALL selected muons, even with entries above display range.
  const double bw=hE->GetXaxis()->GetBinWidth(1);
  hE->Scale(1./(n*bw));
  hQ->Scale(1./(n*bw));
  root.cd();
  hE->Write();
  hQ->Write();

  TCanvas c("c_geant4_k2a100","Geant4 versus K2A, first 100 ns",1000,730);
  CanvasStyle(c);
  hE->SetMinimum(0.);
  hE->SetMaximum(1.48*std::max(hE->GetMaximum(),hQ->GetMaximum()));
  hE->Draw("HIST");
  hQ->Draw("HIST SAME");
  Header("Geant4 E_{dep} vs K2A U+V, ion signal at 100 ns; N = "+std::to_string(n));
  TLegend leg(.52,.61,.91,.74);
  leg.SetFillStyle(0);
  leg.SetBorderSize(0);
  leg.SetTextFont(42);
  leg.SetTextSize(.033);
  leg.AddEntry(hE.get(),"Geant4 gas E_{dep}","l");
  leg.AddEntry(hQ.get(),"K2A U+V ion-induced, 100 ns","l");
  leg.Draw();
  TLatex note;
  note.SetNDC();note.SetTextFont(42);note.SetTextSize(.029);
  note.DrawLatex(.55,.54,Form("Mean E_{dep} = %.3g keV",eMean));
  note.DrawLatex(.55,.49,Form("Mean Q_{U+V}(100 ns) = %.3g fC",qMean));
  note.SetTextColor(kGray+2);note.SetTextSize(.024);
  note.DrawLatex(.19,.76,"Same muons; independent Geant4 and Heed energy-loss draws");
  Save(c,dir,"10_geant4_vs_k2a_100ns_mean_normalized");
  std::cout<<"Geant4 vs K2A 100 ns, matched="<<n
           <<" mean Edep [keV]="<<eMean
           <<" mean induced U+V [fC]="<<qMean<<"\n";
}

void PlotSelection(const std::string& dir,const std::vector<Row>& rows,
                   const std::vector<double>& original,TFile& root) {
  std::vector<double> all,valid;
  for(const auto& r:rows) {all.push_back(r.edep);if(r.accepted)valid.push_back(r.edep);}
  const double range=Quantile(original,.99)*1.06;
  std::vector<std::vector<double>> v={original,all,valid};
  const int colors[3]={kBlack,kBlue+1,kOrange+7};
  const char* labels[3]={"Original Geant4 N = 1000",
                        "Matched microscopic archive",
                        "K2A in domain"};
  std::vector<std::unique_ptr<TH1D>> hs;
  for(int i=0;i<3;++i) {
    auto h=MakeHist("h_selection_"+std::to_string(i),v[i],range,55);
    SetHist(*h,colors[i],"Geant4 gas E_{dep} [keV]","Fraction of sample / bin");
    h->Scale(1./v[i].size()); // overflow remains; probability over entire population
    root.cd();h->Write();
    hs.push_back(std::move(h));
  }
  TCanvas c("c_selection","Geant4 selection bias",1000,730);
  CanvasStyle(c);
  double hm=0;for(auto& h:hs)hm=std::max(hm,h->GetMaximum());
  hs[0]->SetMinimum(0);hs[0]->SetMaximum(hm*1.5);
  hs[0]->Draw("HIST");for(int i=1;i<3;++i)hs[i]->Draw("HIST SAME");
  Header("Selection effects from microscopic archive and K2A domain");
  TLegend legend(.51,.58,.91,.74);
  legend.SetBorderSize(0);legend.SetFillStyle(0);legend.SetTextSize(.03);
  legend.SetTextFont(42);
  for(int i=0;i<3;++i)legend.AddEntry(hs[i].get(),labels[i],"l");
  legend.Draw();
  TLatex note;note.SetNDC();note.SetTextColor(kGray+2);
  note.SetTextSize(.027);note.DrawLatex(.19,.765,"Common binning; each source normalized to its own N");
  Save(c,dir,"06_geant4_selection_bias");
}
void PlotUV(const std::string& dir,const std::vector<Row>& rows,TFile& root) {
  auto u=Pick(rows,4),v=Pick(rows,5);
  const double range=1.06*std::max(Quantile(u,.99),Quantile(v,.99));
  auto hu=MakeHist("h_U_500ns",u,range,55);
  auto hv=MakeHist("h_V_500ns",v,range,55);
  SetHist(*hu,kBlue+1,"Induced ion charge at 500 ns [fC]","Muons / bin");
  SetHist(*hv,kOrange+7,"Induced ion charge at 500 ns [fC]","Muons / bin");
  root.cd();hu->Write();hv->Write();
  TCanvas c("c_uv","U/V charge comparison",1000,730);
  CanvasStyle(c);
  const double hmax=std::max(hu->GetMaximum(),hv->GetMaximum());
  hu->SetMaximum(hmax*1.48);
  hu->SetMinimum(0);
  hu->Draw("HIST");hv->Draw("HIST SAME");
  Header("Ion-induced charge, first 500 ns; matched muons");
  TLegend leg(.58,.62,.89,.74);
  leg.SetFillStyle(0);leg.SetBorderSize(0);leg.SetTextFont(42);leg.SetTextSize(.035);
  leg.AddEntry(hu.get(),"U plane","l");
  leg.AddEntry(hv.get(),"V plane","l");
  leg.Draw();
  TLatex note;note.SetNDC();note.SetTextColor(kGray+2);note.SetTextSize(.028);
  note.DrawLatex(.19,.765,Form("Mean Q_{U}/Q_{V} = %.3f",Mean(u)/Mean(v)));
  Save(c,dir,"07_U_V_induced_500ns");
}

// Effective ion yield / primary electron, for the SAME Garfield data independent
// of K2A usability. A central Gaussian fit is a hypothesis test, not a truth label.
void PlotGainPerMuon(const std::string& dir,const std::vector<Row>& rows,TFile& root) {
  std::vector<double> all, many;
  for(const auto& r:rows) {
    if(!std::isfinite(r.gainIonsPerElectron)) continue;
    // Plot in thousands of ions to avoid ROOT auto-axis x10^3 corner labeling.
    all.push_back(r.gainIonsPerElectron/1000.);
    if(r.electrons>=20.) many.push_back(r.gainIonsPerElectron/1000.);
  }
  if(all.size()<20 || many.size()<20)
    throw std::runtime_error("Too few muons with meaningful effective ion gain");
  const double mu=Mean(many);
  double var=0.,skew=0.,kurt=0.;
  for(double x:many) var+=(x-mu)*(x-mu);
  var/=many.size();
  const double sigma=std::sqrt(var);
  if(!(sigma>0.)) throw std::runtime_error("Zero effective ion-gain variance");
  for(double x:many) {
    const double d=(x-mu)/sigma;
    skew+=d*d*d;
    kurt+=d*d*d*d;
  }
  skew/=many.size();
  kurt=kurt/many.size()-3.;
  double xmax=1.15*std::max(Quantile(all,.99),Quantile(many,.99));
  xmax=std::max(xmax,mu+3*sigma);
  auto hAll=MakeHist("h_ion_gain_all",all,xmax,65);
  auto hMany=MakeHist("h_ion_gain_nprim_ge20",many,xmax,65);
  SetHist(*hAll,kGray+2,"Ion yield [10^{3} ions / primary electron]","Muons / bin");
  SetHist(*hMany,kBlue+1,"Ion yield [10^{3} ions / primary electron]","Muons / bin");
  hAll->SetLineWidth(2);hMany->SetLineWidth(3);
  // Central Gaussian fit; report skewness independently so a pretty central
  // fit is not mistaken for Gaussian behavior over the full distribution.
  TF1 fgaus("f_gauss_gain_central","gaus",
             std::max(0.,mu-1.5*sigma),mu+1.5*sigma);
  fgaus.SetParameters(hMany->GetMaximum(),mu,sigma);
  fgaus.SetLineColor(kRed+1);
  fgaus.SetLineWidth(3);
  fgaus.SetLineStyle(2);
  const int fitStatus=int(hMany->Fit(&fgaus,"RQ0"));
  root.cd();hAll->Write();hMany->Write();
  if(fitStatus==0) fgaus.Write();
  TCanvas canvas("c_ion_gain_muon","Muon-level effective ion gain",1000,730);
  CanvasStyle(canvas);
  // Keep the annotation/legend band above the high-statistics peak.
  hAll->SetMaximum(1.9*std::max(hAll->GetMaximum(),hMany->GetMaximum()));
  hAll->SetMinimum(0.);
  hAll->Draw("HIST");
  hMany->Draw("HIST SAME");
  if(fitStatus==0) fgaus.Draw("SAME");
  Header("Event-averaged Garfield ion production; no K2A cut");
  TLegend leg(.57,.63,.92,.755);
  leg.SetBorderSize(0);leg.SetFillStyle(0);leg.SetTextFont(42);leg.SetTextSize(.030);
  leg.AddEntry(hAll.get(),Form("All muons (N = %d)",int(all.size())),"l");
  leg.AddEntry(hMany.get(),Form("N_{e} #geq 20 (N = %d)",int(many.size())),"l");
  if(fitStatus==0)leg.AddEntry(&fgaus,"Gaussian fit to central range","l");
  leg.Draw();
  // The left side has no gain data (gain is ~20-50 x 10^3); put statistics there.
  TLatex info;info.SetNDC();info.SetTextFont(42);info.SetTextSize(.027);
  info.DrawLatex(.19,.71,Form("Mean = %.2f #times 10^{3}",mu));
  info.DrawLatex(.19,.67,Form("RMS / mean = %.3f",sigma/mu));
  info.DrawLatex(.19,.63,Form("Skewness = %.3f",skew));
  info.DrawLatex(.19,.59,Form("Excess kurtosis = %.3f",kurt));
  Save(canvas,dir,"08_effective_ion_gain_per_muon");
  std::cout<<"Gain per muon: all="<<all.size()<<" Nprim>=20="<<many.size()
           <<" mean="<<(1000.*mu)<<" sd="<<(1000.*sigma)<<" CV="<<sigma/mu
           <<" skew="<<skew<<" excessKurtosis="<<kurt
           <<" centralGaussianFitStatus="<<fitStatus;
  if(fitStatus==0) std::cout<<" fitMean="<<(1000.*fgaus.GetParameter(1))
                            <<" fitSigma="<<(1000.*fgaus.GetParameter(2))
                            <<" fitChi2Ndf="<<(fgaus.GetNDF()>0?
                             fgaus.GetChisquare()/fgaus.GetNDF():-1.);
  std::cout<<"\n";
}
void PlotTimeFraction(const std::string& dir,const std::vector<Row>& rows,TFile& root) {
  // Fraction of *avalanche-ion* charge on both cathodes; no prompt electrons.
  // Show the arithmetic mean and RMS event spread, not a median/quantile band.
  const std::array<int,4> windows{{100,200,500,1000}};
  std::array<std::vector<double>,4> fractions;
  for(const auto& r:rows) {
    if(!r.accepted || r.ion<=0.) continue;
    for(std::size_t j=0;j<4;++j)
      fractions[j].push_back(r.ionFractionUV[j]);
  }
  std::array<double,4> avg{{}},rms{{}};
  double ymax=0.;
  for(std::size_t j=0;j<4;++j) {
    if(fractions[j].empty()) throw std::runtime_error("Empty event-fraction series");
    avg[j]=Mean(fractions[j]);
    double v=0.;
    for(double x:fractions[j]) v+=(x-avg[j])*(x-avg[j]);
    rms[j]=std::sqrt(v/fractions[j].size());
    ymax=std::max(ymax,avg[j]+3*rms[j]);
  }
  TCanvas c("c_ion_time_fraction","Early cathode charge fraction",1000,730);
  CanvasStyle(c);
  c.SetLogx(1);
  auto* frame=c.DrawFrame(75.,0.,1350.,std::max(52.,ymax*1.15),
      ";Integration time [ns];U+V ion signal / avalanche ion charge [%]");
  frame->GetYaxis()->SetTitleOffset(1.38);
  frame->GetXaxis()->SetTitleOffset(1.14);
  TGraphErrors g(4);
  for(int i=0;i<4;++i) {
    g.SetPoint(i,windows[i],avg[i]);
    g.SetPointError(i,0.,rms[i]);
  }
  g.SetMarkerStyle(20);
  g.SetMarkerSize(1.3);
  g.SetLineColor(kBlue+1);
  g.SetMarkerColor(kBlue+1);
  g.SetLineWidth(3);
  g.Draw("LP SAME");
  const std::string nAccepted=std::to_string(fractions[0].size());
  Header("Ion-only U+V; arithmetic mean #pm event RMS; N = "+nAccepted);
  TLegend leg(.61,.77,.91,.82);
  leg.SetBorderSize(0);leg.SetFillStyle(0);
  leg.SetTextFont(42);leg.SetTextSize(.032);
  leg.AddEntry(&g,("Mean #pm RMS (N = "+nAccepted+")").c_str(),"lep");
  leg.Draw();
  TLatex a;a.SetNDC();a.SetTextFont(42);a.SetTextSize(.030);
  a.DrawLatex(.61,.56,Form("100 ns: %.1f #pm %.1f%%",avg[0],rms[0]));
  a.DrawLatex(.61,.52,Form("500 ns: %.1f #pm %.1f%%",avg[2],rms[2]));
  root.cd();
  g.Write("g_UV_ion_fraction_mean_rms");
  Save(c,dir,"09_UV_ion_fraction_100_to_1000ns");
  std::cout<<"Ion fraction of avalanche charge (mean +/- event RMS):\n";
  for(int i=0;i<4;++i)
    std::cout<<"  "<<windows[i]<<" ns: mean="<<avg[i]
             <<"% RMS="<<rms[i]<<"%\n";
}

} // namespace PILandauRoot

void pi_landau_atlas_root(const char* matched_csv,const char* original_csv,const char* outdir) {
  using namespace PILandauRoot;
  const std::string out(outdir), matched(matched_csv),original(original_csv);
  if(gSystem->AccessPathName(out.c_str())) throw std::runtime_error("Output directory does not exist: "+out);
  if(!gSystem->AccessPathName((out+"/histograms.root").c_str()))
    throw std::runtime_error("Existing ROOT output: refusing to overwrite "+out+"/histograms.root");
  const auto rows=ReadMatched(matched);
  const auto source=ReadOriginalEdep(original);
  const auto a=Pick(rows,0);
  const auto e=Pick(rows,1);
  const auto q=Pick(rows,2);
  const auto z=Pick(rows,3);
  if(z.empty()) throw std::runtime_error("No accepted K2A muons in matched CSV");
  // Require a proper population before presentation. The preselected 1000 is independent of any K2A tuning.
  if(rows.size()>source.size()) throw std::runtime_error("More matched events than frozen Geant4 source crossings");
  Style();
  const std::string rootpath=out+"/histograms.root";
  std::unique_ptr<TFile> file(TFile::Open(rootpath.c_str(),"CREATE"));
  if(!file || file->IsZombie()) throw std::runtime_error("Could not open ROOT output: "+rootpath);
  TNamed prov("provenance",("Matched:"+matched+"; Original:"+original+
      "; +2100V; nonsealed; sample K2A-usable; ROOT ATLAS-style; no new physics").c_str());
  prov.Write();
  SaveSingle(out,"01_geant4_energy",Pick(rows,0),"Geant4 gas E_{dep} [keV]",kBlack,*file,z.size());
  SaveSingle(out,"02_heed_electrons",Pick(rows,1),"Heed primary electrons / muon",kOrange+7,*file,z.size());
  SaveSingle(out,"03_garfield_ions",Pick(rows,2),"Garfield++ avalanche ion charge [fC]",kBlue+1,*file,z.size());
  SaveSingle(out,"04_k2a_induced_500ns",z,"K2A U+V ion charge at 500 ns [fC]",kGreen+2,*file,z.size());
  PlotShapes(out,rows,*file);
  PlotGeant4K2A100(out,rows,*file);
  PlotSelection(out,rows,source,*file);
  PlotUV(out,rows,*file);
  PlotGainPerMuon(out,rows,*file);
  PlotTimeFraction(out,rows,*file);
  file->Write();
  file->Close();
  std::cout<<std::setprecision(7)
           <<"PASS ROOT/ATLAS-style PI figures; matched="<<rows.size()
           <<", accepted="<<z.size()<<", Geant4 source="<<source.size()<<"\n"
           <<"Accepted Geant4 mean [keV]: "<<Mean(Pick(rows,0))<<"\n"
           <<"Accepted Garfield charge mean [fC]: "<<Mean(q)<<"\n"
           <<"Accepted 500 ns ion U+V mean [fC]: "<<Mean(z)<<"\n"
           <<"Charge ratio of means: "<<Mean(z)/Mean(q)<<"\n"
           <<"Output: "<<out<<"\n";
}
