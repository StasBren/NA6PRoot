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
#include <TGraphAsymmErrors.h>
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
  double edep=0., electrons=0., ion=0., u500=0., v500=0., uv500=0.;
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
  TGaxis::SetMaxDigits(3);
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
  double p99=Quantile(xs,.99), median=Quantile(xs,.50);
  const double zoom=std::max(p99*1.05,median*1.1+1e-6);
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
  a.DrawLatex(.57,.685,Form("Median = %.3g",median));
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
    auto median=Quantile(x,.5);
    if(median<=0) throw std::runtime_error("Nonpositive median in normalized shape comparison");
    for(double& z:x) z/=median;
    auto h=MakeHist("h_shape_"+std::to_string(i),x,8.,80);
    SetHist(*h,colors[i],"Observable / median","Probability density");
    const double binwidth=h->GetXaxis()->GetBinWidth(1);
    h->Scale(1./(x.size()*binwidth)); // normalize to ALL muons, including overflow
    root.cd();h->Write();
    hist.push_back(std::move(h));
  }
  TCanvas c("c_pi_shapes","Median-normalized stage comparison",1000,730);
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
  note.SetTextSize(.027);note.DrawLatex(.19,.765,"Display: 0-8 #times median; overflows retained in ROOT");
  Save(c,dir,"05_median_normalized_shapes");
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
    all.push_back(r.gainIonsPerElectron);
    if(r.electrons>=20.) many.push_back(r.gainIonsPerElectron);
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
  SetHist(*hAll,kGray+2,"Avalanche ions / retained Heed electron","Muons / bin");
  SetHist(*hMany,kBlue+1,"Avalanche ions / retained Heed electron","Muons / bin");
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
  hAll->SetMaximum(1.55*std::max(hAll->GetMaximum(),hMany->GetMaximum()));
  hAll->SetMinimum(0.);
  hAll->Draw("HIST");
  hMany->Draw("HIST SAME");
  if(fitStatus==0) fgaus.Draw("SAME");
  Header("Garfield ion yield per primary; no K2A selection");
  TLegend leg(.51,.59,.91,.73);
  leg.SetBorderSize(0);leg.SetFillStyle(0);leg.SetTextFont(42);leg.SetTextSize(.030);
  leg.AddEntry(hAll.get(),Form("All primaries N = %d",int(all.size())),"l");
  leg.AddEntry(hMany.get(),Form("N_{e} #geq 20, N = %d",int(many.size())),"l");
  if(fitStatus==0)leg.AddEntry(&fgaus,"Gaussian fit to central range","l");
  leg.Draw();
  TLatex info;info.SetNDC();info.SetTextFont(42);info.SetTextSize(.028);
  info.DrawLatex(.52,.50,Form("Mean = %.0f ions/e^{-}",mu));
  info.DrawLatex(.52,.46,Form("RMS / mean = %.3f",sigma/mu));
  info.DrawLatex(.52,.42,Form("Skewness = %.3f",skew));
  info.DrawLatex(.52,.38,Form("Excess kurtosis = %.3f",kurt));
  info.SetTextColor(kGray+2);info.SetTextSize(.023);
  info.DrawLatex(.19,.76,"Microscopic avalanche ions, not collected anode electrons");
  Save(canvas,dir,"08_effective_ion_gain_per_muon");
  std::cout<<"Gain per muon: all="<<all.size()<<" Nprim>=20="<<many.size()
           <<" mean="<<mu<<" sd="<<sigma<<" CV="<<sigma/mu
           <<" skew="<<skew<<" excessKurtosis="<<kurt
           <<" centralGaussianFitStatus="<<fitStatus;
  if(fitStatus==0) std::cout<<" fitMean="<<fgaus.GetParameter(1)
                            <<" fitSigma="<<fgaus.GetParameter(2)
                            <<" fitChi2Ndf="<<(fgaus.GetNDF()>0?
                             fgaus.GetChisquare()/fgaus.GetNDF():-1.);
  std::cout<<"\n";
}
void PlotTimeFraction(const std::string& dir,const std::vector<Row>& rows,TFile& root) {
  const std::array<int,4> windows{{100,200,500,1000}};
  std::array<std::vector<double>,4> fractions;
  double maxp84=0.;
  for(const auto& r:rows) {
    if(!r.accepted || r.ion<=0.) continue;
    for(std::size_t j=0;j<4;++j)
      fractions[j].push_back(r.ionFractionUV[j]);
  }
  for(auto& f:fractions) {
    if(f.empty())throw std::runtime_error("No valid per-muon ion-fraction entries");
    maxp84=std::max(maxp84,Quantile(f,.84));
  }
  TCanvas c("c_ion_time_fraction","Early cathode charge fraction",1000,730);
  CanvasStyle(c);
  c.SetLogx(1);
  const double ymax=std::max(70.,maxp84*1.3);
  auto* frame=c.DrawFrame(75.,0.,1350.,ymax,
      ";Integration time [ns];U+V ion signal / avalanche ion charge [%]");
  frame->GetYaxis()->SetTitleOffset(1.38);
  frame->GetXaxis()->SetTitleOffset(1.14);
  TGraphAsymmErrors band(4);
  TGraph mean(4);
  for(int i=0;i<4;++i) {
    const double median=Quantile(fractions[i],.5);
    const double lo=Quantile(fractions[i],.16),hi=Quantile(fractions[i],.84);
    band.SetPoint(i,windows[i],median);
    band.SetPointError(i,0.,0.,std::max(0.,median-lo),std::max(0.,hi-median));
    mean.SetPoint(i,windows[i],Mean(fractions[i]));
  }
  band.SetMarkerStyle(20);band.SetMarkerSize(1.3);
  band.SetLineColor(kBlue+1);band.SetMarkerColor(kBlue+1);band.SetLineWidth(3);
  mean.SetMarkerStyle(24);mean.SetMarkerSize(1.2);
  mean.SetLineColor(kRed+1);mean.SetMarkerColor(kRed+1);mean.SetLineWidth(2);
  band.Draw("P");
  mean.Draw("LP SAME");
  Header("Ion-only; 16-84% event spread; K2A-usable muons");
  TLegend leg(.50,.55,.89,.71);
  leg.SetBorderSize(0);leg.SetFillStyle(0);leg.SetTextFont(42);leg.SetTextSize(.032);
  leg.AddEntry(&band,"Median; 16-84% interval","lp");
  leg.AddEntry(&mean,"Mean of event fractions","lp");
  leg.Draw();
  TLatex a;a.SetNDC();a.SetTextFont(42);a.SetTextSize(.03);
  a.DrawLatex(.50,.48,Form("100 ns: %.1f%% (event mean)",Mean(fractions[0])));
  a.DrawLatex(.50,.44,Form("500 ns: %.1f%% (event mean)",Mean(fractions[2])));
  a.SetTextColor(kGray+2);a.SetTextSize(.026);
  a.DrawLatex(.19,.76,"No prompt electron contribution or electronics shaping");
  root.cd();band.Write("g_UV_ion_fraction_median_16_84");
  mean.Write("g_UV_ion_fraction_event_mean");
  Save(c,dir,"09_UV_ion_fraction_100_to_1000ns");
  std::cout<<"Ion fraction of avalanche charge (mean of event fractions):\n";
  for(int i=0;i<4;++i)
    std::cout<<"  "<<windows[i]<<" ns: mean="<<Mean(fractions[i])
             <<"% median="<<Quantile(fractions[i],.5)
             <<"% p16="<<Quantile(fractions[i],.16)
             <<"% p84="<<Quantile(fractions[i],.84)<<"%\n";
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
  PlotSelection(out,rows,source,*file);
  PlotUV(out,rows,*file);
  PlotGainPerMuon(out,rows,*file);
  PlotTimeFraction(out,rows,*file);
  file->Write();
  file->Close();
  std::cout<<std::setprecision(7)
           <<"PASS ROOT/ATLAS-style PI figures; matched="<<rows.size()
           <<", accepted="<<z.size()<<", Geant4 source="<<source.size()<<"\n"
           <<"Accepted Geant4 mean/median [keV]: "<<Mean(Pick(rows,0))<<"/"<<Quantile(Pick(rows,0),.5)<<"\n"
           <<"Accepted Garfield charge mean [fC]: "<<Mean(q)<<"\n"
           <<"Accepted 500 ns ion U+V mean [fC]: "<<Mean(z)<<"\n"
           <<"Charge ratio of means: "<<Mean(z)/Mean(q)<<"\n"
           <<"Output: "<<out<<"\n";
}
