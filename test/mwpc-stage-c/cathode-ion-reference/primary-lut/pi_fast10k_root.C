// ROOT/ATLAS-style extrapolation ONLY: Geant4 Edep vs *fast 2100 V* K2A 100ns.
// This is NOT a new 10k microscopic Heed/Garfield reference.
// Depends on unmodified plotting primitives from existing source.
#include "pi_landau_atlas_root.C"

void pi_fast10k_root(const char* batchCSV,const char* outputDir) {
  using namespace PILandauRoot;
  const std::string csv(batchCSV),dir(outputDir);
  if(gSystem->AccessPathName(dir.c_str()))throw std::runtime_error("Output dir missing: "+dir);
  if(!gSystem->AccessPathName((dir+"/fast10k_histograms.root").c_str()))
    throw std::runtime_error("Refusing to overwrite existing fast10k ROOT output");
  CsvReader data(csv);
  std::vector<double> e,q;
  int total=0,blocked=0;
  std::vector<std::string> row;
  while(data.Read(row)) {
    ++total;
    auto ok=data.Get(row,"k2a_usable");
    if(ok!="true"&&ok!="false")throw std::runtime_error("Unknown K2A status flag");
    if(ok=="false") {++blocked;continue;}
    e.push_back(data.Numeric(row,"edep_eV")/1000.);
    q.push_back(data.Numeric(row,"Q_UV_ion_100ns_fC"));
  }
  if(total<100||e.size()<50||e.size()!=q.size())
    throw std::runtime_error("Too few common usable fast-model 10k muons");
  const double em=Mean(e),qm=Mean(q);
  if(!(em>0&&qm>0))throw std::runtime_error("Nonpositive average Edep/Q100");
  for(double& v:e)v/=em;
  for(double& v:q)v/=qm;
  Style();
  std::unique_ptr<TFile> f(TFile::Open((dir+"/fast10k_histograms.root").c_str(),"CREATE"));
  if(!f||f->IsZombie())throw std::runtime_error("Cannot create ROOT histogram output");
  const double xMax=8.;
  auto hE=MakeHist("h_geant4_edep_fast10k_mean_normalized",e,xMax,80);
  auto hQ=MakeHist("h_fast_LUT_K2A100_mean_normalized",q,xMax,80);
  SetHist(*hE,kBlack,"Observable / arithmetic mean","Probability density");
  SetHist(*hQ,kGreen+2,"Observable / arithmetic mean","Probability density");
  hE->Scale(1./(e.size()*hE->GetXaxis()->GetBinWidth(1)));
  hQ->Scale(1./(q.size()*hQ->GetXaxis()->GetBinWidth(1)));
  f->cd();hE->Write();hQ->Write();
  TNamed provenance("provenance",
      ("PRELIMINARY/UNVALIDATED 2100V empirical ionization + primary LUT + unchanged K2A;"
       " Geant4 selected 2M-channel native export; source file: "+csv).c_str());
  provenance.Write();
  TCanvas c("c_fast10k_pi_100ns","10k exploratory two-stage comparison",1000,730);
  CanvasStyle(c);
  hE->SetMinimum(0.);
  hE->SetMaximum(1.48*std::max(hE->GetMaximum(),hQ->GetMaximum()));
  hE->Draw("HIST");hQ->Draw("HIST SAME");
  Header("Fast-model preliminary, 100 ns ion signal; common N = "+std::to_string(e.size()));
  TLegend legend(.52,.61,.91,.74);
  legend.SetFillStyle(0);legend.SetBorderSize(0);
  legend.SetTextFont(42);legend.SetTextSize(.032);
  legend.AddEntry(hE.get(),"Geant4 gas E_{dep}","l");
  legend.AddEntry(hQ.get(),"Poisson + LUT + K2A U+V","l");
  legend.Draw();
  TLatex annotation;
  annotation.SetNDC();annotation.SetTextFont(42);annotation.SetTextSize(.028);
  annotation.DrawLatex(.54,.53,Form("Mean E_{dep} = %.3g keV",em));
  annotation.DrawLatex(.54,.49,Form("Mean Q_{100} = %.3g fC",qm));
  annotation.SetTextColor(kGray+2);annotation.SetTextSize(.026);
  annotation.DrawLatex(.19,.76,"Fast ionization/LUT NOT yet physics validated");
  Save(c,dir,"fast10k_geant4_vs_K2A_100ns");
  f->Write();f->Close();
  std::cout<<"FAST 10K PRELIMINARY: attempted="<<total<<" accepted="<<e.size()
           <<" blocked="<<blocked<<" Emean_keV="<<em
           <<" Q100mean_fC="<<qm<<"\n";
}
