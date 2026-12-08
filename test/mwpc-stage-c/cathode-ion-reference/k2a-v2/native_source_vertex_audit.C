// Read-only actual native geometry navigation for saved production vertices.
#include <TGeoManager.h>
#include <TGeoPhysicalNode.h>
#include <TGeoBBox.h>
#include <TGeoMatrix.h>
#include <TGeoNode.h>
#include <TGeoVolume.h>
#include <TFile.h>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <map>
#include <string>
#include <stdexcept>
#include <cmath>
#include <algorithm>
struct OwnerFrame { std::string path; TGeoHMatrix mat; double dx,dy,dz; };
void native_source_vertex_audit(const char* geom,const char* input,const char* output) {
  TFile f(geom,"READ");
  if(f.IsZombie())throw std::runtime_error("geometry open");
  auto* geo=dynamic_cast<TGeoManager*>(f.Get("Geometry"));
  if(!geo)geo=TGeoManager::Import(geom);
  if(!geo)throw std::runtime_error("geometry missing");
  gGeoManager=geo;
  std::ifstream in(input);std::ofstream out(output);
  if(!in||!out)throw std::runtime_error("input/output");
  out<<std::setprecision(17)<<"event,track_id,det_id,vertex_u_mm,vertex_v_mm,vertex_w_mm,vertex_min_face_mm,vertex_class\n";
  std::map<int,OwnerFrame> frames;long long n=0;
  int event,track,det,station;double x,y,z;
  while(in>>event>>track>>det>>station>>x>>y>>z){
    auto it=frames.find(det);
    if(it==frames.end()){
      auto name="MS_Lr"+std::to_string(station)+"_Ch"+std::to_string(det)+"_Gas";
      auto* a=geo->GetAlignableEntry(name.c_str());
      if(!a||!geo->cd(a->GetPath()))throw std::runtime_error("gas alignable "+name);
      auto* box=dynamic_cast<TGeoBBox*>(geo->GetCurrentVolume()->GetShape());
      if(!box||std::abs(box->GetDZ()-.3)>1e-8||std::abs(box->GetOrigin()[0])+std::abs(box->GetOrigin()[1])+std::abs(box->GetOrigin()[2])>1e-10)throw std::runtime_error("unexpected gas shape/gap "+name);
      it=frames.emplace(det,OwnerFrame{a->GetPath(),*geo->GetCurrentMatrix(),box->GetDX(),box->GetDY(),box->GetDZ()}).first;
    }
    auto& a=it->second;double master[3]={x,y,z},local[3];
    a.mat.MasterToLocal(master,local);
    double d=10*std::min(std::min(a.dx-std::abs(local[0]),a.dy-std::abs(local[1])),a.dz-std::abs(local[2]));
    auto* node=geo->FindNode(x,y,z);
    std::string path=node?geo->GetPath():"";
    // Ambiguity band 1 um; do not assign interface vertices to gas.
    std::string cls=std::abs(d)<=.001?"BOUNDARY_AMBIGUOUS":
        d<0?"OUTSIDE_BOX":path==a.path?"INSIDE_GAS":"INSIDE_BOX_OTHER_VOLUME";
    out<<event<<","<<track<<","<<det<<","<<10*local[0]<<","<<10*local[2]<<","<<-10*local[1]<<","<<d<<","<<cls<<"\n";
    ++n;
  }
  if(!in.eof()||!out)throw std::runtime_error("vertex audit I/O");
  std::cout<<"NATIVE_VERTEX_COMPLETE "<<n<<std::endl;
}
