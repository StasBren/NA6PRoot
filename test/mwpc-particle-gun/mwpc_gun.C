#if !defined(__CINT__) || defined(__MAKECINT__)
#include "NA6PGenerator.h"
#include "NA6PMCStack.h"
#include <TDatabasePDG.h>
#include <TMCProcess.h>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>
#endif

// One forward CHARGED PARTICLE per event. By default centred on chamber.
 // Uses Geant4 FTFP_BERT and the ACTUAL prototype chamber geometry.
 // Direct gas injection is an intentionally UNREALISTIC upper-stress case:
 // it does not represent particle survival of the upstream absorber.
// If MWPC_GUN_GRID_N and MWPC_GUN_AREA_CM are set, the source walks over a
// regular square grid while keeping every muon normal to the chamber plane.
class MWPCGun final : public NA6PGenerator
{
 public:
  MWPCGun(double momentumGeV, int pdg)
    : NA6PGenerator("MWPCGun"), mMomentum(momentumGeV), mPdg(pdg)
  {
    if (mMomentum <= 0.) {
      throw std::runtime_error("MWPCGun momentum must be positive");
    }
    switch (mPdg) {
      case 13: case -13: case 211: case -211:
      case 321: case -321: case 2212: case -2212:
      case 1000010020: case 1000020040: break;
      default:
        throw std::runtime_error("Unsupported gun PDG: use mu±, pi±, K±, p/pbar, deuteron, alpha");
    }

    const char* gridN = std::getenv("MWPC_GUN_GRID_N");
    const char* area = std::getenv("MWPC_GUN_AREA_CM");
    if ((gridN && !area) || (!gridN && area)) {
      throw std::runtime_error("Set both MWPC_GUN_GRID_N and MWPC_GUN_AREA_CM, or neither");
    }
    if (gridN && area) {
      mGridN = std::stoi(gridN);
      mAreaCM = std::stod(area);
      if (mGridN < 2 || mAreaCM <= 0.) {
        throw std::runtime_error("MWPC grid scan requires GRID_N >= 2 and AREA_CM > 0");
      }
      mPositions.open("gun_xy.csv");
      if (!mPositions) {
        throw std::runtime_error("Cannot create gun_xy.csv");
      }
      mPositions << "event,x_cm,y_cm\n" << std::setprecision(17);
    }
  }

  void generate() override
  {
    double vx = 0.;
    double vy = 0.;
    constexpr double vz = -10.; // cm, safely upstream of the chamber

    if (mGridN > 1) {
      const int total = mGridN * mGridN;
      if (mEvent >= total) {
        throw std::runtime_error("MWPCGun received more events than grid points");
      }
      const int ix = mEvent % mGridN;
      const int iy = mEvent / mGridN;
      vx = -0.5 * mAreaCM + mAreaCM * static_cast<double>(ix) / (mGridN - 1);
      vy = -0.5 * mAreaCM + mAreaCM * static_cast<double>(iy) / (mGridN - 1);
      mPositions << mEvent << ',' << vx << ',' << vy << '\n';
      mPositions.flush();
    }

    // Nuclear PDG codes may not be registered in ROOT's TDatabasePDG:
    // use their physical nuclear rest masses. Geant4VMC/FTFP_BERT must
    // independently recognize ion identity; fail in runtime otherwise.
    double mass=0.;
    if (mPdg==1000010020) mass=1.87561294257;  // deuteron nucleus
    else if (mPdg==1000020040) mass=3.7273794066; // 4He alpha nucleus
    else {
      auto* particle=TDatabasePDG::Instance()->GetParticle(mPdg);
      if (!particle) throw std::runtime_error("TDatabasePDG lacks requested charged hadron");
      mass=particle->Mass();
    }
    if (!(mass>0.))throw std::runtime_error("Nonphysical hadron/ion rest mass");
    const double energy = std::sqrt(mMomentum * mMomentum + mass * mass);

    auto* stack = getStack();
    auto* header = stack->getEventHeader();
    header->setVX(vx);
    header->setVY(vy);
    header->setVZ(vz);
    header->setEventID(mEvent);
    stack->setPVGenerated(true);

    int track = -1;
    stack->PushTrack(true, -1, mPdg,
                     0., 0., mMomentum, energy,
                     vx, vy, vz, 0.,
                     0., 0., 0., TMCProcess::kPPrimary,
                     track, 1., 0);

    header->getGenHeaders().emplace_back(1, 0, header->getNPrimaries(), 0, "MWPCGun");
    header->incNPrimaries(1);
    ++mEvent;
  }

 private:
  double mMomentum = 20.;
  int mPdg = 13;
  int mEvent = 0;
  int mGridN = 1;
  double mAreaCM = 0.;
  std::ofstream mPositions;
};

NA6PGenerator* mwpc_gun(double momentumGeV = 20., int pdg = 13)
{
  return new MWPCGun(momentumGeV, pdg);
}
