#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <stdexcept>
#include "Garfield/Random.hh"
#include "Garfield/RandomEngineRoot.hh"
#include <limits>
#include <string>
#include <set>

#include "Garfield/ComponentAnalyticField.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/TrackHeed.hh"

namespace {

double ReadArg(const int argc, char** argv, const std::string& key,
               const double defaultValue) {
  for (int i = 1; i + 1 < argc; ++i) {
    if (argv[i] == key) return std::atof(argv[i + 1]);
  }
  return defaultValue;
}

int ReadIntArg(const int argc, char** argv, const std::string& key,
               const int defaultValue) {
  for (int i = 1; i + 1 < argc; ++i) {
    if (argv[i] == key) return std::atoi(argv[i + 1]);
  }
  return defaultValue;
}

std::string ReadStringArg(const int argc, char** argv,
                          const std::string& key,
                          const std::string& defaultValue) {
  for (int i = 1; i + 1 < argc; ++i) {
    if (argv[i] == key) return argv[i + 1];
  }
  return defaultValue;
}

}  // namespace

int main(int argc, char** argv) {
  // Fast Heed-only ensemble for primary-ionisation statistics.
  //
  // This intentionally stops BEFORE Garfield electron drift/avalanche.
  // For every independently injected charged-particle track we store:
  //   - number of Heed ionisation clusters,
  //   - total number of conduction electrons,
  //   - total energy transferred in the gas.
  //
  // For every cluster we store:
  //   - number of conduction electrons in that cluster,
  //   - energy transferred to that cluster,
  //   - cluster position/time.
  //
  // This lets us study separately:
  //   1) total primary ionisation electrons per incident particle;
  //   2) cluster-size fluctuations;
  //   3) dE_track vs N_e(track);
  //   4) dE_cluster vs N_e(cluster).

  // Standalone hadron source ionisation. Not production rate or signal.
  const std::string particle=ReadStringArg(argc,argv,"--particle","p");
  const std::set<std::string> supported={"mu-","mu+","pi+","pi-","K+","K-","p","pbar","d","alpha"};
  if (!supported.count(particle)) {
    std::cerr<<"Unsupported Heed particle; supported mu/pi/K/p/pbar/d/alpha\n";
    return 2;
  }
  const int seed=ReadIntArg(argc,argv,"--seed",20261203);
  const int maxClusters=ReadIntArg(argc,argv,"--max-clusters",30000);
  const double pitchCm =
      0.1 * ReadArg(argc, argv, "--pitch-mm", 3.0);
  const double wireDiameterCm =
      1.e-4 * ReadArg(argc, argv, "--wire-diam-um", 30.0);
  const double gapMinusCm =
      0.1 * ReadArg(argc, argv, "--gap-minus-mm", 3.0);
  const double gapPlusCm =
      0.1 * ReadArg(argc, argv, "--gap-plus-mm", 3.0);
  const double hv = ReadArg(argc, argv, "--hv", 2100.0);
  const double u0Cm = 0.1 * ReadArg(argc, argv, "--u0-mm", 0.3);
  const double momentumEv =
      1.e9 * ReadArg(argc, argv, "--momentum-gev", 0.3);
  const double thetaDeg = ReadArg(argc, argv, "--theta-deg", 0.0);
  const double phiDeg = ReadArg(argc, argv, "--phi-deg", 0.0);
  const int tracks = ReadIntArg(argc, argv, "--tracks", 3);
  const std::string prefix =
      ReadStringArg(argc, argv, "--output-prefix", "heed_hadron_stress");
  std::cout<<"STRESS SOURCE particle="<<particle<<" pGeV="<<momentumEv*1.e-9
           <<" seed="<<seed<<" (direct 3+3mm ArCO2 gas; NO absorber; NO K2A)\n";

  if (pitchCm <= 0. || wireDiameterCm <= 0. ||
      gapMinusCm <= 0. || gapPlusCm <= 0. ||
      momentumEv < 3.e7 || momentumEv > 20.e9 ||
      tracks <= 0 || tracks > 20 || seed <= 0 ||
      maxClusters < 100 || maxClusters > 100000 ||
      std::abs(thetaDeg) >= 80.) {
    std::cerr << "Invalid input parameters.\n";
    return 2;
  }

  // Match the original 2100V campaign's seeded Garfield engine approach.
  auto engine=std::make_unique<Garfield::RandomEngineRoot>(seed);
  Garfield::Random::SetEngine(*engine);
  Garfield::MediumMagboltz gas;
  gas.SetComposition("ar", 70., "co2", 30.);
  gas.SetTemperature(293.15);
  gas.SetPressure(760.);
  gas.SetMaxElectronEnergy(200.);
  gas.Initialise(false);

  Garfield::ComponentAnalyticField field;
  field.SetMedium(&gas);

  constexpr int halfNumberOfWires = 4;
  for (int iw = -halfNumberOfWires; iw <= halfNumberOfWires; ++iw) {
    field.AddWire(iw * pitchCm, 0., wireDiameterCm, hv, "anode");
  }
  field.AddPlaneY(-gapMinusCm, 0., "cathode_minus");
  field.AddPlaneY(+gapPlusCm, 0., "cathode_plus");

  Garfield::Sensor sensor;
  sensor.AddComponent(&field);
  const double uExtent = (halfNumberOfWires + 0.5) * pitchCm;
  sensor.SetArea(-uExtent, -gapMinusCm, -5.0,
                  uExtent, +gapPlusCm, 5.0);

  Garfield::TrackHeed heed;
  heed.SetSensor(&sensor);
  heed.SetParticle(particle);
  heed.SetMomentum(momentumEv);
  heed.EnableDeltaElectronTransport();

  const double pi = std::acos(-1.0);
  const double theta = thetaDeg * pi / 180.;
  const double phi = phiDeg * pi / 180.;
  const double dirU = std::sin(theta) * std::cos(phi);
  const double dirV = -std::cos(theta);
  const double dirW = std::sin(theta) * std::sin(phi);

  const double marginCm = std::min(0.01, 0.05 * gapPlusCm);
  const double vStartCm = gapPlusCm - marginCm;

  const std::string trackName = prefix + "_tracks.csv";
  const std::string clusterName = prefix + "_clusters.csv";

  std::ofstream trackOut(trackName);
  std::ofstream clusterOut(clusterName);
  if (!trackOut || !clusterOut) {
    std::cerr << "Could not open output files.\n";
    return 3;
  }

  trackOut << "track,clusters,electrons,total_dE_eV,"
              "mean_cluster_electrons,max_cluster_electrons,"
              "max_cluster_dE_eV\n";
  clusterOut << "track,cluster,electrons,energy_transfer_eV,"
                "u_mm,v_mm,w_mm,t_ns\n";

  bool incomplete=false;
  long long totalClusters = 0;
  long long totalElectrons = 0;
  double totalEnergyEv = 0.;

  for (int itrack = 0; itrack < tracks; ++itrack) {
    if (!heed.NewTrack(
        u0Cm, vStartCm, 0., 0.,
        dirU, dirV, dirW)) {
      std::cerr<<"TrackHeed NewTrack FAILED for "<<particle<<" at "
               <<momentumEv*1.e-9<<" GeV/c\n";
      return 3;
    }

    int nClusters = 0;
    long long nElectrons = 0;
    int maxClusterElectrons = 0;
    double dETrack = 0.;
    double maxClusterDE = 0.;

    double xc = 0., yc = 0., zc = 0., tc = 0.;
    double ec = 0., extra = 0.;
    int nc = 0;

    while (heed.GetCluster(xc, yc, zc, tc, nc, ec, extra)) {
      if (nClusters>=maxClusters || nc<0 || nc>2000000) {
        std::cerr<<"INCOMPLETE: extreme ionisation clusters exceeded stress safety limits\n";
        incomplete=true;
        break;
      }
      clusterOut
          << itrack << "," << nClusters << ","
          << nc << "," << ec << ","
          << 10. * xc << "," << 10. * yc << "," << 10. * zc << ","
          << tc << "\n";

      ++nClusters;
      nElectrons += nc;
      if (nElectrons>2000000) {
        std::cerr<<"INCOMPLETE: >2 million primary electrons in one ionizing track, stop before memory/overflow risk\n";
        incomplete=true;
        break;
      }
      dETrack += ec;
      maxClusterElectrons = std::max(maxClusterElectrons, nc);
      maxClusterDE = std::max(maxClusterDE, ec);
    }

    const double meanClusterElectrons =
        nClusters > 0
            ? static_cast<double>(nElectrons) /
                  static_cast<double>(nClusters)
            : 0.;

    trackOut
        << itrack << ","
        << nClusters << ","
        << nElectrons << ","
        << dETrack << ","
        << meanClusterElectrons << ","
        << maxClusterElectrons << ","
        << maxClusterDE << "\n";

    totalClusters += nClusters;
    if (incomplete) break;
    totalElectrons += nElectrons;
    totalEnergyEv += dETrack;

    if ((itrack + 1) % 500 == 0 || itrack + 1 == tracks) {
      std::cout << "completed " << (itrack + 1)
                << " / " << tracks << " tracks\n";
    }
  }

  std::cout << std::fixed << std::setprecision(3);
  std::cout << "\n=== HEED HADRON/ION PRIMARY-IONISATION STRESS ===\n"
            << "tracks                    : " << tracks << "\n"
            << "particle                  : " <<particle<< "\n"
            << "momentum                  : "
            << momentumEv * 1.e-9 << " GeV/c\n"
            << "gas                       : Ar/CO2 70/30\n"
            << "gas gap                   : "
            << 10. * gapMinusCm << " + "
            << 10. * gapPlusCm << " mm\n"
            << "theta / phi               : "
            << thetaDeg << " / " << phiDeg << " deg\n"
            << "mean clusters / track     : "
            << static_cast<double>(totalClusters) / tracks << "\n"
            << "mean electrons / track    : "
            << static_cast<double>(totalElectrons) / tracks << "\n"
            << "mean dE / track           : "
            << totalEnergyEv / tracks << " eV\n"
            << "global dE / electron      : "
            << (totalElectrons > 0
                    ? totalEnergyEv / static_cast<double>(totalElectrons)
                    : 0.)
            << " eV/e-\n"
            << "\nWrote:\n"
            << "  " << trackName << "\n"
            << "  " << clusterName << "\n";

  if (incomplete) {
    std::cerr<<"UNSAFE: truncated high-ionisation sample; no complete track claimed\n";
    return 4;
  }
  return 0;
}
