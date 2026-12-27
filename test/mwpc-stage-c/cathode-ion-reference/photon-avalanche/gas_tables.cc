// Prints what the installed Garfield++ implements for Ar/CO2 70/30, 760 Torr, 293.15 K: CO2 photoabsorption, ionisation yield, mean free path, de-excitation table.
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/OpticalData.hh"
#include <cstdio>
using namespace Garfield;
int main() {
  MediumMagboltz gas; gas.SetComposition("ar", 70., "co2", 30.); gas.SetTemperature(293.15); gas.SetPressure(760.); gas.SetMaxElectronEnergy(200.);
  const double n = gas.GetNumberDensity();
  std::printf("n = %.4g cm-3\nE[eV]  sigma_CO2[Mb]  eta_CO2  mfp in 30%% CO2 [um]\n", n);
  for (double e : {11.3, 11.62, 11.83, 13.0, 13.5, 13.86, 14.09, 14.15, 14.30, 14.71, 15.0, 15.3}) {
    const double s = OpticalData::PhotoabsorptionCrossSection("CO2", e), y = OpticalData::PhotoionisationYield("CO2", e);
    std::printf("%6.2f %10.2f %8.3f %10.1f\n", e, s * 1e18, y, s > 0 ? 1e4 / (n * .3 * s) : 0.);
  }
  gas.EnableDeexcitation(); gas.Initialise(true);
}
