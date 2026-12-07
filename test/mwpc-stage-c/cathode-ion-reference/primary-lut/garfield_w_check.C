// Prints the W value and Fano factor that Garfield++ assigns to the chamber gas (and its components). TrackHeed
// converts each Heed energy transfer into conduction electrons with the medium's W and Fano factor, so these are the
// numbers behind "electrons per crossing". Read-only: no transport, no gas table.
//
//   root -l -b -q 'garfield_w_check.C'      (after source thisroot.sh; GARFIELD_INSTALL must be set)
#include <cstdio>
#include <cstdlib>
#include <string>

#include <TInterpreter.h>
#include <TROOT.h>
#include <TSystem.h>

void garfield_w_check() {
  const char* g = std::getenv("GARFIELD_INSTALL");
  if (!g) { std::printf("GARFIELD_INSTALL not set\n"); return; }
  gInterpreter->AddIncludePath((std::string(g) + "/include").c_str());
  if (gSystem->Load((std::string(g) + "/lib/libGarfield.so").c_str()) < 0) { std::printf("cannot load libGarfield\n"); return; }
  gROOT->ProcessLine("#include \"Garfield/MediumMagboltz.hh\"");
  gROOT->ProcessLine(
      "{ auto show = [](const char* label, Garfield::MediumMagboltz& m) {"
      "    std::printf(\"%-26s W = %6.2f eV   Fano = %5.3f\\n\", label, m.GetW(), m.GetFanoFactor()); };"
      "  Garfield::MediumMagboltz mix; mix.SetComposition(\"ar\", 70., \"co2\", 30.);"
      "  mix.SetTemperature(293.15); mix.SetPressure(760.); show(\"Ar/CO2 70/30 (chamber)\", mix);"
      "  Garfield::MediumMagboltz ar; ar.SetComposition(\"ar\", 100.); show(\"Ar\", ar);"
      "  Garfield::MediumMagboltz co2; co2.SetComposition(\"co2\", 100.); show(\"CO2\", co2); }");
}
