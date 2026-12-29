// Magboltz drift velocity and diffusion, 760 Torr, 293.15 K. usage: diff co2|ch4 PERCENT NCOLL
#include "Garfield/MediumMagboltz.hh"
#include <cstdio>
#include <string>
int main(int, char** v) { using namespace Garfield; const double pc = std::stod(v[2]);
  for (double E : {230., 350., 500., 800., 1200., 2000., 3500., 6000., 11000.}) { MediumMagboltz g; g.SetComposition("ar", 100. - pc, v[1], pc); g.SetTemperature(293.15); g.SetPressure(760.);
    double vx, vy, vz, dl, dt, a, e, r, s, lor, vxe, vye, vze, dle, dte, ae, ee, re, se, lore, at, wv, wr, wve, wre; std::array<double, 6> dts; (void)0;
    g.SetFieldGrid(E, E, 1, false); g.GenerateGasTable(std::stoi(v[3]), false); g.ElectronDiffusion(E, 0, 0, 0, 0, 0, dl, dt); g.ElectronVelocity(E, 0, 0, 0, 0, 0, vx, vy, vz);
    std::printf("RES %s %g %g v %.3f cm/us DL %.1f DT %.1f um/sqrtcm\n", v[1], pc, E, -vx * 1e3, dl * 1e4, dt * 1e4); std::fflush(stdout); } }
