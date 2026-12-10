// seedtest: does rpcSeed() make Garfield (including Heed) reproducible across processes?
//   ./seedtest <seed>   prints 5 uniform numbers drawn after rpcSeed(seed), then the Heed clusters of one
//                       pion track in 2 mm of argon. run_signals.sh runs it twice with the same seed and
//                       once with another seed: same seed -> identical output, other seed -> different.
#include <cstdio>
#include <cstdlib>
#include "Garfield/ComponentConstant.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/TrackHeed.hh"
#include "rpc_seed.hh"
using namespace Garfield;

int main(int argc, char** argv) {
  const unsigned int seed = argc > 1 ? (unsigned int)std::strtoul(argv[1], nullptr, 10) : 1u;
  MediumMagboltz gas("ar", 100.);
  gas.SetTemperature(293.15);
  gas.SetPressure(760.);
  ComponentConstant cmp;
  cmp.SetElectricField(0., -50000., 0.);
  cmp.SetArea(-1., -0.1, -1., 1., 0.1, 1.);
  cmp.SetMedium(&gas);
  Sensor sensor;
  sensor.AddComponent(&cmp);
  TrackHeed track(&sensor);
  track.SetParticle("pion");
  track.SetMomentum(7.e9);
  rpcSeed(seed);
  std::printf("api %s\nuniform", rpcSeedApi());
  for (int i = 0; i < 5; ++i) std::printf(" %.12f", RndmUniform());
  std::printf("\n");
  rpcSeed(seed);                      // as in step3: seed immediately before the track
  track.NewTrack(0., -0.099, 0., 0., 0., 1., 0.);
  int n = 0;
  for (const auto& c : track.GetClusters()) {
    std::printf("cluster %.9f %.9f %.9f %zu\n", c.x, c.y, c.z, c.electrons.size());
    if (++n >= 20) break;
  }
  std::printf("clusters %d\n", n);
  return 0;
}
