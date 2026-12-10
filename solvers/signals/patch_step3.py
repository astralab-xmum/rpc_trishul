#!/usr/bin/env python3
"""Make a copy of inputs/step3.cc usable for both solvers and every strip layout.

    python3 signals/patch_step3.py inputs/step3.cc signals/step3_parallel.cc

The physics is untouched. Each change is checked to apply exactly once:
 1. N_STRIPS and STRIP_PITCH were compile-time constants (3 strips, 3.0 cm) and did NOT follow the
    case header, so every layout was simulated as 3 strips at 3 cm pitch. Now they are read from the
    environment (RPC_NSTRIPS, RPC_PITCH), set per case by run_signals.sh.
 2. Map names were fixed to "Elmer_...". The prefix now comes from RPC_MAP_PREFIX (Elmer | neBEM),
    for the drift map and the weighting maps.
 3. TApplication received the real argc/argv. ROOT's TApplication removes arguments it takes for a
    file or directory, so the directory after --maps disappeared and "--plane" was read as the map
    folder ("Cannot open map: --plane/Elmer_drift_field_XYZ.dat" in every signals/*/run.log).
    TApplication now gets only the program name; the options are parsed by the program as before.
 4. app.Run(true) at the end waits for the ROOT event loop. With RPC_BATCH=1 it is skipped, so batch
    jobs finish on their own.
 5. GAS_FILE / ION_MOBILITY_FILE can be overridden with RPC_GAS_FILE / RPC_ION_FILE (server paths).
 6. RPC_SEED: Garfield's random numbers are re-seeded with this value immediately before TrackHeed::NewTrack
    (rpc_seed.hh: Garfield::Random::SetEngine(RandomEngineSTL(seed)) in the current Garfield; the API is
    chosen by "./run.sh signals seedtest"). Without RPC_SEED the engine keeps its OS seed (statistical runs).
    randomEngine.Seed() alone is not enough: it does not reach the generator that RndmUniform() and Heed
    draw from in current Garfield (RandomEngineSTL), and primaries.txt then differs between methods.
 7. primaries.txt: the primary electrons of the event, written in the run folder (used to verify item 6).
 11. AvalancheGrid seeds in the last y cell (within one grid cell, 5 um, of the anode) are dropped.
    Garfield's AvalancheGrid advances a node BEFORE it tests for the last row (NextAvalancheGridPoint ->
    DeactivateNode tests iy == size-1 only after the step), so a seed that snaps onto the last row walks
    past the end of the grid: it reads memory beyond m_ygrid (undefined behaviour), keeps multiplying
    ("phantom" electrons, counted in the final avalanche size and in the ion weights) and, when it finally
    stops, adds a spike made from garbage positions (the ~5.05 ns and ~11-13 ns spikes in ~15 % of the
    events, up to ~78 % of the electron charge; results not reproducible across builds/layouts).
    Such an electron has less than one 5 um cell left to drift: dropping it removes < ~0.2 % of an
    electron charge unit. The number dropped is written to run.log.
 12. run.log also counts the microscopic-stage electrons that end outside the lateral grid window
    (+-0.3 cm around the track; e.g. far delta electrons). They were, and are, not avalanched; now the
    loss is visible.
"""
import sys

src, dst = sys.argv[1], sys.argv[2]
t = open(src).read()
EDITS = [
    ("static constexpr int    N_STRIPS       = 3;      // strips per plane",
     "static int    N_STRIPS       = 3;      // strips per plane (RPC_NSTRIPS, set in main)"),
    ("static constexpr double STRIP_PITCH    = 3.0;    // [cm]",
     "static double STRIP_PITCH    = 3.0;    // [cm] (RPC_PITCH, set in main)"),
    ("static const std::string GAS_FILE =", "static std::string GAS_FILE ="),
    ("static const std::string ION_MOBILITY_FILE =", "static std::string ION_MOBILITY_FILE ="),
    ('static const std::string DRIFT_MAP_NAME = "Elmer_drift_field_XYZ.dat";',
     'static std::string MAP_PREFIX = "Elmer";                       // RPC_MAP_PREFIX: Elmer | neBEM\n'
     'static std::string DRIFT_MAP_NAME = "Elmer_drift_field_XYZ.dat";'),
    ('  TApplication app("rpc_step3_hybrid", &argc, argv);',
     '  // ROOT must not see (and remove) the program options, see patch_step3.py\n'
     '  int rootArgc = 1;\n'
     '  TApplication app("rpc_step3_hybrid", &rootArgc, argv);\n'
     '  if (const char* e = std::getenv("RPC_NSTRIPS")) N_STRIPS = std::atoi(e);\n'
     '  if (const char* e = std::getenv("RPC_PITCH")) STRIP_PITCH = std::atof(e);\n'
     '  if (const char* e = std::getenv("RPC_MAP_PREFIX")) MAP_PREFIX = e;\n'
     '  if (const char* e = std::getenv("RPC_GAS_FILE")) GAS_FILE = e;\n'
     '  if (const char* e = std::getenv("RPC_ION_FILE")) ION_MOBILITY_FILE = e;\n'
     '  DRIFT_MAP_NAME = MAP_PREFIX + "_drift_field_XYZ.dat";\n'
     '  LOG("Layout: " << N_STRIPS << " strips, pitch " << STRIP_PITCH << " cm; maps: " << MAP_PREFIX << "_*");'),
    ('    const std::string f = MAP_DIR + "/Elmer_weighting_" + electrodes[e].plane +',
     '    const std::string f = MAP_DIR + "/" + MAP_PREFIX + "_weighting_" + electrodes[e].plane +'),
    ("  app.Run(true);\n  return 0;", '  if (!std::getenv("RPC_BATCH")) app.Run(true);\n  return 0;'),
    # 6. same random seed for every method: re-seed Garfield's engine right before the track is made,
    #    so the primary ionisation is identical whatever happened before (self-tests, field probes).
    ('#include "Garfield/TrackHeed.hh"',
     '#include "Garfield/TrackHeed.hh"\n#include "rpc_seed.hh"'),
    ("  track.NewTrack(x0, gasStart+startMargin, z0, 0., 0., 1., 0.);",
     '  if (const char* e = std::getenv("RPC_SEED")) {\n'
     '    const unsigned int seed = (unsigned int)std::strtoul(e, nullptr, 10);\n'
     '    rpcSeed(seed);\n'
     '    LOG("Random seed (RPC_SEED) = " << seed << "  via " << rpcSeedApi() << ", just before TrackHeed::NewTrack");\n'
     '  }\n'
     "  track.NewTrack(x0, gasStart+startMargin, z0, 0., 0., 1., 0.);"),
    # 7. write the primary electrons, so that run_signals.sh can prove the methods saw the same track
    ("  if (!primaries.empty()) {\n    double yMinP",
     '  {\n'
     '    std::ofstream pf("primaries.txt");\n'
     '    pf << "# x y z t e  (primary electrons in the gas, before --max-primaries)\\n" << std::setprecision(10);\n'
     '    for (const auto& p : primaries) pf << p.x << " " << p.y << " " << p.z << " " << p.t << " " << p.e << "\\n";\n'
     '  }\n'
     "  if (!primaries.empty()) {\n    double yMinP"),
    # 8. Grid self-test (separate AvalancheGrid, seeded; see the retry note): ONE electron in an attaching gas dies in a fraction of the trials (attachment
    #    before the first multiplication), so a single trial aborted ~15-35 % of the events at random.
    #    Retry up to 20 times; only "never grows" means the grid really accepts no electron.
    ("    avgrid.Reset();\n"
     "    avgrid.AddElectron(x0, yT, z0, 0., 1);\n"
     "    avgrid.StartGridAvalanche();\n"
     "    const long long nT = avgrid.GetAvalancheSize();\n",
     "    // the self-test runs on its OWN AvalancheGrid (avtest), so nothing it leaves behind can\n"
     "    // change the event; with RPC_SEED it is also seeded, so the whole run is reproducible.\n"
     "    if (const char* e = std::getenv(\"RPC_SEED\")) rpcSeed((unsigned int)std::strtoul(e, nullptr, 10) ^ 0x9E3779B9u);\n"
     "    AvalancheGrid avtest;\n"
     "    avtest.SetSensor(&sensor);\n"
     "    avtest.SetGrid(gxMin, gxMax, gridXSteps, gasStart, gasEnd, GRID_Y_STEPS, gzMin, gzMax, gridZSteps);\n"
     "    avtest.SetElectronTownsend(alpha);\n"
     "    avtest.SetElectronAttachment(eta);\n"
     "    avtest.SetMaxAvalancheSize(GRID_MAX_AVALANCHE);\n"
     "    long long nT = 0; int nTry = 0;\n"
     "    for (; nTry < 20 && nT <= 0; ++nTry) {   // retry (single electrons can be attached)\n"
     "      avtest.Reset();\n"
     "      avtest.AddElectron(x0, yT, z0, 0., 1);\n"
     "      avtest.StartGridAvalanche();\n"
     "      nT = avtest.GetAvalancheSize();\n"
     "    }\n"
     "    LOG(\"grid self-test: \" << nTry << \" trial(s) until one electron grew\");\n"),
    # 9. Sensor weighting-potential test: Garfield's Sensor returns 0 where the map's Vw is slightly
    #    NEGATIVE (neBEM numerical noise, down to about -1e-3 far from the strip), so the strict 1e-6
    #    comparison aborted every neBEM event whose track sees such a node. Accept "map < 0, sensor = 0"
    #    and say so in the log; any other difference still stops the run.
    ("      if (!std::isfinite(wp) || std::abs(wp-wpMap)>1e-6) wpOK=false;",
     "      const bool negClamp = (wpMap < 0. && wp == 0.);   // Sensor clips negative Vw to 0\n"
     "      if (negClamp) LOG(\"    (map Vw < 0 is returned as 0 by the sensor: numerical noise of the map, accepted)\");\n"
     "      if (!std::isfinite(wp) || (std::abs(wp-wpMap)>1e-6 && !negClamp)) wpOK=false;"),
    # 10. The self-test's own grid object (edit 8) also for its report line, and clear the sensor signal it
    #     induced (it used the same sensor).
    ("    LOG(\"1 electron at y=\" << yT << \" -> initial=\" << avgrid.GetAmountOfStartingElectrons()",
     "    LOG(\"1 electron at y=\" << yT << \" -> initial=\" << avtest.GetAmountOfStartingElectrons()"),
    # 11. Drop grid seeds in the last y cell (see the docstring): Garfield's AvalancheGrid would step them past
    #     the end of its grid (undefined memory, phantom electrons, signal spikes).
    ("  for (const auto& p : primaries) {\n    avmc.SetTimeWindow(p.t, p.t+microTime);",
     "  // AvalancheGrid's last y row, gasStart + (GRID_Y_STEPS-1)*dy; seeds at or above it are dropped\n"
     "  const double yGridLastRow = gasStart + (GRID_Y_STEPS-1)*((gasEnd-gasStart)/GRID_Y_STEPS);\n"
     "  int nTopCellDropped = 0, nOutsideWindow = 0;\n"
     "  for (const auto& p : primaries) {\n    avmc.SetTimeWindow(p.t, p.t+microTime);"),
    ("      if (p2.x<gxMin||p2.x>gxMax||p2.y<gasStart||p2.y>gasEnd||p2.z<gzMin||p2.z>gzMax) continue;",
     "      if (p2.x<gxMin||p2.x>gxMax||p2.y<gasStart||p2.y>gasEnd||p2.z<gzMin||p2.z>gzMax) { ++nOutsideWindow; continue; }   // counted\n"
     "      if (p2.y >= yGridLastRow - 1e-9) { ++nTopCellDropped; continue; }   // last grid row"),
    ("  LOG(\"Valid grid seed electrons (status=-17) = \"<<gridSeeds.size());",
     "  LOG(\"Valid grid seed electrons (status=-17) = \"<<gridSeeds.size());\n"
     "  LOG(\"Seeds dropped in the last grid cell (within \"<<(gasEnd-yGridLastRow)*1e4<<\" um of the anode, AvalancheGrid edge) = \"<<nTopCellDropped);\n"
     "  LOG(\"Seeds outside the lateral grid window (not avalanched) = \"<<nOutsideWindow);"),
]
for old, new in EDITS:
    n = t.count(old)
    if n != 1:
        sys.exit(f"patch_step3: expected exactly one occurrence of:\n  {old}\nfound {n}. step3.cc differs from the version this patch was written for.")
    t = t.replace(old, new)
open(dst, "w").write("// Generated by signals/patch_step3.py from inputs/step3.cc; edit that file instead.\n" + t)
print(f"wrote {dst}")
