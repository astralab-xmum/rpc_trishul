// rpc_seed.hh: one place that seeds Garfield's random numbers, for every Garfield version.
//
// RPC_SEED_API (chosen at build time by "./run.sh signals seedtest", stored in signals/build/seed_api):
//   1  RandomEngineSTL e; e.SetSeed(seed); Garfield::Random::SetEngine(e)   current Garfield (RandomEngineSTL.hh)
//   2  Garfield::Random::SetSeed(seed)                                current Garfield, default engine
//   3  Garfield::randomEngine.SetSeed(seed)                           older Garfield (global engine object)
//   4  Garfield::randomEngine.Seed(seed)                              oldest Garfield (RandomEngineRoot)
// In the current Garfield an unseeded run draws from a default engine seeded by the OS, so every
// process differs; with rpcSeed(s) two processes with the same s give the same random sequence.
#pragma once
#include "Garfield/Random.hh"
#ifndef RPC_SEED_API
#define RPC_SEED_API 1
#endif
#if RPC_SEED_API == 1
#include "Garfield/RandomEngineSTL.hh"
#endif

inline const char* rpcSeedApi() {
#if RPC_SEED_API == 1
  return "RandomEngineSTL e; e.SetSeed(seed); Garfield::Random::SetEngine(e)";
#elif RPC_SEED_API == 2
  return "Garfield::Random::SetSeed(seed)";
#elif RPC_SEED_API == 3
  return "Garfield::randomEngine.SetSeed(seed)";
#else
  return "Garfield::randomEngine.Seed(seed)";
#endif
}

inline void rpcSeed(const unsigned int seed) {
#if RPC_SEED_API == 1
  // NOT RandomEngineSTL(seed): that constructor seeds in the base class, and the member initialiser
  // m_rng{std::random_device{}()} of RandomEngineSTL runs afterwards and replaces the seed with an OS one.
  // Construct first, then seed, then hand a copy (std::bind copies it) to Random.
  Garfield::RandomEngineSTL engine;
  engine.SetSeed(seed);
  Garfield::Random::SetEngine(engine);
#elif RPC_SEED_API == 2
  Garfield::Random::SetSeed(seed);
#elif RPC_SEED_API == 3
  Garfield::randomEngine.SetSeed(seed);
#else
  Garfield::randomEngine.Seed(seed);
#endif
}
