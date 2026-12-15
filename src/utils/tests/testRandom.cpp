// ***********************************************************************************
// Idefix MHD astrophysical code
//
// Source file src/utils/tests/testRandom.cpp
//
// Last modified : 12/2026
//
// Copyright(C) by :
// - Geoffroy Lesur <geoffroy.lesur@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2026)
// and other code contributors
//
// Licensed under CeCILL 2.1 License, see COPYING for more information
// ***********************************************************************************

// headers
#include <algorithm>
#include <cstdint>

#include <Kokkos_Random.hpp>

#include "gtest-idfx.hpp"
#include "random.hpp"

namespace {

using HostExecutionSpace = Kokkos::DefaultHostExecutionSpace;

// Number of streams used when comparing the seeding with the Kokkos pool.
constexpr int kStreams = 8;

// Number of draws used to compare the two implementations.
constexpr int kDraws = 128;

// Draws are made inside a kernel so that the same test runs when the default
// execution space is a device (the state array then lives in device memory).
IdefixArray2D<double> DrawUniform(idfx::RandomXorShift64 &rng, int nStreams,
                                  int nDraws) {
  IdefixArray2D<double> draws("draws", nStreams, nDraws);
  Kokkos::parallel_for(
      "DrawUniform", nStreams, KOKKOS_LAMBDA(int i) {
        for (int k = 0; k < nDraws; k++) {
          draws(i, k) = rng.Drand(i);
        }
      });
  return draws;
}

IdefixArray2D<double> DrawNormal(idfx::RandomXorShift64 &rng, int nStreams,
                                 int nDraws) {
  IdefixArray2D<double> draws("draws", nStreams, nDraws);
  Kokkos::parallel_for(
      "DrawNormal", nStreams, KOKKOS_LAMBDA(int i) {
        for (int k = 0; k < nDraws; k++) {
          draws(i, k) = rng.Normal(i);
        }
      });
  return draws;
}

}  // namespace

// The tests are deliberately kept in the global namespace: GoogleTest's TEST
// macro declares a static test_info_ member, and nvcc reports an unreferenced
// member (diagnostic 177) when the test class has internal linkage.
//
// First N draws of a seeded stream must match the stream produced by the
// upstream Kokkos pool. The pool keeps its state private, so comparing the
// seeded streams is the black-box equivalent of comparing the initial state
// arrays entry by entry.
TEST(RandomXorShift64, SeedInitialisationMatchesKokkosPool) {
  const int seeds[] = {0, 1, 42, 123456789};

  for (const int seed : seeds) {
    idfx::RandomXorShift64 rng(kStreams);
    rng.InitFromSeed(seed);

    auto draws = DrawUniform(rng, kStreams, kDraws);
    auto hostDraws =
        Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), draws);

    Kokkos::Random_XorShift64_Pool<HostExecutionSpace> pool(seed, kStreams);

    for (int i = 0; i < kStreams; i++) {
      auto kokkosGen = pool.get_state(i);
      for (int k = 0; k < kDraws; k++) {
        EXPECT_DOUBLE_EQ(hostDraws(i, k), kokkosGen.drand())
            << "seed=" << seed << " stream=" << i << " draw=" << k;
      }
    }
  }
}

// Starting from the same 64-bit state, the xorshift64 step and the Box-Muller
// normal transform must match the upstream Kokkos generator exactly.
TEST(RandomXorShift64, DrawSequenceMatchesKokkosGenerator) {
  constexpr int seed = 12345;

  idfx::RandomXorShift64 rng(1);
  rng.InitFromSeed(seed);

  auto stateHost =
      Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), rng.state());
  const uint64_t initialState = stateHost(0);

  auto draws = DrawUniform(rng, 1, kDraws);
  auto hostDraws =
      Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), draws);

  Kokkos::Random_XorShift64<HostExecutionSpace> kokkosGen(initialState);
  for (int k = 0; k < kDraws; k++) {
    EXPECT_DOUBLE_EQ(hostDraws(0, k), kokkosGen.drand()) << "draw=" << k;
  }

  // Normal() consumes two Drand() values, so restart the generator from the
  // same initial state before comparing the normal sequence.
  idfx::RandomXorShift64 rngNormal(1);
  rngNormal.InitFromSeed(seed);
  auto normalDraws = DrawNormal(rngNormal, 1, kDraws);
  auto hostNormalDraws =
      Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), normalDraws);

  Kokkos::Random_XorShift64<HostExecutionSpace> kokkosGenNormal(initialState);
  for (int k = 0; k < kDraws; k++) {
    EXPECT_NEAR(hostNormalDraws(0, k), kokkosGenNormal.normal(), 1e-15)
        << "draw=" << k;
  }
}

// Basic sanity checks on the distribution: Drand() must fill [0,1) and both
// Drand() and Normal() must have the expected first two moments.
TEST(RandomXorShift64, DistributionRangeAndMoments) {
  constexpr int nDraws = 200000;
  constexpr double meanTolerance = 0.01;
  constexpr double varianceTolerance = 0.02;

  idfx::RandomXorShift64 rng(1);
  rng.InitFromSeed(987654321);
  auto uniformDraws = DrawUniform(rng, 1, nDraws);
  auto uniformHost =
      Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), uniformDraws);

  double minValue = 1.0;
  double maxValue = 0.0;
  double sum = 0.0;
  double sumSquared = 0.0;
  for (int i = 0; i < nDraws; i++) {
    const double value = uniformHost(0, i);
    minValue = std::min(minValue, value);
    maxValue = std::max(maxValue, value);
    sum += value;
    sumSquared += value * value;
  }

  double mean = sum / nDraws;
  double variance = sumSquared / nDraws - mean * mean;
  EXPECT_GE(minValue, 0.0) << "Drand() must not be negative";
  EXPECT_LT(maxValue, 1.0) << "Drand() must be strictly below 1";
  EXPECT_NEAR(mean, 0.5, meanTolerance) << "Drand() mean";
  EXPECT_NEAR(variance, 1.0 / 12.0, varianceTolerance) << "Drand() variance";

  auto normalDraws = DrawNormal(rng, 1, nDraws);
  auto normalHost =
      Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), normalDraws);

  sum = 0.0;
  sumSquared = 0.0;
  for (int i = 0; i < nDraws; i++) {
    const double value = normalHost(0, i);
    sum += value;
    sumSquared += value * value;
  }

  mean = sum / nDraws;
  variance = sumSquared / nDraws - mean * mean;
  EXPECT_NEAR(mean, 0.0, meanTolerance) << "Normal() mean";
  EXPECT_NEAR(variance, 1.0, varianceTolerance) << "Normal() variance";

  auto stateHost =
      Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), rng.state());
  for (int i = 0; i < static_cast<int>(stateHost.extent(0)); i++) {
    EXPECT_NE(stateHost(i), static_cast<uint64_t>(0))
        << "stream " << i << " reached zero";
  }
}
