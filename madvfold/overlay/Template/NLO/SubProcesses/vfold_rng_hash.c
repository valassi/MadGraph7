/* Copyright (C) 2026 CERN.
 * Licensed under the GNU Lesser General Public License (version 3 or later).
 * Created by A. Valassi (Nov 2026) for project MadVfold (arXiv:2609.23500).
 *
 * Step 16f: counter-based random numbers for the fold slots of the FKS
 * configurations other than the first (see vfold_rng_slots.f90).
 *
 * vfold_rng_hash_u01(seed, islot, icfg) returns a number uniformly
 * distributed in ]0,1[, which is a deterministic function of its three
 * arguments: seed is a random number drawn once per fold (the fold slot
 * ISLOT_FD_FKS_SEED), islot identifies the draw site and icfg the FKS
 * configuration. Different (islot, icfg) give statistically independent
 * numbers for the same seed, as do different seeds: the bits of the seed
 * and the (islot, icfg) counter go through two rounds of the splitmix64
 * finalizer (Steele, Lea and Flood, OOPSLA 2014, also used to seed the
 * xoshiro generators), a bijective 64-bit mixing function.
 * No state is kept, so that the same value is returned when a fold is
 * replayed, and the RANMAR stream (ran2) is not used at all.
 *
 * This file is compiled with $(CXX) by makefile_fks_dir (as vfold_cpu_time.c),
 * so it must also be valid C++.
 */

#include <stdint.h>
#include <string.h>

static inline uint64_t vfold_splitmix64( uint64_t x )
{
  x += 0x9E3779B97F4A7C15ULL;
  x = ( x ^ ( x >> 30 ) ) * 0xBF58476D1CE4E5B9ULL;
  x = ( x ^ ( x >> 27 ) ) * 0x94D049BB133111EBULL;
  return x ^ ( x >> 31 );
}

#ifdef __cplusplus
extern "C"
{
#endif

  double vfold_rng_hash_u01( double seed, int islot, int icfg )
  {
    uint64_t bits;
    memcpy( &bits, &seed, sizeof( bits ) );
    const uint64_t counter = ( (uint64_t)(uint32_t)islot << 32 ) | (uint64_t)(uint32_t)icfg;
    const uint64_t h = vfold_splitmix64( vfold_splitmix64( bits ) ^ counter );
    /* The 53 most significant bits, centred in their bin: never 0 or 1 */
    return ( (double)( h >> 11 ) + 0.5 ) * ( 1.0 / 9007199254740992.0 );
  }

#ifdef __cplusplus
}
#endif
