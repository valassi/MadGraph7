// Copyright (C) 2026 CERN.
// Licensed under the GNU Lesser General Public License (version 3 or later).
// Created by A. Valassi (Dec 2026) for project MadVfold (arXiv:2609.23500).
//
// MadVfold step 18d: mode VN of the virtuals (ENV_VFOLD_VIRT_MODE=VN).
// The Ninja calls of one MadLoop evaluation, queued by NINJA_LOOP in
// CT_interface.f, are evaluated in SIMD batches by vninja (a Ninja compiled
// with SIMD types, see the vninja directory of the vectorized Ninja project,
// test-ninja branch vninja_LOCALCLAUDE). The vninja shared library is loaded
// at runtime with dlopen (as the cudacpp libraries are by
// vfold_cudacpp_dispatcher.cpp), so that this process directory does not
// depend on it at build time; its references to scalar Ninja (used for the
// master integrals and fallbacks) are resolved by the libninja that this
// program is linked to (the same that MadLoop uses in mode VS).
//
// Step 18f: the SIMD backend is chosen at runtime, as for cudacpp. The library
// is ENV_VFOLD_VNINJA_BASE/libvninja_<backend>.so (one per backend, avx2, 512y
// or 512z, see "make vninja-all" in the vninja directory), where the backend
// is ENV_VFOLD_VNINJA_BACKEND, or else that of cudacpp,
// ENV_VFOLD_CUDACPP_BACKEND (default 512y, as in vfold_cudacpp_dispatcher.cpp).

#include <complex>
#include <cstdio>
#include <cstdlib>
#include <dlfcn.h>
#include <string>

namespace
{
  typedef std::complex<double> cplx;
  typedef int ( *WidthFn )();
  typedef void ( *BatchFn )( int nb, int n, int rank, int ncoef, const cplx* const tensor[], double* const smat[],
                             const double* const p[], const cplx* const m2[], const double mur2[], cplx tot[],
                             cplx totr[], int status[] );
  typedef void ( *CountersFn )();
  WidthFn widthFn = nullptr;
  BatchFn batchFn = nullptr;
  CountersFn countersFn = nullptr;
  CountersFn clearFn = nullptr; // step 18h

  void load()
  {
    if( batchFn ) return;
    const char* base = std::getenv( "ENV_VFOLD_VNINJA_BASE" );
    if( !base || !base[0] )
    {
      std::fprintf( stderr, "ERROR! ENV_VFOLD_VIRT_MODE=VN needs ENV_VFOLD_VNINJA_BASE (the directory of the vninja libraries)\n" );
      std::exit( 1 );
    }
    const char* backend = std::getenv( "ENV_VFOLD_VNINJA_BACKEND" );
    if( !backend || !backend[0] ) backend = std::getenv( "ENV_VFOLD_CUDACPP_BACKEND" );
    if( !backend || !backend[0] ) backend = "512y";
    const std::string sb( backend );
    if( sb != "avx2" && sb != "512y" && sb != "512z" )
    {
      std::fprintf( stderr, "ERROR! vninja has no backend '%s' (set ENV_VFOLD_VNINJA_BACKEND to avx2, 512y or 512z)\n", backend );
      std::exit( 1 );
    }
    const std::string slib = std::string( base ) + "/libvninja_" + sb + ".so";
    const char* lib = slib.c_str();
    void* h = dlopen( lib, RTLD_NOW | RTLD_GLOBAL );
    if( !h )
    {
      std::fprintf( stderr, "ERROR! dlopen(%s) failed: %s\n", lib, dlerror() );
      std::exit( 1 );
    }
    widthFn = (WidthFn)dlsym( h, "vninja_width" );
    batchFn = (BatchFn)dlsym( h, "vninja_tensor_evaluate_batch_smat_cm" );
    countersFn = (CountersFn)dlsym( h, "vninja_print_counters" );
    clearFn = (CountersFn)dlsym( h, "vninja_clear_integral_cache" );
    if( !widthFn || !batchFn || !countersFn || !clearFn )
    {
      std::fprintf( stderr, "ERROR! %s does not contain the vninja API\n", lib );
      std::exit( 1 );
    }
    std::printf( "MadVfold: vninja backend %s loaded from %s (SIMD width %d)\n", backend, lib, widthFn() );
    std::atexit( countersFn );
  }
}

extern "C"
{
  // Fortran: CALL VFOLD_VNINJA_WIDTH(W)
  void vfold_vninja_width_( int* w )
  {
    load();
    *w = widthFn();
  }

  // Fortran: CALL VFOLD_VNINJA_NEWPASS()
  // Step 18h: a new evaluation of a phase-space point (one pass of MadLoop's stability test). Empty the
  // cache of master integrals of vninja (ENV_VFOLD_VNINJA_MICACHE=exact or sym; the default is the cache of scalar
  // Ninja, which is emptied by MadLoop), so that no integrals are shared between the two passes.
  void vfold_vninja_newpass_()
  {
    load();
    clearFn();
  }

  // Step 18k: the inputs are the calls IDX(1:NB) (from 1) of the queue, with no copies
  // Fortran: CALL VFOLD_VNINJA_BATCH(NB, IDX, NLL, RANK, NCOEF, LDT, TENSOR, LDS, SMAT, LDP, P, LDM, M2, MUR2, TOT, TOTR, STATUS)
  // with IDX(NB), TENSOR(LDT,*), SMAT(LDS,*), P(LDP,*), M2(LDM,*), MUR2(NB), TOT(3,NB), TOTR(NB), STATUS(NB)
  void vfold_vninja_batch_( const int* nb, const int* idx, const int* nll, const int* rank, const int* ncoef, const int* ldt,
                            const cplx* tensor, const int* lds, double* smat, const int* ldp, const double* p,
                            const int* ldm, const cplx* m2, const double* mur2, cplx* tot, cplx* totr, int* status )
  {
    load();
    const int nmax = 64;
    if( *nb > nmax )
    {
      std::fprintf( stderr, "ERROR! vfold_vninja_batch: nb=%d > %d\n", *nb, nmax );
      std::exit( 1 );
    }
    const cplx* t[nmax];
    double* s[nmax];
    const double* pp[nmax];
    const cplx* m[nmax];
    for( int i = 0; i < *nb; i++ )
    {
      t[i] = tensor + (size_t)( idx[i] - 1 ) * *ldt;
      s[i] = smat + (size_t)( idx[i] - 1 ) * *lds;
      pp[i] = p + (size_t)( idx[i] - 1 ) * *ldp;
      m[i] = m2 + (size_t)( idx[i] - 1 ) * *ldm;
    }
    batchFn( *nb, *nll, *rank, *ncoef, t, s, pp, m, mur2, tot, totr, status );
  }
}
