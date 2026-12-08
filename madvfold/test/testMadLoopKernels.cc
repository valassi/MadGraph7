// Copyright (C) 2026 CERN.
// Licensed under the GNU Lesser General Public License (version 3 or later).
// Created by A. Valassi (Dec 2026) for project MadVfold (arXiv:2609.23500).
//
// Step 18u: unit test of the SIMD kernels of MadLoop (vfold_madloop_kernels.cpp), for one backend
// (ENV_VFOLD_MADLOOP_BACKEND=avx2 or 512z), on random inputs:
// - UPDATE_WL (both orders, LCUT_SIZE and IN_SIZE 1..4, random zero vectors, halves and lanes of B), against
//   the scalar C++ version of the Fortran code in the same file (updateSmall, which has the same terms in the
//   same order as the Fortran code, here with OUT_SIZE=4);
// - the color sums (ctSum and bornConstants), against scalar C++ versions of the Fortran code (see the
//   comments of vfold_madloop_kernels.cpp), written here.
// The results must be equal (==, i.e. bit-identical up to the sign of zeros). The test also prints a checksum
// of all the results of the kernels: it must be the same for all backends (runTestMadLoopKernels.sh).
// Build: see runTestMadLoopKernels.sh (the kernels are #included, to test the functions of their anonymous
// namespace, and must be compiled as in makefile_fks_dir, with -ffp-contract=off).

#include "vfold_madloop_kernels.cpp"

#include <cstdint>
#include <random>

namespace
{
  // Are a and b equal (x==y for all elements; +0 and -0 are equal)?
  bool same( const std::vector<double>& a, const std::vector<double>& b )
  {
    if( a.size() != b.size() ) return false;
    for( size_t i = 0; i < a.size(); i++ )
      if( !( a[i] == b[i] ) ) return false;
    return true;
  }

  // A checksum of the bits of the results (FNV-1a; -0 is counted as +0)
  uint64_t checksum = 1469598103934665603ULL;
  void addChecksum( const std::vector<double>& v )
  {
    for( double x : v )
    {
      if( x == 0 ) x = 0; // -0 -> +0
      uint64_t u;
      std::memcpy( &u, &x, sizeof( u ) );
      for( int b = 0; b < 8; b++ ) checksum = ( checksum ^ ( ( u >> ( 8 * b ) ) & 0xff ) ) * 1099511628211ULL;
    }
  }

  // The Fortran code of the CT x Born sum of SLOOPMATRIX (see ctSum), in scalar C++
  void ctSumRef( const int* cfn, const int* cfd, int nrows, int nborn, int nct, const double* ampl, const double* amp,
                 int helmult, int nso, const int* loopso, const int* bornso, const int* sqso, int target, double* ans )
  {
    for( int j = 0; j < nborn; j++ )
    {
      const double h2 = 2. * helmult;
      const double ctr = h2 * amp[2 * j], cti = h2 * -amp[2 * j + 1]; // CTEMP = 2*HEL_MULT*DCONJG(AMP(J))
      for( int i = 0; i < nct; i++ )
      {
        const int n = i + nrows * j;
        const double x = cfn[n] / (double)std::abs( cfd[n] );
        const double cfr = ( cfd[n] < 0 ? 0. : x ), cfi = ( cfd[n] < 0 ? x : 0. ); // CFTOT
        const int it = sqso[loopso[i] - 1 + nso * ( bornso[j] - 1 )];
        if( target >= 0 && it != target ) continue;
        for( int k = 0; k < 3; k++ )
        {
          const double ar = ampl[6 * i + 2 * k], ai = ampl[6 * i + 2 * k + 1];
          const double pr = cfr * ar - cfi * ai, pi = cfr * ai + cfi * ar; // CFTOT*AMPL(K,I)
          const double temp2 = pr * ctr - pi * cti;                       // DBLE(CFTOT*AMPL(K,I)*CTEMP)
          ans[1 + k + 4 * it] = ans[1 + k + 4 * it] + temp2;
          ans[1 + k] = ans[1 + k] + temp2;
        }
      }
    }
  }

  // The Fortran code of the Born constants of CREATE_LOOP_COEFS (see bornConstants), in scalar C++
  void bornConstRef( const int* cfn, const int* cfd, int nrows, int nborn, int nso, const double* amp, const int* bornso,
                     int id, double* cst )
  {
    for( int so = 0; so < 2 * nso; so++ ) cst[so] = 0;
    for( int j = 0; j < nborn; j++ )
    {
      const int n = id - 1 + nrows * j;
      const double x = cfn[n] / (double)std::abs( cfd[n] );
      const double cfr = ( cfd[n] < 0 ? 0. : x ), cfi = ( cfd[n] < 0 ? x : 0. ); // CFTOT
      const double ar = amp[2 * j], ai = -amp[2 * j + 1];                       // CONJG(AMP(J))
      double* c = cst + 2 * ( bornso[j] - 1 );
      c[0] = c[0] + ( cfr * ar - cfi * ai );
      c[1] = c[1] + ( cfr * ai + cfi * ar );
    }
  }
}

int main()
{
  const char* backend = std::getenv( "ENV_VFOLD_MADLOOP_BACKEND" );
  setenv( "ENV_VFOLD_VIRT_MODE", "VM", 1 ); // the kernels are on in mode VM
  std::printf( "testMadLoopKernels: backend %s\n", backend ? backend : "<unset>" );
  std::mt19937_64 rng( 12345 );
  std::uniform_real_distribution<double> u( -1., 1. );
  std::uniform_int_distribution<int> coin( 0, 3 );
  const int four = 4;
  if( vfold_madloop_simd_( &four ) == 0 )
  {
    std::printf( "ERROR! the SIMD kernels are off\n" );
    return 1;
  }

  // UPDATE_WL: (NCA,NCB) as in the routines of MadLoop up to rank 4 (LOOPMAXCOEFS=70, VERTEXMAXCOEFS=15)
  const int lda = 70, ldb = 15;
  long ncalls = 0, ndiff = 0;
  const int nab[][2] = { { 1, 5 }, { 5, 5 }, { 15, 5 }, { 35, 5 }, { 70, 5 }, { 15, 15 }, { 35, 15 } };
  for( int iter = 0; iter < 200; iter++ )
    for( const auto& ab : nab )
      for( int order = 0; order < 2; order++ )
        for( int lcut = 1; lcut <= 4; lcut++ )
          for( int insize = 1; insize <= 4; insize++ )
          {
            const int nca = ab[0], ncb = ab[1], ncout = std::min( lda, nca + ncb + 20 );
            std::vector<int> pos( lda * ldb, 0 ); // COMB_COEF_POS: each (L,M) to one coefficient of OUT
            for( int m = 0; m < ncb; m++ )
              for( int l = 0; l < nca; l++ ) pos[l + lda * m] = ( l + 3 * m ) % ncout;
            std::vector<double> a( 2 * 4 * lda * 4 ), b( 2 * 4 * ldb * 4 );
            for( auto& x : a ) x = u( rng );
            for( auto& x : b ) x = u( rng );
            // zero vectors B(:,M,K) (all J), zero halves (J=1,2 or J=3,4), zero single lanes
            for( int k = 0; k < 4; k++ )
              for( int m = 0; m < ncb; m++ )
              {
                double* bv = b.data() + 2 * 4 * ( m + ldb * k );
                const int z = coin( rng );
                if( z == 1 ) std::memset( bv, 0, 8 * sizeof( double ) );
                if( z == 2 ) std::memset( bv + 4 * ( coin( rng ) % 2 ), 0, 4 * sizeof( double ) );
                if( z == 3 ) std::memset( bv + 2 * coin( rng ), 0, 2 * sizeof( double ) );
              }
            std::vector<double> o1( 2 * 4 * lda * 4 ), o2;
            for( auto& x : o1 ) x = u( rng ); // the parts of OUT that are not set must not change
            o2 = o1;
            vfold_madloop_simd_( &four );
            vfold_madloop_update_wl_( &order, &nca, &ncb, &ncout, &lda, &ldb, pos.data(), a.data(), &lcut, b.data(), &insize, o1.data() );
            updateSmall( order, nca, ncb, ncout, lda, ldb, pos.data(), a.data(), lcut, b.data(), insize, 4, o2.data() );
            ncalls++;
            if( !same( o1, o2 ) ) ndiff++;
            addChecksum( o1 );
          }
  std::printf( "UPDATE_WL: %ld calls, %ld different from the scalar code\n", ncalls, ndiff );

  // The color sums
  long ncol = 0, ncdiff = 0;
  for( int iter = 0; iter < 2000; iter++ )
  {
    // nct <= nrows: the CT amplitudes are the first rows of the color matrix
    const int nrows = 1 + iter % 37, nborn = 1 + iter % 11, nso = 1 + iter % 3, nct = 1 + ( iter % 23 ) % nrows;
    // getColor caches the color matrix by the address of CF_N: one (leaked) array for each iteration
    int* cfn = new int[nrows * nborn];
    int* cfd = new int[nrows * nborn];
    for( int n = 0; n < nrows * nborn; n++ )
    {
      cfn[n] = ( coin( rng ) == 0 ? 0 : (int)( 10 * u( rng ) ) );
      cfd[n] = ( 1 + coin( rng ) ) * ( coin( rng ) == 0 ? -1 : 1 );
    }
    std::vector<double> amp( 2 * nborn ), ampl( 6 * nct );
    for( auto& x : amp ) x = u( rng );
    for( auto& x : ampl ) x = ( coin( rng ) == 0 ? 0. : u( rng ) );
    std::vector<int> bornso( nborn ), loopso( nct ), sqso( nso * nso );
    for( auto& x : bornso ) x = 1 + coin( rng ) % nso;
    for( auto& x : loopso ) x = 1 + coin( rng ) % nso;
    for( auto& x : sqso ) x = 1 + coin( rng ) % nso; // ML5SQSOINDEX: 1..NSO (ANS(*,0) is the sum of all)
    const int helmult = 1 + coin( rng );
    const int target = ( iter % 5 == 0 ? 1 + coin( rng ) % nso : -1 );
    std::vector<double> ans1( 4 * ( nso + 1 ) ), ans2;
    for( auto& x : ans1 ) x = u( rng );
    ans2 = ans1;
    vfold_madloop_ctsum_( cfn, cfd, &nrows, &nborn, &nct, ampl.data(), amp.data(), &helmult, &nso, loopso.data(),
                          bornso.data(), sqso.data(), &target, ans1.data() );
    ctSumRef( cfn, cfd, nrows, nborn, nct, ampl.data(), amp.data(), helmult, nso, loopso.data(), bornso.data(), sqso.data(),
              target, ans2.data() );
    ncol++;
    if( !same( ans1, ans2 ) ) ncdiff++;
    addChecksum( ans1 );
    for( int id = 1; id <= nrows; id++ )
    {
      std::vector<double> c1( 2 * nso ), c2( 2 * nso );
      vfold_madloop_bornconst_( cfn, cfd, &nrows, &nborn, &nso, amp.data(), bornso.data(), &id, c1.data() );
      bornConstRef( cfn, cfd, nrows, nborn, nso, amp.data(), bornso.data(), id, c2.data() );
      ncol++;
      if( !same( c1, c2 ) ) ncdiff++;
      addChecksum( c1 );
    }
  }
  std::printf( "color sums: %ld calls, %ld different from the scalar code\n", ncol, ncdiff );
  std::printf( "checksum of all results: %016llx\n", (unsigned long long)checksum );
  const bool ok = ( ndiff == 0 && ncdiff == 0 );
  std::printf( "%s\n", ok ? "PASSED" : "FAILED" );
  return ok ? 0 : 1;
}
