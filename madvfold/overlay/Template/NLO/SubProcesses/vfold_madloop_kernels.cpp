// Copyright (C) 2026 CERN.
// Licensed under the GNU Lesser General Public License (version 3 or later).
// Created by A. Valassi (Dec 2026) for project MadVfold (arXiv:2609.23500).
//
// MadVfold step 18g: mode VM of the virtuals (ENV_VFOLD_VIRT_MODE=VM), SIMD
// versions of the double precision UPDATE_WL_<r1>_<r2> of MadLoop's
// polynomial.f, OUT(j,*,i) = sum_k A(k,*,i) x B(j,*,k), where x is the product
// of two polynomials in the loop momentum. The SIMD lanes are j=1,4: B and OUT
// are contiguous in j, and A(k,l,i) is broadcast. The terms of each element
// of OUT are added in the same order as in the Fortran code and there is no
// FMA contraction (this file must be compiled with -ffp-contract=off): the
// results are bit-identical. Vectors B(:,m,k) that are all zero are skipped:
// this does not change the results (the sums start from +0, hence are never
// -0, and adding +-0 to them is a no-op) unless A is infinite or NaN.
//
// Step 18l: in the routines with the vertex coefficients first (order=1), the
// 256-bit kernels process each half of j=1,4 separately and skip the half
// vectors of B that are zero (those of massless fermions have only two of four
// components), and the rest of OUT (that nobody reads, as it is not set by the
// expanded routines, order=0, either) is not set to zero.
//
// Step 18n: the 256-bit kernels (avx2, 512y) of both orders sum the terms of each
// coefficient of OUT in registers (both halves of j=1,4, skipping the zero half
// vectors of B), in the same order as the Fortran code, and store each element
// of OUT once (in step 18l the sums of order=1 were in a local array of all the
// coefficients, zeroed and copied to OUT, which took about a quarter of the time
// of UPDATE_WL in g g -> t t~ g g). The 512z kernel does not change.
//
// Step 18p: the UPDATE_WL with OUT_SIZE<4 (e.g. ghost loop lines), which used the
// Fortran code, use a scalar C++ version of it (the same terms in the same order,
// bit-identical) that does not set the rest of OUT to zero (32 KB in each call of
// the routines with order=1). In g g -> t t~ g g the virtuals are about 3% faster.
//
// Step 18q: the 512z kernel has the structure of step 18n (the sums of each
// coefficient of OUT in registers, in the order of the Fortran code, one 512-bit
// vector for j=1,4, each element of OUT stored once) instead of a list of the
// terms of each coefficient; the 256-bit kernels broadcast A once when both
// halves of B are not zero. Bit-identical; on an Intel Gold 6326 the kernels of
// g g -> t t~ g g are 8% (512z) and 2-3% (avx2, 512y) faster.
//
// Step 18r: the SIMD kernels can also be used without vninja, with the original
// scalar Ninja (mode "VL" in the tables: ENV_VFOLD_VIRT_MODE=VS, or VB, and
// ENV_VFOLD_MADLOOP_SIMD=1), to measure the MadLoop and Ninja speedups separately:
// VS (neither), VN (vninja only), VL (MadLoop kernels only) and VM (both). The
// kernels do not depend on vninja (they build the loop coefficients of one loop
// group, before the Ninja calls). Bit-identical to VS, as in VM.
//
// Step 18j: the color algebra of MadLoop (loops over color factors CF_N/CF_D,
// computed once as doubles): the CT x Born sum of SLOOPMATRIX (the lanes are
// the 3 components of ANS) and the Born constants of CREATE_LOOP_COEFS. Both
// add the terms in the same order as in Fortran (bit-identical), and use
// 256-bit vectors for all backends.
//
// The SIMD backend is chosen at runtime: ENV_VFOLD_MADLOOP_BACKEND, or else
// ENV_VFOLD_CUDACPP_BACKEND (default 512y). avx2 and 512y use two 256-bit
// vectors, 512z uses one 512-bit vector.

#ifndef VFOLD_MADLOOP_KERNELS_BODY
#define VFOLD_MADLOOP_KERNELS_BODY

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <string>
#include <vector>

namespace
{
  // The pairs (l,m) of coefficients of A and B that contribute to each coefficient of OUT, in the order of
  // the Fortran code: by l, then m (order=0) or by m, then l (order=1); for each OUT coefficient there is at
  // most one m for each l, and one l for each m. One plan for each (order,nca,ncb,lda), made at the first call.
  struct Plan
  {
    int order, nca, ncb, lda, ncout;
    std::vector<int> start;     // [ncout+1]
    std::vector<int> l, m;      // the pairs
  };
  const Plan& getPlan( int order, int nca, int ncb, int ncout, int lda, const int* pos )
  {
    static std::vector<Plan*> plans;
    for( const Plan* p : plans )
      if( p->nca == nca && p->ncb == ncb && p->order == order && p->lda == lda ) return *p;
    Plan* p = new Plan{ order, nca, ncb, lda, ncout, {}, {}, {} };
    for( int c = 0; c < ncout; c++ )
    {
      p->start.push_back( p->l.size() );
      for( int x = 0; x < ( order == 0 ? nca : ncb ); x++ )
        for( int y = 0; y < ( order == 0 ? ncb : nca ); y++ )
        {
          const int l = ( order == 0 ? x : y ), m = ( order == 0 ? y : x );
          if( pos[l + lda * m] != c ) continue;
          p->l.push_back( l );
          p->m.push_back( m );
        }
    }
    p->start.push_back( p->l.size() );
    plans.push_back( p );
    return *p;
  }
}

#ifdef __x86_64__
#include <immintrin.h>
namespace
{
  constexpr int maxb = 70; // rank 4 (vfold_codegen.py does not use the kernels above this)
}
#pragma GCC push_options
#pragma GCC target( "avx2" )
namespace vfold_madloop_avx2
{
  struct V
  {
    __m256d lo, hi;
  };
  static inline V load( const double* p ) { return { _mm256_loadu_pd( p ), _mm256_loadu_pd( p + 4 ) }; }
  static inline void store( double* p, const V& v )
  {
    _mm256_storeu_pd( p, v.lo );
    _mm256_storeu_pd( p + 4, v.hi );
  }
  static inline V bcast( double x ) { return { _mm256_set1_pd( x ), _mm256_set1_pd( x ) }; }
  static inline V mul( const V& a, const V& b ) { return { _mm256_mul_pd( a.lo, b.lo ), _mm256_mul_pd( a.hi, b.hi ) }; }
  static inline V add( const V& a, const V& b ) { return { _mm256_add_pd( a.lo, b.lo ), _mm256_add_pd( a.hi, b.hi ) }; }
  // i*v for complex v=(re,im): (-im,re)
  static inline __m256d itimes256( const __m256d& v )
  {
    return _mm256_xor_pd( _mm256_permute_pd( v, 0x5 ), _mm256_setr_pd( -0., 0., -0., 0. ) );
  }
  static inline V itimes( const V& v ) { return { itimes256( v.lo ), itimes256( v.hi ) }; }
  static inline int nonzero( const V& v )
  {
    const __m256d z = _mm256_setzero_pd();
    return _mm256_movemask_pd( _mm256_or_pd( _mm256_cmp_pd( v.lo, z, _CMP_NEQ_UQ ), _mm256_cmp_pd( v.hi, z, _CMP_NEQ_UQ ) ) ) != 0;
  }
#define VFOLD_MADLOOP_HALVES
#include "vfold_madloop_kernels.cpp"
#undef VFOLD_MADLOOP_HALVES
}
#pragma GCC pop_options

#pragma GCC push_options
#pragma GCC target( "avx512f" )
namespace vfold_madloop_512z
{
  typedef __m512d V;
  static inline V load( const double* p ) { return _mm512_loadu_pd( p ); }
  static inline void store( double* p, const V& v ) { _mm512_storeu_pd( p, v ); }
  static inline V bcast( double x ) { return _mm512_set1_pd( x ); }
  static inline V mul( const V& a, const V& b ) { return _mm512_mul_pd( a, b ); }
  static inline V add( const V& a, const V& b ) { return _mm512_add_pd( a, b ); }
  static inline V itimes( const V& v )
  {
    const __m512d sign = _mm512_setr_pd( -0., 0., -0., 0., -0., 0., -0., 0. );
    return _mm512_castsi512_pd( _mm512_xor_si512( _mm512_castpd_si512( _mm512_permute_pd( v, 0x55 ) ), _mm512_castpd_si512( sign ) ) );
  }
  static inline int nonzero( const V& v ) { return _mm512_cmp_pd_mask( v, _mm512_setzero_pd(), _CMP_NEQ_UQ ) != 0; }
#include "vfold_madloop_kernels.cpp"
}
#pragma GCC pop_options
#endif

namespace
{
  // 0: off, 1: avx2 or 512y, 2: 512z
  int init()
  {
    const char* mode = std::getenv( "ENV_VFOLD_VIRT_MODE" );
    const bool vm = ( mode && std::strcmp( mode, "VM" ) == 0 );
    const char* mlsimd = std::getenv( "ENV_VFOLD_MADLOOP_SIMD" ); // step 18r: the kernels without vninja ("VL")
    const bool vl = ( mlsimd && std::strcmp( mlsimd, "1" ) == 0 );
    if( !vm && !vl ) return 0;
    const char* backend = std::getenv( "ENV_VFOLD_MADLOOP_BACKEND" );
    if( !backend || !backend[0] ) backend = std::getenv( "ENV_VFOLD_CUDACPP_BACKEND" );
    if( !backend || !backend[0] ) backend = "512y";
    const std::string sb( backend );
    int simd = 0;
    if( sb == "avx2" || sb == "512y" ) simd = 1;
    else if( sb == "512z" ) simd = 2;
    if( simd == 0 )
    {
      std::fprintf( stderr, "ERROR! no MadLoop SIMD backend '%s' (set ENV_VFOLD_MADLOOP_BACKEND to avx2, 512y or 512z)\n", backend );
      std::exit( 1 );
    }
#ifdef __x86_64__
    if( !( simd == 1 ? __builtin_cpu_supports( "avx2" ) : __builtin_cpu_supports( "avx512f" ) ) )
    {
      std::fprintf( stderr, "ERROR! MadLoop SIMD backend '%s' is not supported by this CPU\n", backend );
      std::exit( 1 );
    }
#else
    std::fprintf( stderr, "ERROR! ENV_VFOLD_VIRT_MODE=VM is only available on x86_64\n" );
    std::exit( 1 );
#endif
    std::printf( "MadVfold: MadLoop SIMD kernels, backend %s%s\n", backend, vm ? "" : " (ENV_VFOLD_MADLOOP_SIMD=1)" );
    return simd;
  }
  int simdMode()
  {
    static const int mode = init();
    return mode;
  }

  // Step 18p: UPDATE_WL with OUT_SIZE<4 (e.g. ghost loop lines), scalar, with the loops of the Fortran code
  // (the same terms in the same order, the same skipping of zero B in order=1), but only the part of OUT that
  // is set by the Fortran code and read later (j<=OUT_SIZE, c<NCOUT, i<=LCUT_SIZE) is set to zero: the Fortran
  // code of order=1 sets all of OUT(4,0:LOOPMAXCOEFS-1,4) to zero (32 KB), the code of order=0 does not either.
  // The OUT_SIZE of the next call of vfold_madloop_update_wl_ (that does not have it) is set by vfold_madloop_simd_.
  int nextOutSize = 4;
  void updateSmall( int order, int nca, int ncb, int ncout, int lda, int ldb, const int* pos, const double* a, int lcut,
                    const double* b, int insize, int outsize, double* out )
  {
    // element (j,c,i) of a (4,0:ld-1,4) complex array (j,i from 0)
    auto ix = [&]( int j, int c, int i, int ld ) { return 2 * ( j + 4 * ( c + ld * i ) ); };
    auto madd = [&]( double* o, const double* x, const double* y ) // o += x*y (as gfortran -O, no FMA)
    {
      const double re = x[0] * y[0] - x[1] * y[1];
      const double im = x[0] * y[1] + x[1] * y[0];
      o[0] = o[0] + re;
      o[1] = o[1] + im;
    };
    if( order == 1 )
    {
      for( int i = 0; i < lcut; i++ )
        for( int c = 0; c < ncout; c++ )
          for( int j = 0; j < outsize; j++ ) out[ix( j, c, i, lda )] = 0, out[ix( j, c, i, lda ) + 1] = 0;
      for( int j = 0; j < outsize; j++ )
        for( int m = 0; m < ncb; m++ )
          for( int k = 0; k < insize; k++ )
          {
            const double* bu = b + ix( j, m, k, ldb );
            if( bu[0] == 0. && bu[1] == 0. ) continue;
            for( int l = 0; l < nca; l++ )
            {
              const int p = pos[l + lda * m];
              for( int i = 0; i < lcut; i++ ) madd( out + ix( j, p, i, lda ), a + ix( k, l, i, lda ), bu );
            }
          }
    }
    else
    {
      for( int i = 0; i < lcut; i++ )
        for( int j = 0; j < outsize; j++ )
        {
          for( int c = 0; c < ncout; c++ ) out[ix( j, c, i, lda )] = 0, out[ix( j, c, i, lda ) + 1] = 0;
          for( int k = 0; k < insize; k++ )
            for( int l = 0; l < nca; l++ )
              for( int m = 0; m < ncb; m++ ) madd( out + ix( j, pos[l + lda * m], i, lda ), a + ix( k, l, i, lda ), b + ix( j, m, k, ldb ) );
        }
    }
  }
}

extern "C"
{
  // Fortran: IF(VFOLD_MADLOOP_SIMD(OUT_SIZE).NE.0): use the SIMD kernels?
  // (with 4 lanes the SIMD kernels; with OUT_SIZE<4, e.g. ghost loop lines, the scalar updateSmall, step 18p)
  int vfold_madloop_simd_( const int* outsize )
  {
    if( simdMode() == 0 || *outsize < 1 || *outsize > 4 ) return 0;
    nextOutSize = *outsize;
    return simdMode();
  }

  // ORDER: the order in which the terms of each OUT element are added in the Fortran code
  // 0: k,l (write_expanded_wl_updater); 1: m,k (write_compact_wl_updater, vertex coefs first)
  // POS(0:LDA-1,0:*): COMB_COEF_POS. LDA=LOOPMAXCOEFS, LDB=VERTEXMAXCOEFS (MAXLWFSIZE must be 4).
  void vfold_madloop_update_wl_( const int* order, const int* nca, const int* ncb, const int* ncout, const int* lda,
                                 const int* ldb, const int* pos, const double* a, const int* lcut, const double* b,
                                 const int* insize, double* out )
  {
    if( nextOutSize != 4 )
    {
      const int outsize = nextOutSize;
      nextOutSize = 4;
      updateSmall( *order, *nca, *ncb, *ncout, *lda, *ldb, pos, a, *lcut, b, *insize, outsize, out );
      return;
    }
#ifdef __x86_64__
    if( simdMode() == 2 )
      vfold_madloop_512z::update( *order, *nca, *ncb, *ncout, *lda, *ldb, pos, a, *lcut, b, *insize, out );
    else
      vfold_madloop_avx2::update( *order, *nca, *ncb, *ncout, *lda, *ldb, pos, a, *lcut, b, *insize, out );
#else
    (void)order, (void)nca, (void)ncb, (void)ncout, (void)lda, (void)ldb, (void)pos, (void)a, (void)lcut, (void)b, (void)insize, (void)out;
#endif
  }
}

#ifdef __x86_64__
#pragma GCC push_options
#pragma GCC target( "avx2" )
namespace vfold_madloop_color
{
  // The color factors CF(i,j)=CF_N/|CF_D| (times the imaginary unit if CF_D<0) of one process, as doubles
  struct Color
  {
    const int* cfn;
    int nrows, nborn;
    std::vector<double> xr, xi;  // [i+nrows*j]
    std::vector<int> row;        // [i]: the index of the (unique) row i
    std::vector<double> ur, ui;  // [u+nu*j]: unique rows
    int nu;
    // The Born constants of each unique row for the last Born amplitudes
    std::vector<double> amp;     // last AMP (empty at the beginning)
    std::vector<double> cst;     // [2*(u+nu*so)]
    int nso = 0;
  };

  Color& getColor( const int* cfn, const int* cfd, int nrows, int nborn )
  {
    static std::vector<Color*> colors;
    for( Color* c : colors )
      if( c->cfn == cfn && c->nrows == nrows && c->nborn == nborn ) return *c;
    Color* c = new Color{};
    c->cfn = cfn;
    c->nrows = nrows;
    c->nborn = nborn;
    c->xr.resize( (size_t)nrows * nborn );
    c->xi.resize( (size_t)nrows * nborn );
    for( size_t n = 0; n < (size_t)nrows * nborn; n++ )
    {
      const double x = cfn[n] / (double)std::abs( cfd[n] );
      c->xr[n] = ( cfd[n] < 0 ? 0. : x );
      c->xi[n] = ( cfd[n] < 0 ? x : 0. );
    }
    std::map<std::vector<double>, int> rows;
    std::vector<int> first;
    for( int i = 0; i < nrows; i++ )
    {
      std::vector<double> r;
      for( int j = 0; j < nborn; j++ )
      {
        r.push_back( c->xr[i + (size_t)nrows * j] );
        r.push_back( c->xi[i + (size_t)nrows * j] );
      }
      auto ins = rows.insert( { r, (int)first.size() } );
      if( ins.second ) first.push_back( i );
      c->row.push_back( ins.first->second );
    }
    c->nu = first.size();
    for( int j = 0; j < nborn; j++ )
      for( int i : first )
      {
        c->ur.push_back( c->xr[i + (size_t)nrows * j] );
        c->ui.push_back( c->xi[i + (size_t)nrows * j] );
      }
    colors.push_back( c );
    return *c;
  }

  // CONST(so) = sum_j CF(i,j)*conj(AMP(j)) over the j with BORNSO(j)=so, for all unique rows i (if AMP has changed)
  void bornConstants( Color& c, int nso, const double* amp, const int* bornso, int id, double* out )
  {
    const size_t nb = 2 * (size_t)c.nborn;
    if( c.amp.size() != nb || c.nso != nso || std::memcmp( c.amp.data(), amp, nb * sizeof( double ) ) != 0 )
    {
      c.amp.assign( amp, amp + nb );
      c.nso = nso;
      c.cst.assign( 2 * (size_t)c.nu * nso, 0. );
      for( int j = 0; j < c.nborn; j++ )
      {
        const double ar = amp[2 * j], ai = -amp[2 * j + 1];
        double* cs = c.cst.data() + 2 * (size_t)c.nu * ( bornso[j] - 1 );
        const double* ur = c.ur.data() + (size_t)c.nu * j;
        const double* ui = c.ui.data() + (size_t)c.nu * j;
        for( int u = 0; u < c.nu; u++ )
        {
          cs[2 * u] += ur[u] * ar - ui[u] * ai;
          cs[2 * u + 1] += ur[u] * ai + ui[u] * ar;
        }
      }
    }
    const int u = c.row[id - 1];
    for( int so = 0; so < nso; so++ )
    {
      out[2 * so] = c.cst[2 * ( u + (size_t)c.nu * so )];
      out[2 * so + 1] = c.cst[2 * ( u + (size_t)c.nu * so ) + 1];
    }
  }

  void ctSum( const Color& c, int nct, const double* ampl, const double* amp, int helmult, int nso, const int* loopso,
              const int* bornso, const int* sqso, int target, double* ans )
  {
    const __m256i mask = _mm256_setr_epi64x( 0, -1, -1, -1 ); // ANS(0,*) is the Born
    const __m256d zero = _mm256_setzero_pd();
    // The CT amplitudes that are not all zero (the others do not change the sums), as (0,K=1,2,3) vectors
    static std::vector<double> av; // 8 doubles for each: real parts, imaginary parts
    static std::vector<int> idx;
    av.resize( 8 * (size_t)nct );
    idx.resize( nct );
    int nz = 0;
    for( int i = 0; i < nct; i++ )
    {
      const double* a = ampl + 6 * (size_t)i;
      double* v = av.data() + 8 * (size_t)nz;
      v[0] = v[4] = 0.;
      bool any = false;
      for( int k = 0; k < 3; k++ )
      {
        v[1 + k] = a[2 * k];
        v[5 + k] = a[2 * k + 1];
        any = any || !( a[2 * k] == 0. ) || !( a[2 * k + 1] == 0. );
      }
      idx[nz] = i;
      nz += any;
    }
    const double h2 = 2. * helmult;
    __m256d acc0 = _mm256_loadu_pd( ans ); // ANS(*,0)
    int cur = -1;
    __m256d acc = zero; // ANS(*,cur)
    for( int j = 0; j < c.nborn; j++ )
    {
      const __m256d cr = _mm256_set1_pd( h2 * amp[2 * j] );
      const __m256d ci = _mm256_set1_pd( h2 * -amp[2 * j + 1] );
      const double* xr = c.xr.data() + (size_t)c.nrows * j;
      const double* xi = c.xi.data() + (size_t)c.nrows * j;
      const int* sq = sqso + (size_t)nso * ( bornso[j] - 1 );
      for( int n = 0; n < nz; n++ )
      {
        const int i = idx[n];
        const int it = sq[loopso[i] - 1];
        if( target >= 0 && it != target ) continue;
        if( it != cur )
        {
          if( cur >= 0 ) _mm256_maskstore_pd( ans + 4 * cur, mask, acc );
          cur = it;
          acc = _mm256_loadu_pd( ans + 4 * cur );
        }
        const __m256d ar = _mm256_loadu_pd( av.data() + 8 * (size_t)n );
        const __m256d ai = _mm256_loadu_pd( av.data() + 8 * (size_t)n + 4 );
        const __m256d vr = _mm256_set1_pd( xr[i] ), vi = _mm256_set1_pd( xi[i] );
        const __m256d pr = _mm256_sub_pd( _mm256_mul_pd( vr, ar ), _mm256_mul_pd( vi, ai ) );
        const __m256d pi = _mm256_add_pd( _mm256_mul_pd( vr, ai ), _mm256_mul_pd( vi, ar ) );
        const __m256d t = _mm256_sub_pd( _mm256_mul_pd( pr, cr ), _mm256_mul_pd( pi, ci ) );
        acc = _mm256_add_pd( acc, t );
        acc0 = _mm256_add_pd( acc0, t );
      }
    }
    if( cur >= 0 ) _mm256_maskstore_pd( ans + 4 * cur, mask, acc );
    _mm256_maskstore_pd( ans, mask, acc0 );
  }
}
#pragma GCC pop_options
#endif

extern "C"
{
  // Step 18j: the Born constants of CREATE_LOOP_COEFS, CONST(NAMPSO), for the loop COLOR_ID
  void vfold_madloop_bornconst_( const int* cfn, const int* cfd, const int* nrows, const int* nborn, const int* nso,
                                 const double* amp, const int* bornso, const int* colorid, double* cst )
  {
#ifdef __x86_64__
    using namespace vfold_madloop_color;
    bornConstants( getColor( cfn, cfd, *nrows, *nborn ), *nso, amp, bornso, *colorid, cst );
#else
    (void)cfn, (void)cfd, (void)nrows, (void)nborn, (void)nso, (void)amp, (void)bornso, (void)colorid, (void)cst;
#endif
  }

  // Step 18j: the CT x Born sum of SLOOPMATRIX, for one helicity: ANS(0:3,0:*), AMPL(3,NCT), AMP(NBORN);
  // SQSO(LOOPSO,BORNSO) is the index in ANS of each pair of split orders; TARGET is -1 for all of them
  void vfold_madloop_ctsum_( const int* cfn, const int* cfd, const int* nrows, const int* nborn, const int* nct,
                             const double* ampl, const double* amp, const int* helmult, const int* nso,
                             const int* loopso, const int* bornso, const int* sqso, const int* target, double* ans )
  {
#ifdef __x86_64__
    using namespace vfold_madloop_color;
    ctSum( getColor( cfn, cfd, *nrows, *nborn ), *nct, ampl, amp, *helmult, *nso, loopso, bornso, sqso, *target, ans );
#else
    (void)cfn, (void)cfd, (void)nrows, (void)nborn, (void)nct, (void)ampl, (void)amp, (void)helmult, (void)nso,
      (void)loopso, (void)bornso, (void)sqso, (void)target, (void)ans;
#endif
  }
}

#else // The kernel: this is included above in each SIMD namespace

#ifndef VFOLD_MADLOOP_HALVES
// Step 18q (512-bit kernel, both orders): as updatePlanHalves (step 18n) with one 512-bit vector for j=1,4 (the
// sums of each coefficient c of OUT in registers, in the order of the Fortran code, skipping the vectors of B that
// are zero, each element of OUT stored once); in step 18n the 512z kernel made a list of the terms of each c first
template<int LCUT>
static inline __attribute__( ( always_inline ) ) void addTermFull( V* acc, const double* at, long stride, const V* bx )
{
#pragma GCC unroll 4
  for( int i = 0; i < LCUT; i++ )
    acc[i] = add( acc[i], add( mul( bcast( at[stride * i] ), bx[0] ), mul( bcast( at[stride * i + 1] ), bx[1] ) ) );
}

template<int ORDER, int LCUT>
static void updatePlanFull( const Plan& plan, int ncb, int ldb, const double* a, const double* b, int insize, double* out )
{
  constexpr int W = 4; // MAXLWFSIZE
  const long stride = 2 * W * (long)plan.lda;
  V bb[2 * W * maxb];          // [2*(k+W*m)]: B(:,m,k), i times it
  unsigned char nz[W * maxb];  // B(:,m,k) is not zero
  for( int m = 0; m < ncb; m++ )
    for( int k = 0; k < insize; k++ )
    {
      const int x = k + W * m;
      const V bv = load( b + 2 * W * ( m + ldb * (long)k ) );
      bb[2 * x] = bv;
      bb[2 * x + 1] = itimes( bv );
      nz[x] = nonzero( bv );
    }
  for( int c = 0; c < plan.ncout; c++ )
  {
    V acc[LCUT];
    for( int i = 0; i < LCUT; i++ ) acc[i] = bcast( 0 );
    const int p0 = plan.start[c], p1 = plan.start[c + 1];
    if( ORDER == 0 )
    {
      for( int k = 0; k < insize; k++ )
        for( int p = p0; p < p1; p++ )
        {
          const int x = k + W * plan.m[p];
          if( nz[x] ) addTermFull<LCUT>( acc, a + 2 * ( k + W * plan.l[p] ), stride, bb + 2 * x );
        }
    }
    else
    {
      for( int p = p0; p < p1; p++ )
        for( int k = 0; k < insize; k++ )
        {
          const int x = k + W * plan.m[p];
          if( nz[x] ) addTermFull<LCUT>( acc, a + 2 * ( k + W * plan.l[p] ), stride, bb + 2 * x );
        }
    }
    double* outc = out + 2 * W * c;
    for( int i = 0; i < LCUT; i++ ) store( outc + stride * i, acc[i] );
  }
}
#endif

#ifdef VFOLD_MADLOOP_HALVES
// Step 18n: one term A(k,l,i)*B(:,m,k) of OUT(:,c,i), i=1,LCUT, for the halves h of j=1,4 with bit h set in nz
// (bx: half 0 of B(:,m,k), i times it, half 1, i times it)
template<int LCUT>
static inline __attribute__( ( always_inline ) ) void addTermHalves( __m256d* acc0, __m256d* acc1, const double* at, long stride,
                                                                     const __m256d* bx, unsigned nz )
{
  if( nz == 3 )
  {
#pragma GCC unroll 4
    for( int i = 0; i < LCUT; i++ )
    {
      const __m256d ar = _mm256_set1_pd( at[stride * i] ), ai = _mm256_set1_pd( at[stride * i + 1] );
      acc0[i] = _mm256_add_pd( acc0[i], _mm256_add_pd( _mm256_mul_pd( ar, bx[0] ), _mm256_mul_pd( ai, bx[1] ) ) );
      acc1[i] = _mm256_add_pd( acc1[i], _mm256_add_pd( _mm256_mul_pd( ar, bx[2] ), _mm256_mul_pd( ai, bx[3] ) ) );
    }
    return;
  }
  if( nz & 1 )
#pragma GCC unroll 4
    for( int i = 0; i < LCUT; i++ )
      acc0[i] = _mm256_add_pd( acc0[i], _mm256_add_pd( _mm256_mul_pd( _mm256_set1_pd( at[stride * i] ), bx[0] ),
                                                       _mm256_mul_pd( _mm256_set1_pd( at[stride * i + 1] ), bx[1] ) ) );
  if( nz & 2 )
#pragma GCC unroll 4
    for( int i = 0; i < LCUT; i++ )
      acc1[i] = _mm256_add_pd( acc1[i], _mm256_add_pd( _mm256_mul_pd( _mm256_set1_pd( at[stride * i] ), bx[2] ),
                                                       _mm256_mul_pd( _mm256_set1_pd( at[stride * i + 1] ), bx[3] ) ) );
}

// Step 18n (256-bit kernels, both orders): for each coefficient c of OUT, the sums of its terms in the order of the
// Fortran code (order=0: by k, then by l; order=1: by m, then by k), in registers, for both 256-bit halves of j=1,4,
// skipping the half vectors of B that are zero (as in step 18l); each element of OUT is stored once. (In step 18l,
// order=1 only, the sums were in a local array of all coefficients, zeroed and then copied to OUT, one half at a time.)
template<int ORDER, int LCUT>
static void updatePlanHalves( const Plan& plan, int ncb, int ldb, const double* a, const double* b, int insize, double* out )
{
  constexpr int W = 4; // MAXLWFSIZE
  const long stride = 2 * W * (long)plan.lda;
  __m256d bh[4 * W * maxb]; // [4*(k+W*m)+...]: half 0 of B(:,m,k), i times it, half 1, i times it
  unsigned char nzh[W * maxb]; // bit h: half h of B(:,m,k) is not zero
  for( int m = 0; m < ncb; m++ )
    for( int k = 0; k < insize; k++ )
    {
      const int x = k + W * m;
      unsigned nz = 0;
      for( int h = 0; h < 2; h++ )
      {
        const __m256d bv = _mm256_loadu_pd( b + 2 * W * ( m + ldb * (long)k ) + 4 * h );
        bh[4 * x + 2 * h] = bv;
        bh[4 * x + 2 * h + 1] = itimes256( bv );
        nz |= ( _mm256_movemask_pd( _mm256_cmp_pd( bv, _mm256_setzero_pd(), _CMP_NEQ_UQ ) ) != 0 ) << h;
      }
      nzh[x] = nz;
    }
  for( int c = 0; c < plan.ncout; c++ )
  {
    __m256d acc0[LCUT], acc1[LCUT];
    for( int i = 0; i < LCUT; i++ ) acc0[i] = acc1[i] = _mm256_setzero_pd();
    const int p0 = plan.start[c], p1 = plan.start[c + 1];
    if( ORDER == 0 )
    {
      for( int k = 0; k < insize; k++ )
        for( int p = p0; p < p1; p++ )
        {
          const int x = k + W * plan.m[p];
          if( nzh[x] ) addTermHalves<LCUT>( acc0, acc1, a + 2 * ( k + W * plan.l[p] ), stride, bh + 4 * x, nzh[x] );
        }
    }
    else
    {
      for( int p = p0; p < p1; p++ )
        for( int k = 0; k < insize; k++ )
        {
          const int x = k + W * plan.m[p];
          if( nzh[x] ) addTermHalves<LCUT>( acc0, acc1, a + 2 * ( k + W * plan.l[p] ), stride, bh + 4 * x, nzh[x] );
        }
    }
    double* outc = out + 2 * W * c;
    for( int i = 0; i < LCUT; i++ )
    {
      _mm256_storeu_pd( outc + stride * i, acc0[i] );
      _mm256_storeu_pd( outc + stride * i + 4, acc1[i] );
    }
  }
}
#endif

static void update( int order, int nca, int ncb, int ncout, int lda, int ldb, const int* pos, const double* a, int lcut,
                    const double* b, int insize, double* out )
{
  constexpr int W = 4; // MAXLWFSIZE
  if( ncb > maxb || lcut < 1 || lcut > W )
  {
    std::fprintf( stderr, "ERROR! vfold_madloop_update_wl: ncb=%d lcut=%d\n", ncb, lcut );
    std::exit( 1 );
  }
  const Plan& plan = getPlan( order, nca, ncb, ncout, lda, pos );
#ifdef VFOLD_MADLOOP_HALVES
  if( order == 0 )
    switch( lcut )
    {
      case 4: updatePlanHalves<0, 4>( plan, ncb, ldb, a, b, insize, out ); break;
      case 3: updatePlanHalves<0, 3>( plan, ncb, ldb, a, b, insize, out ); break;
      case 2: updatePlanHalves<0, 2>( plan, ncb, ldb, a, b, insize, out ); break;
      case 1: updatePlanHalves<0, 1>( plan, ncb, ldb, a, b, insize, out ); break;
    }
  else
    switch( lcut )
    {
      case 4: updatePlanHalves<1, 4>( plan, ncb, ldb, a, b, insize, out ); break;
      case 3: updatePlanHalves<1, 3>( plan, ncb, ldb, a, b, insize, out ); break;
      case 2: updatePlanHalves<1, 2>( plan, ncb, ldb, a, b, insize, out ); break;
      case 1: updatePlanHalves<1, 1>( plan, ncb, ldb, a, b, insize, out ); break;
    }
#else
  if( order == 0 )
    switch( lcut )
    {
      case 4: updatePlanFull<0, 4>( plan, ncb, ldb, a, b, insize, out ); break;
      case 3: updatePlanFull<0, 3>( plan, ncb, ldb, a, b, insize, out ); break;
      case 2: updatePlanFull<0, 2>( plan, ncb, ldb, a, b, insize, out ); break;
      case 1: updatePlanFull<0, 1>( plan, ncb, ldb, a, b, insize, out ); break;
    }
  else
    switch( lcut )
    {
      case 4: updatePlanFull<1, 4>( plan, ncb, ldb, a, b, insize, out ); break;
      case 3: updatePlanFull<1, 3>( plan, ncb, ldb, a, b, insize, out ); break;
      case 2: updatePlanFull<1, 2>( plan, ncb, ldb, a, b, insize, out ); break;
      case 1: updatePlanFull<1, 1>( plan, ncb, ldb, a, b, insize, out ); break;
    }
#endif
}

#endif
