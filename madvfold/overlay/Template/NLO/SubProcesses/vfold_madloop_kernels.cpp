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
// The SIMD backend is chosen at runtime: ENV_VFOLD_MADLOOP_BACKEND, or else
// ENV_VFOLD_CUDACPP_BACKEND (default 512y). avx2 and 512y use two 256-bit
// vectors, 512z uses one 512-bit vector.

#ifndef VFOLD_MADLOOP_KERNELS_BODY
#define VFOLD_MADLOOP_KERNELS_BODY

#include <cstdio>
#include <cstdlib>
#include <cstring>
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
#include "vfold_madloop_kernels.cpp"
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
    if( !mode || std::strcmp( mode, "VM" ) != 0 ) return 0;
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
    std::printf( "MadVfold: MadLoop SIMD kernels, backend %s\n", backend );
    return simd;
  }
  int simdMode()
  {
    static const int mode = init();
    return mode;
  }
}

extern "C"
{
  // Fortran: IF(VFOLD_MADLOOP_SIMD(OUT_SIZE).NE.0): use the SIMD kernels?
  // (only with 4 lanes: the others, e.g. scalar or ghost loop lines, use the Fortran code)
  int vfold_madloop_simd_( const int* outsize )
  {
    return ( *outsize == 4 ? simdMode() : 0 );
  }

  // ORDER: the order in which the terms of each OUT element are added in the Fortran code
  // 0: k,l (write_expanded_wl_updater); 1: m,k (write_compact_wl_updater, vertex coefs first)
  // POS(0:LDA-1,0:*): COMB_COEF_POS. LDA=LOOPMAXCOEFS, LDB=VERTEXMAXCOEFS (MAXLWFSIZE must be 4).
  void vfold_madloop_update_wl_( const int* order, const int* nca, const int* ncb, const int* ncout, const int* lda,
                                 const int* ldb, const int* pos, const double* a, const int* lcut, const double* b,
                                 const int* insize, double* out )
  {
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

#else // The kernel: this is included above in each SIMD namespace

// OUT(:,c,i) = sum_t A(t,i)*B(:,t) for i=1,LCUT, for one coefficient c (B(:,t) and i*B(:,t) are in bb)
template<int LCUT>
static inline __attribute__( ( always_inline ) ) void sumTerms( double* out, const double* a, long stride, const V* bb,
                                                                int nt, const int* offa, const int* offb )
{
  V acc[LCUT];
  for( int i = 0; i < LCUT; i++ ) acc[i] = bcast( 0 );
  for( int t = 0; t < nt; t++ )
  {
    const V& b = bb[offb[t]];
    const V& bs = bb[offb[t] + 1];
    const double* at = a + offa[t];
#pragma GCC unroll 4
    for( int i = 0; i < LCUT; i++ )
      acc[i] = add( acc[i], add( mul( bcast( at[stride * i] ), b ), mul( bcast( at[stride * i + 1] ), bs ) ) );
  }
  for( int i = 0; i < LCUT; i++ ) store( out + stride * i, acc[i] );
}

static void update( int order, int nca, int ncb, int ncout, int lda, int ldb, const int* pos, const double* a, int lcut,
                    const double* b, int insize, double* out )
{
  constexpr int W = 4; // MAXLWFSIZE
  constexpr int maxb = 70; // rank 4 (vfold_codegen.py does not use the kernels above this)
  if( ncb > maxb || lcut < 1 || lcut > W )
  {
    std::fprintf( stderr, "ERROR! vfold_madloop_update_wl: ncb=%d lcut=%d\n", ncb, lcut );
    std::exit( 1 );
  }
  const Plan& plan = getPlan( order, nca, ncb, ncout, lda, pos );
  const long stride = 2 * W * (long)lda;
  V bb[2 * W * maxb]; // B(:,m,k) and i*B(:,m,k)
  int nz[W * maxb];   // is B(:,m,k) not zero?
  for( int m = 0; m < ncb; m++ )
    for( int k = 0; k < insize; k++ )
    {
      const V bv = load( b + 2 * W * ( m + ldb * k ) );
      nz[k + W * m] = nonzero( bv );
      bb[2 * ( k + W * m )] = bv;
      bb[2 * ( k + W * m ) + 1] = itimes( bv );
    }
  for( int c = 0; c < ncout; c++ )
  {
    // The non-zero terms of this coefficient, in the order of the Fortran code
    int offa[W * maxb], offb[W * maxb], nt = 0;
    const int p0 = plan.start[c], p1 = plan.start[c + 1];
    auto addTerm = [&]( int p, int k )
    {
      offa[nt] = 2 * ( k + W * plan.l[p] );
      offb[nt] = 2 * ( k + W * plan.m[p] );
      nt += nz[k + W * plan.m[p]]; // (no branch)
    };
    if( order == 0 )
      for( int k = 0; k < insize; k++ )
        for( int p = p0; p < p1; p++ ) addTerm( p, k );
    else
      for( int p = p0; p < p1; p++ )
        for( int k = 0; k < insize; k++ ) addTerm( p, k );
    double* outc = out + 2 * W * c;
    switch( lcut )
    {
      case 4: sumTerms<4>( outc, a, stride, bb, nt, offa, offb ); break;
      case 3: sumTerms<3>( outc, a, stride, bb, nt, offa, offb ); break;
      case 2: sumTerms<2>( outc, a, stride, bb, nt, offa, offb ); break;
      case 1: sumTerms<1>( outc, a, stride, bb, nt, offa, offb ); break;
    }
  }
  // As in Fortran: the compact routines also set the rest of OUT to zero
  if( order != 0 )
    for( int i = 0; i < W; i++ )
    {
      const int c0 = ( i < lcut ? ncout : 0 );
      std::memset( out + stride * i + 2 * W * c0, 0, sizeof( double ) * 2 * W * ( lda - c0 ) );
    }
}

#endif
