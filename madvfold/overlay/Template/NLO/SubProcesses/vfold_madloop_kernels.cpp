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
// How the SIMD lanes work (step 18t: a summary). The kernels work in place on
// the COMPLEX*16 arrays of MadLoop, where the real and imaginary parts of each
// complex number are interleaved: the 4 lanes j=1,4 of B(:,m,k) or OUT(:,c,i)
// are the 8 consecutive doubles (re1,im1,re2,im2,re3,im3,re4,im4). Only B
// depends on the lane j, A(k,l,i) = ar + i*ai is the same for the 4 lanes, and
// each term of OUT is the complex product A*B, i.e. (ar*br-ai*bi, ar*bi+ai*br)
// in each lane. This is computed for all lanes at once as
//   A*B = ar*B + ai*(i*B),   where i*B = (-im1,re1,-im2,re2,...)
// with ar and ai broadcast to all 8 doubles, and i*B (a swap of the real and
// imaginary parts of each lane, then a change of sign of the real parts)
// computed once for each vector B and used in all its terms. These are the
// same operations, in the same order, as the complex product of the Fortran
// code in each lane: hence the bit-identical results.
//
// Step 18l: in the routines with the vertex coefficients first (order=1), the
// 256-bit kernels process each half of j=1,4 separately and skip the half
// vectors of B that are zero (those of massless fermions have only two of four
// components), and the rest of OUT (that nobody reads, as it is not set by the
// expanded routines, order=0, either) is not set to zero.
//
// Step 18n: the 256-bit kernels of both orders sum the terms of each coefficient
// of OUT in registers (both halves of j=1,4, skipping the zero half vectors of B),
// in the same order as the Fortran code, and store each element of OUT once (in
// step 18l the sums of order=1 were in a local array of all the coefficients,
// zeroed and copied to OUT, which took about a quarter of the time of UPDATE_WL
// in g g -> t t~ g g). The 512-bit kernel does not change.
//
// Step 18p: the UPDATE_WL with OUT_SIZE<4 (e.g. ghost loop lines), which used the
// Fortran code, use a scalar C++ version of it (the same terms in the same order,
// bit-identical) that does not set the rest of OUT to zero (32 KB in each call of
// the routines with order=1). In g g -> t t~ g g the virtuals are about 3% faster.
//
// Step 18q: the 512-bit kernel has the structure of step 18n (the sums of each
// coefficient of OUT in registers, in the order of the Fortran code, one 512-bit
// vector for j=1,4, each element of OUT stored once) instead of a list of the
// terms of each coefficient; the 256-bit kernels broadcast A once when both
// halves of B are not zero. Bit-identical; on an Intel Gold 6326 the kernels of
// g g -> t t~ g g are 8% (512z) and 2-3% (avx2) faster.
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
// Step 18t: the SIMD code uses the vector extensions of gcc and clang (vector
// types of 4 or 8 doubles with the usual arithmetic operators) instead of the
// x86 intrinsics, with the same operations in the same order (bit-identical to
// step 18s). On x86_64, the 256-bit and 512-bit code is compiled for AVX2 and
// AVX512F (target pragmas), as the rest of madevent is built without -march.
// On other architectures (e.g. ARM), the same code is compiled for the default
// target of the compiler, which splits the vectors into its own SIMD registers.
//
// THE BACKENDS (step 18t). Only two backends are supported: avx2 (namespace
// vfold_madloop_256, compiled for AVX2: j=1,4 as two halves of 4 doubles) and
// 512z (namespace vfold_madloop_512, compiled for AVX512F: j=1,4 as one vector
// of 8 doubles). The backend 512y of cudacpp (AVX512 instructions with vectors
// of 4 doubles) is NOT supported. The backend is ENV_VFOLD_MADLOOP_BACKEND, or,
// if that is not set, ENV_VFOLD_CUDACPP_BACKEND if this is avx2 or 512z; in all
// other cases (512y, or anything else) the job stops with an error asking to set
// ENV_VFOLD_MADLOOP_BACKEND, so that no backend is ever chosen silently. (Until
// step 18s, 512y was silently accepted and used the avx2 kernels: the MadLoop
// "512y" of all the runs before step 18t is avx2.)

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

  constexpr int W = 4;     // MAXLWFSIZE: the lanes j=1,4
  constexpr int maxb = 70; // rank 4 (vfold_codegen.py does not use the kernels above this)

  // The vector types (gcc/clang vector extensions): 4 doubles (256 bits) and 8 doubles (512 bits),
  // and the integer vectors of the same size (for the sign bits and the results of comparisons)
  typedef double vd4 __attribute__( ( vector_size( 32 ) ) );
  typedef long long vl4 __attribute__( ( vector_size( 32 ) ) );
  typedef double vd8 __attribute__( ( vector_size( 64 ) ) );
  typedef long long vl8 __attribute__( ( vector_size( 64 ) ) );
  // The same with 8-byte alignment, to load and store them at any address of a double array (MadLoop's arrays)
  typedef double vd4u __attribute__( ( vector_size( 32 ), aligned( 8 ), may_alias ) );
  typedef double vd8u __attribute__( ( vector_size( 64 ), aligned( 8 ), may_alias ) );
  constexpr long long SIGN = (long long)0x8000000000000000ULL; // the sign bit of a double
}

// Permutations of the elements of a vector (constant indices), e.g. VFOLD_SWAP4, the swap of the real and
// imaginary parts of each complex number in a vector of 4 doubles
#if defined( __clang__ )
#define VFOLD_SHUF4( v, i0, i1, i2, i3 ) __builtin_shufflevector( v, v, i0, i1, i2, i3 )
#define VFOLD_SHUF8( v, i0, i1, i2, i3, i4, i5, i6, i7 ) __builtin_shufflevector( v, v, i0, i1, i2, i3, i4, i5, i6, i7 )
#else
#define VFOLD_SHUF4( v, i0, i1, i2, i3 ) __builtin_shuffle( v, vl4{ i0, i1, i2, i3 } )
#define VFOLD_SHUF8( v, i0, i1, i2, i3, i4, i5, i6, i7 ) __builtin_shuffle( v, vl8{ i0, i1, i2, i3, i4, i5, i6, i7 } )
#endif
#define VFOLD_SWAP4( v ) VFOLD_SHUF4( v, 1, 0, 3, 2 )
#define VFOLD_SWAP8( v ) VFOLD_SHUF8( v, 1, 0, 3, 2, 5, 4, 7, 6 )

// The code between VFOLD_TARGET_<isa> and VFOLD_TARGET_END is compiled for that instruction set on x86_64 (the
// rest of madevent is built without -march, and the instruction set is checked at runtime), and for the default
// target of the compiler on other architectures
#if defined( __x86_64__ ) && defined( __clang__ )
#define VFOLD_TARGET_AVX2 _Pragma( "clang attribute push( __attribute__( ( target( \"avx2\" ) ) ), apply_to = function )" )
#define VFOLD_TARGET_AVX512F _Pragma( "clang attribute push( __attribute__( ( target( \"avx512f\" ) ) ), apply_to = function )" )
#define VFOLD_TARGET_END _Pragma( "clang attribute pop" )
#elif defined( __x86_64__ )
#define VFOLD_TARGET_AVX2 _Pragma( "GCC push_options" ) _Pragma( "GCC target( \"avx2\" )" )
#define VFOLD_TARGET_AVX512F _Pragma( "GCC push_options" ) _Pragma( "GCC target( \"avx512f\" )" )
#define VFOLD_TARGET_END _Pragma( "GCC pop_options" )
#else
#define VFOLD_TARGET_AVX2
#define VFOLD_TARGET_AVX512F
#define VFOLD_TARGET_END
#endif

//----------------------------------------------------------------------------
// The 256-bit kernels (backend avx2): j=1,4 as two halves of 4 doubles (lanes j=1,2 and j=3,4)
//----------------------------------------------------------------------------

VFOLD_TARGET_AVX2
namespace vfold_madloop_256
{
  static inline vd4 load( const double* p ) { return *(const vd4u*)p; }
  static inline void store( double* p, vd4 v ) { *(vd4u*)p = v; }
  static inline vd4 bcast( double x ) { return vd4{ x, x, x, x }; }
  // i*v for the complex numbers (re,im) of v: (-im,re)
  static inline vd4 itimes( const vd4& v ) { return (vd4)( (vl4)VFOLD_SWAP4( v ) ^ vl4{ SIGN, 0, SIGN, 0 } ); }
  // Is any element of v not zero? (true for NaN, as v != 0 is an unordered comparison; the results of the
  // comparison, -1 or 0, are combined with vector shuffles and or, as extracting them one by one is slower)
  static inline bool nonzero( const vd4& v )
  {
    vl4 nz = (vl4)( v != vd4{} );
    nz = nz | VFOLD_SHUF4( nz, 2, 3, 0, 1 );
    nz = nz | VFOLD_SHUF4( nz, 1, 0, 3, 2 );
    return nz[0] != 0;
  }

  // One term A(k,l,i)*B(:,m,k) of OUT(:,c,i), i=1,LCUT, for the halves h of j=1,4 with bit h set in nz
  // (at: A(k,l,1), with stride between the i; bx: half 0 of B(:,m,k), i times it, half 1, i times it)
  template<int LCUT>
  static inline __attribute__( ( always_inline ) ) void addTermHalves( vd4* acc0, vd4* acc1, const double* at, long stride,
                                                                       const vd4* bx, unsigned nz )
  {
    if( nz == 3 ) // both halves: broadcast A once
    {
#pragma GCC unroll 4
      for( int i = 0; i < LCUT; i++ )
      {
        const vd4 ar = bcast( at[stride * i] ), ai = bcast( at[stride * i + 1] );
        acc0[i] = acc0[i] + ( ar * bx[0] + ai * bx[1] );
        acc1[i] = acc1[i] + ( ar * bx[2] + ai * bx[3] );
      }
      return;
    }
    if( nz & 1 )
#pragma GCC unroll 4
      for( int i = 0; i < LCUT; i++ )
        acc0[i] = acc0[i] + ( bcast( at[stride * i] ) * bx[0] + bcast( at[stride * i + 1] ) * bx[1] );
    if( nz & 2 )
#pragma GCC unroll 4
      for( int i = 0; i < LCUT; i++ )
        acc1[i] = acc1[i] + ( bcast( at[stride * i] ) * bx[2] + bcast( at[stride * i + 1] ) * bx[3] );
  }

  // For each coefficient c of OUT, the sums of its terms in the order of the Fortran code (order=0: by k, then
  // by l; order=1: by m, then by k), in registers, for both halves of j=1,4, skipping the half vectors of B that
  // are zero; each element of OUT is stored once
  template<int ORDER, int LCUT>
  static void updatePlan( const Plan& plan, int ncb, int ldb, const double* a, const double* b, int insize, double* out )
  {
    const long stride = 2 * W * (long)plan.lda;
    vd4 bh[4 * W * maxb];        // [4*(k+W*m)+...]: half 0 of B(:,m,k), i times it, half 1, i times it
    unsigned char nzh[W * maxb]; // bit h: half h of B(:,m,k) is not zero
    for( int m = 0; m < ncb; m++ )
      for( int k = 0; k < insize; k++ )
      {
        const int x = k + W * m;
        unsigned nz = 0;
        for( int h = 0; h < 2; h++ )
        {
          const vd4 bv = load( b + 2 * W * ( m + ldb * (long)k ) + 4 * h );
          bh[4 * x + 2 * h] = bv;
          bh[4 * x + 2 * h + 1] = itimes( bv );
          nz |= nonzero( bv ) << h;
        }
        nzh[x] = nz;
      }
    for( int c = 0; c < plan.ncout; c++ )
    {
      vd4 acc0[LCUT], acc1[LCUT];
      for( int i = 0; i < LCUT; i++ ) acc0[i] = acc1[i] = vd4{};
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
        store( outc + stride * i, acc0[i] );
        store( outc + stride * i + 4, acc1[i] );
      }
    }
  }

  template<int ORDER>
  static void update( const Plan& plan, int ncb, int ldb, const double* a, int lcut, const double* b, int insize, double* out )
  {
    switch( lcut )
    {
      case 4: updatePlan<ORDER, 4>( plan, ncb, ldb, a, b, insize, out ); break;
      case 3: updatePlan<ORDER, 3>( plan, ncb, ldb, a, b, insize, out ); break;
      case 2: updatePlan<ORDER, 2>( plan, ncb, ldb, a, b, insize, out ); break;
      case 1: updatePlan<ORDER, 1>( plan, ncb, ldb, a, b, insize, out ); break;
    }
  }
}
VFOLD_TARGET_END

//----------------------------------------------------------------------------
// The 512-bit kernels (backend 512z): j=1,4 as one vector of 8 doubles
//----------------------------------------------------------------------------

VFOLD_TARGET_AVX512F
namespace vfold_madloop_512
{
  static inline vd8 load( const double* p ) { return *(const vd8u*)p; }
  static inline void store( double* p, vd8 v ) { *(vd8u*)p = v; }
  static inline vd8 bcast( double x ) { return vd8{ x, x, x, x, x, x, x, x }; }
  // i*v for the complex numbers (re,im) of v: (-im,re)
  static inline vd8 itimes( const vd8& v )
  {
    return (vd8)( (vl8)VFOLD_SWAP8( v ) ^ vl8{ SIGN, 0, SIGN, 0, SIGN, 0, SIGN, 0 } );
  }
  // Is any element of v not zero? (as for the 256-bit kernels)
  static inline bool nonzero( const vd8& v )
  {
    vl8 nz = (vl8)( v != vd8{} );
    nz = nz | VFOLD_SHUF8( nz, 4, 5, 6, 7, 0, 1, 2, 3 );
    nz = nz | VFOLD_SHUF8( nz, 2, 3, 0, 1, 6, 7, 4, 5 );
    nz = nz | VFOLD_SHUF8( nz, 1, 0, 3, 2, 5, 4, 7, 6 );
    return nz[0] != 0;
  }

  // One term A(k,l,i)*B(:,m,k) of OUT(:,c,i), i=1,LCUT (at: A(k,l,1), with stride between the i; bx: B(:,m,k),
  // i times it)
  template<int LCUT>
  static inline __attribute__( ( always_inline ) ) void addTerm( vd8* acc, const double* at, long stride, const vd8* bx )
  {
#pragma GCC unroll 4
    for( int i = 0; i < LCUT; i++ )
      acc[i] = acc[i] + ( bcast( at[stride * i] ) * bx[0] + bcast( at[stride * i + 1] ) * bx[1] );
  }

  // As in the 256-bit kernels, with one vector for j=1,4 (and skipping the vectors of B that are zero)
  template<int ORDER, int LCUT>
  static void updatePlan( const Plan& plan, int ncb, int ldb, const double* a, const double* b, int insize, double* out )
  {
    const long stride = 2 * W * (long)plan.lda;
    vd8 bb[2 * W * maxb];       // [2*(k+W*m)]: B(:,m,k), i times it
    unsigned char nz[W * maxb]; // B(:,m,k) is not zero
    for( int m = 0; m < ncb; m++ )
      for( int k = 0; k < insize; k++ )
      {
        const int x = k + W * m;
        const vd8 bv = load( b + 2 * W * ( m + ldb * (long)k ) );
        bb[2 * x] = bv;
        bb[2 * x + 1] = itimes( bv );
        nz[x] = nonzero( bv );
      }
    for( int c = 0; c < plan.ncout; c++ )
    {
      vd8 acc[LCUT];
      for( int i = 0; i < LCUT; i++ ) acc[i] = vd8{};
      const int p0 = plan.start[c], p1 = plan.start[c + 1];
      if( ORDER == 0 )
      {
        for( int k = 0; k < insize; k++ )
          for( int p = p0; p < p1; p++ )
          {
            const int x = k + W * plan.m[p];
            if( nz[x] ) addTerm<LCUT>( acc, a + 2 * ( k + W * plan.l[p] ), stride, bb + 2 * x );
          }
      }
      else
      {
        for( int p = p0; p < p1; p++ )
          for( int k = 0; k < insize; k++ )
          {
            const int x = k + W * plan.m[p];
            if( nz[x] ) addTerm<LCUT>( acc, a + 2 * ( k + W * plan.l[p] ), stride, bb + 2 * x );
          }
      }
      double* outc = out + 2 * W * c;
      for( int i = 0; i < LCUT; i++ ) store( outc + stride * i, acc[i] );
    }
  }

  template<int ORDER>
  static void update( const Plan& plan, int ncb, int ldb, const double* a, int lcut, const double* b, int insize, double* out )
  {
    switch( lcut )
    {
      case 4: updatePlan<ORDER, 4>( plan, ncb, ldb, a, b, insize, out ); break;
      case 3: updatePlan<ORDER, 3>( plan, ncb, ldb, a, b, insize, out ); break;
      case 2: updatePlan<ORDER, 2>( plan, ncb, ldb, a, b, insize, out ); break;
      case 1: updatePlan<ORDER, 1>( plan, ncb, ldb, a, b, insize, out ); break;
    }
  }
}
VFOLD_TARGET_END

//----------------------------------------------------------------------------
// The choice of the backend, and the scalar code for OUT_SIZE<4
//----------------------------------------------------------------------------

namespace
{
  // 0: off, 1: the 256-bit kernels (backend avx2), 2: the 512-bit kernels (backend 512z)
  int init()
  {
    const char* mode = std::getenv( "ENV_VFOLD_VIRT_MODE" );
    const bool vm = ( mode && std::strcmp( mode, "VM" ) == 0 );
    const char* mlsimd = std::getenv( "ENV_VFOLD_MADLOOP_SIMD" ); // step 18r: the kernels without vninja ("VL")
    const bool vl = ( mlsimd && std::strcmp( mlsimd, "1" ) == 0 );
    if( !vm && !vl ) return 0;
    // Only avx2 and 512z (cudacpp's 512y is not supported); never a silent choice (see THE BACKENDS above)
    auto supported = []( const char* b ) { return b && ( std::strcmp( b, "avx2" ) == 0 || std::strcmp( b, "512z" ) == 0 ); };
    const char* mlb = std::getenv( "ENV_VFOLD_MADLOOP_BACKEND" );
    const char* ccb = std::getenv( "ENV_VFOLD_CUDACPP_BACKEND" );
    const char* backend = nullptr;
    const char* from = nullptr;
    if( mlb && mlb[0] )
    {
      if( !supported( mlb ) )
      {
        std::fprintf( stderr, "ERROR! ENV_VFOLD_MADLOOP_BACKEND=%s: the MadLoop SIMD kernels only support avx2 and 512z%s\n", mlb,
                      std::strcmp( mlb, "512y" ) == 0 ? " (512y is not implemented)" : "" );
        std::exit( 1 );
      }
      backend = mlb;
      from = "ENV_VFOLD_MADLOOP_BACKEND";
    }
    else if( supported( ccb ) )
    {
      backend = ccb;
      from = "ENV_VFOLD_CUDACPP_BACKEND, as ENV_VFOLD_MADLOOP_BACKEND is not set";
    }
    else
    {
      std::fprintf( stderr, "ERROR! the MadLoop SIMD kernels need ENV_VFOLD_MADLOOP_BACKEND=avx2 or 512z (ENV_VFOLD_CUDACPP_BACKEND=%s"
                    " is not a MadLoop backend: only avx2 and 512z are supported, 512y is not implemented)\n", ( ccb && ccb[0] ) ? ccb : "<unset>" );
      std::exit( 1 );
    }
    const int simd = ( std::strcmp( backend, "avx2" ) == 0 ? 1 : 2 );
#ifdef __x86_64__
    if( !( simd == 1 ? __builtin_cpu_supports( "avx2" ) : __builtin_cpu_supports( "avx512f" ) ) )
    {
      std::fprintf( stderr, "ERROR! MadLoop SIMD backend '%s' is not supported by this CPU\n", backend );
      std::exit( 1 );
    }
#endif
    std::printf( "MadVfold: MadLoop SIMD kernels, backend %s (from %s)%s\n", backend, from, vm ? "" : " (ENV_VFOLD_MADLOOP_SIMD=1)" );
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
    if( *ncb > maxb || *lcut < 1 || *lcut > W )
    {
      std::fprintf( stderr, "ERROR! vfold_madloop_update_wl: ncb=%d lcut=%d\n", *ncb, *lcut );
      std::exit( 1 );
    }
    const Plan& plan = getPlan( *order, *nca, *ncb, *ncout, *lda, pos );
    if( simdMode() == 2 )
    {
      if( *order == 0 )
        vfold_madloop_512::update<0>( plan, *ncb, *ldb, a, *lcut, b, *insize, out );
      else
        vfold_madloop_512::update<1>( plan, *ncb, *ldb, a, *lcut, b, *insize, out );
    }
    else
    {
      if( *order == 0 )
        vfold_madloop_256::update<0>( plan, *ncb, *ldb, a, *lcut, b, *insize, out );
      else
        vfold_madloop_256::update<1>( plan, *ncb, *ldb, a, *lcut, b, *insize, out );
    }
  }
}

//----------------------------------------------------------------------------
// Step 18j: the color algebra (256-bit vectors for all backends)
//----------------------------------------------------------------------------

VFOLD_TARGET_AVX2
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

  static inline vd4 load( const double* p ) { return *(const vd4u*)p; }
  // Store the components 1,2,3 of v (ANS(1:3,*)), not component 0 (ANS(0,*), the Born)
  static inline void store123( double* p, vd4 v )
  {
    p[1] = v[1];
    p[2] = v[2];
    p[3] = v[3];
  }
  static inline vd4 bcast( double x ) { return vd4{ x, x, x, x }; }

  // The lanes are the components (0,K=1,2,3) of ANS(*,so): the Born component 0 is computed but not stored
  void ctSum( const Color& c, int nct, const double* ampl, const double* amp, int helmult, int nso, const int* loopso,
              const int* bornso, const int* sqso, int target, double* ans )
  {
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
    vd4 acc0 = load( ans ); // ANS(*,0)
    int cur = -1;
    vd4 acc = vd4{}; // ANS(*,cur)
    for( int j = 0; j < c.nborn; j++ )
    {
      const vd4 cr = bcast( h2 * amp[2 * j] );
      const vd4 ci = bcast( h2 * -amp[2 * j + 1] );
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
          if( cur >= 0 ) store123( ans + 4 * cur, acc );
          cur = it;
          acc = load( ans + 4 * cur );
        }
        const vd4 ar = load( av.data() + 8 * (size_t)n );
        const vd4 ai = load( av.data() + 8 * (size_t)n + 4 );
        const vd4 vr = bcast( xr[i] ), vi = bcast( xi[i] );
        const vd4 pr = vr * ar - vi * ai;
        const vd4 pi = vr * ai + vi * ar;
        const vd4 t = pr * cr - pi * ci;
        acc = acc + t;
        acc0 = acc0 + t;
      }
    }
    if( cur >= 0 ) store123( ans + 4 * cur, acc );
    store123( ans, acc0 );
  }
}
VFOLD_TARGET_END

extern "C"
{
  // Step 18j: the Born constants of CREATE_LOOP_COEFS, CONST(NAMPSO), for the loop COLOR_ID
  void vfold_madloop_bornconst_( const int* cfn, const int* cfd, const int* nrows, const int* nborn, const int* nso,
                                 const double* amp, const int* bornso, const int* colorid, double* cst )
  {
    using namespace vfold_madloop_color;
    bornConstants( getColor( cfn, cfd, *nrows, *nborn ), *nso, amp, bornso, *colorid, cst );
  }

  // Step 18j: the CT x Born sum of SLOOPMATRIX, for one helicity: ANS(0:3,0:*), AMPL(3,NCT), AMP(NBORN);
  // SQSO(LOOPSO,BORNSO) is the index in ANS of each pair of split orders; TARGET is -1 for all of them
  void vfold_madloop_ctsum_( const int* cfn, const int* cfd, const int* nrows, const int* nborn, const int* nct,
                             const double* ampl, const double* amp, const int* helmult, const int* nso,
                             const int* loopso, const int* bornso, const int* sqso, const int* target, double* ans )
  {
    using namespace vfold_madloop_color;
    ctSum( getColor( cfn, cfd, *nrows, *nborn ), *nct, ampl, amp, *helmult, *nso, loopso, bornso, sqso, *target, ans );
  }
}
