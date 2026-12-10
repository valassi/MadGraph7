// Copyright (C) 2026 CERN.
// Licensed under the GNU Lesser General Public License (version 3 or later).
// Created by A. Valassi (Dec 2026) for project MadVfold (arXiv:2609.23500).
//
// Step 19b: mode VP of the virtuals (ENV_VFOLD_VIRT_MODE=VP): the one-loop virtuals
// of MadLoop are computed by pyAmpliCol (arXiv:2610.10729), see BinothLHA.f.
// As for vninja (vfold_vninja_dispatcher.cpp), the library that serves them,
// libvfold_pyamplicol.so (pyAmpliCol's virtual runtime and a thin interface,
// see madvfold/pyamplicol), is loaded at runtime with dlopen,
// so that this process directory does not depend on it at build time.
//
// Environment:
// - ENV_VFOLD_PYAC_BASE (required): the directory with lib/libvfold_pyamplicol.so
//   and the artifacts (artifacts/<process>, e.g. artifacts/epem_bbxmummupg for
//   P0_epem_bbxmummupg: the P directory name without its P<n>_ prefix);
// - ENV_VFOLD_PYAC_ARTIFACT (optional): the artifact directory, overriding the above;
// - ENV_VFOLD_PYAC_THREADS (optional, default 1): the threads of pyAmpliCol
//   (1 because MG5aMC runs one job per core).
// SELinux: pyAmpliCol compiles the loop coefficients at runtime (SymJIT), which
// needs executable memory; if SELinux denies it on the heap (selinuxuser_execheap
// off), preload jemalloc, whose memory comes from mmap (see the README).

#include <dlfcn.h>

#include <chrono>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>
#include <unordered_map>
#include <vector>

#ifndef VFOLD_PDIR
#define VFOLD_PDIR ""
#endif

extern "C" int vfold_pyac_nleg_();

namespace
{
  typedef int ( *open_t )( const char*, int, int );
  typedef int ( *eval_t )( int, const double*, const double*, const double*, const int*, double*, int* );
  eval_t evaluateRaw = nullptr;
  double tEval = 0; // seconds in pyAmpliCol (all calls)
  long nEvalCalls = 0, nEvalPoints = 0;
  int evaluate( int n, const double* p, const double* m, const double* a, const int* h, double* o, int* s )
  {
    // ENV_VFOLD_PYAC_DUMP=<file>: append the inputs of every point (the format of test/benchVfoldPyac.cpp, without its header line)
    static FILE* dump = nullptr;
    static bool dumpInit = false;
    if( !dumpInit )
    {
      dumpInit = true;
      const char* d = std::getenv( "ENV_VFOLD_PYAC_DUMP" );
      if( d && d[0] ) dump = std::fopen( d, "a" );
    }
    if( dump )
    {
      const int nleg = vfold_pyac_nleg_();
      for( int i = 0; i < n; i++ )
      {
        std::fprintf( dump, "%d %.17g", h[i], m[i] );
        for( int k = 0; k < 4 * nleg; k++ ) std::fprintf( dump, " %.17g", p[(size_t)i * 4 * nleg + k] );
        std::fprintf( dump, " %.17g 1 1 1\n", a[i] );
      }
      std::fflush( dump );
    }
    auto t0 = std::chrono::steady_clock::now();
    int rc = evaluateRaw( n, p, m, a, h, o, s );
    tEval += std::chrono::duration<double>( std::chrono::steady_clock::now() - t0 ).count();
    nEvalCalls++;
    nEvalPoints += n;
    return rc;
  }
  void printEvalStats()
  {
    if( nEvalCalls )
      std::printf( "MadVfold: pyAmpliCol: %ld calls, %ld points, %.3f s (%.3f ms/point)\n", nEvalCalls, nEvalPoints, tEval,
                   1e3 * tEval / nEvalPoints );
  }

  int readInt( const char* path )
  {
    std::ifstream in( path );
    int v = -1;
    if( in ) in >> v;
    return v;
  }

  void checkSelinux()
  {
    // enforce=1 and selinuxuser_execheap=0: executable heap memory is denied
    if( readInt( "/sys/fs/selinux/enforce" ) != 1 ) return;
    if( readInt( "/sys/fs/selinux/booleans/selinuxuser_execheap" ) != 0 ) return;
    const char* pre = std::getenv( "LD_PRELOAD" );
    if( pre && std::strstr( pre, "jemalloc" ) ) return;
    std::fprintf( stderr, "ERROR! ENV_VFOLD_VIRT_MODE=VP: SELinux denies executable heap memory (selinuxuser_execheap=0),\n"
                          "which the JIT of pyAmpliCol needs: run with LD_PRELOAD=<path>/libjemalloc.so.2 and MALLOC_CONF=dss:disabled\n"
                          "(e.g. /cvmfs/sft.cern.ch/lcg/releases/jemalloc/5.3.0-15d8d/x86_64-el9-gcc13-opt/lib/libjemalloc.so.2)\n" );
    std::exit( 1 );
  }

  void init( int nleg )
  {
    const char* base = std::getenv( "ENV_VFOLD_PYAC_BASE" );
    if( !base || !base[0] )
    {
      std::fprintf( stderr, "ERROR! ENV_VFOLD_VIRT_MODE=VP needs ENV_VFOLD_PYAC_BASE (the directory of libvfold_pyamplicol.so)\n" );
      std::exit( 1 );
    }
    checkSelinux();
    const std::string lib = std::string( base ) + "/lib/libvfold_pyamplicol.so";
    void* h = dlopen( lib.c_str(), RTLD_NOW | RTLD_LOCAL );
    if( !h )
    {
      std::fprintf( stderr, "ERROR! ENV_VFOLD_VIRT_MODE=VP: cannot load %s: %s\n", lib.c_str(), dlerror() );
      std::exit( 1 );
    }
    auto op = (open_t)dlsym( h, "vfold_pyac_open" );
    evaluateRaw = (eval_t)dlsym( h, "vfold_pyac_evaluate" );
    std::atexit( printEvalStats );
    if( !op || !evaluateRaw )
    {
      std::fprintf( stderr, "ERROR! ENV_VFOLD_VIRT_MODE=VP: missing symbols in %s\n", lib.c_str() );
      std::exit( 1 );
    }
    std::string artifact;
    const char* art = std::getenv( "ENV_VFOLD_PYAC_ARTIFACT" );
    if( art && art[0] )
      artifact = art;
    else
    {
      std::string pdir = VFOLD_PDIR; // e.g. P0_epem_bbxmummupg
      const size_t us = pdir.find( '_' );
      if( pdir.empty() || pdir[0] != 'P' || us == std::string::npos )
      {
        std::fprintf( stderr, "ERROR! ENV_VFOLD_VIRT_MODE=VP: unknown P directory '%s', set ENV_VFOLD_PYAC_ARTIFACT\n", pdir.c_str() );
        std::exit( 1 );
      }
      artifact = std::string( base ) + "/artifacts/" + pdir.substr( us + 1 );
    }
    int threads = 1;
    const char* th = std::getenv( "ENV_VFOLD_PYAC_THREADS" );
    if( th && th[0] ) threads = std::atoi( th );
    op( artifact.c_str(), nleg, threads );
  }
}

extern "C"
{
  // Fortran: CALL VFOLD_PYAC_VIRT(NPTS, P(0:3,NEXTERNAL-1,NPTS), MUR2(NPTS), ALPHAS(NPTS), IHEL(NPTS), ANS(0:3,NPTS), STATUS(NPTS))
  // (in BinothLHA.f, nleg = NEXTERNAL-1 is the size of the second dimension of P, passed by VFOLD_VP_VIRT as NPTS=1 points)
  void vfold_pyac_virt_( const int* npts, const double* p, const double* mur2, const double* alphas, const int* ihel, double* ans,
                         int* status );
}

// The number of external legs of the virtual: nexternal-1 (from nexternal.inc via vfold_pyac_nleg_ in BinothLHA.f)
extern "C" int vfold_pyac_nleg_();

void vfold_pyac_virt_( const int* npts, const double* p, const double* mur2, const double* alphas, const int* ihel, double* ans,
                       int* status )
{
  if( !evaluateRaw ) init( vfold_pyac_nleg_() );
  evaluate( *npts, p, mur2, alphas, ihel, ans, status );
}
// Step 19b: batching of the virtuals over the kpoints (modes VPb1 and VPb, the two-walk ME modes F and C).
// Walk 1 (gathering: mint_module.f90 -> vfold_vp_gather_virtual in fks_singular.f -> BinothLHA) stashes the
// inputs of each virtual that walk 2 will compute, in the order of walk 2. They are evaluated lazily, when walk 2
// (BinothLHA) first asks for one of them: that point and the next pending ones, up to a chunk of
// ENV_VFOLD_PYAC_CHUNK points (default 64) in one call in mode VPb, or only that point in mode VPb1 (the batch
// infrastructure, one point per call, as mode F for the MEs). Lazily, because the MINT2 candidate queues gather
// more kpoints than they use (mint_module.f90): the virtuals of the candidates that are never popped are never
// evaluated (except within the last chunk). Each result is retrieved once, by an exact match of its inputs; a point
// that was not stashed is evaluated directly (a miss is never wrong). The stash is not cleared by the batch resets:
// the MINT2 queues park, unpark and regather their batches, so a virtual may be gathered again (it is then ignored)
// and retrieved after other batches were gathered.
namespace
{
  struct Item
  {
    std::string key;
    std::vector<double> p;
    double mur2, alphas;
    int ihel;
    bool evaluated;
    double ans[4];
    int status;
  };
  struct Cache
  {
    int nleg = 0;
    std::vector<Item> items; // in stash order
    size_t first = 0; // items before this index are all evaluated or retrieved (compaction)
    std::unordered_map<std::string, size_t> index; // key -> position in items (not yet retrieved)
    long nstash = 0, nstashDup = 0, nhit = 0, nmiss = 0, ncalls = 0, neval = 0;
  };
  Cache cache;
  int vpMode = -1; // 0 VP (one point per call, no batching), 1 VPb1, 2 VPb
  int chunk = 64;

  std::string makeKey( const double* p, const double* mur2, const double* alphas, const int* ihel )
  {
    if( cache.nleg == 0 ) cache.nleg = vfold_pyac_nleg_();
    const size_t n4 = 4 * (size_t)cache.nleg;
    std::string k( ( n4 + 2 ) * sizeof( double ) + sizeof( int ), '\0' );
    char* c = &k[0];
    std::memcpy( c, p, n4 * sizeof( double ) );
    c += n4 * sizeof( double );
    std::memcpy( c, mur2, sizeof( double ) );
    c += sizeof( double );
    std::memcpy( c, alphas, sizeof( double ) );
    c += sizeof( double );
    std::memcpy( c, ihel, sizeof( int ) );
    return k;
  }

  // Evaluate the pending items from position i0 on, up to n of them, in one call (VPb) or one per call (VPb1)
  void evaluateFrom( size_t i0, int n )
  {
    if( !evaluateRaw ) init( vfold_pyac_nleg_() );
    const size_t n4 = 4 * (size_t)cache.nleg;
    std::vector<size_t> sel;
    for( size_t i = i0; i < cache.items.size() && (int)sel.size() < n; i++ )
      if( !cache.items[i].evaluated && cache.index.count( cache.items[i].key ) ) sel.push_back( i );
    const int m = (int)sel.size();
    std::vector<double> p( m * n4 ), mur2( m ), as( m ), ans( 4 * (size_t)m );
    std::vector<int> ih( m ), st( m );
    for( int j = 0; j < m; j++ )
    {
      const Item& it = cache.items[sel[j]];
      std::memcpy( &p[j * n4], it.p.data(), n4 * sizeof( double ) );
      mur2[j] = it.mur2; as[j] = it.alphas; ih[j] = it.ihel;
    }
    evaluate( m, p.data(), mur2.data(), as.data(), ih.data(), ans.data(), st.data() );
    cache.ncalls++;
    cache.neval += m;
    for( int j = 0; j < m; j++ )
    {
      Item& it = cache.items[sel[j]];
      for( int c = 0; c < 4; c++ ) it.ans[c] = ans[4 * (size_t)j + c];
      it.status = st[j];
      it.evaluated = true;
    }
  }

  void compact()
  {
    // drop the leading items that were retrieved (no longer in the index), and rebuild the index if many were dropped
    size_t i = cache.first;
    while( i < cache.items.size() && !cache.index.count( cache.items[i].key ) ) i++;
    cache.first = i;
    if( cache.first > 4096 && cache.first * 2 > cache.items.size() )
    {
      cache.items.erase( cache.items.begin(), cache.items.begin() + cache.first );
      cache.first = 0;
      cache.index.clear();
      for( size_t j = 0; j < cache.items.size(); j++ ) cache.index[cache.items[j].key] = j;
    }
  }

  void printStats()
  {
    if( vpMode > 0 )
    {
      long nunev = 0;
      for( auto& kv : cache.index ) if( !cache.items[kv.second].evaluated ) nunev++;
      std::printf( "MadVfold: VP%s (chunk %d): stashed %ld virtuals (%ld again), evaluated %ld in %ld calls, retrieved %ld,"
                   " missed (evaluated directly) %ld, evaluated and unused %ld, never evaluated %ld\n",
                   vpMode == 2 ? "b" : "b1", chunk, cache.nstash, cache.nstashDup, cache.neval, cache.ncalls, cache.nhit, cache.nmiss,
                   (long)cache.index.size() - nunev, nunev );
    }
  }
}

extern "C"
{
  // 0 VP, 1 VPb1, 2 VPb (ENV_VFOLD_VIRT_MODE)
  int vfold_pyac_mode_()
  {
    if( vpMode < 0 )
    {
      const char* m = std::getenv( "ENV_VFOLD_VIRT_MODE" );
      vpMode = ( m && std::strcmp( m, "VPb" ) == 0 ) ? 2 : ( m && std::strcmp( m, "VPb1" ) == 0 ) ? 1 : 0;
      const char* c = std::getenv( "ENV_VFOLD_PYAC_CHUNK" );
      if( c && c[0] ) chunk = std::atoi( c );
      if( chunk < 1 ) chunk = 1;
      if( vpMode == 1 ) chunk = 1;
      if( vpMode > 0 ) std::atexit( printStats );
    }
    return vpMode;
  }

  // The batch resets and evaluations of mint_module.f90: nothing to do (the stash is kept, the evaluation is lazy)
  void vfold_pyac_reset_batch_() {}
  void vfold_pyac_evaluate_batch_() {}

  void vfold_pyac_stash_( const double* p, const double* mur2, const double* alphas, const int* ihel )
  {
    const std::string k = makeKey( p, mur2, alphas, ihel );
    cache.nstash++;
    if( cache.index.count( k ) ) { cache.nstashDup++; return; }
    const size_t n4 = 4 * (size_t)cache.nleg;
    Item it;
    it.key = k;
    it.p.assign( p, p + n4 );
    it.mur2 = *mur2; it.alphas = *alphas; it.ihel = *ihel;
    it.evaluated = false;
    it.status = 0;
    cache.index[k] = cache.items.size();
    cache.items.push_back( std::move( it ) );
  }

  // found=1 and ans/status set if the inputs were stashed (exact match; evaluated now if pending, with the next
  // pending ones up to a chunk; the entry is then removed), else found=0
  void vfold_pyac_lookup_( const double* p, const double* mur2, const double* alphas, const int* ihel, double* ans, int* status,
                           int* found )
  {
    *found = 0;
    if( vfold_pyac_mode_() == 0 ) return;
    auto it = cache.index.find( makeKey( p, mur2, alphas, ihel ) );
    if( it == cache.index.end() )
    {
      cache.nmiss++;
      static const bool debug = std::getenv( "ENV_VFOLD_PYAC_DEBUG" ) && std::getenv( "ENV_VFOLD_PYAC_DEBUG" )[0] == '1';
      static int ndebug = 0;
      if( debug && ndebug++ < 20 )
        std::printf( "PYACDEBUG miss: ihel %d mur2 %.17g as %.17g p0 %.17g (stash %zu)\n", *ihel, *mur2, *alphas, p[0], cache.index.size() );
      return;
    }
    const size_t i = it->second;
    if( !cache.items[i].evaluated ) evaluateFrom( i, chunk );
    const Item& item = cache.items[i];
    for( int c = 0; c < 4; c++ ) ans[c] = item.ans[c];
    *status = item.status;
    cache.index.erase( it );
    cache.nhit++;
    *found = 1;
    compact();
  }
}
