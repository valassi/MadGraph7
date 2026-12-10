// Copyright (C) 2026 CERN.
// Licensed under the GNU Lesser General Public License (version 3 or later).
// Created by A. Valassi (Dec 2026) for project MadVfold (arXiv:2609.23500).
//
// libvfold_pyamplicol.so: mode VP of the virtuals (ENV_VFOLD_VIRT_MODE=VP).
// The one-loop virtuals of MadLoop (SLOOPMATRIX_THRES, the helicity sum, and
// SLOOPMATRIXHEL_THRES, one helicity) are computed instead by pyAmpliCol
// (arXiv:2610.10729, https://github.com/MadGraphTeam/pyamplicol) through the
// batched C API of its virtual runtime (rusticol_virtual.h), which is linked
// statically into this library from the pyAmpliCol wheel (librusticol_capi.a).
// The library is loaded at runtime with dlopen by vfold_pyac_dispatcher.cpp
// in the process directory, as the vninja libraries are.
//
// Conventions (verified against MadLoop for e+ e- > mu+ mu- b b~ g):
// - the artifact is generated with the external legs in the MadLoop order, so
//   the momenta P(0:3,NEXTERNAL-1) of MadLoop are passed unchanged;
// - the results are those of MadLoop's ANS(0:3,0) (Born, finite, single and
//   double pole, CDR, Cepsilon=(4pi)^eps/Gamma(1-eps)), with mu_r^2 = QES2;
// - alpha_s: the artifact is evaluated at as_ref (vfold_pyac.txt) and the
//   Born and virtual are rescaled by (alpha_s/as_ref)^power (exact);
// - one helicity: MadLoop's helicity index k is mapped to a pyAmpliCol row
//   (vfold_pyac.txt), and the result is multiplied by spin_avg (pyAmpliCol's
//   rows keep the initial-state spin average, SLOOPMATRIXHEL does not).
// The artifact directory contains vfold_pyac.txt, written by mkPyacInfo.py.

#include "rusticol_virtual.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace
{
  struct Context
  {
    rusticol_virtual_handle* handle = nullptr;
    int nleg = 0;
    double asRef = 0;
    int bornPow = 0;
    int virtPow = 0;
    double spinAvg = 0;
    std::vector<uint32_t> helmap; // helmap[k-1] = pyAmpliCol row of MadLoop helicity k
    std::string artifact;
  };

  Context* ctx = nullptr;

  [[noreturn]] void fail( const char* what )
  {
    const char* msg = rusticol_virtual_last_error_message();
    std::fprintf( stderr, "ERROR! libvfold_pyamplicol: %s: %s\n", what, msg ? msg : "(no message)" );
    std::fflush( stderr );
    std::abort();
  }

  void check( int rc, const char* what )
  {
    if( rc != RUSTICOL_VIRTUAL_OK ) fail( what );
  }

  void readInfo( Context& c )
  {
    const std::string path = c.artifact + "/vfold_pyac.txt";
    std::ifstream in( path );
    if( !in )
    {
      std::fprintf( stderr, "ERROR! libvfold_pyamplicol: cannot open %s (run mkPyacInfo.py)\n", path.c_str() );
      std::abort();
    }
    std::string line;
    int nhel = -1;
    while( std::getline( in, line ) )
    {
      if( line.empty() || line[0] == '#' ) continue;
      std::istringstream ls( line );
      std::string key;
      ls >> key;
      if( key == "nleg" ) ls >> c.nleg;
      else if( key == "as_ref" ) ls >> c.asRef;
      else if( key == "born_as_power" ) ls >> c.bornPow;
      else if( key == "virt_as_power" ) ls >> c.virtPow;
      else if( key == "spin_avg" ) ls >> c.spinAvg;
      else if( key == "nhel" ) { ls >> nhel; c.helmap.assign( nhel, 0 ); }
      else if( key == "helmap" )
      {
        int k = 0;
        uint32_t row = 0;
        ls >> k >> row;
        if( k < 1 || k > nhel ) { std::fprintf( stderr, "ERROR! libvfold_pyamplicol: bad helmap line '%s'\n", line.c_str() ); std::abort(); }
        c.helmap[k - 1] = row;
      }
    }
    if( c.nleg <= 0 || c.asRef <= 0 || c.spinAvg <= 0 || nhel <= 0 )
    {
      std::fprintf( stderr, "ERROR! libvfold_pyamplicol: incomplete %s\n", path.c_str() );
      std::abort();
    }
  }

  // Evaluate the points idx[] (all with the same kind: helicity sum if rows is empty, else one row per point)
  void evaluateGroup( const std::vector<int>& idx, const std::vector<uint32_t>& rows, const double* p,
                      const double* mur2, const double* alphas, double* ans, int* status )
  {
    const size_t n = idx.size();
    if( n == 0 ) return;
    const size_t nmom = (size_t)ctx->nleg * 4;
    std::vector<double> mom( n * nmom ), scale( n );
    for( size_t i = 0; i < n; i++ )
    {
      std::memcpy( &mom[i * nmom], p + (size_t)idx[i] * nmom, nmom * sizeof( double ) );
      scale[i] = mur2[idx[i]];
    }
    rusticol_virtual_batch_request req;
    std::memset( &req, 0, sizeof( req ) );
    req.momenta = mom.data();
    req.momentum_count = n * nmom;
    req.point_count = n;
    req.point_ids = nullptr;
    req.mu_r2 = scale.data();
    req.scale_count = n;
    req.resolved = 0;
    req.r2_strategy = nullptr;
    rusticol_virtual_result* res = nullptr;
    if( rows.empty() )
      check( rusticol_virtual_evaluate( ctx->handle, &req, &res ), "rusticol_virtual_evaluate" );
    else
    {
      rusticol_virtual_selection sel;
      std::memset( &sel, 0, sizeof( sel ) );
      sel.helicity_by_point = rows.data();
      sel.helicity_by_point_count = n;
      check( rusticol_virtual_evaluate_selected( ctx->handle, &req, &sel, &res ), "rusticol_virtual_evaluate_selected" );
    }
    rusticol_virtual_result_shape_info sh;
    check( rusticol_virtual_result_shape( res, &sh ), "rusticol_virtual_result_shape" );
    const size_t nok = sh.successful_points;
    std::vector<double> born( sh.born_values ), virt( sh.virtual_values );
    std::vector<uint64_t> okIds( nok );
    std::vector<uint32_t> st( n );
    if( sh.born_values ) check( rusticol_virtual_result_copy_born( res, born.data(), born.size() ), "copy_born" );
    if( sh.virtual_values ) check( rusticol_virtual_result_copy_virtual( res, virt.data(), virt.size() ), "copy_virtual" );
    if( nok ) check( rusticol_virtual_result_copy_successful_ids( res, okIds.data(), nok ), "copy_successful_ids" );
    check( rusticol_virtual_result_copy_statuses( res, st.data(), n ), "copy_statuses" );
    const size_t neps = sh.axes.epsilon_count;
    const size_t nbo = sh.axes.born_orders, nvo = sh.axes.virtual_orders;
    if( neps != 3 || ( nok && ( born.size() != nok * nbo || virt.size() != nok * nvo * neps ) ) )
    {
      std::fprintf( stderr, "ERROR! libvfold_pyamplicol: unexpected result layout (eps=%zu born=%zu virt=%zu ok=%zu)\n",
                    neps, born.size(), virt.size(), nok );
      std::abort();
    }
    for( size_t i = 0; i < n; i++ )
    {
      const int ip = idx[i];
      for( int c = 0; c < 4; c++ ) ans[4 * ip + c] = 0;
      // 0 success; 1 best effort (unchecked value); 2 failed (no value)
      status[ip] = ( st[i] == RUSTICOL_VIRTUAL_FAILED ? 2 : st[i] == RUSTICOL_VIRTUAL_BEST_EFFORT ? 1 : 0 );
    }
    for( size_t j = 0; j < nok; j++ )
    {
      const size_t i = okIds[j]; // point_ids NULL: the ids are 0..n-1
      const int ip = idx[i];
      const double r = alphas[ip] / ctx->asRef;
      const double fb = std::pow( r, ctx->bornPow ) * ( rows.empty() ? 1 : ctx->spinAvg );
      const double fv = std::pow( r, ctx->virtPow ) * ( rows.empty() ? 1 : ctx->spinAvg );
      double b = 0, e0 = 0, e1 = 0, e2 = 0;
      for( size_t o = 0; o < nbo; o++ ) b += born[j * nbo + o];
      for( size_t o = 0; o < nvo; o++ )
      {
        e0 += virt[( j * nvo + o ) * neps + 0];
        e1 += virt[( j * nvo + o ) * neps + 1];
        e2 += virt[( j * nvo + o ) * neps + 2];
      }
      ans[4 * ip + 0] = b * fb;
      ans[4 * ip + 1] = e0 * fv;
      ans[4 * ip + 2] = e1 * fv;
      ans[4 * ip + 3] = e2 * fv;
    }
    rusticol_virtual_result_free( res );
  }
}

extern "C"
{
  // Open the artifact (a directory with vfold_pyac.txt), with nleg external legs, on nthreads threads (0: all cores)
  int vfold_pyac_open( const char* artifact, int nleg, int nthreads )
  {
    if( ctx ) return 0;
    ctx = new Context;
    ctx->artifact = artifact;
    readInfo( *ctx );
    if( ctx->nleg != nleg )
    {
      std::fprintf( stderr, "ERROR! libvfold_pyamplicol: the artifact has %d legs, MadLoop %d\n", ctx->nleg, nleg );
      std::abort();
    }
    char params[128];
    std::snprintf( params, sizeof( params ), "{\"aS\":[\"%.17g\",\"0\"]}", ctx->asRef );
    // The runtime options (TOML [evaluation] table): the threads, which also bound the load (rusticol_virtual_open
    // without options loads on every core), and optionally ENV_VFOLD_PYAC_OPTIONS, keys separated by ';'
    // (e.g. "reduction_unchecked = true; lane_rescue = false")
    std::string toml = "[evaluation]\nthreads = " + std::to_string( nthreads ) + "\n";
    const char* extra = std::getenv( "ENV_VFOLD_PYAC_OPTIONS" );
    if( extra && extra[0] )
    {
      std::string e = extra;
      for( char& ch : e ) if( ch == ';' ) ch = '\n';
      toml += e + "\n";
    }
    check( rusticol_virtual_open_with_options( artifact, nullptr, params, nullptr, toml.c_str(), &ctx->handle ),
           "rusticol_virtual_open_with_options" );
    rusticol_virtual_shape_info shape;
    check( rusticol_virtual_shape( ctx->handle, &shape ), "rusticol_virtual_shape" );
    if( (int)shape.external_count != nleg || shape.helicities < ctx->helmap.size() )
    {
      std::fprintf( stderr, "ERROR! libvfold_pyamplicol: artifact shape (legs %zu, helicities %zu) does not match vfold_pyac.txt\n",
                    shape.external_count, shape.helicities );
      std::abort();
    }
    std::printf( "MadVfold: pyAmpliCol virtuals (mode VP) from %s: %d legs, %zu helicities, as_ref %g, %d threads%s%s\n",
                 artifact, nleg, ctx->helmap.size(), ctx->asRef, nthreads, extra && extra[0] ? ", options: " : "",
                 extra && extra[0] ? extra : "" );
    std::fflush( stdout );
    return 0;
  }

  // Evaluate npts points: p[ip][leg][0:3] (MadLoop order), mur2[ip], alphas[ip], ihel[ip] (0: helicity
  // sum, as SLOOPMATRIX; k>0: MadLoop helicity k, as SLOOPMATRIXHEL); ans[ip][0:3] as MadLoop's ANS(0:3,0);
  // status[ip]: 0 ok, 1 best effort, 2 failed (ans=0)
  int vfold_pyac_evaluate( int npts, const double* p, const double* mur2, const double* alphas, const int* ihel,
                           double* ans, int* status )
  {
    if( !ctx ) { std::fprintf( stderr, "ERROR! libvfold_pyamplicol: evaluate before open\n" ); std::abort(); }
    std::vector<int> sumIdx, helIdx;
    std::vector<uint32_t> rows;
    for( int ip = 0; ip < npts; ip++ )
    {
      if( ihel[ip] == 0 ) sumIdx.push_back( ip );
      else if( ihel[ip] >= 1 && ihel[ip] <= (int)ctx->helmap.size() )
      {
        helIdx.push_back( ip );
        rows.push_back( ctx->helmap[ihel[ip] - 1] );
      }
      else
      {
        std::fprintf( stderr, "ERROR! libvfold_pyamplicol: invalid helicity %d\n", ihel[ip] );
        std::abort();
      }
    }
    evaluateGroup( sumIdx, {}, p, mur2, alphas, ans, status );
    evaluateGroup( helIdx, rows, p, mur2, alphas, ans, status );
    return 0;
  }
}
