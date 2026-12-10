// Copyright (C) 2026 CERN.
// Licensed under the GNU Lesser General Public License (version 3 or later).
// Created by A. Valassi (Dec 2026) for project MadVfold (arXiv:2609.23500).
// Timing of libvfold_pyamplicol.so: one call per point vs one batched call
#include <dlfcn.h>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>
typedef int ( *open_t )( const char*, int, int );
typedef int ( *eval_t )( int, const double*, const double*, const double*, const int*, double*, int* );
int main( int argc, char** argv )
{
  std::string lib = std::string( argv[1] ) + "/libvfold_pyamplicol.so";
  void* h = dlopen( lib.c_str(), RTLD_NOW | RTLD_LOCAL );
  auto op = (open_t)dlsym( h, "vfold_pyac_open" );
  auto ev = (eval_t)dlsym( h, "vfold_pyac_evaluate" );
  int nrep = argc > 4 ? std::atoi( argv[4] ) : 3;
  FILE* f = std::fopen( argv[3], "r" );
  int n, nleg;
  if( std::fscanf( f, "%d %d", &n, &nleg ) != 2 ) return 1;
  std::vector<double> p( n * nleg * 4 ), mu( n ), als( n, 0.118 ), ref( 4 ), ans( n * 4 );
  std::vector<int> hel( n ), st( n );
  for( int i = 0; i < n; i++ )
  {
    if( std::fscanf( f, "%d %lf", &hel[i], &mu[i] ) != 2 ) return 1;
    for( int j = 0; j < nleg * 4; j++ ) if( std::fscanf( f, "%lf", &p[i * nleg * 4 + j] ) != 1 ) return 1;
    for( int c = 0; c < 4; c++ ) if( std::fscanf( f, "%lf", &ref[c] ) != 1 ) return 1;
  }
  op( argv[2], nleg, 1 );
  ev( 1, p.data(), mu.data(), als.data(), hel.data(), ans.data(), st.data() ); // warm up
  auto now = [] { return std::chrono::steady_clock::now(); };
  for( int kind = 0; kind < 2; kind++ ) // 0: helicity sum rows, 1: one-helicity rows
  {
    std::vector<int> idx;
    for( int i = 0; i < n; i++ ) if( ( hel[i] != 0 ) == ( kind == 1 ) ) idx.push_back( i );
    const int m = idx.size();
    std::vector<double> pp( m * nleg * 4 ), mm( m ), aa( m, 0.118 ), oo( m * 4 );
    std::vector<int> hh( m ), ss( m );
    for( int j = 0; j < m; j++ )
    {
      for( int k = 0; k < nleg * 4; k++ ) pp[j * nleg * 4 + k] = p[idx[j] * nleg * 4 + k];
      mm[j] = mu[idx[j]]; hh[j] = hel[idx[j]];
    }
    auto t0 = now();
    for( int r = 0; r < nrep; r++ )
      for( int j = 0; j < m; j++ ) ev( 1, &pp[j * nleg * 4], &mm[j], &aa[j], &hh[j], &oo[4 * j], &ss[j] );
    auto t1 = now();
    for( int r = 0; r < nrep; r++ ) ev( m, pp.data(), mm.data(), aa.data(), hh.data(), oo.data(), ss.data() );
    auto t2 = now();
    double d1 = std::chrono::duration<double>( t1 - t0 ).count() / ( nrep * m ) * 1e3;
    double d2 = std::chrono::duration<double>( t2 - t1 ).count() / ( nrep * m ) * 1e3;
    std::printf( "%-13s %4d points: one call per point %7.2f ms/pt, one batched call %7.2f ms/pt\n",
                 kind ? "one helicity" : "helicity sum", m, d1, d2 );
  }
  return 0;
}
