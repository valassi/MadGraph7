// Copyright (C) 2026 CERN.
// Licensed under the GNU Lesser General Public License (version 3 or later).
// Created by A. Valassi (Dec 2026) for project MadVfold (arXiv:2609.23500).
// Standalone test of libvfold_pyamplicol.so against MadLoop reference values
// Usage: testVfoldPyac <libdir> <artifact> <reference file> [alphas]
#include <dlfcn.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <string>
typedef int ( *open_t )( const char*, int, int );
typedef int ( *eval_t )( int, const double*, const double*, const double*, const int*, double*, int* );
int main( int argc, char** argv )
{
  if( argc < 4 ) { std::printf( "Usage: %s <libdir> <artifact> <reference> [alphas]\n", argv[0] ); return 1; }
  std::string lib = std::string( argv[1] ) + "/libvfold_pyamplicol.so";
  void* h = dlopen( lib.c_str(), RTLD_NOW | RTLD_LOCAL );
  if( !h ) { std::printf( "dlopen: %s\n", dlerror() ); return 1; }
  auto op = (open_t)dlsym( h, "vfold_pyac_open" );
  auto ev = (eval_t)dlsym( h, "vfold_pyac_evaluate" );
  const double as = argc > 4 ? std::atof( argv[4] ) : 0.118;
  FILE* f = std::fopen( argv[3], "r" );
  int n, nleg;
  if( std::fscanf( f, "%d %d", &n, &nleg ) != 2 ) return 1;
  std::vector<double> p( n * nleg * 4 ), mu( n ), als( n, as ), ref( n * 4 ), ans( n * 4 );
  std::vector<int> hel( n ), st( n );
  for( int i = 0; i < n; i++ )
  {
    if( std::fscanf( f, "%d %lf", &hel[i], &mu[i] ) != 2 ) return 1;
    for( int j = 0; j < nleg * 4; j++ ) if( std::fscanf( f, "%lf", &p[i * nleg * 4 + j] ) != 1 ) return 1;
    for( int c = 0; c < 4; c++ ) if( std::fscanf( f, "%lf", &ref[4 * i + c] ) != 1 ) return 1;
  }
  op( argv[2], nleg, 1 );
  ev( n, p.data(), mu.data(), als.data(), hel.data(), ans.data(), st.data() );
  const double r = as / 0.118, pw[4] = { 1, 2, 2, 2 };
  double worst[2][4] = { { 0 } };
  int nbad = 0;
  for( int i = 0; i < n; i++ )
  {
    if( st[i] ) nbad++;
    for( int c = 0; c < 4; c++ )
    {
      double x = ref[4 * i + c] * std::pow( r, pw[c] );
      double d = std::fabs( ans[4 * i + c] / x - 1 );
      double& w = worst[hel[i] ? 1 : 0][c];
      if( d > w ) w = d;
    }
  }
  std::printf( "%d points (status!=0: %d), alphas %g\n", n, nbad, as );
  const char* lab[2] = { "helicity sum", "one helicity" };
  for( int g = 0; g < 2; g++ )
    std::printf( "  %-13s max rel diff vs MadLoop: born %.1e finite %.1e single %.1e double %.1e\n", lab[g], worst[g][0], worst[g][1], worst[g][2], worst[g][3] );
  return 0;
}
