// Copyright (C) 2026 CERN.
// Licensed under the GNU Lesser General Public License (version 3 or later).
// Created by A. Valassi (Oct 2026) for project MadVfold (arXiv:2609.23500).
//-------------------------------------------------------------------------

/* AV road B (step 11a): faster implementations of the Fortran cpu_time intrinsic.
 *
 * MG5aMC times its buckets with "call cpu_time(t)" (92 calls in SubProcesses and
 * Source), which gfortran compiles into calls to _gfortran_cpu_time_4 (all MG5
 * timers are real*4). libgfortran implements it with a getrusage() syscall: with
 * folding these timers are called ~9M times per MINT2 run of eebbbb at f841 k64,
 * and the syscalls alone cost ~19% of the C/avx2 run time (strace: 18.3M getrusage
 * calls = all of the 8.4 s of sys time).
 *
 * vfold_cpu_time(t) is a Fortran-callable replacement with three implementations,
 * chosen once at the first call by ENV_VFOLD_CPUTIME:
 *   0 (default) getrusage(RUSAGE_SELF) user+sys, exactly as libgfortran-11 does
 *   1           clock_gettime(CLOCK_MONOTONIC), via the vDSO (no syscall)
 *   2           __builtin_ia32_rdtsc() (x86_64 with constant_tsc only, otherwise 1),
 *               calibrated once against CLOCK_MONOTONIC at the first call
 *  -1 / -2 (step 11b) mode 0 in the reference modes F0 and F1, which are meant
 *               to behave like the original code, and mode 1 / 2 in F2, F and C
 *               (as ENV_VFOLD_BSF_FUSED=-1). The ME mode is read here directly from
 *               ENV_VFOLD_ME_MODE, as the first call (the start of the Total timer
 *               in driver_mintMC.f) comes before setup_av_me_mode: the Fortran
 *               check_av_cpu_time (vfold_mode.f90) then verifies that the mode chosen
 *               here agrees with vfold_is_reference_mode().
 * Modes 1 and 2 measure WALL time since the first call (not process CPU time):
 * the same for single-threaded CPU runs, different for multi-threaded or GPU runs.
 * The time since the first call (not an absolute time) is returned because t is
 * a real*4: an absolute monotonic time would have a resolution of ~1 s.
 *
 * _gfortran_cpu_time_4 below is defined in the executable, so the static linker
 * binds all "call cpu_time" of the executable (including the Source libraries)
 * to it rather than to libgfortran: no MG5 source file needs to be changed.
 * If this ever breaks, build with -DVFOLD_NO_CPU_TIME_INTERPOSE and replace
 * "call cpu_time(" by "call vfold_cpu_time(" in the Fortran sources instead.
 *
 * This file is compiled with $(CXX) by makefile_fks_dir (%.o: %.c rule).
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/resource.h>
#include <time.h>

#ifdef __cplusplus
extern "C" {
#endif

static int vfold_cputime_mode = -1;  /* -1: not yet initialised */
static int vfold_cputime_setting = 0; /* ENV_VFOLD_CPUTIME as parsed (-2..2) */
static struct timespec vfold_mono0;  /* modes 1 and 2: time of the first call */
static unsigned long long vfold_tsc0 = 0;
static double vfold_sec_per_tick = 0;

static double vfold_mono_since0( void )
{
  struct timespec t;
  clock_gettime( CLOCK_MONOTONIC, &t );
  return ( t.tv_sec - vfold_mono0.tv_sec ) + 1e-9 * ( t.tv_nsec - vfold_mono0.tv_nsec );
}

#if defined( __x86_64__ )
static int vfold_has_constant_tsc( void )
{
  int found = 0;
  char line[4096];
  FILE* f = fopen( "/proc/cpuinfo", "r" );
  if( !f ) return 0;
  while( fgets( line, sizeof( line ), f ) )
    if( strncmp( line, "flags", 5 ) == 0 ) { found = ( strstr( line, " constant_tsc" ) != NULL ); break; }
  fclose( f );
  return found;
}
#endif

static void vfold_cputime_init( void )
{
  const char* env = getenv( "ENV_VFOLD_CPUTIME" );
  int mode = ( env && env[0] ) ? atoi( env ) : 0;
  if( mode < -2 || mode > 2 ) mode = 0;
  vfold_cputime_setting = mode;
  if( mode < 0 )
  {
    /* step 11b: getrusage in the reference modes F0/F1 (see vfold_is_reference_mode) */
    const char* me = getenv( "ENV_VFOLD_ME_MODE" );
    int reference = me && ( strcmp( me, "F0" ) == 0 || strcmp( me, "F1" ) == 0 );
    mode = reference ? 0 : -mode;
  }
  clock_gettime( CLOCK_MONOTONIC, &vfold_mono0 );
  if( mode == 2 )
  {
#if defined( __x86_64__ )
    if( vfold_has_constant_tsc() )
    {
      /* calibrate the tsc frequency over ~10 ms (busy wait, once per job) */
      double dt;
      unsigned long long tsc1;
      vfold_tsc0 = __builtin_ia32_rdtsc();
      while( ( dt = vfold_mono_since0() ) < 0.01 ) {}
      tsc1 = __builtin_ia32_rdtsc();
      vfold_sec_per_tick = dt / (double)( tsc1 - vfold_tsc0 );
    }
    else
      mode = 1;
#else
    mode = 1;
#endif
  }
  vfold_cputime_mode = mode;
  if( mode == 2 )
    printf( " AV: vfold_cpu_time mode=2 (rdtsc, %.4f GHz) set by ENV_VFOLD_CPUTIME=%d\n", 1e-9 / vfold_sec_per_tick,
            vfold_cputime_setting );
  else if( env && env[0] )
    printf( " AV: vfold_cpu_time mode=%d (%s) set by ENV_VFOLD_CPUTIME=%d\n", mode,
            mode == 1 ? "clock_gettime monotonic" : "getrusage", vfold_cputime_setting );
  else
    printf( " AV: vfold_cpu_time mode=%d (getrusage)\n", mode );
  fflush( stdout );
}

/* Fortran: integer, external :: vfold_cpu_time_mode; mode = vfold_cpu_time_mode(setting)
   returns the implementation in use (0, 1, 2) and the ENV_VFOLD_CPUTIME setting (-2..2) */
int vfold_cpu_time_mode_( int* setting )
{
  if( vfold_cputime_mode < 0 ) vfold_cputime_init();
  *setting = vfold_cputime_setting;
  return vfold_cputime_mode;
}

/* Fortran: real*4 t; call vfold_cpu_time(t) */
void vfold_cpu_time_( float* t )
{
  if( vfold_cputime_mode < 0 ) vfold_cputime_init();
  if( vfold_cputime_mode == 0 )
  {
    /* same arithmetic as libgfortran-11 cpu_time_4 (intrinsics/cpu_time.c) */
    struct rusage ru;
    long sec, usec;
    if( getrusage( RUSAGE_SELF, &ru ) == 0 )
    {
      sec = ru.ru_utime.tv_sec + ru.ru_stime.tv_sec;
      usec = ru.ru_utime.tv_usec + ru.ru_stime.tv_usec; /* not normalised */
    }
    else
    {
      sec = -1;
      usec = 0;
    }
    *t = sec + usec * 1.e-6f;
  }
#if defined( __x86_64__ )
  else if( vfold_cputime_mode == 2 )
    *t = (float)( ( __builtin_ia32_rdtsc() - vfold_tsc0 ) * vfold_sec_per_tick );
#endif
  else
    *t = (float)vfold_mono_since0();
}

/* Step 18s: the time spent in the loop reduction library of MadLoop (Ninja,
 * COLLIER, CutTools...), a part of the 'Virtuals' timer of the job, printed as
 * 'Virt_reduction' (the rest, 'Virtuals' minus 'Virt_reduction', is MadLoop).
 * MadLoop calls vfold_tred_start(lib,qp) and vfold_tred_stop() around each
 * dispatch of a loop group to the library chosen by CHOOSE_LOOPLIB (lib is its
 * MLReductionLib code, qp is DOING_QP), and around VFOLD_NINJA_FLUSH (lib=-1),
 * where the queued Ninja calls of modes VB/VN/VM are evaluated. There are about
 * 10^3 of these per point, so the clock is always clock_gettime monotonic via
 * the vDSO (no syscall, ~20 ns), also in modes F0/F1 where cpu_time is getrusage:
 * this is the same clock as 'Virtuals' in modes F2/F/C (ENV_VFOLD_CPUTIME=-1),
 * and in F0/F1 it is wall time instead of CPU time (the same in single-core
 * CPU runs). The calls are counted per library (1..7) and precision (dp/qp). */
#define VFOLD_TRED_NLIB 8
static double vfold_tred_sum = 0;
static double vfold_tred_t0 = -1;
static long long vfold_tred_ncalls[VFOLD_TRED_NLIB][2] = { { 0 } };
static long long vfold_tred_nflush = 0;

static double vfold_tred_now( void )
{
  struct timespec t;
  clock_gettime( CLOCK_MONOTONIC, &t );
  return t.tv_sec + 1e-9 * t.tv_nsec;
}

/* Fortran (MadLoop): CALL VFOLD_TRED_START(LIB,QP) with INTEGER LIB, LOGICAL QP */
void vfold_tred_start_( const int* lib, const int* qp )
{
  if( *lib < 0 )
    vfold_tred_nflush++;
  else
    vfold_tred_ncalls[( *lib < VFOLD_TRED_NLIB ) ? *lib : 0][*qp ? 1 : 0]++;
  vfold_tred_t0 = vfold_tred_now();
}

/* Fortran (MadLoop): CALL VFOLD_TRED_STOP() */
void vfold_tred_stop_( void )
{
  if( vfold_tred_t0 < 0 ) return; /* (no start: should not happen) */
  vfold_tred_sum += vfold_tred_now() - vfold_tred_t0;
  vfold_tred_t0 = -1;
}

/* Fortran (driver): the accumulated time in seconds */
double vfold_tred_time_( void )
{
  return vfold_tred_sum;
}

/* Fortran (driver): the number of calls of library lib (0..7) in dp (qp=0) or qp (qp=1),
   or the number of VFOLD_NINJA_FLUSH calls (lib=-1) */
long long vfold_tred_ncalls_( const int* lib, const int* qp )
{
  if( *lib < 0 ) return vfold_tred_nflush;
  if( *lib >= VFOLD_TRED_NLIB ) return 0;
  return vfold_tred_ncalls[*lib][*qp ? 1 : 0];
}

/* Step 18u: the time of the first points of the virtuals in each job, to measure the initialisation of MadLoop
 * (e.g. the first point of each job is evaluated twice, see fks_singular.f). fks_singular.f calls
 * vfold_tvirt_start() and vfold_tvirt_stop() around each virtual point (inside the 'Virtuals' timer). The time of
 * the first ENV_VFOLD_VIRT_NFIRST points (default 1, see below) is 'Virt_first', with its part in the reduction library,
 * 'Virt_first_reduction'. 'Virt_first_excess' estimates the extra time of these points, i.e. the time of the
 * initialisation: Virt_first minus NFIRST times the mean time of the other points of the job (0 if the job has
 * no other points). The clock is that of Virt_reduction (clock_gettime monotonic, also in modes F0/F1).
 * Step 18w: the default of ENV_VFOLD_VIRT_NFIRST is 1 (was 10), as only the first point is slower: in p p -> t t~ j j
 * (g g -> t t~ g g, step 18u), the first point takes ~5.8 s, and points 2 to 10 take ~0.20 s each, as all others. */
static int vfold_tvirt_nfirst = -1;
static long long vfold_tvirt_npoints = 0;
static double vfold_tvirt_t0 = -1, vfold_tvirt_red0 = 0;
static double vfold_tvirt_all = 0, vfold_tvirt_first = 0, vfold_tvirt_first_red = 0;
static double vfold_tvirt_point1 = 0, vfold_tvirt_point1_red = 0;

/* Fortran (fks_singular.f): CALL VFOLD_TVIRT_START() before each virtual point */
void vfold_tvirt_start_( void )
{
  if( vfold_tvirt_nfirst < 0 )
  {
    const char* env = getenv( "ENV_VFOLD_VIRT_NFIRST" );
    vfold_tvirt_nfirst = ( env && atoi( env ) > 0 ) ? atoi( env ) : 1;
  }
  vfold_tvirt_red0 = vfold_tred_sum;
  vfold_tvirt_t0 = vfold_tred_now();
}

/* Fortran (fks_singular.f): CALL VFOLD_TVIRT_STOP() after each virtual point */
void vfold_tvirt_stop_( void )
{
  if( vfold_tvirt_t0 < 0 ) return; /* (no start: should not happen) */
  const double dt = vfold_tred_now() - vfold_tvirt_t0, red = vfold_tred_sum - vfold_tvirt_red0;
  vfold_tvirt_t0 = -1;
  vfold_tvirt_npoints++;
  vfold_tvirt_all += dt;
  if( vfold_tvirt_npoints == 1 )
  {
    vfold_tvirt_point1 = dt;
    vfold_tvirt_point1_red = red;
  }
  if( vfold_tvirt_npoints <= vfold_tvirt_nfirst )
  {
    vfold_tvirt_first += dt;
    vfold_tvirt_first_red += red;
  }
}

/* Fortran (driver): what = 0 Virt_first, 1 Virt_first_reduction, 2 Virt_first_excess, 3 the first point,
   4 its reduction part, 5 all points, 6 the number of first points, 7 the number of all points */
double vfold_tvirt_get_( const int* what )
{
  const long long nf = ( vfold_tvirt_npoints < vfold_tvirt_nfirst ) ? vfold_tvirt_npoints : vfold_tvirt_nfirst;
  const long long nrest = vfold_tvirt_npoints - nf;
  switch( *what )
  {
    case 0: return vfold_tvirt_first;
    case 1: return vfold_tvirt_first_red;
    case 2: return nrest > 0 ? vfold_tvirt_first - nf * ( vfold_tvirt_all - vfold_tvirt_first ) / nrest : 0;
    case 3: return vfold_tvirt_point1;
    case 4: return vfold_tvirt_point1_red;
    case 5: return vfold_tvirt_all;
    case 6: return (double)nf;
    case 7: return (double)vfold_tvirt_npoints;
  }
  return 0;
}

#ifndef VFOLD_NO_CPU_TIME_INTERPOSE
/* gfortran's entry point for "call cpu_time(t)" with a real*4 t */
void _gfortran_cpu_time_4( float* t )
{
  vfold_cpu_time_( t );
}
#endif

#ifdef __cplusplus
}
#endif
