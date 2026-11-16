/* Copyright (C) 2026 CERN.
 * Licensed under the GNU Lesser General Public License (version 3 or later).
 * Created by A. Valassi (Nov 2026) for project MadVfold (arXiv:2609.23500).
 *
 * Step 16k: the limits that must be the same in C++, Fortran and python,
 * defined only here. This file is included by vfold_cudacpp_dispatcher.cpp
 * and by vfold_real_batch.f90 (preprocessed with gfortran -cpp, see
 * makefile_fks_dir), and parsed by madgraph/iolibs/export_fks.py at code
 * generation time. Keep it to plain '#define NAME <integer>' lines and
 * C-style comments, which all three can read.
 */

#ifndef VFOLD_LIMITS_H
#define VFOLD_LIMITS_H 1

/* The maximum number of real-emission processes (cudacpp libraries real<N>)
 * per P directory: MAX_REAL_LIBS in vfold_real_batch.f90 and kMaxRealLibs in
 * vfold_cudacpp_dispatcher.cpp (which both fail at runtime if N is out of
 * range), VFOLD_MAX_REAL_LIBS in export_fks.py (whose code generation fails if
 * a P directory has more). There is no other such limit elsewhere (e.g. the
 * vfold scripts accept any real<N>). It was 9 until step 16j. */
#define VFOLD_MAX_REAL_LIBS 32

#endif /* VFOLD_LIMITS_H */
