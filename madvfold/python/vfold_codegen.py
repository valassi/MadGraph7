################################################################################
#
# Copyright (C) 2026 CERN.
# Licensed under the GNU Lesser General Public License (version 3 or later).
# Created by A. Valassi (Nov 2026) for project MadVfold (arXiv:2609.23500).
#
# MadVfold code generation (step 16t): all the vfold code of the stock code
# generator. This module is imported only by 'output DIR --vfold' (or
# --vfold-with-tests): the stock files only call it from short hooks marked
# 'MadVfold', each inside an 'if vfold' block, in
# - madgraph/interface/amcatnlo_interface.py (the new options of output),
# - madgraph/iolibs/export_fks.py (the installation of the overlays).
#
# 'output DIR --vfold' overlays the files of madvfold/overlay on the stock
# ones, and 'output DIR --vfold-with-tests' also those of madvfold/overlay_test
# (development and test hooks). Both overlay trees mirror the paths of the
# MadGraph7 tree.
#
################################################################################
"""MadVfold code generation: the vfold code of the stock code generator"""

import logging
import os
import re
import subprocess

import madgraph.various.misc as misc
import madgraph.iolibs.file_writers as writers
from madgraph.iolibs.files import cp
from madgraph import MadGraph5Error, MG5DIR

pjoin = os.path.join
logger = logging.getLogger('madgraph.export_fks')

#===============================================================================
# The overlays
#===============================================================================

def overlays(opt):
    """Return the overlay trees to apply, in order (later ones win)"""
    roots = []
    if opt.get('vfold'):
        roots.append(pjoin(MG5DIR, 'madvfold', 'overlay'))
    if opt.get('vfold_tests'):
        roots.append(pjoin(MG5DIR, 'madvfold', 'overlay_test'))
    return roots

def overlay_file(opt, relpath, stockpath):
    """Return the path of relpath (relative to the MadGraph7 tree) in the last
    overlay tree that contains it, or else stockpath"""
    relpath = os.path.normpath(relpath)
    for root in reversed(overlays(opt)):
        if os.path.isfile(pjoin(root, relpath)):
            return pjoin(root, relpath)
    return stockpath

def overlay_text(opt, relpath, stocktext):
    """Return the contents of relpath (relative to the MadGraph7 tree) in the
    last overlay tree that contains it, or else stocktext (the contents of
    the stock file, already read by the caller)"""
    path = overlay_file(opt, relpath, None)
    if path is None:
        return stocktext
    return open(path).read()

def copy_template(opt, dir_path):
    """Overlay the Template/NLO files of the overlay trees on dir_path"""
    for root in overlays(opt):
        if os.path.isdir(pjoin(root, 'Template', 'NLO')):
            logger.info('MadVfold: overlay %s' % pjoin(root, 'Template', 'NLO'))
            misc.copytree(pjoin(root, 'Template', 'NLO'), dir_path)

def copy_internal_files(opt, files_to_copy, internal_dir):
    """Overwrite the python files copied into bin/internal (files_to_copy,
    relative to madgraph/) with their versions in the overlay trees"""
    for cp_file in files_to_copy:
        path = overlay_file(opt, pjoin('madgraph', cp_file), None)
        if path is not None:
            cp(path, pjoin(internal_dir, os.path.basename(cp_file)))

def linkfiles():
    """Files of SubProcesses that the P directories must also link"""
    return ['vfold_tests.inc', 'vfold_mode.f90', 'vfold_cpu_time.c',
            'vfold_rng_hash.c', 'vfold_rng_slots.f90', 'vfold_born_batch.f90',
            'vfold_real_batch.f90', 'vfold_cudacpp_dispatcher.cpp', 'vfold_limits.h',
            'vfold_vninja_dispatcher.cpp', # step 18d
            'vfold_madloop_kernels.cpp', # step 18g
            'vfold_pyac_dispatcher.cpp'] # step 19b

def madloop_updater(opt, text, r_1, r_2, order):
    """Step 18g: make the double precision UPDATE_WL_<r_1>_<r_2> of polynomial.f
    (text, as written by q_polynomial.py) call its SIMD version in mode VM.
    The order of the sums is 0 for write_expanded_wl_updater and 1 for
    write_compact_wl_updater with the vertex coefficients first"""
    if not opt.get('vfold'):
        return text
    from madgraph.various.q_polynomial import get_number_of_coefs_for_rank as ncoef
    # The kernels have up to 70 coefficients of the vertex polynomial (rank 4), and the Fortran code is used otherwise
    if ncoef(r_2) > 70:
        return text
    start = 'DO I=1,LCUT_SIZE' if order == 0 else 'C Welcome to the computational heart of MadLoop...'
    pos = text.find(start)
    if pos < 0:
        raise MadGraph5Error('MadVfold: unexpected UPDATE_WL_%d_%d in polynomial.f' % (r_1, r_2))
    hook = '''INTEGER VFOLD_MADLOOP_SIMD
  EXTERNAL VFOLD_MADLOOP_SIMD
  IF (MAXLWFSIZE.EQ.4) THEN
    IF (VFOLD_MADLOOP_SIMD(OUT_SIZE).NE.0) THEN
      CALL VFOLD_MADLOOP_UPDATE_WL(%d,%d,%d,%d,LOOPMAXCOEFS,VERTEXMAXCOEFS,COMB_COEF_POS,A,LCUT_SIZE,B,IN_SIZE,OUT)
      RETURN
    ENDIF
  ENDIF
''' % (order, ncoef(r_1), ncoef(r_2), ncoef(r_1 + r_2))
    return text[:pos] + hook + text[pos:]

def madloop_create_coefs(opt, text):
    """Step 18j: make the double precision CREATE_LOOP_COEFS of polynomial.f
    (text, from polynomial.inc) take the Born constants CONST from the SIMD
    kernels in mode VM"""
    if not opt.get('vfold'):
        return text
    start = re.search(r'^[ \t]*DO I=1,NAMPSO[ \t]*\n[ \t]*CONST\(I\)=CMPLX_ZERO[ \t]*\n[ \t]*ENDDO[ \t]*\n', text, re.M)
    loop = re.search(r'^[ \t]*DO I=1,NBORNAMPS[ \t]*\n(?:.*\n)*?[ \t]*ENDDO[ \t]*\n', text, re.M)
    prefix = re.search(r'(\w*)ML5SOINDEX_FOR_BORN_AMP\(I\)', text)
    if not start or not loop or not prefix or loop.start() < start.end():
        raise MadGraph5Error('MadVfold: unexpected CREATE_LOOP_COEFS in polynomial.inc')
    decl = '''C MadVfold step 18j: SIMD kernels in mode VM
      INTEGER VFOLD_MADLOOP_SIMD
      EXTERNAL VFOLD_MADLOOP_SIMD
      INTEGER VFCT_BORNSO(NBORNAMPS)
      LOGICAL VFCT_INIT
      SAVE VFCT_BORNSO,VFCT_INIT
      DATA VFCT_INIT/.FALSE./
'''
    hook = '''      IF (VFOLD_MADLOOP_SIMD(4).NE.0) THEN
        IF (.NOT.VFCT_INIT) THEN
          DO I=1,NBORNAMPS
            VFCT_BORNSO(I)=%sML5SOINDEX_FOR_BORN_AMP(I)
          ENDDO
          VFCT_INIT=.TRUE.
        ENDIF
        CALL VFOLD_MADLOOP_BORNCONST(CF_N,CF_D,NCOLORROWS,NBORNAMPS,NAMPSO,AMP,VFCT_BORNSO,COLOR_ID,CONST)
      ELSE
''' % prefix.group(1)
    return text[:start.start()] + decl + text[start.start():loop.start()] + hook + loop.group(0) + '      ENDIF\n' + text[loop.end():]

def madloop_collier_interface(opt, text):
    """Step 18k: in mode VM, make CLEAR_COLLIER_CACHE of COLLIER_interface.f
    (text, from COLLIER_interface.inc) zero its MadLoop arrays only if
    COLLIERLOOP has written to them since the last time"""
    if not opt.get('vfold'):
        return text
    mark = re.search(r'^[ \t]*LOOP_ID_DONE\(ID\) = \.TRUE\.[ \t]*\n', text, re.M)
    loop = re.search(r'^[ \t]*DO I=1,NLOOPGROUPS[ \t]*\n[ \t]*LOOP_ID_DONE\(I\) = \.FALSE\.[ \t]*\n', text, re.M)
    prefix = re.search(r'SUBROUTINE (\S*)CLEAR_COLLIER_CACHE\(\)', text)
    commons = list(re.finditer(r'^[ \t]*common/\S*COLLIER_TIR_COEFS/.*\n', text, re.M | re.I))
    if not mark or not loop or not prefix or len(commons) != 2 or not mark.end() < prefix.start() < loop.start():
        raise MadGraph5Error('MadVfold: unexpected COLLIER_interface.inc')
    decl = '''C MadVfold step 18k
        LOGICAL VFOLD_COLLIER_DIRTY
        common/%sVFOLD_COLLIER/VFOLD_COLLIER_DIRTY
''' % prefix.group(1)
    init = '        DATA VFOLD_COLLIER_DIRTY/.TRUE./\n'
    hook = '''        IF (VFOLD_MADLOOP_SIMD(4).NE.0) THEN
          IF (.NOT.VFOLD_COLLIER_DIRTY) RETURN
          VFOLD_COLLIER_DIRTY=.FALSE.
        ENDIF
'''
    func = '        INTEGER VFOLD_MADLOOP_SIMD\n        EXTERNAL VFOLD_MADLOOP_SIMD\n'
    return ''.join([text[:commons[0].end()], decl, init, text[commons[0].end():mark.end()],
                    '        VFOLD_COLLIER_DIRTY=.TRUE.\n', text[mark.end():commons[1].end()], decl, func,
                    text[commons[1].end():loop.start()], hook, text[loop.start():]])

def madloop_loop_amplitude(opt, text):
    """Step 18s: time the reduction library in the LOOP_* subroutines of
    CT_interface.f (text, from helas_loop_amplitude.inc): VFOLD_TRED_START and
    VFOLD_TRED_STOP (vfold_cpu_time.c) around the dispatch of the loop group to
    the library chosen by CHOOSE_LOOPLIB (Ninja, COLLIER via TIRLOOP, CutTools...),
    whose time is printed as 'Virt_reduction', a part of 'Virtuals'"""
    if not opt.get('vfold'):
        return text
    choose = re.search(r'^[ \t]*CALL %\(proc_prefix\)sCHOOSE_LOOPLIB\(.*\)[ \t]*\n', text, re.M)
    endif = list(re.finditer(r'^      ENDIF[ \t]*\n(?=\t  ELSE[ \t]*\n)', text, re.M))
    if not choose or len(endif) != 1 or not choose.end() < endif[0].start():
        raise MadGraph5Error('MadVfold: unexpected helas_loop_amplitude.inc')
    start = 'C MadVfold step 18s: time the reduction library (Virt_reduction)\n      CALL VFOLD_TRED_START(MLReductionLib(I_LIB),DOING_QP)\n'
    stop = '      CALL VFOLD_TRED_STOP()\n'
    return ''.join([text[:choose.end()], start, text[choose.end():endif[0].end()], stop, text[endif[0].end():]])

def limit(opt, name):
    """Return the integer value of '#define <name> <value>' in vfold_limits.h
    (step 16k: the limits shared by C++, Fortran and python are defined only
    there, e.g. VFOLD_MAX_REAL_LIBS)"""
    relpath = pjoin('Template', 'NLO', 'SubProcesses', 'vfold_limits.h')
    path = overlay_file(opt, relpath, None)
    if path is None:
        raise MadGraph5Error('MadVfold: %s not found in the overlay trees' % relpath)
    for line in open(path):
        match = re.match(r'\s*#\s*define\s+%s\s+(\d+)\b' % name, line)
        if match:
            return int(match.group(1))
    raise MadGraph5Error('MadVfold: no #define %s in %s' % (name, path))

#===============================================================================
# The model (Source/MODEL, step 16s): see vfold_model.py
#===============================================================================

def use_vfold_model_class():
    """Make export_v4.ProcessExporterFortran.convert_model write Source/MODEL
    with the vfold subclass of UFO_model_to_mg4 (until use_stock_model_class
    is called). The subclass also behaves as the stock class unless the
    'vfold' option is set, so this is harmless if it is not undone"""
    import madgraph.iolibs.export_v4 as export_v4
    from madvfold.python import vfold_model
    export_v4.UFO_model_to_mg4 = vfold_model.VfoldUFO_model_to_mg4

def use_stock_model_class():
    """Undo use_vfold_model_class"""
    import madgraph.iolibs.export_v4 as export_v4
    from madvfold.python import vfold_model
    export_v4.UFO_model_to_mg4 = vfold_model.StockUFO_model_to_mg4

def use_vfold_loop_exporter(exporter):
    """Make the exporter an instance of the vfold subclass of its class (step
    18x), whose MadLoop methods write the vfold V0 directories of the virtuals
    (see vfold_loop.py: these were hooks in loop_exporters.py in steps 18b to
    18w). The subclass behaves as the stock class unless the 'vfold' option
    is set"""
    import madgraph.loop.loop_exporters as loop_exporters
    from madvfold.python import vfold_loop
    if not isinstance(exporter, loop_exporters.LoopProcessOptimizedExporterFortranSA):
        raise MadGraph5Error('MadVfold: the exporter %s is not a LoopProcessOptimizedExporterFortranSA' % type(exporter).__name__)
    exporter.__class__ = vfold_loop.vfold_class(type(exporter))

#===============================================================================
# The P directories
#===============================================================================

def write_real_me_chooser(opt, writer, matrix_element):
    """Write vfold_real_me_chooser.f, where NFKS_REAL_LIBRARY(n) is the index
    N of the cudacpp library real<N> (built from matrix_<N>.f, see
    vfold/genCudacppSpec.sh) which computes in mode C the real-emission ME of
    nFKSprocess n: same loop as SMATRIX_REAL in write_real_wrappers"""
    # Step 16k: fail if there are more real processes than cudacpp libraries
    if matrix_element.real_processes:
        n_me_max = max(info['n_me'] for info in matrix_element.get_fks_info_list())
        max_real_libs = limit(opt, 'VFOLD_MAX_REAL_LIBS')
        if n_me_max > max_real_libs:
            raise MadGraph5Error('MadVfold: %s has %d real-emission processes,'
                ' but at most %d are supported (VFOLD_MAX_REAL_LIBS in vfold_limits.h)' % (
                matrix_element.born_me.get('processes')[0].shell_string(),
                n_me_max, max_real_libs))
    text = """integer function nfks_real_library(nfksprocess)
        implicit none
        integer nfksprocess
        """
    if matrix_element.real_processes:
        for n, info in enumerate(matrix_element.get_fks_info_list()):
            text += """if (nfksprocess.eq.%(n)d) then
                nfks_real_library = %(n_me)d
                else""" % {'n': n + 1, 'n_me' : info['n_me']}
        text += """
            write(*,*) 'ERROR: invalid n in NFKS_REAL_LIBRARY :', nfksprocess
            stop\n endif
            return \n end
            """
    else:
        text += """
            nfks_real_library = 0
            return
            end
            """
    writer.writelines(text)
    return 0

def sborn_sf_link_call(call):
    """The call of colour-linked Born ilink in sborn_sf.f: from the served
    points if available (step 11y), else the stock call"""
    return "if (bsf_served) then\n\
        call vfold_bsf_served_link(%(ilink)d,wgt_col)\n\
        else\n" + call + "\n\
        endif"

def write_bsf_inc(me, nlinks):
    """Write vfold_bsf.inc: the number of colour-linked Borns, i.e. of the
    links in the served points (vfold_born_batch.f90), which must be the
    number of links computed by the cudacpp Born library (both from
    fks_common.find_color_links on the Born legs, in the same order).
    Step 14g: also the index, for each Born leg, of its ANS(2) in the served
    points, for the possible massless mothers of an FKS splitting, i.e. the
    massless coloured legs, also in the initial state (0 for the other legs):
    these must be the same legs as in the cudacpp Born library
    (vfold_bornextras.py)"""
    process = me.get('processes')[0]
    model = process.get('model')
    ans2_index = []
    nans2 = 0
    for leg in process.get('legs'):
        particle = model.get_particle(leg.get('id'))
        if particle.get('mass').lower() == 'zero' \
                and particle.get('color') != 1:
            nans2 += 1
            ans2_index.append(nans2)
        else:
            ans2_index.append(0)
    writers.FortranWriter('vfold_bsf.inc').writelines(
        'integer vfold_nbsf\nparameter (vfold_nbsf=%d)\n' % nlinks + \
        'integer vfold_nans2\nparameter (vfold_nans2=%d)\n' % nans2 + \
        'integer vfold_ans2_index(%d)\n' % len(ans2_index) + \
        'data vfold_ans2_index /%s/\n' % ','.join(['%d' % i for i in ans2_index]))

#===============================================================================
# The output command (amcatnlo_interface.py)
#===============================================================================

def check_version():
    """The overlays are patched copies of the MadGraph7 0.2.1 templates
    (madvfold/overlay*), so they cannot be used with any other version"""
    if misc.get_pkg_info()['version'] != '0.2.1':
        raise MadGraph5Error('MadVfold: output --vfold requires '
                             'MadGraph7 0.2.1, this is version %s'
                             % misc.get_pkg_info()['version'])

def after_output(cmd, vfold_tests):
    """The vfold steps of the output command after the stock export: cmd is
    the amcatnlo interface (with cmd._export_dir, cmd._curr_model and
    cmd._fks_multi_proc)"""
    # The widths of the coloured particles in the initial and final states
    # are set to zero in the param_card: MG5 does the same when it launches an
    # NLO run (see 'gauge cancellation' in common_run_interface.py), but only
    # in the Fortran param_card.inc, while the cudacpp libraries of mode C read
    # the param_card
    zero_widths_in_param_card(cmd)
    # Generate and build the cudacpp libraries for mode C
    # (if the cudacpp plugin is installed, else only a warning)
    gencc = pjoin(cmd._export_dir, 'vfold', 'generateCudacpp.sh')
    logger_cmd.info('MadVfold: run %s' % gencc)
    if subprocess.call([gencc] + (['-tests'] if vfold_tests else []) + [MG5DIR]) != 0:
        raise MadGraph5Error('MadVfold: %s failed' % gencc)
    # Prepare the directory for the vfold tests, if requested
    if vfold_tests:
        setup = pjoin(MG5DIR, 'madvfold', 'test', 'setupVfoldTests.sh')
        logger_cmd.info('MadVfold: run %s %s' % (setup, cmd._export_dir))
        if subprocess.call([setup, cmd._export_dir]) != 0:
            raise MadGraph5Error('MadVfold: %s failed' % setup)

logger_cmd = logging.getLogger('cmdprint') # as in amcatnlo_interface.py

def zero_widths_in_param_card(cmd):
    """Set to zero in the param_card the widths of the coloured particles
    in the initial and final states, as MG5 does for the Fortran code of NLO
    runs"""
    pdgs = set()
    for born in cmd._fks_multi_proc.get('born_processes'):
        for leg in born.born_amp.get('process').get('legs'):
            particle = cmd._curr_model.get_particle(leg.get('id'))
            if particle.get('color') != 1 and particle.get('width').lower() != 'zero':
                pdgs.add(abs(particle.get('pdg_code')))
    for pdg in sorted(pdgs):
        logger_cmd.info('MadVfold: the width of the particle with PDG id %d is set to zero' % pdg)
    for card in ['param_card.dat', 'param_card_default.dat']:
        path = pjoin(cmd._export_dir, 'Cards', card)
        text = open(path).read()
        for pdg in sorted(pdgs):
            text, nsub = re.subn(r'(?mi)^(DECAY\s+%d\s+)\S+' % pdg, r'\g<1>0.000000e+00', text)
            if nsub != 1:
                raise MadGraph5Error('MadVfold: no width for PDG id %d in %s' % (pdg, path))
        open(path, 'w').write(text)
