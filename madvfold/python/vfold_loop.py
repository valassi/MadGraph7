################################################################################
#
# Copyright (C) 2026 CERN.
# Licensed under the GNU Lesser General Public License (version 3 or later).
# Created by A. Valassi (Dec 2026) for project MadVfold (arXiv:2609.23500).
#
# MadVfold: vfold extensions of the MadLoop output (the V0 directories of the
# virtual corrections), i.e. of the MadLoop exporters of loop_exporters.py
# (step 18x: these were hooks in loop_exporters.py in steps 18b to 18w).
# Imported only by 'output DIR --vfold', which makes the exporter an instance
# of a vfold subclass of its stock class (see use_vfold_loop_exporter in
# vfold_codegen.py), whose methods behave exactly as the stock ones unless
# the 'vfold' option is set.
#
# The methods overloaded here call the stock ones, and never copy stock code:
# - the MadLoop templates read by the stock method are replaced by their
#   vfold versions as they are read (each of them must be read the expected
#   number of times, so that a change of the stock code fails loudly);
# - the polynomial routines of the stock method are written by a vfold
#   subclass of q_polynomial.FortranPolynomialRoutines, and the text that
#   the stock method writes is patched (each anchor must be found once).
#
################################################################################
"""MadVfold extensions of the MadLoop output (the V0 directories)"""

import builtins
import contextlib
import io
import os

import madgraph.loop.loop_exporters as loop_exporters
import madgraph.various.q_polynomial as q_polynomial
from madgraph import MadGraph5Error

from madvfold.python import vfold_codegen

#===============================================================================
# The MadLoop templates
#===============================================================================

@contextlib.contextmanager
def vfold_templates(exporter, patches):
    """While the stock code of loop_exporters.py runs, return the vfold version
    of each MadLoop template of exporter.template_dir in patches, a dictionary
    {name: (function, nreads)}: the text of the template is replaced by
    function(text), and the template must be read nreads times (any number of
    times if nreads is None). Implemented by an 'open' in the namespace of
    loop_exporters.py, which hides the builtin one there and only there."""
    if 'open' in vars(loop_exporters):
        raise MadGraph5Error('MadVfold: loop_exporters.open is already defined')
    reads = dict((name, 0) for name in patches)
    def vfold_open(path, *args, **kwargs):
        name = os.path.basename(path) if isinstance(path, str) else None
        if name in patches and os.path.dirname(os.path.realpath(path)) == os.path.realpath(exporter.template_dir) \
           and not args and not kwargs:
            reads[name] += 1
            with builtins.open(path) as infile:
                return io.StringIO(patches[name][0](infile.read()))
        return builtins.open(path, *args, **kwargs)
    loop_exporters.open = vfold_open
    try:
        yield
    finally:
        del loop_exporters.open
    for name, (function, nreads) in patches.items():
        if nreads is not None and reads[name] != nreads:
            raise MadGraph5Error('MadVfold: %s read %d times by loop_exporters.py (expected %d)' % (name, reads[name], nreads))

def overlay_template(exporter, name):
    """The vfold version of a template of exporter.template_dir in the overlay
    trees (step 18b), as a function of the stock text"""
    relpath = os.path.join('madgraph', 'iolibs', 'template_files', os.path.basename(exporter.template_dir), name)
    return lambda text: vfold_codegen.overlay_text(exporter.opt, relpath, text)

#===============================================================================
# The polynomial routines
#===============================================================================

class VfoldFortranPolynomialRoutines(q_polynomial.FortranPolynomialRoutines):
    """The stock FortranPolynomialRoutines, whose double precision UPDATE_WL
    routines (mp_prefix '') call their SIMD version in mode VM (step 18g)"""
    vfold_opt = {} # the options of the exporter (set in write_polynomial_subroutines)

    def write_expanded_wl_updater(self, r_1, r_2):
        text = super(VfoldFortranPolynomialRoutines, self).write_expanded_wl_updater(r_1, r_2)
        if self.mp_prefix == '':
            text = vfold_codegen.madloop_updater(self.vfold_opt, text, r_1, r_2, 0)
        return text

    def write_compact_wl_updater(self, r_1, r_2, loop_over_vertex_coefs_first=True):
        text = super(VfoldFortranPolynomialRoutines, self).write_compact_wl_updater(r_1, r_2, loop_over_vertex_coefs_first)
        if self.mp_prefix == '' and loop_over_vertex_coefs_first:
            text = vfold_codegen.madloop_updater(self.vfold_opt, text, r_1, r_2, 1)
        return text

@contextlib.contextmanager
def vfold_polynomial_routines(opt):
    """While the stock code of loop_exporters.py runs, make it use
    VfoldFortranPolynomialRoutines (as use_vfold_model_class in vfold_codegen.py)"""
    if q_polynomial.FortranPolynomialRoutines is not StockFortranPolynomialRoutines:
        raise MadGraph5Error('MadVfold: q_polynomial.FortranPolynomialRoutines is already replaced')
    VfoldFortranPolynomialRoutines.vfold_opt = opt
    q_polynomial.FortranPolynomialRoutines = VfoldFortranPolynomialRoutines
    try:
        yield
    finally:
        q_polynomial.FortranPolynomialRoutines = StockFortranPolynomialRoutines
        VfoldFortranPolynomialRoutines.vfold_opt = {}

StockFortranPolynomialRoutines = q_polynomial.FortranPolynomialRoutines

class VfoldCreateCoefsWriter(object):
    """A proxy of the writer of polynomial.f, which patches the double
    precision CREATE_LOOP_COEFS (step 18j) in the text written by the stock
    write_polynomial_subroutines: this is the first routine of the one text
    that contains CREATE_LOOP_COEFS, so that madloop_create_coefs patches the
    same lines as if it was given the double precision routine alone"""
    def __init__(self, writer, opt):
        self.vfold_writer = writer
        self.vfold_opt = opt
        self.vfold_npatched = 0

    def writelines(self, lines, *args, **kwargs):
        if isinstance(lines, str) and 'CREATE_LOOP_COEFS' in lines:
            lines = vfold_codegen.madloop_create_coefs(self.vfold_opt, lines)
            self.vfold_npatched += 1
        return self.vfold_writer.writelines(lines, *args, **kwargs)

    def __getattr__(self, name):
        return getattr(self.vfold_writer, name)

#===============================================================================
# The vfold MadLoop exporters
#===============================================================================

class VfoldLoopExporterMixin(object):
    """The vfold methods of the MadLoop exporters (before the stock class in
    the MRO): they behave exactly as the stock ones unless 'vfold' is set"""

    def write_CT_interface(self, writer, matrix_element, *args, **kwargs):
        """CT_interface.f: the vfold CT_interface.inc (step 18b) and the timer
        of the reduction library in helas_loop_amplitude.inc (step 18s)"""
        stock = super(VfoldLoopExporterMixin, self).write_CT_interface
        if not self.opt.get('vfold'):
            return stock(writer, matrix_element, *args, **kwargs)
        patches = {'CT_interface.inc': (overlay_template(self, 'CT_interface.inc'), 1),
                   'helas_loop_amplitude.inc': (lambda text: vfold_codegen.madloop_loop_amplitude(self.opt, text), None)}
        with vfold_templates(self, patches):
            return stock(writer, matrix_element, *args, **kwargs)

    def write_COLLIER_interface(self, writer, matrix_element, *args, **kwargs):
        """COLLIER_interface.f: clear the COLLIER cache only if needed (step 18k)"""
        stock = super(VfoldLoopExporterMixin, self).write_COLLIER_interface
        if not self.opt.get('vfold'):
            return stock(writer, matrix_element, *args, **kwargs)
        patches = {'COLLIER_interface.inc': (lambda text: vfold_codegen.madloop_collier_interface(self.opt, text), 1)}
        with vfold_templates(self, patches):
            return stock(writer, matrix_element, *args, **kwargs)

    def write_polynomial_subroutines(self, writer, matrix_element, *args, **kwargs):
        """polynomial.f: the SIMD kernels of UPDATE_WL (step 18g) and the SIMD
        color algebra of CREATE_LOOP_COEFS (step 18j)"""
        stock = super(VfoldLoopExporterMixin, self).write_polynomial_subroutines
        if not self.opt.get('vfold'):
            return stock(writer, matrix_element, *args, **kwargs)
        proxy = VfoldCreateCoefsWriter(writer, self.opt)
        with vfold_polynomial_routines(self.opt):
            result = stock(proxy, matrix_element, *args, **kwargs)
        if proxy.vfold_npatched != 1:
            raise MadGraph5Error('MadVfold: CREATE_LOOP_COEFS written %d times by write_polynomial_subroutines (expected 1)' % proxy.vfold_npatched)
        return result

    def write_loopmatrix(self, writer, matrix_element, *args, **kwargs):
        """loop_matrix.f: the vfold loop_matrix_standalone.inc (step 18b)"""
        stock = super(VfoldLoopExporterMixin, self).write_loopmatrix
        if not self.opt.get('vfold'):
            return stock(writer, matrix_element, *args, **kwargs)
        patches = {'loop_matrix_standalone.inc': (overlay_template(self, 'loop_matrix_standalone.inc'), 1)}
        with vfold_templates(self, patches):
            return stock(writer, matrix_element, *args, **kwargs)

_vfold_classes = {}

def vfold_class(cls):
    """The vfold subclass of a MadLoop exporter class (created once, and kept in
    this module under its name, e.g. VfoldProcessOptimizedExporterFortranFKS)"""
    if cls not in _vfold_classes:
        name = 'Vfold' + cls.__name__
        if name in globals():
            raise MadGraph5Error('MadVfold: %s is already defined' % name)
        vcls = type(name, (VfoldLoopExporterMixin, cls), {'__module__': __name__})
        globals()[name] = vcls
        _vfold_classes[cls] = vcls
    return _vfold_classes[cls]
