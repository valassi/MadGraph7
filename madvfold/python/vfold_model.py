################################################################################
#
# Copyright (C) 2026 CERN.
# Licensed under the GNU Lesser General Public License (version 3 or later).
# Created by A. Valassi (Nov 2026) for project MadVfold (arXiv:2609.23500).
#
# MadVfold: vfold extensions of the Fortran model export (Source/MODEL), i.e.
# of export_v4.UFO_model_to_mg4 (step 16s). Imported only by 'output DIR
# --vfold', whose convert_model hook in export_fks.py replaces the class
# UFO_model_to_mg4 of export_v4.py by VfoldUFO_model_to_mg4 while the stock
# convert_model writes Source/MODEL (see vfold_codegen.use_vfold_model_class).
# VfoldUFO_model_to_mg4 behaves exactly as the stock class unless the
# 'vfold' option is set.
#
# The methods overloaded here call the stock ones first and then add to, or
# patch, the files that they have written: they never copy stock code, and
# each patch asserts that its anchor is found exactly once, so that a change
# of the stock code fails loudly at 'output' time.
#
################################################################################
"""MadVfold extensions of the Fortran model export (Source/MODEL)"""

import os
import re

import madgraph.iolibs.export_v4 as export_v4

pjoin = os.path.join

# The stock class (export_v4.UFO_model_to_mg4 may later be replaced by the
# vfold class, see vfold_codegen.use_vfold_model_class)
StockUFO_model_to_mg4 = export_v4.UFO_model_to_mg4


class VfoldUFO_model_to_mg4(StockUFO_model_to_mg4):
    """UFO_model_to_mg4 with the MadVfold alphaS memo (step 16s).

    UPDATE_AS_PARAM (couplings.f) recomputes the alpha_S dependent model
    parameters and couplings at each call, but many consecutive calls have
    the same alpha_S and scale (e.g. the folds of one kpoint, the Born and
    the counterterms of one phase space point). The memo (vfold_asmemo.f)
    keeps the results of the last calls in a few slots, keyed on (G, MU_R,
    UPDATELOOP): on a hit, UPDATE_AS_PARAM restores them and returns."""

    # Number of memo slots
    vfold_asmemo_nslot = 4

    def vfold_asmemo_supported(self):
        """The memo key (G, MU_R, UPDATELOOP) is complete only for models
        without running parameters (no extra scale) and without the LO
        vector API (no VECID argument)"""
        return not self.vector_size and not self.model['running_elements']

    def create_couplings_main(self, nb_def_by_file=25):
        """Write couplings.f (stock), then add the memo calls to
        UPDATE_AS_PARAM and write vfold_asmemo.f"""
        super(VfoldUFO_model_to_mg4, self).create_couplings_main(nb_def_by_file)
        if not self.opt.get('vfold'):
            return
        if self.vfold_asmemo_supported():
            self.vfold_patch_update_as_param()
        self.vfold_write_asmemo()

    def create_makeinc(self):
        """Write makeinc.inc (stock), then add vfold_asmemo.o"""
        super(VfoldUFO_model_to_mg4, self).create_makeinc()
        if not self.opt.get('vfold'):
            return
        path = pjoin(self.dir_path, 'makeinc.inc')
        text = open(path).read()
        assert text.count('MODEL = ') == 1, 'MadVfold: no unique MODEL list in makeinc.inc'
        open(path, 'w').write(text.replace('MODEL = ', 'MODEL = vfold_asmemo.o ', 1))

    def vfold_patch_update_as_param(self):
        """In couplings.f, look up the memo after the declarations of
        UPDATE_AS_PARAM, and store into it before its RETURN"""
        path = pjoin(self.dir_path, 'couplings.f')
        text = open(path).read()
        start = '      SUBROUTINE UPDATE_AS_PARAM()\n'
        assert text.count(start) == 1, 'MadVfold: no unique UPDATE_AS_PARAM in couplings.f'
        i = text.index(start)
        end = text.index('\n      END\n', i)
        body = text[i:end]
        decl = "      INCLUDE 'coupl.inc'\n"
        ret = '      RETURN'
        assert body.count(decl) == 1, 'MadVfold: no unique coupl.inc in UPDATE_AS_PARAM'
        assert body.count(ret) == 1 and body.rstrip().endswith(ret), \
            'MadVfold: UPDATE_AS_PARAM must have a single RETURN at its end'
        body = body.replace(decl, decl + \
"""C     MadVfold (step 16s): alphaS memo (see vfold_asmemo.f)
      LOGICAL VFOLD_ASMEMO_FIND
      EXTERNAL VFOLD_ASMEMO_FIND
      IF (VFOLD_ASMEMO_FIND()) RETURN
""")
        j = body.rindex(ret)
        body = body[:j] + '      CALL VFOLD_ASMEMO_STORE()\n' + body[j:]
        open(path, 'w').write(text[:i] + body + text[end:])

    @staticmethod
    def vfold_read_commons(path, wanted):
        """Variables of the commons of a fixed-form include file, as
        {common: [(name, type), ...]}, where type is 'R' or 'C' and arrays
        such as GAL(2) are expanded element by element"""
        lines = []
        for line in open(path).read().split('\n'):
            if line[:1] in 'cC!*':
                continue
            if len(line) > 5 and line[5] not in ' 0' and lines:
                lines[-1] += line[6:]
            else:
                lines.append(line)
        types, dims, commons = {}, {}, {}
        for line in lines:
            m = re.match(r'\s*(DOUBLE\s+PRECISION|DOUBLE\s+COMPLEX)\s*(.*)', line, re.I)
            if m:
                tp = 'C' if 'COMPLEX' in m.group(1).upper() else 'R'
                decl = m.group(2).split('::')[-1]  # e.g. 'DOUBLE COMPLEX, TARGET :: GC_4, ...'
                for v in re.findall(r'(\w+)(?:\s*\((\w+)\))?', decl):
                    types[v[0].upper()] = tp
                    if v[1]:
                        dims[v[0].upper()] = v[1]
            m = re.match(r'\s*COMMON\s*/\s*(\w+)\s*/\s*(.*)', line, re.I)
            if m:
                commons[m.group(1).upper()] = [v.strip().upper() for v in m.group(2).split(',') if v.strip()]
        out = {}
        for common, names in commons.items():
            if common not in wanted:
                continue
            out[common] = []
            for name in names:
                assert name in types, 'MadVfold: no type for %s in %s' % (name, path)
                if name in dims:
                    assert dims[name].isdigit(), 'MadVfold: unsupported dimension of %s in %s' % (name, path)
                    out[common] += [('%s(%d)' % (name, k), types[name]) for k in range(1, int(dims[name]) + 1)]
                else:
                    out[common].append((name, types[name]))
        return out

    def vfold_asmemo_variables(self):
        """The variables restored by the memo, as [(name, type), ...]: those
        that UPDATE_AS_PARAM assigns, i.e. AS and the alpha_S dependent
        parameters (params_dep, intparam_definition.inc), the alpha_S
        dependent couplings (coups_dep, COUP<n> of the dependent couplings)
        and GAL. Their types are read from the commons that hold them, those
        of the parameters (PARAMS_R, PARAMS_C) and of the couplings
        (COUPLINGS, WEAK): a variable that is not found there is an error
        (the key G, MU_R is in the commons STRONG, RSCALE)"""
        wanted = ['PARAMS_R', 'PARAMS_C', 'COUPLINGS', 'WEAK']
        commons = self.vfold_read_commons(pjoin(self.dir_path, 'input.inc'), wanted)
        commons.update(self.vfold_read_commons(pjoin(self.dir_path, 'coupl.inc'), wanted))
        types = dict(v for common in wanted for v in commons.get(common, []))
        names = ['AS'] + \
            [p.name.upper() for p in self.params_dep if self.check_needed_param(p.name)] + \
            [c.name.upper() for c in self.coups_dep] + ['GAL(1)', 'GAL(2)']
        out = []
        for name in names:
            assert name in types, 'MadVfold: %s is not in the commons %s' % (name, wanted)
            if (name, types[name]) not in out:
                out.append((name, types[name]))
        return out

    @staticmethod
    def vfold_fortran_lines(lines):
        """Fixed-form lines from statements, split at 72 columns"""
        out = []
        for line in lines:
            line = '      ' + line
            while len(line) > 72:
                out.append(line[:72])
                line = '     $ ' + line[72:]
            out.append(line)
        return '\n'.join(out)

    def vfold_write_asmemo(self):
        """Write vfold_asmemo.f (a stub if the memo is not supported)"""
        fsock = self.open('vfold_asmemo.f', comment='C')
        if not self.vfold_asmemo_supported():
            fsock.write(VFOLD_ASMEMO_STUB)
            fsock.close()
            return
        variables = self.vfold_asmemo_variables()
        real = [name for name, tp in variables if tp == 'R']
        cplx = [name for name, tp in variables if tp == 'C']
        save = ['VFAS_R(%d,VFAS_K) = %s' % (n + 1, v) for n, v in enumerate(real)] + \
               ['VFAS_C(%d,VFAS_K) = %s' % (n + 1, v) for n, v in enumerate(cplx)]
        rest = ['%s = VFAS_R(%d,VFAS_K)' % (v, n + 1) for n, v in enumerate(real)] + \
               ['%s = VFAS_C(%d,VFAS_K)' % (v, n + 1) for n, v in enumerate(cplx)]
        common = VFOLD_ASMEMO_COMMON % {'nslot': self.vfold_asmemo_nslot,
                                        'nr': max(1, len(real)), 'nc': max(1, len(cplx))}
        fsock.write(VFOLD_ASMEMO_CODE % {
            'common': common, 'nvar': len(real) + len(cplx),
            'nreal': len(real), 'ncplx': len(cplx),
            'save': self.vfold_fortran_lines(save),
            'restore': self.vfold_fortran_lines(['  ' + r for r in rest])})
        fsock.close()


VFOLD_ASMEMO_COMMON = """      INTEGER VFAS_NSLOT, VFAS_NR, VFAS_NC
      PARAMETER (VFAS_NSLOT=%(nslot)d, VFAS_NR=%(nr)d, VFAS_NC=%(nc)d)
      DOUBLE PRECISION VFAS_R(VFAS_NR,VFAS_NSLOT)
      DOUBLE COMPLEX VFAS_C(VFAS_NC,VFAS_NSLOT)
      DOUBLE PRECISION VFAS_G(VFAS_NSLOT), VFAS_MUR(VFAS_NSLOT)
      LOGICAL VFAS_UL(VFAS_NSLOT), VFAS_OK(VFAS_NSLOT)
      INTEGER VFAS_NEXT, VFAS_ON
      COMMON /VFOLD_ASMEMO/ VFAS_R, VFAS_C, VFAS_G, VFAS_MUR, VFAS_UL,
     $ VFAS_OK, VFAS_NEXT, VFAS_ON
      INTEGER*8 VFAS_NHIT, VFAS_NMISS
      COMMON /VFOLD_ASMEMO_STATS/ VFAS_NHIT, VFAS_NMISS
      LOGICAL UPDATELOOP
      COMMON /TO_UPDATELOOP/ UPDATELOOP
"""

VFOLD_ASMEMO_CODE = """C     MadVfold (step 16s): memo of UPDATE_AS_PARAM (see couplings.f),
C     written by madvfold/python/vfold_model.py.
C     The last VFAS_NSLOT calls are kept in slots keyed on (G, MU_R,
C     UPDATELOOP): on a hit, VFOLD_ASMEMO_FIND restores the %(nvar)d variables
C     that UPDATE_AS_PARAM assigns (%(nreal)d real, %(ncplx)d complex)
C     and UPDATE_AS_PARAM returns; on a miss, UPDATE_AS_PARAM computes them
C     and VFOLD_ASMEMO_STORE stores them into the oldest slot.
C     Without UPDATELOOP, UPDATE_AS_PARAM keeps the loop-only parameters of
C     the last call with UPDATELOOP (and computes the couplings from them):
C     a call with UPDATELOOP therefore invalidates the slots without it.
C     The memo is off unless VFOLD_ASMEMO_SETON(1) is called (vfold_mode.f90
C     setup_av_asmemo, in modes F2, F and C). It assumes that the other model
C     parameters (param_card) do not change after the first call.

      SUBROUTINE VFOLD_ASMEMO_SETON(ION)
      IMPLICIT NONE
      INTEGER ION
%(common)s
      INTEGER VFAS_K
      VFAS_ON = ION
      DO VFAS_K = 1, VFAS_NSLOT
        VFAS_OK(VFAS_K) = .FALSE.
      ENDDO
      VFAS_NEXT = 1
      WRITE(*,*) 'AV: vfold_asmemo=', VFAS_ON, ' slots=', VFAS_NSLOT,
     $ ' variables=', %(nvar)d
      RETURN
      END

      LOGICAL FUNCTION VFOLD_ASMEMO_FIND()
      IMPLICIT NONE
%(common)s
      INCLUDE 'input.inc'
      INCLUDE 'coupl.inc'
      INTEGER VFAS_K
      DATA VFAS_ON, VFAS_NHIT, VFAS_NMISS /0, 0, 0/
      VFOLD_ASMEMO_FIND = .FALSE.
      IF (VFAS_ON.NE.1) RETURN
      IF (UPDATELOOP) THEN
        DO VFAS_K = 1, VFAS_NSLOT
          IF (.NOT.VFAS_UL(VFAS_K)) VFAS_OK(VFAS_K) = .FALSE.
        ENDDO
      ENDIF
      DO VFAS_K = 1, VFAS_NSLOT
        IF (VFAS_OK(VFAS_K) .AND. VFAS_G(VFAS_K).EQ.G .AND.
     $   VFAS_MUR(VFAS_K).EQ.MU_R .AND.
     $   (VFAS_UL(VFAS_K).EQV.UPDATELOOP)) THEN
%(restore)s
          VFAS_NHIT = VFAS_NHIT + 1
          VFOLD_ASMEMO_FIND = .TRUE.
          RETURN
        ENDIF
      ENDDO
      VFAS_NMISS = VFAS_NMISS + 1
      RETURN
      END

      SUBROUTINE VFOLD_ASMEMO_STORE()
      IMPLICIT NONE
%(common)s
      INCLUDE 'input.inc'
      INCLUDE 'coupl.inc'
      INTEGER VFAS_K
      IF (VFAS_ON.NE.1) RETURN
      VFAS_K = VFAS_NEXT
      VFAS_NEXT = MOD(VFAS_NEXT, VFAS_NSLOT) + 1
      VFAS_OK(VFAS_K) = .TRUE.
      VFAS_G(VFAS_K) = G
      VFAS_MUR(VFAS_K) = MU_R
      VFAS_UL(VFAS_K) = UPDATELOOP
%(save)s
      RETURN
      END
"""

VFOLD_ASMEMO_STUB = """C     MadVfold (step 16s): no memo of UPDATE_AS_PARAM for this model (running
C     parameters or LO vector API: the key G, MU_R, UPDATELOOP is incomplete),
C     written by madvfold/python/vfold_model.py.

      SUBROUTINE VFOLD_ASMEMO_SETON(ION)
      IMPLICIT NONE
      INTEGER ION
      INTEGER*8 VFAS_NHIT, VFAS_NMISS
      COMMON /VFOLD_ASMEMO_STATS/ VFAS_NHIT, VFAS_NMISS
      DATA VFAS_NHIT, VFAS_NMISS /0, 0/
      IF (ION.NE.0) WRITE(*,*) 'AV: vfold_asmemo not supported',
     $ ' for this model (running parameters or vector API): off'
      WRITE(*,*) 'AV: vfold_asmemo=', 0
      RETURN
      END
"""
