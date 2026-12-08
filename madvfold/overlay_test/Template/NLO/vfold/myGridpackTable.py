#!/usr/bin/env python3
# Copyright (C) 2026 CERN.
# Licensed under the GNU Lesser General Public License (version 3 or later).
# Created by A. Valassi (Nov 2026) for project MadVfold (arXiv:2609.23500).

"""Timing tables and LHE comparison for runs of a MadVfold gridpack in several modes.

Usage:
    vfold/myGridpackTable.py [-g GROUPING] [-f FORMAT] [--no-lhe] RUNDIR1 [RUNDIR2 ...]

Example:
    madvfold/overlay_test/Template/NLO/vfold/myGridpackTable.py \\
        madvfold/DEV/LOCALCLAUDE/gridpacks/pptt_F0/F1 madvfold/DEV/LOCALCLAUDE/gridpacks/pptt_F0/Cavx2

Each RUNDIR is the Events/run_xx output of one run of vfold/runGridpack.sh
(step 16c, e.g. as moved to <outdir>/<mode> by madvfold/DEV/testGridpack.sh):
GRIDPACKLOG.txt (or LOG.txt), jobtimes.txt, P*/GF*/log_MINT2.txt, events.lhe[.gz].
The columns are named after their mode (and backend), e.g. F1 and C/avx2; the
first column is the reference for the ratios and the LHE comparison.

Four tables are printed:
    1. ORCHESTRATION: the wall time of bin/generate_events -o, split into the
       time before the first MINT2 job starts (MG5aMC python: job setup), the
       span of the MINT2 jobs (from the first start to the last end), and the
       time after the last job ends (MG5aMC python: collection of the results,
       unweighting and LHE writing, but also the latency with which MG5aMC
       notices that the last job has ended: madgraph/various/cluster.py
       MultiCore.wait falls back from waiting on a lock to polling with a
       sleep growing by 2 s per poll, up to 180 s, if no job ends within 300 s,
       i.e. it may notice a long job's end up to ~2*sqrt(T) s late after T s
       of polling); the sum over jobs of their wall time (from
       the ajob script: the birth and modification times of each channel's
       log.txt), of their Fortran 'Total' timer and of the difference (process
       startup outside the Fortran timers); and the occupancy of the cores
       during the span, i.e. sum of job wall times / (ncores x span).
    2. FORTRAN TIMERS: the 'Time spent in' timers summed over all channels, in
       the rows of vfold/myTimingTable.py (not rescaled: all columns generate
       the same number of events, which is what a production run pays for).
       NB: F0/F1 use getrusage (process CPU time), the other modes wall time.
       For single-core runs (-j 1), a WALL row and the time outside the Fortran
       timers (job start/exit, gaps between jobs, python before/after the jobs)
       are added, so that the rows add up to the wall time of generate_events -o;
       with -j N (N>1), they add up to the sum of the job wall times.
    3. PER CHANNEL: the Fortran Total and the number of events of each channel.
    4. LHE: the cross section and events in each events.lhe and an event-by-event
       comparison to the F1 column if there is one, else to the first column (the
       MINT2 order of the events is only kept with ENV_VFOLDTEST_NOSHUFFLE=1).

With -f tex1 or -f tex2, only the FORTRAN TIMERS table is printed, as a LaTeX
tabular with 1 or 2 decimals (the LHE files are not read): the rows outside the
Fortran timers are summed into a single row. As for vfold/myTimingTable.py, the
column width \tmtwidth must be defined in the main tex file.
"""

import argparse
import glob
import gzip
import math
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import myTimingTable as mtt  # noqa: E402


#----------------------------------------------------------------------------
# Reading
#----------------------------------------------------------------------------

def _readlog(rundir):
    for name in ('GRIDPACKLOG.txt', 'LOG.txt'):
        path = os.path.join(rundir, name)
        if os.path.isfile(path):
            return path, open(path, errors='replace').read()
    sys.exit('ERROR! no GRIDPACKLOG.txt or LOG.txt in %s' % rundir)


def read_run(rundir):
    """One run of vfold/runGridpack.sh: everything needed for the four tables."""
    logpath, text = _readlog(rundir)
    d = mtt.read_mode(rundir)
    if d is None:
        sys.exit('ERROR! no P*/GF*/log_MINT2.txt in %s' % rundir)
    env = mtt.read_env(logpath)
    d['env'] = env
    g = lambda key, default=None: (re.search(r'^%s=(.*)$' % key, text, re.M) or [None, default])[1]
    nevents = g('GRIDPACK_NEVENTS')
    # Header values for mtt.build_table (myLaunch.sh writes them as ENV_VFOLDTEST_*)
    if nevents:
        env.setdefault('ENV_VFOLDTEST_NEVENTS', nevents)
    m = re.search(r'^CREATION: folding:\s*(\S+)', text, re.M)
    if m:
        env.setdefault('ENV_VFOLDTEST_FOLDING', m.group(1))
    d['ncores'] = int(g('GRIDPACK_NCORES', '0') or 0)
    d['start'] = int(g('START_NS', '0')) / 1e9
    d['end'] = int(g('END_NS', '0')) / 1e9
    m = re.search(r'Total cross section:\s*([-0-9.Ee+]+)\s*\+-\s*([-0-9.Ee+]+)\s*pb', text)
    d['xsec'] = (float(m.group(1)), float(m.group(2))) if m else None
    m = re.search(r'^CREATION: mode:\s*(\S+)', text, re.M)
    d['created'] = m.group(1) if m else '?'
    # MINT2 jobs: channel -> (start, end) in seconds since the epoch
    jobs = {}
    jt = os.path.join(rundir, 'jobtimes.txt')
    if os.path.isfile(jt):
        for line in open(jt):
            if line.startswith('#') or not line.strip():
                continue
            ch, s, e = line.split()
            jobs[ch] = (int(s) / 1e9 if int(s) > 0 else None, int(e) / 1e9)
    d['jobs'] = jobs
    # Per channel: Fortran timers and events
    d['channels'] = {}
    for log in sorted(glob.glob(os.path.join(rundir, 'P*', 'GF*', 'log_MINT2.txt'))):
        ch = os.path.relpath(os.path.dirname(log), rundir)
        t, o, c = mtt.read_channel_log(log)
        d['channels'][ch] = {'total': t.get('Total', 0.0),
                             'events': c['ev_novi'] + c['ev_virt'] + c['ev_born']}
    # Column name, as in mtt.read_step for a single run directory
    mode = env.get('ENV_VFOLD_ME_MODE') or os.path.basename(rundir)
    backend = env.get('ENV_VFOLD_CUDACPP_BACKEND')
    d['name'] = mode + ('/' + backend if mode == 'C' and backend else '')
    if mode == 'C' and backend == 'cuda':  # e.g. C/cuda512 (vecsize scans)
        d['name'] += env.get('ENV_VFOLD_VECSIZE_USED', '')
    if mode != 'C' and env.get('ENV_VFOLD_MG7BORNNOOPT') == '1':  # e.g. F1u (step 16w)
        d['name'] += 'u'
    # Step 18t: the MadLoop SIMD backend really used, from the first 'MadLoop SIMD kernels' line of the
    # channel logs. Before step 18t that line has no '(from ...)' and its backend 512y was the avx2 kernels
    # (an alias, removed in step 18t, where only avx2 and 512z are supported): it is labelled avx2.
    d['ml_backend'] = None
    for log in sorted(glob.glob(os.path.join(rundir, 'P*', 'GF*', 'log_MINT2.txt'))):
        m = re.search(r'^MadVfold: MadLoop SIMD kernels, backend (\S+)( \(from )?', open(log, errors='replace').read(), re.M)
        if m:
            d['ml_backend'] = 'avx2' if (m.group(1) == '512y' and not m.group(2)) else m.group(1)
            d['ml_alias'] = d['ml_backend'] != m.group(1)
            break
    d['lhe'] = None
    for name in ('events.lhe.gz', 'events.lhe'):
        if os.path.isfile(os.path.join(rundir, name)):
            d['lhe'] = os.path.join(rundir, name)
            break
    return d


def read_lhe(path):
    """XSECUP/XERRUP sums from <init>, and per event: (ids, weight, momenta)."""
    opener = gzip.open if path.endswith('.gz') else open
    xsec, xerr2, events = 0.0, 0.0, []
    with opener(path, 'rt', errors='replace') as f:
        state, lines = None, []
        for line in f:
            s = line.strip()
            if s.startswith('<init'):
                state, lines = 'init', []
            elif s.startswith('</init'):
                for l in lines[1:]:
                    w = l.split()
                    if len(w) >= 4:
                        xsec += float(w[0]); xerr2 += float(w[1]) ** 2
                state = None
            elif s.startswith('<event'):
                state, lines = 'event', []
            elif s.startswith('</event') or (state == 'event' and s.startswith('<')):
                if state == 'event' and lines:
                    head = lines[0].split()
                    nup = int(head[0])
                    parts = [l.split() for l in lines[1:1 + nup]]
                    ids = tuple(int(p[0]) for p in parts)
                    mom = [tuple(float(x) for x in p[6:10]) for p in parts]
                    events.append((ids, float(head[2]), mom))
                state = None if s.startswith('</event') else 'skip'
            elif state in ('init', 'event'):
                if s and not s.startswith('#'):
                    lines.append(s)
    return xsec, math.sqrt(xerr2), events


#----------------------------------------------------------------------------
# Tables
#----------------------------------------------------------------------------

def _table(title, columns, rows, fmt='%10.3f', notes=()):
    llen = max([len('mode')] + [len(r[0]) for r in rows])
    w = max([10] + [len(c) for c in columns])
    out = ['', '### ' + title] + ['- ' + n for n in notes]
    hline = '|-%s-|' % ('-' * llen) + ('-%s-|' % ('-' * w)) * len(columns)
    out += [hline, '| %s |' % 'mode'.ljust(llen) + ''.join(' %s |' % c.rjust(w) for c in columns), hline]
    for label, values in rows:
        cells = []
        for v in values:
            if v is None:
                cells.append('-'.rjust(w))
            elif isinstance(v, str):
                cells.append(v.rjust(w))
            elif isinstance(v, int):
                cells.append(('%d' % v).rjust(w))
            else:
                cells.append((fmt % v).rjust(w))
        out.append('| %s |' % label.ljust(llen) + ''.join(' %s |' % c for c in cells))
    out.append(hline)
    return '\n'.join(out) + '\n'


def orchestration_table(runs):
    cols = [r['name'] for r in runs]
    rows = {k: [] for k in ('wall', 'pre', 'span', 'post', 'jobwall', 'fortran', 'startup', 'ncores', 'occupancy',
                            'outside', 'speedup')}
    for r in runs:
        wall = r['end'] - r['start']
        starts = [s for s, e in r['jobs'].values() if s is not None]
        ends = [e for s, e in r['jobs'].values()]
        jobwall = sum(e - s for s, e in r['jobs'].values() if s is not None) if starts else None
        fortran = sum(c['total'] for c in r['channels'].values())
        if starts and ends:
            first, last = min(starts), max(ends)
            span = last - first
            pre, post = first - r['start'], r['end'] - last
        else:
            span = pre = post = None
        rows['wall'].append(wall)
        rows['pre'].append(pre)
        rows['span'].append(span)
        rows['post'].append(post)
        rows['jobwall'].append(jobwall)
        rows['fortran'].append(fortran)
        rows['startup'].append(jobwall - fortran if jobwall is not None else None)
        rows['ncores'].append(r['ncores'])
        rows['occupancy'].append(jobwall / (r['ncores'] * span) if (jobwall and span and r['ncores']) else None)
        rows['outside'].append((wall - span) / wall if (span is not None and wall) else None)
    ref = rows['wall'][0]
    rows['speedup'] = [ref / w if w else None for w in rows['wall']]
    table = [('Wall (generate_events -o)', rows['wall']),
             ('  before first job (python)', rows['pre']),
             ('  MINT2 jobs span', rows['span']),
             ('  after last job (python+polling)', rows['post']),
             ('Sum of job wall times', rows['jobwall']),
             ('  Fortran Total timers', rows['fortran']),
             ('  outside Fortran timers', rows['startup']),
             ('ncores', rows['ncores']),
             ('Core occupancy in span', rows['occupancy']),
             ('Fraction outside jobs', rows['outside']),
             ('Speedup (wall) vs %s' % cols[0], rows['speedup'])]
    nev = [r['env'].get('ENV_VFOLDTEST_NEVENTS', '?') for r in runs]
    notes = ['times in seconds; gridpack created in mode %s; NEVENTS=%s' % (runs[0]['created'], '/'.join(sorted(set(nev)))),
             'job wall times from the ajob script (birth and modification times of each channel log.txt)',
             'F0/F1 Fortran timers use getrusage (process CPU time), the other modes clock_gettime (wall time)']
    return _table('ORCHESTRATION (bash/python of MG5aMC vs MINT2 jobs)', cols, table, notes=notes)


def fortran_table(runs, grouping, fmt='txt', branch=None, step=None):
    isTex = fmt != 'txt'
    data = {}
    for r in runs:
        # Column names as in the vecsize scans of vfold/myTimingTable.py (e.g. C/cuda#512):
        # the column is named C/cuda and its vecsize is in the cudacpp_vecsize row (narrower)
        name = re.sub(r'^(C/cuda)(\d+)$', r'\1#\2', r['name'])
        while name in data:
            name += "'"
        data[name] = r
    table = mtt.build_table(data, 'gridpack', grouping, rescale=False, isTex=isTex)
    # Step 18r: as in the tex tables of vfold/myTimingTable.py --branch (e.g. those of eebbbb), the code
    # branch of the runs first in the title (underlined in tex), and the step of the code before 'gridpack'
    # (e.g. '\underline{vfold7cg} | pp_ttxjj | step18q | gridpack | NEVENTS=1000 | ...' in tex)
    if step:
        table['title'] = step + ' | ' + table['title']
    table['branch'] = branch
    # Step 18q: two header rows for the virtuals (from ENV_VFOLD_VIRT_MODE and the vninja/MadLoop variables
    # of the run log), if any run sets them: 'virtuals' (VS scalar, VN SIMD Ninja, VM SIMD Ninja and MadLoop,
    # '+sym' with the symmetric Ninja integral cache ENV_VFOLD_VNINJA_MICACHE=sym) and 'virt_backend' (the
    # SIMD backend of vninja, or vninja/MadLoop if they differ; '-' in VS). The virtuals of the Fortran
    # modes are always scalar (VS). Primes added to make the column names unique are then removed.
    if any('ENV_VFOLD_VIRT_MODE' in r['env'] for r in data.values()):
        virts, vbknds = [], []
        for name, r in data.items():
            e = r['env']
            vm = e.get('ENV_VFOLD_VIRT_MODE', 'VS') if name.startswith('C/') else 'VS'
            # Step 18r: the MadLoop SIMD kernels without vninja (VS or VB with ENV_VFOLD_MADLOOP_SIMD=1) are 'VL',
            # and with vninja (VN with ENV_VFOLD_MADLOOP_SIMD=1) they are the same as VM
            # Step 18w: VL is now ENV_VFOLD_VIRT_MODE=VL (ENV_VFOLD_MADLOOP_SIMD=1 still read from old logs)
            mlsimd = name.startswith('C/') and e.get('ENV_VFOLD_MADLOOP_SIMD') == '1'
            if vm == 'VL' or (vm in ('VS', 'VB') and mlsimd):
                virts.append('VL')
                vbknds.append(r.get('ml_backend') or e.get('ENV_VFOLD_MADLOOP_BACKEND') or e.get('ENV_VFOLD_CUDACPP_BACKEND', '?')); continue
            if vm == 'VN' and mlsimd:
                vm = 'VM'
            if vm == 'VS':
                virts.append('VS'); vbknds.append('-'); continue
            virts.append(vm + ('+sym' if e.get('ENV_VFOLD_VNINJA_MICACHE') == 'sym' else ''))
            nb = e.get('ENV_VFOLD_VNINJA_BACKEND', '?')
            mb = (r.get('ml_backend') or e.get('ENV_VFOLD_MADLOOP_BACKEND') or e.get('ENV_VFOLD_CUDACPP_BACKEND', nb)) if vm == 'VM' else nb
            vbknds.append(nb if mb == nb else nb + '/' + mb)
        table['headrows'] += [('virtuals', virts), ('virt_backend', vbknds)]
        table['colnames'] = [c.rstrip("'") for c in table['colnames']]
        if any(v != 'VS' for v in virts):
            table['subtitles'].append('virtuals: VS scalar, VN SIMD Ninja, VL SIMD MadLoop, VM SIMD Ninja and MadLoop'
                                      ' (+sym: symmetric Ninja integral cache); virt_backend: vninja[/MadLoop]')
        if any(r.get('ml_alias') for r in data.values()):
            table['subtitles'].append('MadLoop backend avx2: the MadLoop kernels of ENV_VFOLD_MADLOOP_BACKEND=512y'
                                      ' before step 18t (an alias of avx2)')
    # Say what the F1u column is (step 16w, as F1[u] in vfold/myTimingTable.py)
    if 'F1u' in data:
        table['subtitles'].append('F1u: F1 without two stock MadGraph7 optimizations (cache and %s'
                                  ' rescaling of Born amplitudes)' % ('$\\alpha\\sb{S}$' if isTex else 'alphaS'))
    # Step 16o: add the time outside the Fortran timers, so that the rows add up
    # to the wall time of generate_events -o (single-core runs: with -j N, N>1, the
    # jobs overlap and the rows add up to the sum of the job wall times instead)
    orch = [_orchestration(r) for r in runs]
    if all(o is not None for o in orch):
        single = all(r['ncores'] == 1 for r in runs)
        if single and isTex:
            # In tex, the last three rows outside the Fortran timers are summed into one
            top = ('WALL (generate_events -o)', [o['wall'] for o in orch])
            extra = [('Job start/exit', [o['jobwall'] - o['fortran'] for o in orch]),
                     ('Python before/after/between jobs',
                      [o['pre'] + (o['span'] - o['jobwall']) + o['post'] for o in orch])]
            table['subtitles'].append('single-core run: WALL TOTAL = FORTRAN TOTAL + Job start/exit'
                                      ' + Python outside jobs (before, between and after the jobs)')
        elif single:
            top = ('WALL (generate_events -o)', [o['wall'] for o in orch])
            extra = [('Job start/exit', [o['jobwall'] - o['fortran'] for o in orch]),
                     ('Gaps between jobs', [o['span'] - o['jobwall'] for o in orch]),
                     ('Python before first job', [o['pre'] for o in orch]),
                     ('Python after last job', [o['post'] for o in orch])]
            table['subtitles'].append('single-core run: WALL = TOTAL + Job start/exit + Gaps between jobs + Python'
                                      ' before first job + Python after last job')
        else:
            top = ('SUM OF JOB WALL TIMES', [o['jobwall'] for o in orch])
            extra = [('Job start/exit', [o['jobwall'] - o['fortran'] for o in orch])]
            table['subtitles'].append('multi-core run: SUM OF JOB WALL TIMES = TOTAL + Job start/exit'
                                      + (' (without the python before/after the jobs)' if isTex else
                                         ' (the python before/after the jobs is in the ORCHESTRATION table)'))
        if isTex and single:
            table['subtitles'].append('in the getrusage modes, Job start/exit also includes'
                                      ' the difference between wall and CPU time')
        else:
            table['subtitles'].append('Job start/exit: job wall time (ajob script) minus Fortran Total, summed over jobs;'
                                      ' in F0/F1 it also includes the difference between CPU and wall time')
        table['rows'] = [top] + table['rows'] + extra
    if isTex:
        # Step 17i: shorter row names in tex, with the Fortran timers indented under FORTRAN TOTAL
        extras = set(label for label, values in extra) if all(o is not None for o in orch) else set()
        texlabels = {'WALL (generate_events -o)': 'WALL TOTAL', 'TOTAL': 'FORTRAN TOTAL',
                     'Python before/after/between jobs': 'Python outside jobs'}
        table['rows'] = [(texlabels[label] if label in texlabels else
                          label if label in extras or label == 'SUM OF JOB WALL TIMES' else '- ' + label, values)
                         for label, values in table['rows']]
        # Step 17i: the process name (e.g. pp_ttxjj) instead of the list of P directories
        proc = _process_name(runs)
        table['title'] = proc + ' | ' + table['title']
        # Step 17i: how many channels were run (those with at least one event), out of all
        # the channels with MINT1 grids (from madvfold/test/grids/<proc>/folding_<f>, if found)
        nrun = sorted(set(len(r['channels']) for r in runs))
        sub = 'MINT2 jobs: %s channels run (those with at least one event)' % '/'.join(str(n) for n in nrun)
        fold = runs[0]['env'].get('ENV_VFOLDTEST_FOLDING', '').replace(',', '_')
        grids = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', '..',
                             'test', 'grids', proc, 'folding_' + fold)
        ntot = len(glob.glob(os.path.join(grids, 'P*', 'GF*', 'res_1.dat'))) if fold else 0
        if ntot > 0:
            sub += ' out of %d' % ntot
        table['subtitles'].append(sub)
        fnum = '%.1f' if fmt == 'tex1' else '%.2f'
        out = mtt.render_tex(table, fmt=fnum)
        # Step 17i: in tex1, numbers with six characters (e.g. 1234.5) touch each other in a column
        # of width \tmtwidth: use a cell 0.5em wider (\tmtcellw) in all rows of such columns only
        # Step 17j: and a cell 1.0em wider (\tmtcellww) in columns with seven characters (12345.6)
        maxlen = {}
        if fmt == 'tex1':
            for label, values in table['rows']:
                for j, v in enumerate(values):
                    if isinstance(v, (int, float)):
                        maxlen[j] = max(maxlen.get(j, 0), len(fnum % v))
        wide = {j: (r'\tmtcellww{' if n >= 7 else r'\tmtcellw{') for j, n in maxlen.items() if n >= 6}
        lines = out.split('\n')
        for i, line in enumerate(lines):
            if wide and line.startswith(r'\providecommand{\tmtcell}'):
                lines[i] = (line + '\n' + r'\providecommand{\tmtcellw}[1]{\makebox[\dimexpr\tmtwidth+0.5em\relax][r]{#1}}'
                            + '\n' + r'\providecommand{\tmtcellww}[1]{\makebox[\dimexpr\tmtwidth+1.0em\relax][r]{#1}}')
            elif wide and r'\tmtcell{' in line and not line.startswith('%'):
                cells = line.split(' & ')
                lines[i] = ' & '.join(c.replace(r'\tmtcell{', wide[j - 1]) if j - 1 in wide else c
                                      for j, c in enumerate(cells))
            # Step 17i: these subtitles are commented out (remove the '%' to include them)
            elif any(r'{\em ' + sub in line for sub in (r'ml\_reduction:', 'F1u:', 'single-core run:',
                                                         'in the getrusage modes')):
                lines[i] = '%' + line
        return '\n'.join(lines)
    return mtt.render_text(table, fmt='%.1f', prefix='FORTRAN TIMERS (summed over all channels)')


def _process_name(runs):
    """Process name as in the grids directories (e.g. 'generate p p > t t~ j j [QCD]' -> pp_ttxjj),
    from the banner of events.lhe.gz; the list of P directories if no banner is found (step 17i)"""
    for r in runs:
        lhe = os.path.join(r['dir'], 'events.lhe.gz')
        if not os.path.isfile(lhe):
            continue
        with gzip.open(lhe, 'rt', errors='replace') as f:
            for line in f:
                m = re.match(r'^\s*generate\s+([^\[#]*>[^\[#]*)', line)
                if m:
                    ini, fin = m.group(1).split('>', 1)
                    return (''.join(ini.split()) + '_' + ''.join(fin.split())).replace('~', 'x')
                if line.startswith('<event'):
                    break
    procs = sorted(set(os.path.dirname(ch) for r in runs for ch in r['channels']))
    return '+'.join(p.replace('P0_', '') for p in procs)


def _orchestration(r):
    """Wall, job span, time before/after the jobs, sum of job wall times and of Fortran Totals (None without jobtimes.txt)."""
    starts = [s for s, e in r['jobs'].values() if s is not None]
    ends = [e for s, e in r['jobs'].values()]
    if not starts or not ends or len(starts) != len(ends):
        return None
    first, last = min(starts), max(ends)
    return {'wall': r['end'] - r['start'], 'span': last - first, 'pre': first - r['start'], 'post': r['end'] - last,
            'jobwall': sum(e - s for s, e in r['jobs'].values()),
            'fortran': sum(c['total'] for c in r['channels'].values())}


def channel_table(runs):
    cols = [r['name'] for r in runs]
    chans = sorted(set(ch for r in runs for ch in r['channels']),
                   key=lambda c: [int(x) if x.isdigit() else x for x in re.split(r'(\d+)', c)])
    rows = []
    for ch in chans:
        rows.append((ch + ' Total', [r['channels'].get(ch, {}).get('total') for r in runs]))
    for ch in chans:
        rows.append((ch + ' events', [r['channels'].get(ch, {}).get('events') for r in runs]))
    for ch in chans:
        rows.append((ch + ' job wall', [(lambda j: j[1] - j[0] if j and j[0] is not None else None)(r['jobs'].get(ch))
                                        for r in runs]))
    return _table('PER CHANNEL (Fortran Total [s], events, job wall time [s])', cols, rows)


def lhe_table(runs):
    cols = [r['name'] for r in runs]
    lhes = []
    for r in runs:
        lhes.append(read_lhe(r['lhe']) if r['lhe'] else None)
    rows = [('xsec (MG5aMC summary) [pb]', [('%.4g+-%.2g' % r['xsec']) if r['xsec'] else None for r in runs]),
            ('xsec (LHE init) [pb]', [('%.4g+-%.2g' % (l[0], l[1])) if l else None for l in lhes]),
            ('events', [len(l[2]) if l else None for l in lhes]),
            ('negative weights [%]', [100.0 * sum(1 for e in l[2] if e[1] < 0) / len(l[2]) if l and l[2] else None
                                      for l in lhes]),
            # (MG5aMC NLO events have weights +-ABS cross section, i.e. their mean is the cross section)
            ('mean weight [pb]', [sum(e[1] for e in l[2]) / len(l[2]) if l and l[2] else None for l in lhes])]
    # Initial states (the first two particles): gg, q qbar (incl. qbar q), qg (incl. gq, qbar g, g qbar), other
    def itype(ids):
        a, b = ids[:2]
        if a == 21 and b == 21:
            return 'gg'
        if 21 in (a, b):
            return 'qg'
        if a * b < 0:
            return 'qqbar'
        return 'other'
    for it in ('gg', 'qqbar', 'qg', 'other'):
        counts = [sum(1 for e in l[2] if itype(e[0]) == it) if l else None for l in lhes]
        if any(counts):
            rows.append(('  events %s' % it, counts))
    # Event by event comparison to the reference column: F1 if present (F0 draws
    # different random numbers, so its events are not expected to be the same)
    iref = cols.index('F1') if 'F1' in cols else 0
    ref = lhes[iref]
    same, maxw, maxp, firstdiff = [], [], [], []
    for l in lhes:
        if not (ref and l):
            same.append(None); maxw.append(None); maxp.append(None); firstdiff.append(None)
            continue
        n, mw, mp, fd = 0, 0.0, 0.0, None
        for i, (a, b) in enumerate(zip(ref[2], l[2])):
            if a[0] != b[0]:
                if fd is None:
                    fd = i
                continue
            dw = abs(a[1] - b[1]) / max(abs(a[1]), abs(b[1]), 1e-300)
            dp = max(abs(x - y) / max(abs(pa[3]), 1e-300) for pa, pb in zip(a[2], b[2]) for x, y in zip(pa, pb))
            if dw > 1e-6 or dp > 1e-6:
                if fd is None:
                    fd = i
            else:
                n += 1
            mw, mp = max(mw, dw), max(mp, dp)
        same.append(n); maxw.append('%.1e' % mw); maxp.append('%.1e' % mp)
        firstdiff.append(fd if fd is not None else '-')
    rows += [('same as %s (1e-6)' % cols[iref], same),
             ('  max rel diff weight', maxw),
             ('  max rel diff momenta', maxp),
             ('  first different event', firstdiff)]
    return _table('LHE (events.lhe)', cols, rows, fmt='%10.4g',
                  notes=['event by event comparison to %s: same particles, weights and momenta within 1e-6' % cols[iref],
                         'with -o, the cross section is that of the MINT0/MINT1 grids (the same in all modes)'])


#----------------------------------------------------------------------------
# Main
#----------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('rundirs', nargs='+', help='run directories of vfold/runGridpack.sh (Events/run_xx)')
    ap.add_argument('-g', '--grouping', default='default', choices=sorted(mtt.GROUPINGS))
    ap.add_argument('-f', '--format', default='txt', choices=['txt', 'tex1', 'tex2'],
                    help='txt: all tables; tex1/tex2: only the FORTRAN TIMERS table in LaTeX (1/2 decimals)')
    ap.add_argument('--no-lhe', action='store_true', help='skip the LHE table')
    ap.add_argument('--branch', default=None,
                    help='code branch of the runs, e.g. vfold7cg: printed first in the title of the Fortran timers table')
    ap.add_argument('--step', default=None,
                    help='step of the code of the runs, e.g. step18q: printed before "gridpack" in that title')
    args = ap.parse_args()
    for opt, val in (('--branch', args.branch), ('--step', args.step)):
        if val is not None and not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9._-]*', val):
            sys.exit('ERROR! invalid %s (letters, digits, dots, dashes, underscores): %s' % (opt, val))
    runs = [read_run(d.rstrip('/')) for d in args.rundirs]
    if args.format != 'txt':
        sys.stdout.write(fortran_table(runs, args.grouping, args.format, args.branch, args.step))
        return
    procs = sorted(set(os.path.dirname(ch) for r in runs for ch in r['channels']))
    print('==================== %s ====================' % '+'.join(p.replace('P0_', '') for p in procs))
    print('runs: ' + ', '.join('%s=%s' % (r['name'], r['dir']) for r in runs))
    sys.stdout.write(orchestration_table(runs))
    sys.stdout.write(fortran_table(runs, args.grouping, branch=args.branch, step=args.step))
    sys.stdout.write(channel_table(runs))
    if not args.no_lhe:
        sys.stdout.write(lhe_table(runs))


if __name__ == '__main__':
    main()
