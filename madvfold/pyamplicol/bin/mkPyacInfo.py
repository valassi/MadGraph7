#!/usr/bin/env python3
# Copyright (C) 2026 CERN.
# Licensed under the GNU Lesser General Public License (version 3 or later).
# Created by A. Valassi (Dec 2026) for project MadVfold (arXiv:2609.23500).
#
# Write <artifact>/vfold_pyac.txt, the information that libvfold_pyamplicol.so
# needs to serve a MadLoop process from a pyAmpliCol artifact:
# - as_ref: the alpha_s of the artifact (set explicitly at open), and the powers
#   of alpha_s of the Born and of the virtual (the results are rescaled exactly
#   by (alpha_s/as_ref)^power, verified to 1e-11 for e+e- > mu+mu-bb~g);
# - spin_avg: the initial-state spin average, by which pyAmpliCol's helicity
#   rows (|A(h)|^2/avg) differ from MadLoop's SLOOPMATRIXHEL (verified: x4);
# - helmap: for each MadLoop/Born helicity index k (1-based, the rows of
#   MadLoop5_resources/HelConfigs.dat), the zero-based pyAmpliCol helicity row
#   with the same helicities. The artifact must be generated with the external
#   legs in the MadLoop order (e.g. "e+ e- > b b~ m- m+ G" for P0_epem_bbxmummupg).
#
# Usage: venv/bin/python mkPyacInfo.py <artifact> <HelConfigs.dat> "<MadLoop legs as PDG ids>"
# Example: mkPyacInfo.py artifacts/epem_bbxmummupg .../HelConfigs.dat "-11 11 5 -5 13 -13 21"

import sys
from pyamplicol import Runtime

def main():
    if len(sys.argv) != 4:
        print(__doc__ if __doc__ else 'Usage: mkPyacInfo.py <artifact> <HelConfigs.dat> "<pdg ids>"')
        sys.exit(1)
    art, helcfg, pdgs = sys.argv[1], sys.argv[2], [int(x) for x in sys.argv[3].split()]
    rt = Runtime.load(art, threads=1)
    ph = rt.physics
    legs = ph.external_particles
    if [l.pdg_id for l in legs] != pdgs:
        sys.exit('ERROR! The legs of the artifact %s are not those of MadLoop %s'
                 % ([l.pdg_id for l in legs], pdgs))
    ins = rt.inspect()
    border = dict(ins['born_orders'][0])
    sectors = ins['sectors']
    if len(ins['born_orders']) != 1 or len(sectors) != 1:
        sys.exit('ERROR! Only one Born order and one virtual sector are supported: %s %s'
                 % (ins['born_orders'], sectors))
    vorder = dict(sectors[0]['order'])
    if border.get('QCD', 0) % 2 or vorder.get('QCD', 0) % 2:
        sys.exit('ERROR! Odd QCD orders %s %s' % (border, vorder))
    born_pow, virt_pow = border.get('QCD', 0) // 2, vorder.get('QCD', 0) // 2
    rows = {tuple(h.values): h.index for h in ph.helicities}
    nin = sum(1 for l in legs if l.state == 'incoming')
    spin = 1
    for i in range(nin):
        spin *= len({h.values[i] for h in ph.helicities})
    ml = [tuple(int(x) for x in l.split()) for l in open(helcfg) if l.strip()]
    helmap = []
    for k, cfg in enumerate(ml, start=1):
        if cfg not in rows:
            sys.exit('ERROR! MadLoop helicity %d %s has no pyAmpliCol row' % (k, cfg))
        helmap.append(rows[cfg])
    out = art.rstrip('/') + '/vfold_pyac.txt'
    with open(out, 'w') as f:
        f.write('# written by mkPyacInfo.py for libvfold_pyamplicol.so (MadVfold mode VP)\n')
        f.write('# process %s legs %s\n' % (ph.process, ' '.join(l.name for l in legs)))
        f.write('nleg %d\n' % len(legs))
        f.write('as_ref 0.118\n')
        f.write('born_as_power %d\n' % born_pow)
        f.write('virt_as_power %d\n' % virt_pow)
        f.write('spin_avg %d\n' % spin)
        f.write('nhel %d\n' % len(helmap))
        for k, r in enumerate(helmap, start=1):
            f.write('helmap %d %d\n' % (k, r))
    print('Wrote %s: nleg %d, born_as_power %d, virt_as_power %d, spin_avg %d, %d helicities'
          % (out, len(legs), born_pow, virt_pow, spin, len(helmap)))

if __name__ == '__main__':
    main()
