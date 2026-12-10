# madvfold/pyamplicol: the virtuals from pyAmpliCol (mode VP, step 19b)

pyAmpliCol (arXiv:2610.10729, https://github.com/MadGraphTeam/pyamplicol, 0BSD,
version 1.0.4 from PyPI, used unchanged) can replace MadLoop+Ninja for the
one-loop virtuals of a MadVfold process directory: `ENV_VFOLD_VIRT_MODE=VP`,
`VPb1` or `VPb`, with `ENV_VFOLD_PYAC_BASE=<this directory>`. The code in the
process directory is in the overlay (step 19b: `BinothLHA.f`,
`vfold_pyac_dispatcher.cpp`...); this directory has the tools to install
pyAmpliCol, build the interface library and generate the pyAmpliCol inputs
("artifacts") of each P directory.

## Contents

| path | what |
|---|---|
| `installPyAmpliCol.sh` | installs `venv/` (pyamplicol from PyPI), the restriction `vfold_wt0`, builds `lib/libvfold_pyamplicol.so`, runs `pyamplicol self-test` |
| `models/restrict_vfold_wt0.dat` | loop_sm `restrict_default.dat` with the top width 0 (the param_card of ppttjj) |
| `src/vfold_pyamplicol.cpp`, `src/Makefile` | the interface library (`make -C src`), statically linked with pyAmpliCol's C API from the wheel (`sdk/`) |
| `bin/genArtifacts.sh` | the artifacts of all (or some) P directories of a process directory, into `artifacts/<P dir without P<n>_>` |
| `bin/mkPyacInfo.py` | `<artifact>/vfold_pyac.txt`: alpha_s powers, spin average, helicity map MadLoop -> pyAmpliCol |
| `bin/genWatch.sh` | memory watchdog of the generation (`MAXRSS_KB`) |
| `bin/mkPyacGridpack.sh` | a VP gridpack from a MadLoop gridpack made before step 19b (`patches/step19b_subprocesses.diff`) |
| `bin/runVirtGridpackPyac.sh` | VS, VP, VPb1, VPb runs of a gridpack via `DEV/testGridpack.sh`, and the table of the virtuals |
| `test/` | standalone test (`make -C src tests`) against MadLoop reference values of e+ e- > mu+ mu- b b~ g |

Not committed (`.gitignore`): `venv/`, `sdk/`, `lib/`, `artifacts/`, `gridpacks/`, the test executables.

## Install and use

```
madvfold/pyamplicol/installPyAmpliCol.sh            # run, do not source; ~1 minute, ~1 GB (venv, sdk, lib)
madvfold/pyamplicol/bin/genArtifacts.sh -r default madvfold/DEV/eemumubbg_vfgen   # eemumubbg (WT=1.4915)
madvfold/pyamplicol/bin/genArtifacts.sh madvfold/DEV/<ppttjj process dir>       # ppttjj (vfold_wt0, the default)
export ENV_VFOLD_PYAC_BASE=$PWD/madvfold/pyamplicol ENV_VFOLD_VIRT_MODE=VPb
export LD_PRELOAD=/cvmfs/sft.cern.ch/lcg/releases/jemalloc/5.3.0-15d8d/x86_64-el9-gcc13-opt/lib/libjemalloc.so.2 MALLOC_CONF=dss:disabled
```
- The restriction must give the parameters of the process's param_card (checked: eemumubbg = `default`,
  ppttjj = `vfold_wt0`); alpha_s is set to 0.118 at open and the results are rescaled to the alpha_s of each point.
- The artifact legs are in the order of the MadLoop process, with the particle names of pyAmpliCol's
  loop_sm (muons `m-`/`m+`, gluon `G`); `genArtifacts.sh` reads them from the V directory.
- Artifacts are tied to the pyAmpliCol version that wrote them (regenerate after an upgrade).
- Generation: ~40 s and ~1 GB per ppttjj P directory (also g g > t t~ g g); on a small node use
  `-c 2` and `MAXRSS_KB=2500000`.

## The modes (ENV_VFOLD_VIRT_MODE)

| mode | what | like |
|---|---|---|
| VP   | pyAmpliCol instead of MadLoop, one point per call, where MadLoop is called (BinothLHA) | F2 (any ME mode) |
| VPb1 | the virtuals of the kpoints are gathered in walk 1 and evaluated one point per call | F (ME modes F/C) |
| VPb  | the same, evaluated in chunks of `ENV_VFOLD_PYAC_CHUNK` points (default 64) per call | C (ME modes F/C) |

- All other values (VS, VL, VB, VN, VM) use MadLoop (and vninja): the switch is only the environment,
  no rebuild. `libvfold_pyamplicol.so` is loaded with dlopen only in the VP modes.
- The same helicity as in VS is computed (MC over helicities, `PickHelicityMC` from its fold slot):
  the events agree with VS to the precision of the LHE. `ENV_VFOLD_PYAC_HELSUM=1`: the exact helicity
  sum instead (the events then differ from VS within the MC error of the helicity sampling).
- Batching (VPb1/VPb): walk 1 calls `vfold_vp_gather_virtual` (fks_singular.f) where it skips
  compute_nbody_noborn, with the predicate of the virtual of walk 2, and BinothLHA only stashes the
  inputs; walk 2 looks each virtual up by an exact match of its inputs, and pending points are evaluated
  lazily in chunks (the MINT2 candidates that are never popped are never evaluated). A point not found
  is evaluated directly (never wrong, only not batched). Statistics at the end of each job:
  `MadVfold: VPb (chunk 64): stashed ...`. The batch and the gathering are timed as virtuals (tOLP, tIS).
- Other environment: `ENV_VFOLD_PYAC_ARTIFACT` (instead of `<BASE>/artifacts/<P dir without P<n>_>`),
  `ENV_VFOLD_PYAC_THREADS` (default 1), `ENV_VFOLD_PYAC_OPTIONS` (pyAmpliCol runtime options separated
  by ';', e.g. `reduction_target = 1e-3`), `ENV_VFOLD_PYAC_DEBUG=1`, `ENV_VFOLD_PYAC_DUMP=<file>`.

## Conventions (verified against MadLoop for e+ e- > mu+ mu- b b~ g, test/)

- Results = MadLoop's ANS(0:3,0): Born, finite, single, double pole (CDR,
  Cepsilon=(4pi)^eps/Gamma(1-eps)), mu_r^2 = QES2 as in BinothLHA.
- Helicity sum: 213 points, max rel diff Born 5e-14, finite 2.4e-7, poles 2e-10.
- One helicity: MadLoop's helicity k (the rows of HelConfigs.dat) maps to the pyAmpliCol row with the
  same helicities (binary order, no sign flips); MadLoop = spin average x pyAmpliCol;
  max rel diff finite 9e-6, poles 4e-9.
- alpha_s: the rescaling (alpha_s/0.118)^power is exact (2e-11).
- ppttjj: all 18 P directories agree with MadLoop (check_poles, 19 points each): finite within 6e-8, poles 3e-9.

## SELinux

pyAmpliCol compiles its loop coefficients at runtime (SymJIT), which needs executable memory. With
SELinux enforcing and `selinuxuser_execheap=0` (aicoral92;
`cat /sys/fs/selinux/enforce /sys/fs/selinux/booleans/selinuxuser_execheap`), mprotect(PROT_EXEC) on
heap memory is denied and the JIT fails. Fix: preload jemalloc (its memory comes from mmap) with
`LD_PRELOAD=<libjemalloc.so.2> MALLOC_CONF=dss:disabled` (`MALLOC_MMAP_THRESHOLD_` does not work).
The dispatcher stops with an explicit error if SELinux would deny it and jemalloc is not preloaded.

## Licence

pyAmpliCol is 0BSD; it statically links Symbolica (proprietary): pyAmpliCol has permission to
redistribute what its runtime needs, users "remain responsible for obtaining the appropriate Symbolica
use license" (the package key covers pyAmpliCol's own calls). Using it (and gridpacks with it) on our own
nodes is normal use; ask the authors before publishing gridpacks.

## Performance (aicoral92, Cascade Lake; the wheel dispatches at runtime, AVX-512 there)

- eemumubbg, MC over helicities (one helicity per point): pyAmpliCol 26.9 ms/point one per call,
  14.3 ms/point batched (VPb); MadLoop VS 16.6 ms/point. Most of pyAmpliCol's cost is in its reduction
  acceptance checks (`reduction_unchecked` is NOT acceptable: up to a factor 87 wrong on real points).
- ppttjj: ~178 ms/point (VPb) vs ~235 ms/point (VS).
