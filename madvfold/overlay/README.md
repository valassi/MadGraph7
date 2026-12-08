# MadVfold overlay: vfold code

Files installed by `output DIR --vfold` (and `--vfold-with-tests`), instead
of the stock mg5amcnlo ones or in addition to them (see `overlays` in
`madvfold/python/vfold_codegen.py`). Paths mirror the mg5amcnlo tree:
- `Template/NLO/...` is overlaid on the generated process directory;
- `madgraph/<subdir>/<file>.py` replaces the copy in `bin/internal`;
- `madgraph/iolibs/template_files/<file>` replaces the template used to
  write the files of the P directories (only where a MadVfold hook in
  `export_fks.py` asks `vfold_codegen.overlay_text` for it: `born_hel_splitorders_fks.inc` for `born_hel.f`,
  `bornmatrix_colorlinks_fks.inc` for `born.f`, `sborn_sf_fks.inc` for
  `sborn_sf.f`), or where the vfold MadLoop exporter of `vfold_loop.py`
  asks for it (step 18b: `loop_optimized/CT_interface.inc` for
  `CT_interface.f` and `loop_optimized/loop_matrix_standalone.inc` for
  `loop_matrix.f`, the MadLoop files of the `V0_*` directories of the
  virtuals).

All the vfold Python code of the code generator (step 16t) is in
`madvfold/python` (`vfold_codegen.py`, `vfold_model.py` for
`Source/MODEL`, and `vfold_loop.py` for the MadLoop files of the `V0_*`
directories), which is imported only by `output DIR --vfold`: the stock
files `madgraph/interface/amcatnlo_interface.py` and
`madgraph/iolibs/export_fks.py` only call it from short hooks marked
`MadVfold`, each inside an `if vfold` block. The stock
`madgraph/loop/loop_exporters.py` is not modified (step 18x: in steps 18b
to 18w it had MadVfold hooks, now in `vfold_loop.py`).

Each patched stock file is first added here as a verbatim copy of the
mg5amcnlo version it is based on, so that `git diff` against that commit
gives the MadVfold patch set (e.g. to port it to later mg5amcnlo versions).

The scripts in `Template/NLO/vfold` generate and build the cudacpp
libraries for mode C (see `../README_CUDACPP.md`): `output --vfold` runs
`vfold/generateCudacpp.sh` in the process directory. Before running the
process directory, `source vfold/setupVfoldDefaults.sh` sets example values
of the `ENV_VFOLD_*` variables read at runtime by the vfold code (mode C
with the avx2 cudacpp backend and its SIMD width, kpoint batching, SBORN
served from cudacpp): users must tune them to their needs.
`source vfold/unsetVfold.sh` unsets all the vfold environment variables
(including those of the tests), to go back to the Fortran defaults.
`vfold/runGridpack.sh` (step 16c) generates events from a gridpack created
by `madvfold/DEV/genGridpack.sh` (see `../README_CUDACPP.md`).

Each file is installed only once: development and test hooks in the
Fortran code (e.g. the FVZ dumps) are included in the files of this tree,
but they are disabled at compile time by `SubProcesses/vfold_tests.inc`
(`vfold_tests=.false.`), which `--vfold-with-tests` replaces by the copy
in `../overlay_test` (`vfold_tests=.true.`).
