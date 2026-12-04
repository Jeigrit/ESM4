# ESM4.5 with online PDAF ocean data assimilation

This branch (`esm45-pdaf`) adds online ensemble data assimilation of ocean temperature and salinity to GFDL ESM4.5,
using [PDAF](https://pdaf.awi.de) V3.1.3 (unmodified library). It starts from NOAA-GFDL/ESM4 commit `7edbf6f`
(branch `esm45_pubrel`). The ensemble members run together in one job (FMS ensemble manager); PDAF analyses the
ocean state of all members on the ocean PEs.

## What is changed

Commits are tagged by purpose:

| Tag | Meaning |
|---|---|
| `[PDAF]` | PDAF coupling. Executable code is inside `#ifdef USE_PDAF_ocn` or in `src/pdaf_modules`, which is compiled only when `PDAF_ROOT` is set |
| `[ensemble-fix]` | Needed to run several ensemble members in one job (not PDAF code) |
| `[platform]` | Needed on our cluster (not PDAF code) |

| Repository (path) | Changes | Compare with the ESM4.5 base |
|---|---|---|
| ESM4 (this repository) | `[PDAF]` `src/pdaf_modules/`, `misc/scratch-build.bash`, `exec/compile.sh`, `run/PDAF_example/`; `[platform]` build safety checks in `misc/scratch-build.bash`, `misc/tested_platforms/cmlc/`; 6 submodules point to the forks below | [compare](https://github.com/Jeigrit/ESM4/compare/7edbf6f50a7a7eae78a1013fd36bf63dd3a480f2...esm45-pdaf) |
| MOM6 (`src/MOM6`) | `[PDAF]` `src/core/MOM.F90`: state packing, analysis call, increment write-back, common layer grid option | [compare](https://github.com/Jeigrit/MOM6/compare/3d479de4d4c3528633bb450454de4ea7b98e5070...esm45-pdaf) |
| FMScoupler (`src/FMScoupler`) | `[PDAF]` `full/full_coupler_mod.F90`: PDAF communicators and coupling-step information | [compare](https://github.com/Jeigrit/FMScoupler/compare/a992100d376852dde3ad660024d01de7f9ceb8f1...esm45-pdaf) |
| lm4 (`src/lm4p`) | `[ensemble-fix]` `land_model.F90`: PE numbers from `lnd%pelist` (land initialization hung for member 2 and later) | [compare](https://github.com/Jeigrit/lm4/compare/f0fce68dc1c834e086ce7d557e049dd8830c02b8...esm45-pdaf) |
| ocean_BGC (`src/ocean_BGC`) | `[ensemble-fix]` COBALT diagnostic-only arrays allocated only when their diagnostics are requested (memory) | [compare](https://github.com/Jeigrit/ocean_BGC/compare/5760648c59983b66aa44591b1a6a0133f852f333...esm45-pdaf) |
| atmos_phys (`src/atmos_phys`) | `[platform]` `xactive_bvoc.F90`: diagnostic ids initialized to -1 | [compare](https://github.com/Jeigrit/atmos_phys/compare/ea9e1d924e7493b3b2ef09d3c89316faedf6c731...esm45-pdaf) |
| icebergs (`src/icebergs`) | `[platform]` `icebergs_fms2io.F90`: restart variable `i` renamed to `nbergs_global` (compatibility with original restart files not checked) | [compare](https://github.com/Jeigrit/icebergs/compare/765b4cab2d82ac2d740b946b61f9d3dc02d733f0...esm45-pdaf) |
| PDAF (`src/PDAF`, new submodule) | The official PDAF repository at tag `PDAF_V3.1.3`, unmodified | — |

The other submodules are the original ones. Each commit message explains its change.

## Get the code

```
git clone --recursive -b esm45-pdaf https://github.com/Jeigrit/ESM4.git
```

This also gets PDAF V3.1.3 into `src/PDAF`.

## Build

Run the commands below from the top of the ESM4 checkout.

1. Build PDAF in the submodule `src/PDAF` (PDAF V3.1.3, https://pdaf.awi.de). Choose the PDAF build settings
   for your compiler and MPI from `src/PDAF/make.arch/`; we used `linux_mpiifort_impi` (Intel Fortran, Intel MPI):
   ```
   make -C src/PDAF PDAF_ARCH=linux_mpiifort_impi all
   ```
   This makes `src/PDAF/include/` and `src/PDAF/lib/libpdaf-d.a`.
2. Build ESM4.5 as usual with `misc/scratch-build.bash`, with `PDAF_ROOT` set to the PDAF top directory, e.g.
   ```
   export PDAF_ROOT=$PWD/src/PDAF
   misc/scratch-build.bash -m <machine> -p <platform> -t prod-openmp -f esm45 -d <build_dir>
   ```
   With `PDAF_ROOT` set, the build adds `-DUSE_PDAF_ocn`, `src/pdaf_modules`, the PDAF library and `-mkl`
   (LAPACK/BLAS for PDAF). `exec/compile.sh` is our wrapper for this (`PDAF_ROOT` = `src/PDAF`, platform files
   `misc/tested_platforms/cmlc/`).

## Run

Start from the ESM4.5 piControl run directory and change:

1. `input.nml` (the one at the top of the run directory): add `&ensemble_nml` with `ensemble_size` (at least 2).
   See `run/PDAF_example/input.nml` (the distributed `input.nml` with this block added).
2. Put `pdaf_ocn.nml` next to `input.nml`. See `run/PDAF_example/pdaf_ocn.nml`; change `prffiles(1)` to your
   profile observation file and keep `dim_ens_ocn` equal to `ensemble_size`.
3. `INPUT/`: one set of restart files per member, with the member suffix FMS expects (e.g. `MOM.res.ens_01.nc`,
   `MOM.res.ens_02.nc`).
4. Job size: `atmos_npes` and `ocean_npes` in `input.nml` are per member, so the job needs
   `ensemble_size x (atmos_npes + ocean_npes)` MPI ranks. With the GFDL run script
   (`misc/tested_platforms/ncrc5/ESM4.5piControl_runscript.sbatch`) and 2 members, use `--ntasks=432` for the
   atmosphere part and `--ntasks=3440` for the ocean part (FMS places all atmosphere PEs first, then all ocean PEs),
   and increase the number of nodes. In that script the ocean part sets `OMMP_NUM_THREADS=1`; this should be
   `OMP_NUM_THREADS=1`.
5. We also set `MKL_NUM_THREADS=1` (PDAF is linked with MKL).

## What we tested

- Our cluster (Intel 2020 compilers, Intel MPI 2019, netCDF 4.6.1), build target `prod`, 2 members, a reduced
  layout (54 atmosphere + 126 ocean PEs per member, 1 thread), 2-hour runs with an analysis at 2 h.
- `prod-openmp` was built and run once in the same setting (1 atmosphere thread).
- Not tested: the GFDL layout (216 x 2 threads + 1720 per member) and 2 atmosphere threads with PDAF.
  `domains_stack_size = 7000000` may be too small with PDAF; our reduced layouts used `20000000`.

## Origin of src/pdaf_modules

Most files were inherited from ESM4.1-PDAF by H.-C. Jung (public code location not identified) and adapted to
ESM4.5 and PDAF V3.1.3 by Woojin Jeon (changes are marked `wjj:`). The ESM4.1-PDAF build settings point to
PDAF-D V1.15.1.

Inherited from ESM4.1-PDAF (17 files):
- PDAF-derived (13 files, headers by Lars Nerger, AWI): the same $Id lines appear in PDAF-D V1.15.x/V1.16 files
  (testsuite/src/dummymodel_1D, testsuite/src/main, modelbindings/AWI-CM).
- GFDL FMS oda_tools (ECDA), 3 files: mod_oda_core_ecda_pdaf, mod_oda_types_pdaf, mod_xbt_drop_rate_adjust_pdaf.
- mod_gen_model_increment_pdaf: no header; earlier origin not identified.

New for ESM4.5 (7 files, marked "new file"): obs_*_pdafomi, mod_obs_ocn_pdafomi, mod_callback_obs_pdafomi,
mod_global_geo_pdaf, mod_commonlayer_pdaf.

## Notes

- Code comments marked `wjj:` describe our changes.
