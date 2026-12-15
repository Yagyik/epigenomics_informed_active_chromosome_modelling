# Epigenomics-informed active chromosome modelling

## Requirements and setup

Use Python 3.10 or later. Native simulations require a C compiler, GSL and `bc`. Initial-position optimisation also requires MPI.

```bash
./scripts/setup_environment.sh --python-only
source .venv/bin/activate
```

Python setup takes about 40 seconds on an Intel Core i7-1260P with 32 GB RAM once `venv` and the native dependencies are installed.

The setup and benchmark were tested only on Ubuntu 24.04 LTS.

The [workflow examples](pipeline/examples/README.md) cover input preparation, trajectory sweeps and analysis of the resulting trajectories.

## Smoke test

```bash
python benchmarks/run.py --smoke --out ./smoke-output
```

## Benchmark

```bash
python benchmarks/run.py --out ./benchmark-output
```

The default benchmark takes about 20 minutes on that machine, including comparison with the bundled reference traces.

Use `--rebuild-inputs` to regenerate the MD inputs from the packaged gross Hi-C and LAS regions, or `--fresh-las` to repeat the LAS search from the contact matrices first. Both write a trace comparison in `comparison.csv`.

The reference [trace CSV](benchmarks/reference/energy.csv), [PNG](benchmarks/reference/energy.png) and [short trajectories](benchmarks/reference/trajectories.tar.gz) are in `benchmarks/reference/`. The benchmark uses $\epsilon_{ij}^{s}=0.75$, $\Delta\sigma_a=0.001$ and ellipsoidal geometry. See the [benchmark metadata](benchmarks/reference/metadata.json) for the initialization settings.

![Short benchmark traces of intermingling energy](benchmarks/reference/energy.png)

## Repository structure

```text
genChromProps/
  make_chrom_props.py
genConstraintsInteractions/
  make_ipd.py, make_iad.py, build_intmat_from_iad.py
genInitPositions/
  genStartPos.c, genFunctions/, run_genStart*.py
genSurfMeshes/
  prepSurf_perturb.c, functions/, run_prepSurf*.py
dediffSimulation/
  md_EM_patchy_confined_gr.c, functions/, run_46ch_script_usePrepped.sh
annealSimulation/
  md_EM_patchy_confined_gr.c, functions/, run_46ch_script_usePrepped_reprog.sh
pipeline/
  run_pipeline.py, prepare_reference.py, las.py, aggregate_las.py, plot_las.py, verify_inputs.py
  examples/, params/, variants/
sequence_data/
  features_matrix_all_loci_norm.csv.gz
HiC_LAS_data/
  filtered/, baseline_regions.tar.gz
processed_HiC_epigenomic_data/
  ChromPartitionProps.dat, HiC_expt_mat.dat, IPD.dat, IAD.dat, ConstraintsVector.dat
chromosome_analysis_modules/
  src/, analysis/
benchmarks/
  run.py, inputs.sha256, reference/
scripts/
  setup_environment.sh, setup_environment.ps1
```
