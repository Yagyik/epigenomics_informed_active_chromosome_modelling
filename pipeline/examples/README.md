# Simulation and analysis examples

## Run a trajectory sweep

With the environment activated, run from the repository root.

```bash
export CHROMOSOME_REPO_ROOT="$(pwd -P)"
export CHROMOSOME_DATA_ROOT="$CHROMOSOME_REPO_ROOT/../chromosome_runs"
mkdir -p "$CHROMOSOME_DATA_ROOT/manifests"
cp pipeline/examples/{trajectory_sweep,trajectory_analysis,analysis_roots}.yaml \
  "$CHROMOSOME_DATA_ROOT/manifests/"

python pipeline/run_pipeline.py --mode simulate \
  --config "$CHROMOSOME_DATA_ROOT/manifests/trajectory_sweep.yaml"
```

[`trajectory_sweep.yaml`](trajectory_sweep.yaml) runs four trajectories using
the packaged ellipsoidal starts and meshes. It crosses two activities with
two replicate sets at fixed stress noise and attraction. Each set uses its own
prepared start, interaction matrix and default MD seed. Outputs go under
`trajectories/dedifferentiation/Set_*/`, with one run directory per parameter
combination. Each run writes parameters, thermo and constraint traces,
snapshots and restart files.

The packaged inputs are in `benchmarks/reference/inputs/{ell,sph}/`. Each
`Set_*` folder contains a `SimStart`, its `IntMat`, and the two mesh files
under `prepSurf_perturb/`. Run `python benchmarks/run.py --verify-inputs`
to check the packaged files before running MD.

Edit `sweep.set_ids`, `sweep.actscale`, `sweep.sigactdel` and `sweep.epsij_mult`
to change the replicate sets, active speeds, active stress noise and
interaction-scale multipliers. The runner takes all combinations of the four
lists. Set `workers` for concurrent local runs. The example uses 200 passive
steps and 800 production steps. Set `passive_init_steps: 20000` and choose
`simlength`, `thermo` and `dump` for a production sweep.

Use the packaged spheroidal inputs by setting `surface_meshes_dir` to
`benchmarks/reference/inputs/sph`, `pref: sph`, `in_suffix: sph3` and
`tp: "0.2"`. For inputs built under your data root, remove the
`surface_meshes_dir` and `expected_mat` overrides to use the generated mesh
bundles and constraints from the base config.

## Analyse the trajectories

```bash
python chromosome_analysis_modules/analysis/workflows/run.py \
  --manifest "$CHROMOSOME_DATA_ROOT/manifests/trajectory_analysis.yaml" \
  --roots "$CHROMOSOME_DATA_ROOT/manifests/analysis_roots.yaml"
```

[`analysis_roots.yaml`](analysis_roots.yaml) locates the run folders, start
bundles and output directory.
[`trajectory_analysis.yaml`](trajectory_analysis.yaml) selects the four runs
above. It reads `Conf-thermo.dat`, `Conf-Constraints.dat`, the matching
`ConstraintsVector.dat`, and the selected `Conf-Anadump_*.dat` files with
their set-specific `IntMat`. It writes energy traces, per-run endpoint means,
a plot of mean energy versus activity with replicate standard deviations,
scaled IPD, geometry, UpSet and weighted intermingling under `derived/`.

When changing the sweep, update the run paths and parameter values in the
analysis YAML. Each endpoint input has a replicate ID and parameter values.
`group_by` decides which runs are averaged together. Set the endpoint window
and snapshot steps to match the run length and output intervals.
For saved trajectories, point the roots and file entries at their locations
and supply the interaction matrix and constraints used for each run.
See the [analysis workflow guide](../../chromosome_analysis_modules/analysis/workflows/README.md)
for other analyses, including decompaction and hull plots. Use the
[benchmark](../../README.md#benchmark) to compare newly generated traces
with the shipped numerical reference.

## Generate inputs

Set `CHROMOSOME_DATA_ROOT` to a writable directory for generated files.

To run LAS and prepare inputs using the packaged 250 kb contact matrices
and feature table:

```bash
python pipeline/run_pipeline.py --config pipeline/examples/from_contacts.json \
  --stages las aggregate_las chrom_props ipd_hic_basic iad_rnaseq_hicmask \
  expected_mat verify_processed init_positions_ell prep_surf_meshes_ell verify_ell
```

Use the `sph` stages for spheroidal geometry. Set `las.workers` for parallel
pair searches. The benchmark's `--rebuild-inputs` option uses the packaged
gross Hi-C and baseline LAS regions to regenerate downstream matrices, one
start and one mesh locally. Gross Hi-C counts binned LAS rows whose start and
stop coordinates both map to the filtered contact frame along each axis.

Run just `--stages chrom_props` with the same config to use the packaged
feature table for hierarchical clustering. It writes the H3K9me3 and RNA-seq
histograms under `derived/chromosome_properties/` and the partition table
under `processed/baseline/`.

To begin with raw data, populate the input files below within
`CHROMOSOME_DATA_ROOT`, then run:

```bash
python pipeline/run_pipeline.py --config pipeline/examples/from_data.json --mode from-data
```

| Input path | Source |
|---|---|
| `reference/HiC_LAS_data/raw/chrN_chrM.txt` | [IMR90 250 kb Hi-C](https://github.com/anastasiyabel/functional_chromosome_interactions/tree/master/inter_chromosome_250kb_imr90) |
| `reference/HiC_LAS_data/chrom_hg19.centromeres` | [hg19 centromeres](https://github.com/anastasiyabel/functional_chromosome_interactions/tree/master/genome_data) |
| `reference/HiC_LAS_data/rmsk.txt.gz` | [UCSC hg19 RepeatMasker](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/rmsk.txt.gz) |
| `reference/sequence_data/chromosome_sizes.sizes` | [Chromosome lengths](../../benchmarks/reference/matrices/chromosome_sizes.sizes) |
| `reference/sequence_data/feature_tracks.csv` | [Track accessions and filenames](feature_tracks.csv); place the hg19 BED or narrowPeak files beside the CSV |

The raw-feature stage bins locally supplied hg19 intervals on a common 250 kb
grid across the autosomes and writes a normalized feature table.

Use `las_variant.json` with `--stages las aggregate_las ipd_hic_basic
iad_rnaseq_hicmask expected_mat` to rebuild matrices at the moderate LAS
cutoff. To select the strong cutoff, change `moderate` to `strong` in the
three destination and region paths. Keep the baseline partition table.
Use `partition_variant.json` with the start and mesh stages to change mass
allocation with the same mass scale. Use the
[topology commands](../variants/README.md) to change domain or homologue sizes.

## Native launchers and annealing sweeps

Run this setup from the repository root to use the packaged input bundles.
For annealing, set `engine=annealSimulation`, `run_kind=reprogramming` and
`input_geometry=sph`.

```bash
repo_dir=$(pwd -P)
data_dir=$(cd "$CHROMOSOME_DATA_ROOT" && pwd -P)
engine=dediffSimulation
run_kind=dedifferentiation
input_geometry=ell
run_dir="$data_dir/trajectories/$run_kind"
mkdir -p "$run_dir"
gcc -O3 "$repo_dir/$engine/md_EM_patchy_confined_gr.c" -lgsl -lgslcblas -lm \
  -o "$run_dir/mdChrom_batch_gr.exe"
cp "$repo_dir/processed_HiC_epigenomic_data/ConstraintsVector.dat" "$run_dir/"
export CHROM_STARTS_ROOT="$repo_dir/benchmarks/reference/inputs/$input_geometry"
export CHROM_SURFACE_ROOT="$CHROM_STARTS_ROOT"
export CHROM_RUN_ROOT="$run_dir"
export CHROM_MD_BINARY="$run_dir/mdChrom_batch_gr.exe"
cd "$run_dir"
```

For generated inputs, use `$data_dir/surface_meshes` for the two input roots
and copy `$data_dir/processed/baseline/ConstraintsVector.dat` into the run directory.

Fixed activity at `v_a=0.5`, stress noise `0.001`, and interaction scale
`0.75` (the executable receives `8 × 0.75 = 6`).

```bash
"$repo_dir/dediffSimulation/run_46ch_script_usePrepped.sh" \
  fixed_va0.5 3 1 8 6 4 0.001 0.001 0.001 0.001 \
  0.0001 0.0001 0.1 0.1 0.001 2 0.5 0.5 ell 0 0 200000 0.0001
```

Continuous annealing from `v_a=0.6` to `0.2` and stress noise `0.02` to
`0.001`. The 20 updates start at step 100,000 and run every 5,000 steps
before the midpoint of the 400,000-step run. The activity and stress increments
are `-0.02` and `-0.00095` per update.

```bash
for set_id in 1 2; do
  for epa in 3.2 6.0; do
    CHROM_DEWIN=5000 "$repo_dir/annealSimulation/run_46ch_script_usePrepped_reprog.sh" \
      "ramp_epa$epa" sph3 "$set_id" 8 "$epa" 4 0.001 0.001 0.02 -0.00095 0.001 \
      0.0001 0.0001 0.0001 0.1 0.001 2 0.6 -0.02 0.2 sph 0 100000 400000 0.2
  done
done
```

This loops over spheroidal replicate sets and absolute attraction coefficients
(`epa = 8 × epsilon_s`). Use distinct output names for different parameter
combinations within the same set.
The launchers write a `Para_test_46c_whole_*.par` file, thermo and constraint
traces, snapshot dumps and restart files in the run directory.
