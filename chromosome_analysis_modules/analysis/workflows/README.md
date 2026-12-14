# Configured analysis

`run.py` reads a YAML file with one `workflow` or a list of `workflows`.
Each file path uses a named `root` and a `relative_path` within it.

The [trajectory sweep and analysis example](../../../pipeline/examples/README.md)
uses matching YAML files for new runs. The benchmark example below uses the
packaged trajectories.

```bash
python chromosome_analysis_modules/analysis/workflows/run.py \
  --manifest chromosome_analysis_modules/analysis/workflows/benchmark.example.yaml \
  --roots roots.yaml
```

For the benchmark example, extract `benchmarks/reference/trajectories.tar.gz`.
Set the four directories in `roots.yaml`:

```yaml
roots:
  trajectories: /path/to/extracted/trajectories
  reference: /path/to/repo/benchmarks/reference
  processed: /path/to/repo/processed_HiC_epigenomic_data
  derived: /path/to/output
```

For your own runs, set `trajectories` to the directory containing the run
folders and `derived` to the desired output directory. Point the IPD
workflow at the matching `ConstraintsVector.dat`. In
the workflow YAML, set `relative_path` for each run, the selected dump steps
and the matching `IntMat`. Use a separate named root in `roots.yaml` if
interaction matrices are stored outside the trajectory directory. Save both
YAML files under your data root and pass their paths to `run.py`.

| Workflow | Output |
|---|---|
| `geometry`, `pair_hulls`, `density` | Chromosome geometry, pair hulls and intensity profiles |
| `spatial`, `domain_aggregation`, `intermingling` | Domain decompaction and chromosome-pair measurements |
| `categories`, `upset`, `similarity` | Pair categories, UpSet populations and IAD-weighted intermingling |
| `energy_timeseries`, `energy_endpoints` | Thermo energy traces and per-run final-window means, grouped by protocol or other parameters |
| `ipd`, `phase` | IPD adherence correlations and phase tables |
| `activity_minimum`, `envelope`, `hierarchy`, `msd` | Crossover estimates, envelope fluctuations, modal thresholds and displacement statistics |
| `plot` | Line, heatmap, UpSet and hull plots |

For Fig. 4f–h, set `display_reference: 0.4304` in the IPD workflow to report
`(PCC - 0.4304) / (1 - 0.4304)` for either geometry. Use `phase` with
`transform: one_minus` for Fig. 4f. The `fig4_ipd.py` script renders these
panels from per-run phase means and average time traces.

For Fig. 5c, give `energy_endpoints` a half-open step window and sampling
stride for each run. Include the interaction scale and protocol duration in
`parameters` and `group_by`. It exports the per-run means and the mean,
standard deviation and count for each condition.
