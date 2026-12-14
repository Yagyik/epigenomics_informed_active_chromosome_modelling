# External data layout

Set `CHROMOSOME_DATA_ROOT` to a writable location for pipeline output:

```bash
export CHROMOSOME_DATA_ROOT=/path/to/chromosome_modelling_data
```

Each stage creates its output directories, including any missing parents, as it
writes files. With `from_contacts.json`, the feature table, filtered Hi-C and
chromosome lengths come from the repository, so the data root can start empty.
With `from_data.json`, place the raw Hi-C, feature tracks, track list and genome
annotations under `reference/` first. The feature and Hi-C preparation stages
then write their derived tables in that same subtree. See the [input list](../pipeline/examples/README.md).

The stages create the following output directories as needed:

```text
$CHROMOSOME_DATA_ROOT/
├── las/                 LAS regions by threshold
├── processed/           Gross Hi-C, partition, IPD, IAD and adherence vectors
├── derived/             Preprocessing plots and tables
├── initial_conditions/  Optimised starts and solver output
├── surface_meshes/      Prepared starts, IntMat and meshes
├── build/               Compiled executables
├── manifests/           Input checks
└── trajectories/        Run directories and simulation outputs
```

Start MD with the [example execution commands](../pipeline/examples/README.md#run-a-trajectory-sweep).
The local benchmark and smoke test write to `--out`.
The benchmark rebuild options prepare their inputs under `--out/prepared/`.

Each entry under `pipeline/pipeline_config.json` may be overridden in a local
JSON or YAML config. Store run-specific configs under `$CHROMOSOME_DATA_ROOT/manifests/`.
For a config outside the repository, give absolute paths to the base config
and to the repository itself. The [example sweep](../pipeline/examples/trajectory_sweep.yaml)
uses `CHROMOSOME_REPO_ROOT` to supply those paths. Data paths can be
absolute, relative to the repository root, or composed from another entry in
`paths`.

```json
{
  "core_config": "/path/to/checkout/pipeline/pipeline_config.json",
  "paths": {
    "project_root": "/path/to/checkout",
    "data_root": "${CHROMOSOME_DATA_ROOT}",
    "dediff_runs_dir": "{data_root}/existing_dediff_runs"
  }
}
```

Existing datasets can be used in place. A local config can point
`dediff_runs_dir` and `anneal_runs_dir` at different storage locations.
