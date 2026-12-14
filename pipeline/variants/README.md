# Input-variant producers

## Physical topology variants

`make_topology_variant.py` writes a `SimStart` with perturbed masses and radii.

- `domain_volume`: draw one factor from `U(1-f, 1+f)` for every active,
  non-lamin patch, normalize the factors within each physical chromosome, and
  scale radius by the cube root of the normalized volume factor.
- `homologue_volume`: draw one signed delta per chromosome type and scale its
  two homologues by complementary factors `1+delta` and `1-delta`, including
  core, active-domain, and lamin components.

The default fraction is `0.20`. The default random seed equals `set_id`, making
the perturbation deterministic for each independent initial-condition set.
Particle order, chromosome indices, all non-size fields, and `IntMat` are kept
unchanged. Use `--input-intmat` and `--output-intmat` to copy the matrix into
the new input bundle.

Example paths should point to an external data root:

```bash
python pipeline/variants/make_topology_variant.py \
  --mode domain_volume \
  --input-simstart "$CHROMOSOME_DATA_ROOT/initial_conditions/baseline.dat" \
  --output-simstart "$CHROMOSOME_DATA_ROOT/initial_conditions/domain20.dat" \
  --set-id 1
```
