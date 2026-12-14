# IPD adherence reference

`pipeline/make_constraints_vector.py` writes the reference distances and
their active-entry mask from `IPD.dat`. The 231 autosomal pairs are active.
Homologue-diagonal and centroid entries are inactive and have zero placeholders.

The simulator records the reference and mask at markers `1.1` and `1.2`
in `Conf-Constraints.dat`. Subsequent rows contain the timestep and distances.
