# Synthetic matrix for the SMAS quick start

`coordinates.csv` defines a 6 × 6 grid of 36 in-tissue locations. Both `clustered` and `dispersed` have six positive locations. `clustered` places all six adjacent to one another and `dispersed` spreads the positives across the grid. `sparse` has three positive locations.

Run the [quick start](../../README.md#calculate-smas-from-an-existing-matrix) with 300 permutations and seed 42. The scores CSV has all three features and the filtered TSV retains the `clustered` row at the default cutoff. Both files use synthetic counts.
