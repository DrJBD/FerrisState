# Multiple pools: one per side of a membrane

A suggested starting point for modeling more than one compartment. Every
number here is a placeholder until someone checks it against the literature.

## What changed

- **One pool per compartment.** `MITO_POOL` is still the mitochondrial
  matrix. The new `CYTO_POOL` (`ModelParameters.py`) is the other side of
  the membrane. Each pool holds every compound in `STATE_COMPOUNDS`.
- **Reactions run where they belong.** `REACTIVE_COMPARTMENTS = (MITO,)`, so
  SHMT2, GCS and the rest run in the matrix only. The cytosol is a reservoir
  for now. To add cytosolic enzymes later (SHMT1, MTHFD1), list `CYTO` there
  and give it its own rate function.
- **Transporters join the pools.** Each entry in `TRANSPORTERS` moves one
  compound across the membrane:
  `J = Vmax * (S_out/(Km + S_out) - S_in/(Km + S_in))`, in µM/h per matrix
  volume. The outside pool changes by `-J * V_mito / V_cyto`, so material is
  conserved, and the flux stops when both sides are equal.
- **One solver vector.** `pools_to_vector()` lays out all matrix compounds,
  then all cytosol compounds. `solve_ivp` integrates both sides together.
- **The report.** Matrix columns keep their names (`SER`, `Formate`).
  Cytosol columns are prefixed (`cyto:SER`). Fluxes appear as
  `transport_SER_cyto_to_mito`.

## How to check it

`python test_compartments.py` runs four checks:

1. With `cyto_pool=None`, the model matches `main` exactly
   (`baseline_single_pool.json`). The old model is still there.
2. Transport conserves material (concentration x volume, summed over both
   sides).
3. Equal concentrations on both sides give zero flux.
4. The two-pool run stays non-negative, and formate leaves the matrix.

First result, with placeholder values: formate made in one hour is the same
in total (171 µM in matrix units). With two pools, about 16 µM stays in the
matrix and the rest moves to the cytosol (15.6 µM there, in a pool ten times
larger).

## Proposed until confirmed

Each placeholder in `ModelParameters.py` is tagged `PROPOSED`. When you find
a literature value, put the citation beside it and change the tag to
`CONFIRMED`. A `PROPOSED` number is a guess that makes the code run. It is
not a result, so don't report a result that depends on one.

| Value | Now | What to look for |
|---|---|---|
| `COMPARTMENT_VOLUMES` | matrix 1, cytosol 10 | matrix volume as a fraction of the cell, for the cell line being modeled |
| `CYTO_POOL` SER, GLY | same as matrix | measured cytosolic concentrations |
| SER transporter | Vmax 1000, Km 300 | SFXN1 kinetics |
| GLY transporter | Vmax 1000, Km 300 | mitochondrial glycine import |
| Formate transporter | Vmax 1000, Km 100 | formate export (often treated as free diffusion) |

## Adding a third pool

The intermembrane space is folded into the cytosol, since the outer membrane
is porous to small molecules. To split it out:

1. Add `IMS = 'ims'` to `COMPARTMENTS`.
2. Give it a volume and a pool.
3. Point the transporters at the right pair of sides.

Nothing else needs to change. The vector layout, the reporting and the tests
all loop over `COMPARTMENTS`.
