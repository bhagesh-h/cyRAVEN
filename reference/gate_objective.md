# Log-likelihood and gradient of a soft convex gate

Class-weighted binary cross-entropy between the soft gate membership
`prod_j sigmoid(s * (w_j . x + b_j))` and the label, plus a penalty on
the size of the gate. Cross-entropy alone leaves the planes free to move
outwards once the classes are separated. The penalty is the mean
distance from each plane to the centroid of the target cells;
learn_convex_gate() chooses its weight `lambda` on held-out cells.

## Usage

``` r
gate_objective(
  theta,
  X,
  y,
  wt,
  fixed_W,
  centroid,
  s = 40,
  lambda = 0,
  eps = 0.001
)
```

## Arguments

- theta:

  packed parameters: one angle per free plane, then every offset

- X:

  n x 2 matrix of marker values, scaled to the unit square

- y:

  0/1 target indicator

- wt:

  per-cell weight

- fixed_W:

  2 x 4 matrix of the frozen (PC-aligned) unit normals

- centroid:

  length-2 centroid of the target cells

- s:

  sigmoid steepness

- lambda:

  tightness penalty strength

- eps:

  membership clamp

## Value

objective value with a `gradient` attribute

## Details

The membership is rescaled to `[eps, 1-eps]`, because the gradient
contains p/(1-p), which overflows for a non-target cell deep inside the
gate.
