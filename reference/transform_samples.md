# The samples a panel's transform is estimated from

The biological samples without the declared controls. An unstained tube
lowers the cofactor, and a stained control counts one donor twice. In
one data set of PBMC two control tubes changed the cofactor from 261 to
326, and with it every cut. A panel that has only controls uses them.

## Usage

``` r
transform_samples(sids, smap = NULL)
```

## Arguments

- sids:

  sample ids in the panel.

- smap:

  the sample map, or NULL.

## Value

the sample ids to estimate from.
