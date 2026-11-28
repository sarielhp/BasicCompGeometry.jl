# Longest convex subset

`longest_convex_subset.jl` uses the `LongestConvexSubset` module to find the
largest subset of random points in the plane that are in convex position. It
runs for two point sets (50 and 100 points; 12 and 16 in smoke-test mode), prints
the running time and the subset size, and draws the input points (red) and the
convex polygon formed by the subset (purple).

![Random points and their largest convex subset](../figs/longest_convex_subset.png)

## Running

```bash
julia --project=examples examples/longest_convex_subset.jl
```

## Output

- `output/longest_convex_subset_50.pdf` and `output/longest_convex_subset_100.pdf`
  (`_12` and `_16` in smoke-test mode).

## Files

- [`examples/longest_convex_subset.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/longest_convex_subset.jl)
- [`examples/support/runtime.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/support/runtime.jl): output directory and reduced smoke-test sizes.
