# Discrete hull of a disk

`discrete_hull_disk.jl` computes the discrete hull $\mathcal{CH}(D \cap \mathbb{Z}^2)$
of a disk of radius $10^7$ with a random center in the unit square, using
`discrete_hull` (Har-Peled, *An Output Sensitive Algorithm for Discrete Convex
Hulls*, CGTA 1998; $O(r^{2/3} \log r)$ time). It checks the result against the
naive $O(r)$ hull of the column extremes (`discrete_hull_columns`), confirms that
all vertices lie in $D$ and that the polygon is strictly convex, and prints both
timings. It then prints the average hull size over random centers for
$r = 10, \dots, 10^7$; the ratio $|DH|/r^{2/3}$ approaches about 3.45. Finally it
draws, with `IpeDraw`, a disk of radius 7.3, its lattice points, and its discrete hull.

![A disk, its lattice points, and its discrete hull](../figs/discrete_hull_disk.png)

## Running

```bash
julia --project=examples examples/discrete_hull_disk.jl
```

## Output

- `output/discrete_hull_disk.ipe`: editable Ipe source.
- `output/discrete_hull_disk.pdf`: cropped vector PDF.
- Console: verification, timings, and the hull-size table.

## Files

- [`examples/discrete_hull_disk.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/discrete_hull_disk.jl)
- [`examples/support/runtime.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/support/runtime.jl): output directory and reduced smoke-test sizes.
