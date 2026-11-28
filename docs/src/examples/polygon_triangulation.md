# Polygon triangulation

`polygon_triangulation.jl` benchmarks and verifies the polygon triangulation
methods of `triangulate_polygon`: plane sweep (`:sweep`, worst-case $O(n \log n)$),
Seidel's randomized algorithm (`:seidel`, expected $O(n \log^* n)$), and ear
clipping with an unshrunk-cell flat `Kd_tree` index over the reflex vertices
(`:ear_cut_u_kd_tree` and `:ear_cut`). The inputs are non-monotone comb polygons
with $\Theta(n)$ reflex notches. For each method it checks the Euler triangle and
diagonal counts, positive triangle orientation, and area conservation, and prints
a timing table. It then draws a 22-vertex non-monotone "fjord" polygon twice, side
by side: plane-sweep monotone-partition diagonals with stack completion, and
Seidel's trapezoidal split with mountain triangulation.

![Plane-sweep and Seidel triangulations of the same polygon](../figs/polygon_triangulation.png)

## Running

```bash
julia --project=examples examples/polygon_triangulation.jl
julia --project=examples examples/polygon_triangulation.jl --preview   # open in Ipe
```

## Output

- `output/polygon_triangulation.ipe`: editable Ipe source.
- `output/polygon_triangulation.pdf`: cropped vector PDF.
- Console: the benchmark table and the verification result.

## Files

- [`examples/polygon_triangulation.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/polygon_triangulation.jl)
- [`examples/support/runtime.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/support/runtime.jl): output directory and reduced smoke-test sizes.
