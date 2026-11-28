# Voronoi cell of a point against the unit square

`sq_vs_point.jl` computes the Voronoi cell of a point site $p$ with respect to
the four boundary lines of the unit square. The bisector of a point and a line is
a parabola, so the cell is a `CurvePolygon2D` of `ParabolaArc`s. It writes a
10-page PDF:

- Page 1: the interior cell for $p = (0.30, 0.40)$ (four parabolic arcs).
- Page 2: a 3D surface plot of $f(p) = \operatorname{area}(\operatorname{Vor}(p))$ over $[0.01, 0.99]^2$.
- Page 3: the superlevel set where $f(p) > 1/6$.
- Pages 4–9: cells for $p = (0.05, 0.05)$ (with a magnified inset of the two-arc
  lens), $(0.50, 0.10)$, and $(0.50, 0.02)$, each followed by a page of analysis.
- Page 10: a heat map of $f$ over the unit square with a Viridis color bar.

It also writes the heat map as a PNG and an animated GIF of the cell as the site
moves from $(0.50, 0.50)$ down to $(0.50, 0.001)$. The image shows page 1.

![Parabolic Voronoi cell of a point inside the unit square](../figs/sq_vs_point.png)

## Running

```bash
julia --project=examples examples/sq_vs_point.jl
```

## Output

- `output/sq_vs_point.pdf`: 10 pages.
- `output/sq_vs_point_heatmap.png`: the area heat map.
- `output/sq_vs_point.gif`: animation of the moving site (needs `ffmpeg`).

## Files

- [`examples/sq_vs_point.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/sq_vs_point.jl)
- [`examples/support/runtime.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/support/runtime.jl): output directory and reduced smoke-test sizes.
