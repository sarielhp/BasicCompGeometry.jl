# Points, grid cells, and Voronoi cells

`points_and_bins.jl` throws $N = 300$ random points into a $10 \times 10$ grid
and finds the singleton cells, the grid cells that contain exactly one point. For
a singleton it builds the curved polygon bounded by the bisectors between its
point and the boundary of the grid cell, and compares it with the point's Voronoi
cell. The PDF steps through the empty grid, the points with singleton cells
highlighted, a progressive zoom into one singleton cell, the curved polygon, its
neighbors, and the Voronoi cells overlaid. The script uses the Cairo `Canvas`
abstraction to write the same drawing as PDF, an animated GIF, and an HTML slide
deck of SVG pages. The image shows the last page of a reduced run (60 points in a
$5 \times 5$ grid) with Voronoi cells drawn in random colors.

![Random points in a grid with Voronoi cells of singleton points](../figs/points_and_bins.png)

## Running

```bash
julia --project=examples examples/points_and_bins.jl
```

## Output

- `output/points_and_bins.pdf` and `output/points_and_bins.gif`: all pages.
- `output/many_cells.pdf` and `output/many_cells_html/index.html`: key pages
  for several singleton cells, as PDF and as an HTML presentation.
- Console: the number of singleton cells and the chosen cell.

## Files

- [`examples/points_and_bins.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/points_and_bins.jl)
- [`examples/support/runtime.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/support/runtime.jl): output directory and reduced smoke-test sizes.
