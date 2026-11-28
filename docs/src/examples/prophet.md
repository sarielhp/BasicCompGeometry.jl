# Prophet Voronoi diagram

`prophet.jl` computes Voronoi diagrams of random points on the flat torus (a
periodic $3 \times 3$ replication of the unit square) and follows the "prophet",
the site whose cell is largest. It has three modes:

- Mode 1 (prefix): diagrams of the prefixes $\{p_1, \dots, p_k\}$ for
  $k = 4, \dots, N$ (default $N = 100$), tracking the prophet's cell.
- Mode 2 (powers of two): diagrams for $N = 2^3, \dots, 2^{12}$, with styling
  calibrated so that ink covers at most 25% of the page.
- Mode 3 (default, 9 pages): the final diagram for $N = 1000$, the prefix diagram
  when the prophet arrives (cells larger than the prophet's in green), cells with
  at least 1/2 and 1/4 of the maximum area, a furthest-vertex analysis, and LaTeX
  text pages that explain each figure.

Every mode writes the PDF and an HTML presentation of SVG slides. The image shows
page 4 of mode 3 ($N = 300$): the prefix diagram at the prophet's arrival, with the
prophet's cell in blue.

![Prefix Voronoi diagram on the torus with the prophet cell highlighted](../figs/prophet.png)

## Running

```bash
julia --project=examples examples/prophet.jl                # mode 3, N = 1000
julia --project=examples examples/prophet.jl 1 [N] [seed]   # mode 1
julia --project=examples examples/prophet.jl 2 [seed]       # mode 2
julia --project=examples examples/prophet.jl 3 [N] [seed]   # mode 3
```

Mode 3 renders its text pages with `cairo_draw_latex_page` and needs `lualatex` and `pdftocairo`.

## Output

- `output/prophet.pdf`
- `output/svg/index.html`: HTML presentation of the same pages.

## Files

- [`examples/prophet.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/prophet.jl)
- [`examples/support/runtime.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/support/runtime.jl): output directory and reduced smoke-test sizes.
