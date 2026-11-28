# Voronoi flower

`vor_flower.jl` studies the Voronoi diagram of concentric, scaled copies of a
regular polygon together with the origin. It writes a 10-page PDF in which each
figure is followed by a LaTeX summary page:

1. The Voronoi diagram of $T = \bigcup_{i=0}^{10} S_i \cup \{o\}$.
2. The same diagram with the origin's cell (amber) and its vertices $U$ (red).
3. The diagram of $T \cup U$, with the new vertices that are closer to the origin in blue.
4. The diagram of $T \cup U$, with the new cells of $U$ in light green.
5. The diagram of $T$ with empty disks at its vertices, colored by the distance to
   the nearest site.

The figures are drawn with Cairo; the text pages are compiled with `latex_to_pdf`
and interleaved with `pdf_merge` (`LaTeXCairoExt`). The image shows page 3.

![Voronoi diagram of concentric polygons with the origin cell](../figs/vor_flower.png)

## Running

```bash
julia --project=examples examples/vor_flower.jl [output.pdf]
```

Needs `lualatex` (or `pdflatex`), `pdftocairo`, and `qpdf`.

## Output

- `output/flower.pdf` (or the given path): 10 pages.

## Files

- [`examples/vor_flower.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/vor_flower.jl)
- [`examples/support/runtime.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/support/runtime.jl): output directory and reduced smoke-test sizes.
