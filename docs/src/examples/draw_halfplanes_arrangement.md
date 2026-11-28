# Halfplane arrangement faces and depth

`draw_halfplanes_arrangement.jl` reads a set of halfplanes from a file (or
generates random ones), computes their default view and the vertical
decomposition inside it, and rebuilds the convex faces of the arrangement from
chains of adjacent vertical trapezoids. It writes a two-page PDF:

1. The faces, each filled with a distinct soft color, with the boundary lines.
2. A depth heatmap (Viridis colors by face depth, the number of halfplanes
   containing the face), with inward tick marks along every boundary line.

Without `--input`, it reads `output/pruned_halfplanes_k5.txt` if that file exists
(written by `prune_halfplanes_depth.jl 5`), and otherwise generates `--n` random
halfplanes. The image shows page 2.

![Depth heatmap of a halfplane arrangement with inward whiskers](../figs/draw_halfplanes_arrangement.png)

## Running

```bash
julia --project=examples examples/draw_halfplanes_arrangement.jl [--input file.txt] [--output file.pdf] [--n 12]
julia --project=examples examples/draw_halfplanes_arrangement.jl --input output/pruned_halfplanes_k5.txt
```

## Output

- `output/halfplanes_arrangement.pdf` (or the `--output` path): two pages.

## Files

- [`examples/draw_halfplanes_arrangement.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/draw_halfplanes_arrangement.jl)
- [`examples/prune_halfplanes_depth.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/prune_halfplanes_depth.jl): produces input files.
- [`examples/support/runtime.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/support/runtime.jl): output directory and reduced smoke-test sizes.
