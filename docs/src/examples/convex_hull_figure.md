# Convex hull figure

`convex_hull_figure.jl` is a standalone figure script built on `IpeDraw`. It
generates 35 deterministic random points in $[0,10]^2$, computes their convex
hull, and finds the diameter pair by comparing all pairs of hull vertices. The
Ipe figure shows the filled hull, the points, the diameter segment with LaTeX
labels ($p$, $q$, $D = \operatorname{diam}(P)$), a named `Theme`, a legend,
a scale bar, and a zoomed inset around one diameter endpoint.

![Convex hull, diameter, legend, scale bar, and inset](../figs/convex_hull_figure.png)

## Running

The script loads its dependencies through [QuickEnv.jl](https://github.com/sarielhp/QuickEnv.jl),
so it can run without `--project`:

```bash
./examples/convex_hull_figure.jl
julia --project=examples examples/convex_hull_figure.jl
```

## Output

- `output/convex_hull_figure.ipe`: editable Ipe source.
- `output/convex_hull_figure.pdf`: cropped vector PDF, compiled with `ipetoipe`.

## Files

- [`examples/convex_hull_figure.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/convex_hull_figure.jl)
- [`examples/support/runtime.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/support/runtime.jl): output directory and reduced smoke-test sizes.
