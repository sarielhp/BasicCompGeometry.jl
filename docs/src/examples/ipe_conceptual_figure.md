# Conceptual Ipe figure

`ipe_conceptual_figure.jl` draws a conceptual (non-geometric) diagram of an
inverse-estimation step with the low-level, page-coordinate `IpeDraw` interface:
interval bars, highlighted spans, dimension arrows, dashed arrows between levels,
points, and LaTeX labels on separate layers. It uses `open_ipe`, which writes the
Ipe source, the compiled PDF, and a LaTeX `figure` fragment in one call.

![Inverse-estimation diagram with interval bars and LaTeX labels](../figs/ipe_conceptual_figure.png)

## Running

```bash
julia --project=examples examples/ipe_conceptual_figure.jl
```

## Output

- `output/inverse_estimation_demo.ipe`: editable Ipe source.
- `output/inverse_estimation_demo.pdf`: cropped vector PDF.
- `output/inverse_estimation_demo_fig.tex`: LaTeX figure fragment for `\input`.

## Files

- [`examples/ipe_conceptual_figure.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/ipe_conceptual_figure.jl)
- [`examples/support/runtime.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/support/runtime.jl): output directory and reduced smoke-test sizes.
