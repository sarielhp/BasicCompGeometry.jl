# Disks figure

`disks_figure.jl` is a compact use of the `IpeDraw` high-level API. It draws
two unit disks centered at $(0,0)$ and $(1,0)$, marks and labels their two
intersection points, and adds a legend, a scale bar, and a clipped inset around
the upper intersection. `figure(...; fit=...)` fits the world coordinates to the
page; labels and marks stay in page units.

![Two intersecting disks with legend, scale bar, and inset](../figs/disks_figure.png)

## Running

```bash
julia --project=examples examples/disks_figure.jl
julia --project=examples examples/disks_figure.jl --preview   # open the result in Ipe
```

## Output

- `output/disks_figure.ipe`: editable Ipe source.
- `output/disks_figure.pdf`: cropped vector PDF.

## Files

- [`examples/disks_figure.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/disks_figure.jl)
- [`examples/support/runtime.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/support/runtime.jl): output directory and reduced smoke-test sizes.
