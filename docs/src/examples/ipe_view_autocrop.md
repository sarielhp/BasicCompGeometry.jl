# Ipe view autocrop

`ipe_view_autocrop.jl` draws a triangle, its incircle, and its circumcircle on
separate layers of one Ipe page, with three views that reveal them one after the
other. `ipetoipe -pdf` writes each view as one PDF page. Ipe normally crops every
view to the whole page; `add_view!(fig, layers; autocrop=true)` adds Ipe's special
`VIEWBBOX` layer to a view, so that the view is cropped to its own visible objects.
The script writes the page with and without cropping and prints the PDF page
sizes of both, for example:

```text
ipe_view_autocrop   481.294 x 243.146; 481.294 x 243.146; 481.8 x 481.8
ipe_view_nocrop     481.8 x 481.8; 481.8 x 481.8; 481.8 x 481.8
```

The image shows the third view (all three layers).

![Triangle with its incircle and circumcircle](../figs/ipe_view_autocrop.png)

## Running

```bash
julia --project=examples examples/ipe_view_autocrop.jl
```

## Output

- `output/ipe_view_autocrop.ipe`, `output/ipe_view_autocrop.pdf`: cropped views (3 pages).
- `output/ipe_view_nocrop.ipe`, `output/ipe_view_nocrop.pdf`: uncropped views (3 pages).

## Files

- [`examples/ipe_view_autocrop.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/ipe_view_autocrop.jl)
- [`examples/support/runtime.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/support/runtime.jl): output directory and reduced smoke-test sizes.
