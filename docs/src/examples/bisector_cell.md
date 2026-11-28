# Bisector cell of tangent lines

`bisector_cell.jl` generates 10 random lines tangent to the unit square and
computes the bisector of each line with the origin, a parabola with the origin
as focus and the line as directrix. It then builds the cell of the origin in the
arrangement of these parabolas as a `CurvePolygon2D` and draws the parabolas, the
square, the cell, and the origin with Cairo.

![Parabolic bisectors and the cell of the origin](../figs/bisector_cell.png)

## Running

```bash
julia --project=examples examples/bisector_cell.jl
```

## Output

- `output/bisector_cell.pdf`: single-page PDF.

## Files

- [`examples/bisector_cell.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/bisector_cell.jl)
- [`examples/support/runtime.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/support/runtime.jl): output directory and reduced smoke-test sizes.
