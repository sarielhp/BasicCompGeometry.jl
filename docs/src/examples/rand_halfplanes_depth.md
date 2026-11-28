# Random halfplanes depth

`rand_halfplanes_depth.jl` generates $n$ random halfplanes (default 100),
computes their default view and the vertical decomposition of their boundary
lines inside it, and evaluates the depth (the number of halfplanes containing
the point) at the center of every trapezoid. The total depth of the arrangement
is the minimum of these depths. It prints arrangement statistics, checks that the
trapezoid areas add up to the area of the view, and, with `--plot`, draws the
decomposition with each trapezoid colored by depth (blue for low, red for high).

![Vertical decomposition colored by depth](../figs/rand_halfplanes_depth.png)

## Running

```bash
julia --project=examples examples/rand_halfplanes_depth.jl [n] [seed] [--plot]
julia --project=examples examples/rand_halfplanes_depth.jl 100 42 --plot
```

## Output

- `output/rand_halfplanes_depth.pdf` (with `--plot`).
- Console: area check, depth statistics, and the total depth.

## Files

- [`examples/rand_halfplanes_depth.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/rand_halfplanes_depth.jl)
- [`examples/support/runtime.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/support/runtime.jl): output directory and reduced smoke-test sizes.
