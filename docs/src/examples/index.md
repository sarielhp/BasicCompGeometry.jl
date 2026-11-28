# Examples

The [`examples/`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples) directory holds runnable programs that use
`BasicCompGeometry.jl`. Each graphics-producing example has its own page below,
with a description, a rendered frame, its outputs, and its source files.

## Running the examples

Prepare the examples environment against your checkout once:

```bash
julia --startup-file=no --project=examples -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'
```

Then run an example from the repository root:

```bash
julia --project=examples examples/<script>.jl [args...]
```

Some entry points use `@main`, so the examples need Julia 1.11 or newer. Set
`QUICKENV_DISABLE_AUTO=true` for reproducible runs in this environment; otherwise
scripts that load QuickEnv may select its automatic shared environment.
Generated files go to `output/`, or to the directory named by
`BCG_EXAMPLE_OUTPUT_DIR`. `BCG_EXAMPLE_SMOKE=true` shrinks input sizes, sample
counts, and animation lengths; the automated smoke tests
(`ruby test/example_smoke.rb`) run every example this way.

Figure examples need Ipe (`ipetoipe`) for Ipe/PDF output, a LaTeX installation,
`pdftocairo`, and `qpdf`; animated examples also need `ffmpeg`.

## Figure examples

| Example | What it shows |
|:--------|:--------------|
| [Convex hull figure](convex_hull_figure.md) | Ipe figure of a hull and its diameter with labels, legend, scale bar, and inset |
| [Disks figure](disks_figure.md) | Compact `IpeDraw` figure of two intersecting disks |
| [Conceptual Ipe figure](ipe_conceptual_figure.md) | Page-coordinate Ipe diagram with a LaTeX `figure` fragment |
| [Ipe view autocrop](ipe_view_autocrop.md) | Several views of one Ipe page, each cropped to its own objects |
| [Polar duality and bisector arcs](polar_bisectory.md) | Multi-page figure of polar duality, bisector arcs, and staircases |
| [Polygon triangulation](polygon_triangulation.md) | Plane-sweep, Seidel, and ear-clipping triangulation benchmark and figure |
| [Discrete hull of a disk](discrete_hull_disk.md) | Output-sensitive lattice hull of a large disk, verified and drawn |
| [Longest convex subset](longest_convex_subset.md) | Largest subset of random points in convex position |
| [Bisector cell of tangent lines](bisector_cell.md) | Cell of the origin among parabolic bisectors |
| [Voronoi cell against the unit square](sq_vs_point.md) | Parabolic Voronoi cells, area surface, heat map, and animation |
| [Points, grid cells, and Voronoi cells](points_and_bins.md) | Singleton grid cells, curved cells, and Voronoi cells as PDF, GIF, and HTML |
| [Prophet Voronoi diagram](prophet.md) | Voronoi diagrams on the torus and the largest cell |
| [Voronoi flower](vor_flower.md) | Concentric polygons, their Voronoi diagram, and LaTeX summary pages |
| [Halfplane arrangement faces and depth](draw_halfplanes_arrangement.md) | Arrangement faces and a depth heatmap |
| [Random halfplanes depth](rand_halfplanes_depth.md) | Vertical decomposition and arrangement depth |
| [Diameter on the sphere](sphere_diameter.md) | Bounding box tree drawing and approximate vs. exact diameter |

## Console examples

These programs print results and produce no graphics.

- [`ann.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/ann.jl): compares four nearest-neighbor searches over a
  bounding box tree (exact linear scan, `approx_nn`, the greedy `silly_nn`, and
  `hybrid_nn`), reporting the average distance ratio to the exact answer and the
  running times. Usage: `examples/ann.jl <n> <d> <q> [c]` (points, dimension,
  queries, approximation parameter).
- [`polarity.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/polarity.jl): checks numerically that point–plane polarity
  with respect to the unit sphere is an involution, `polar(polar(x)) == x`, in
  several dimensions (in 2D, for lines).
- [`prune_halfplanes_depth.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/prune_halfplanes_depth.jl): generates $6k$
  random halfplanes (or reads a file) and greedily removes halfplanes while every
  trapezoid center of the arrangement keeps depth at least $k$; writes the
  remaining set to `output/pruned_halfplanes_k<k>.txt`, which
  [the arrangement drawing example](draw_halfplanes_arrangement.md) can read.
  Usage: `examples/prune_halfplanes_depth.jl [k] [--input file] [--output file]`.
- [`misc/monte_carlo_area.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/misc/monte_carlo_area.jl): builds the parabolic
  Voronoi cell of a point against the sides of the unit square as a
  `CurvePolygon2D`, and compares Monte Carlo area estimates ($10^4$ to $10^7$
  samples, using `is_inside`) with a reference area from boundary sampling.

### Development scripts

The scripts in [`examples/dev/`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/dev) verify and benchmark the subspace
diameter approximations (`approx_diam_subspace`, WSPD- and FST-based):

| Script | Purpose |
|:-------|:--------|
| `verify_subspace_diam.jl` | Compares both approximations with the exact diameter against their bounds |
| `verify_multi_scale.jl` | The same check across dimensions, sizes, and accuracies |
| `compare_subspace_diam.jl` | Compares the two approximations at scale |
| `compare_subspace_diam_batch.jl` | Paired comparison for one size and accuracy |
| `benchmark_subspace_diam.jl` | Benchmarks exact, WSPD, and FST diameters across sizes and accuracies |

The [example catalog](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/README.md) in the repository has further notes on each
program.
