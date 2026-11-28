# BasicCompGeometry.jl

[![Build Status](https://github.com/sarielhp/BasicCompGeometry.jl/workflows/Documentation/badge.svg)](https://github.com/sarielhp/BasicCompGeometry.jl/actions)
[![Coverage](https://codecov.io/gh/sarielhp/BasicCompGeometry.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/sarielhp/BasicCompGeometry.jl)
[![Documentation](https://img.shields.io/badge/docs-latest-blue.svg)](https://sarielhp.github.io/BasicCompGeometry.jl/dev)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

Computational-geometry primitives, spatial data structures, algorithms, and
vector figures for Julia. The package provides points, segments, and bounding
boxes in arbitrary dimensions; matrix-backed point sequences; convex hulls,
diameter algorithms, discrete (lattice) hulls, polygon triangulation, bounding box trees, WSPD,
and metric space algorithms. A built-in Ipe backend (`IpeDraw`) draws these
objects directly as editable Ipe 7 figures and cropped vector PDFs with LaTeX labels.
The core keeps a small dependency set, with optional Cairo and LaTeX extensions.

## Installation

Requires Julia 1.10 or newer. Install the development version described here:

```julia
using Pkg
Pkg.add(url="https://github.com/sarielhp/BasicCompGeometry.jl")
```

For a release available in General, use `Pkg.add("BasicCompGeometry")`.

## Quick start

```julia
using BasicCompGeometry

p = point(0.0, 0.0)
q = point(3.0, 4.0)
dist(p, q)                            # 5.0
is_inside(point(1.0, 1.0), BBox(p, q)) # true

points = PntSeq([p, q, point(0.0, 4.0), point(1.0, 2.0)])
hull = convex_hull(points; kernel=ExactKernel())
exact_diameter(points)              # 5.0
```

The package targets research code, experiments, and figure generation. Most
algorithms use floating-point decisions. `ExactKernel()` supports exact predicates
in selected operations, including the 2D hull; it does not make every algorithm
or construction exact. See the [numerical scope](docs/src/kernels.md).

## Ipe figures

`IpeDraw` is part of the core package and needs no extra Julia dependencies. It
writes Ipe 7 XML directly from geometric objects, fits world coordinates to the
page, and keeps label offsets and marks in page units:

```julia
using BasicCompGeometry, BasicCompGeometry.IpeDraw

pts = PntSeq([point(cos(t), sin(2t)) for t in 0.3:0.7:6.0])
figure("output/hull.pdf"; fit=pts, margin=12) do fig
    draw!(fig, convex_hull(pts); stroke=:blue, fill=:lightblue, fill_opacity=0.3)
    mark!(fig, pts)
    label!(fig, pts[1], raw"p_1"; offset=(6, 4), anchor=:southwest)
end
```

A `.pdf` target also keeps `output/hull.ipe` for editing in Ipe. It needs Ipe's
`ipetoipe` and LaTeX on `PATH`, whereas a `.ipe` target needs neither.
`open_ipe` adds a LaTeX `\begin{figure}` fragment and page-coordinate drawing.
`new_page!` starts another page, and `svg=true` adds one SVG per PDF page, so a
multi-page figure gets editable Ipe, PDF, and SVG versions from one program
(`write_svg` converts pages to SVG directly, with labels typeset by Ipe).
`movie` turns the pages of a canvas into frames, written as an animated SVG and
a self-contained HTML player.
Styles, themes, layers, multi-view pages (slides) with per-view cropping,
insets, clipping, legends, scale bars, arrows, and dimension markers are covered
in the [vector figures guide](docs/src/figures.md).

## Documentation and examples

- [Documentation](https://sarielhp.github.io/BasicCompGeometry.jl/dev): guides and API reference.
- [Imports and Extras](docs/src/imports.md): the v0.5.0 split into 130 default exports and 91 opt-in public helpers.
- [Migration notes](CHANGELOG.md#050---unreleased): the complete list of moved exports.
- [Example catalog](examples/README.md): ready-to-run geometry and figure programs; the documentation has [a page per example](docs/src/examples/index.md).
- [Vector figures](docs/src/figures.md): editable Ipe source and cropped vector PDFs.
- [Cairo and LaTeX](docs/src/cairo.md): optional drawing extensions and math labels.
- [About](docs/src/about.md): origins, AI contributions, code ownership, and maintenance.

[`examples/convex_hull_figure.jl`](examples/convex_hull_figure.jl) draws a hull
and diameter with math labels, a legend, a scale bar, and an inset:

<p align="center">
  <img src="assets/convex_hull_figure.svg" alt="Convex hull and diameter figure" width="550" />
</p>

Bug reports with a small reproducing example are welcome. Maintenance is
best-effort, with correctness bugs prioritized. Distributed under the [MIT License](LICENSE).
