# Vector figures

`IpeDraw` writes editable Ipe 7 figures with geometry and LaTeX labels. Its
high-level API fits world coordinates to a page while keeping label offsets,
marks, and annotations in page units.

## A first figure

Target a `.ipe` path to write editable source without external compilation:

```julia
using BasicCompGeometry
using BasicCompGeometry.IpeDraw

c1 = Circle(point(0.0, 0.0), 1.0)
c2 = Circle(point(1.0, 0.0), 1.0)
p, q = sort(intersections(c1, c2); by=p -> -p.y)

figure("output/disks.ipe"; fit=[c1, c2], margin=12) do fig
    disk = Style(fill_opacity=0.2, pen=:heavier)
    draw!(fig, c1; style=disk, stroke=:blue, fill=:lightblue)
    draw!(fig, c2; style=disk, stroke=:darkgreen, fill=:lightgreen)
    mark!(fig, [p, q])
    label!(fig, p, raw"p"; offset=(6, 4), anchor=:southwest)
    label!(fig, q, raw"\sqrt{q}"; offset=(6, -6), anchor=:northwest)
end
```

Change the target to `output/disks.pdf` to compile a cropped vector PDF and keep
`output/disks.ipe`. PDF targets require Ipe's `ipetoipe` command on `PATH` and
the LaTeX tools needed by the labels. Pass `keep_source=false` when only the PDF
is wanted, or `preview=true` to open the source in the Ipe editor.
Plain LaTeX strings work without `LaTeXStrings`; load that package if using its
`L"..."` literals.

## Styles and page composition

`Style` collects reusable drawing options. `Theme` names a collection of styles;
`publication_theme()` supplies restrained defaults. In an open `figure` block,
insets and clipping preserve the surrounding viewport:

```julia
theme = Theme(region=Style(fill=:lightblue, stroke=:blue, fill_opacity=0.2))
detail_bbox = BBox(point(-0.2, -0.2), point(1.2, 1.2))

figure("output/inset.ipe"; fit=[c1, c2]) do fig
    draw!(fig, [c1, c2]; style=theme.region)
    inset(fig, PageBox(400, 320, 150, 140); fit=detail_bbox) do zoom
        clip_to(zoom, detail_bbox) do clipped
            draw!(clipped, [c1, c2]; style=theme.region)
        end
    end
    legend!(fig, ["feasible" => theme.region]; position=:northwest)
    scale_bar!(fig, 0.5; label=raw"1/2")
end
```

Drawing methods cover points, segments, boxes, circles and arcs, ellipses,
Bézier curves, and splines. Other helpers draw polygons with holes, B-splines,
scoped affine groups, intervals, dimensions, arrows, hatch patterns, layers,
and progressive presentation views.

See the [canvas and composition reference](reference/ipe.md) and the
[drawing and export reference](reference/ipe-drawing.md).

## Multi-page figures in Ipe, PDF, and SVG

One `figure` block can write a document of several pages. `new_page!` finishes
the current Ipe page and starts an empty one; each page fits its own world box.
With `svg=true`, the call also writes one SVG per PDF page, so the editable
`.ipe` file, the PDF, and the SVGs all come from the same drawing code:

```julia
figure("output/steps.pdf"; svg=true) do fig
    fit!(fig, [a, b, c]; margin=10)
    draw!(fig, [a, b, c])                       # page 1
    new_page!(fig)
    fit!(fig, outer; margin=10)
    draw!(fig, [a, b, c])
    draw!(fig, outer; stroke=:red)              # page 2
end
# output/steps.ipe, output/steps.pdf (2 pages), output/steps-1.svg, output/steps-2.svg
```

The PDF is compiled from the `.ipe` file with `ipetoipe`, and the SVGs are
converted from that PDF with Poppler's `pdftocairo`, so every SVG is cropped like
its PDF page. A page with several views yields one PDF page and one SVG per view,
in order. A `.svg` target writes only the SVGs, plus the `.ipe` source unless
`keep_source=false`; `compile_svg` converts an existing canvas or `.ipe` file.
`page_count` returns the number of pages so far.

Ipe crops each page to its visible objects. To give consecutive pages the same
extent, draw the page's world box with `stroke=:white` and wrap drawing that may
leave it in `clip_to`. `draw!` also fills a `CurvePolygon2D` with exact arcs.
`ipe_rgb(r, g, b)` and `ipe_pen(width)` give exact colors and line widths.
The [polar bisectory example](examples/polar_bisectory.md) writes a 13-page
figure this way.

## Native SVG

`write_svg(canvas, base)` writes the same per-page SVG files as `compile_svg`
without compiling a PDF: it converts the Ipe objects directly, resolving the
stylesheet (colors, pens, dashes, arrows, marks, tilings, opacities) with
`parse_stylesheet`. Only the labels go through Ipe: every distinct label is
typeset once by `ipetoipe` (so metrics and alignment are Ipe's own), cut out of
its page with `pdftocairo`, and placed as shared glyphs. Each page is cropped to
its objects, or per view through `VIEWBBOX`. `svg_pages(canvas)` returns the
documents as strings. To use it from `figure` or `open_ipe`, pass
`svg_engine=:native`, or put `:svg_native` in `outputs`.

## Movies

`movie(f, path)` draws a movie: every page of the canvas is a frame.
`new_frame!` starts the next frame and keeps the world transformation and the
layers, so frames need no re-fit; `new_page!` (re-fitted) also starts a frame.
`new_frame!(fig; duration)` sets how long a frame is shown (default `1/fps`), and
`caption!` attaches a caption shown under it in the player:

```julia
movie("output/orbit.html"; outputs=(:svg, :html), fps=10, width=300, height=300) do fig
    fit!(fig, BBox(point(-1.0, -1.0), point(1.0, 1.0)); margin=10)
    for k in 0:39
        k > 0 && new_frame!(fig)
        draw!(fig, Circle(point(0.0, 0.0), 1.0); stroke=:gray)
        mark!(fig, point(cospi(k / 20), sinpi(k / 20)))
        caption!(fig, "step $k")
    end
end
```

![The orbit movie: a mark circling once in 40 frames](figs/orbit_movie.svg)

The frames are converted once by the native SVG writer. An object shared by
several frames is stored once, and objects that are the same drawing moved or
turned (a translated shape, a group drawn with `ipe_group(...; matrix)`, a label)
share one definition (`rigid = false` turns this off). The `.svg` output is a
single animated SVG (CSS keyframes, no script) that plays in browsers, also as an
image, as above; above 4 MB it warns and recommends the player. The `.html`
output is a self-contained player with play, pause, step, scrub, speed, loop and
captions (keys: space, arrows, Home, End; `#frame=k` in the URL opens frame `k`);
it keeps only the current frame's objects in its SVG. `:ipe` and `:pdf` in
`outputs` also keep the frames as an Ipe document.

`write_movie_svg` and `write_movie_html` write either output from a canvas or from
the `MovieData` of `encode_movie`; `movie_svg` and `movie_html` return the text,
and `decode_movie` and `movie_frames` read the frames back. The [polar bisectory
example](examples/polar_bisectory.md) animates three of its pages this way.

## Low-level page coordinates

`open_ipe` exposes the page-coordinate drawing interface:

```julia
using BasicCompGeometry
using BasicCompGeometry.IpeDraw
using LaTeXStrings

open_ipe("output/interval_demo"; caption="Interval estimation", label="fig:demo") do cv
    add_layer!(cv, "intervals")
    add_layer!(cv, "labels")
    set_layer!(cv, "intervals")
    draw_bar!(cv, 50.0, 350.0, 100.0; label_left=L"0", label_right=L"1")
    draw_span!(cv, 100.0, 250.0, 100.0; fill=:lightgreen, stroke=:darkgreen)
    draw_dimension!(cv, 100.0, 250.0, 130.0; label=L"\Delta \le \varepsilon", arrow=:both)
    set_layer!(cv, "labels")
    draw_point!(cv, 175.0, 100.0; stroke=:darkblue, fill=:darkblue, shape=:disk)
    draw_label!(cv, 175.0, 85.0, L"\mu"; halign=:center)
end
```

## Layers, views, and per-view cropping

An Ipe page can hold several views, each showing a subset of the page's layers;
`ipetoipe -pdf` writes every view as a separate PDF page, which suits
step-by-step slides and figure sequences. By default Ipe crops all views of a
page to the bounding box of the whole page, so an early view showing a small
part of the figure carries the blank space of the later ones.

Ipe crops a view that contains the special `VIEWBBOX` layer to its own visible
objects instead. The layer may stay empty. Add it to each view that should be
cropped independently, either explicitly:

```julia
add_layer!(fig, "VIEWBBOX")
add_view!(fig, ["alpha", "VIEWBBOX"]; active="alpha")
```

or with the `autocrop` flag, which registers the layer and appends it to the
view:

```julia
figure("output/views.pdf"; fit=[outer]) do fig
    layer(fig, "triangle") do f
        draw!(f, [a, b, c])
    end
    layer(fig, "circumcircle") do f
        draw!(f, outer)
    end
    add_view!(fig, ["triangle"]; autocrop=true)                  # tight around the triangle
    add_view!(fig, ["triangle", "circumcircle"]; autocrop=true)  # tight around the circle
end
```

When a page has no explicit views, IpeDraw emits a single view of all layers.
The [view autocrop example](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/ipe_view_autocrop.jl)
writes the same three-view page with and without cropping and prints the PDF
page sizes of both.

## Complete examples

The [convex hull figure](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/convex_hull_figure.jl)
draws the hull and diameter of 35 deterministic points, with math labels, a
legend, a scale bar, and an inset. Run `./examples/convex_hull_figure.jl` from
the repository to produce `output/convex_hull_figure.ipe` and
`output/convex_hull_figure.pdf`. The script was generated with Gemini Flash and
uses [QuickEnv.jl](https://github.com/sarielhp/QuickEnv.jl) for dependencies.

See also the
[conceptual figure example](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/ipe_conceptual_figure.jl)
and the [full example catalog](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/README.md).
