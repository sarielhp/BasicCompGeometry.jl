# Polar duality and bisector arcs

`polar_bisectory.jl` builds a 13-page figure for a point set ``P``, and writes it
as an editable Ipe file, a PDF, and one SVG per page. All three come from the
same IpeDraw drawing code. The pages show:

1. the points of ``P`` and the origin;
2. the convex hull of ``P``;
3. the polar points of the hull's supporting lines, their convex hull ``Q``, the
   polar lines of the hull vertices, and the unit circle;
4. the inversions of the halved hull edges: circular arcs with shaded sectors;
5. the full circles inverted from the supporting lines of the halved edges;
6. the curve polygon `CP` bounded by these arcs, around ``Q``;
7. a tangent line to ``Q`` at a random angle ``\alpha``, its tangency point
   ``q``, and its intersections ``u`` and ``v`` with `CP`
   (`tangent_intersections_cp`);
8. ``u`` and ``v`` as periodic functions of ``\alpha``
   (`before_tangent_to_polygon`, `after_tangent_to_polygon`);
9. the intervals between the two functions;
10. a staircase walk between the two functions with horizontal ray shooting,
    ending at its first self-intersection;
11. the tangent lines to ``Q`` at the staircase walls;
12. the polygon formed by those tangent lines (shown below);
13. the polar points of those lines, with disks through the origin.

![The polygon formed by the staircase tangent lines, inside CP](../figs/polar_bisectory.png)

## One figure, three formats

`figure` with a `.pdf` target and `svg=true` writes the `.ipe` source, compiles
it to a PDF with `ipetoipe`, and converts every PDF page to SVG with
`pdftocairo`. Inside the block, `new_page!` starts the next Ipe page, and each
page fits its own world box:

```julia
figure("output/bisectory_random.pdf"; svg = true, width = 500, height = 500) do fig
    fit!(fig, bb12; margin = 10)          # page 1
    mark!(fig, points)
    new_page!(fig)                        # page 2
    fit!(fig, bb12; margin = 10)
    draw!(fig, hull; stroke = :red)
    # ... pages 3-13
end
```

The pages use the other IpeDraw additions too. `draw!` fills a
`CurvePolygon2D` with exact arcs (the region `CP` and the sectors).
`ipe_rgb` and `ipe_pen` set exact colors and line widths, and `layer` and
`clip_to` group and clip the drawing. The Ipe file keeps the 13 pages, their
layers, and the LaTeX labels editable.

The `movie*` modes animate pages 10, 12, and 13 as the staircase start sweeps
``[0, 2\pi)``. They call the same page code inside `movie(...)`: each frame is an
IpeDraw page, and the frames are encoded once as an animated SVG and once as a
self-contained HTML player. The combined movie places two pages side by side with
`inset`.

## Running

```bash
julia --project=examples examples/polar_bisectory.jl default    # random points
julia --project=examples examples/polar_bisectory.jl --all      # + square and regular 20-gon
julia --project=examples examples/polar_bisectory.jl movie      # page 10 as SVG/HTML movie
```

`movie_12`, `movie_cover`, and `movie_all` animate pages 12 and 13, or all of
them. All modes need Ipe (`ipetoipe`) and LaTeX; the figure modes also need
Poppler (`pdftocairo`), which the movies use to cut out the typeset labels.

## Output

- `output/bisectory_random.ipe`, `.pdf` (13 pages), and
  `output/bisectory_random-1.svg` to `-13.svg`.
- With `--all`, the same for `bisectory_square` and `bisectory_20`.
- Movie modes: `output/staircase.svg` and `.html`, and likewise
  `staircase_12`, `staircase_cover`, and `staircase_all`.

## Files

- [`examples/polar_bisectory.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/polar_bisectory.jl)
- [`examples/support/runtime.jl`](https://github.com/sarielhp/BasicCompGeometry.jl/blob/main/examples/support/runtime.jl): output directory and reduced smoke-test sizes.
