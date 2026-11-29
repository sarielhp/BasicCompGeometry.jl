# Each IpeDraw feature on its own page, rendered three ways from the one Ipe
# document (iperender on the .ipe, pdftocairo on the PDF from ipetoipe, and
# rsvg-convert on the per-page SVG), and compared with an independent drawing of
# the same feature made directly with Cairo from the stylesheet's values.
# LaTeX labels are compared with their boxes as measured by a separate LaTeX run.
#
# Needs Ipe, LaTeX, Poppler and librsvg: runs only with BCG_TEST_EXTERNAL_TOOLS=true.
# Failing pages are written to output/tmp/ipe_features/ (rendered and reference PNGs).

module IpeFeatureTest

using Test
using Printf
using Cairo
using BasicCompGeometry
using BasicCompGeometry.IpeDraw
import BasicCompGeometry: CurvePolygon2D

const W = 200.0          # page size in pt
const H = 140.0
const RES = 4.0          # raster pixels per pt (288 dpi)
const TOL_PT = 1.25      # geometric tolerance between renderings, pt
const DEBUG_DIR = normpath(joinpath(@__DIR__, "..", "output", "tmp", "ipe_features"))
const STYLE_FILE = normpath(joinpath(@__DIR__, "..", "assets", "default.ipe"))

# ---------------------------------------------------------------------------
# Stylesheet values (data shared by both paths; later definitions win, as in Ipe)
# ---------------------------------------------------------------------------

function stylesheet_table(kind::AbstractString)
    table = Dict{String,String}()
    pat = Regex("<$kind name=\"([^\"]*)\" value=\"([^\"]*)\"")
    for m in eachmatch(pat, read(STYLE_FILE, String))
        table[m.captures[1]] = m.captures[2]
    end
    return table
end

const COLORS = stylesheet_table("color")
const PENS = stylesheet_table("pen")
const DASHES = stylesheet_table("dashstyle")

function rgb(name::Symbol)
    s = String(name)
    s == "black" && return (0.0, 0.0, 0.0)
    s == "white" && return (1.0, 1.0, 1.0)
    v = occursin(' ', s) || tryparse(Float64, s) !== nothing ? s : COLORS[s]
    parts = parse.(Float64, split(v))
    return length(parts) == 1 ? (parts[1], parts[1], parts[1]) : Tuple(parts)
end

pen_width(name::Symbol) =
    name == :normal ? 0.4 :
    something(
        tryparse(Float64, String(name)),
        tryparse(Float64, get(PENS, String(name), "")),
    )

function dash_pattern(name::Symbol)
    name in (:solid, :none, :normal) && return Float64[]
    m = match(r"\[([^\]]*)\]", DASHES[String(name)])
    return parse.(Float64, split(m.captures[1]))
end

# ---------------------------------------------------------------------------
# The Cairo reference: page coordinates in pt, y up
# ---------------------------------------------------------------------------

mutable struct RefImg
    buf::Matrix{UInt32}
    surface::Cairo.CairoSurface
    cr::Cairo.CairoContext
end

function RefImg(w::Int, h::Int)
    buf = zeros(UInt32, w, h)
    surface = CairoImageSurface(buf, Cairo.FORMAT_ARGB32; flipxy = false)
    cr = CairoContext(surface)
    set_source_rgb(cr, 1, 1, 1)
    paint(cr)
    translate(cr, 0, h)
    scale(cr, w / W, -h / H)
    set_line_join(cr, Cairo.CAIRO_LINE_JOIN_ROUND)
    set_line_cap(cr, Cairo.CAIRO_LINE_CAP_BUTT)
    return RefImg(buf, surface, cr)
end

src!(r::RefImg, c::Symbol, alpha = 1.0) = set_source_rgba(r.cr, rgb(c)..., alpha)

# Build a path with `build(cr)`, then fill and/or stroke it like Ipe.
function paint_path!(
    r::RefImg,
    build;
    stroke = :black,
    fill = :none,
    pen = :normal,
    dash = :solid,
    opacity = 1.0,
    stroke_opacity = 1.0,
    eofill = false,
)
    cr = r.cr
    new_path(cr)
    build(cr)
    if fill != :none
        set_fill_type(
            cr,
            eofill ? Cairo.CAIRO_FILL_RULE_EVEN_ODD : Cairo.CAIRO_FILL_RULE_WINDING,
        )
        src!(r, fill, opacity)
        stroke == :none ? Cairo.fill(cr) : fill_preserve(cr)
    end
    if stroke != :none
        src!(r, stroke, stroke_opacity)
        set_line_width(cr, pen_width(pen))
        set_dash(cr, dash_pattern(dash), 0.0)
        Cairo.stroke_transformed(cr)
        set_dash(cr, Float64[], 0.0)
    end
    new_path(cr)
end

poly!(cr, pts; close = true) = (
    move_to(cr, pts[1]...);
    foreach(p -> line_to(cr, p...), pts[2:end]);
    close && close_path(cr)
)

# Arrowhead `shape` (:normal or :pointed) of size 7 at `tip`, pointing along `dir`.
function arrowhead!(
    r::RefImg,
    tip,
    dir,
    shape::Symbol,
    color::Symbol,
    pen::Symbol;
    size = 7.0,
)
    d = dir ./ hypot(dir...)
    n = (-d[2], d[1])
    at(u, v) =
        (tip[1] + size * (u * d[1] + v * n[1]), tip[2] + size * (u * d[2] + v * n[2]))
    pts =
        shape == :pointed ? [at(0, 0), at(-1, 1 / 3), at(-0.8, 0), at(-1, -1 / 3)] :
        [at(0, 0), at(-1, 1 / 3), at(-1, -1 / 3)]
    paint_path!(r, cr -> poly!(cr, pts); stroke = color, fill = color, pen = pen)
end

# Mark of `shape` at p with symbol size s (stroke color c, fill color f), per default.ipe.
function mark!(r::RefImg, p, shape::Symbol, s, c::Symbol, f::Symbol)
    sq(h) = [
        (p[1] - h, p[2] - h),
        (p[1] + h, p[2] - h),
        (p[1] + h, p[2] + h),
        (p[1] - h, p[2] + h),
    ]
    disk(cr, rad) = (new_sub_path(cr); arc(cr, p[1], p[2], rad, 0, 2pi))
    ring(cr, a, b) = (disk(cr, a); disk(cr, b))
    if shape == :disk
        paint_path!(r, cr -> disk(cr, 0.6s); stroke = :none, fill = c)
    elseif shape == :circle
        paint_path!(r, cr -> ring(cr, 0.6s, 0.4s); stroke = :none, fill = c, eofill = true)
    elseif shape == :fdisk
        paint_path!(r, cr -> disk(cr, 0.5s); stroke = :none, fill = f)
        paint_path!(r, cr -> ring(cr, 0.6s, 0.4s); stroke = :none, fill = c, eofill = true)
    elseif shape == :square
        paint_path!(r, cr -> poly!(cr, sq(0.6s)); stroke = :none, fill = c)
    elseif shape == :box
        paint_path!(
            r,
            cr -> (poly!(cr, sq(0.6s)); poly!(cr, sq(0.4s)));
            stroke = :none,
            fill = c,
            eofill = true,
        )
    elseif shape == :fsquare
        paint_path!(r, cr -> poly!(cr, sq(0.5s)); stroke = :none, fill = f)
        paint_path!(
            r,
            cr -> (poly!(cr, sq(0.6s)); poly!(cr, sq(0.4s)));
            stroke = :none,
            fill = c,
            eofill = true,
        )
    elseif shape == :cross
        bar1 = [(-0.43, -0.57), (0.57, 0.43), (0.43, 0.57), (-0.57, -0.43)]
        bar2 = [(-0.43, 0.57), (0.57, -0.43), (0.43, -0.57), (-0.57, 0.43)]
        for b in (bar1, bar2)
            paint_path!(
                r,
                cr -> poly!(cr, [(p[1] + s * u, p[2] + s * v) for (u, v) in b]);
                stroke = :none,
                fill = c,
            )
        end
    end
end

# Cubic Bézier pieces of a uniform cubic B-spline (closed: periodic).
function bspline_beziers(P; closed::Bool)
    Q = closed ? P : vcat([P[1], P[1]], P, [P[end], P[end]])  # open: clamped ends
    n = length(Q)
    segs = Tuple{NTuple{2,Float64},NTuple{2,Float64},NTuple{2,Float64},NTuple{2,Float64}}[]
    lerp(a, b, t) = (a[1] + t * (b[1] - a[1]), a[2] + t * (b[2] - a[2]))
    for i in 1:(closed ? n : n-3)
        p0, p1, p2, p3 = (Q[mod1(i + k, n)] for k in 0:3)
        b1 = lerp(p1, p2, 1 / 3)
        b2 = lerp(p1, p2, 2 / 3)
        b0 = lerp(lerp(p0, p1, 2 / 3), b1, 0.5)
        b3 = lerp(b2, lerp(p2, p3, 1 / 3), 0.5)
        push!(segs, (b0, b1, b2, b3))
    end
    return segs
end

# ---------------------------------------------------------------------------
# Raster reading and comparison
# ---------------------------------------------------------------------------

# RGB planes in [0, 1], composited on white.
function read_rgb(path::AbstractString)
    png = read_from_png(path)
    w, h = Int(png.width), Int(png.height)
    buf = zeros(UInt32, w, h)
    img = CairoImageSurface(buf, Cairo.FORMAT_ARGB32; flipxy = false)
    cr = CairoContext(img)
    set_source_rgb(cr, 1, 1, 1)
    paint(cr)
    set_source_surface(cr, png, 0, 0)
    paint(cr)
    Cairo.flush(img)
    return planes(img.data)
end

function planes(buf::Matrix{UInt32})
    ch(s) = Float32.((buf .>> s) .& 0xff) ./ 255.0f0
    return (ch(16), ch(8), ch(0))
end

deficit(img) = 3.0f0 .- (img[1] .+ img[2] .+ img[3])
ink(img; level = 0.08f0) = deficit(img) .> level

# Mean color of the interior of the ink (ink pixels whose neighbors are all ink),
# so that antialiased edges, which depend on pixel phase, do not count. Ink thinner
# than three pixels has no interior: then the darkest 30% of the ink is used.
function core_color(img)
    M = ink(img)
    M .&= .!dilate(.!M, 1)
    if !any(M)
        d = deficit(img)
        M = d .>= 0.7f0 * maximum(d)
    end
    return Tuple(sum(c[M]) / max(count(M), 1) for c in img)
end

# Square dilation of a mask by r pixels, through 2-D prefix sums.
function dilate(m::BitMatrix, r::Int)
    w, h = size(m)
    S = zeros(Int, w + 1, h + 1)
    for y in 1:h, x in 1:w
        S[x+1, y+1] = m[x, y] + S[x, y+1] + S[x+1, y] - S[x, y]
    end
    out = falses(w, h)
    for y in 1:h, x in 1:w
        x0, x1, y0, y1 = max(x - r, 1), min(x + r, w), max(y - r, 1), min(y + r, h)
        out[x, y] = S[x1+1, y1+1] - S[x0, y1+1] - S[x1+1, y0] + S[x0, y0] > 0
    end
    return out
end

crop(m, w, h) = m[1:w, 1:h]

# How far apart two renderings are: the fraction of each one's ink farther than
# TOL_PT from the other's ink, the ratio of their ink mass (total darkness, which
# antialiasing preserves), and their core ink colors.
function compare(a, b)
    w = min(size(a[1], 1), size(b[1], 1))
    h = min(size(a[1], 2), size(b[1], 2))
    a, b = map(c -> crop(c, w, h), a), map(c -> crop(c, w, h), b)
    A, B = ink(a), ink(b)
    r = round(Int, TOL_PT * RES)
    na, nb = count(A), count(B)
    stray_a = na == 0 ? 1.0 : count(A .& .!dilate(B, r)) / na
    stray_b = nb == 0 ? 1.0 : count(B .& .!dilate(A, r)) / nb
    ratio = sum(deficit(a)) / max(sum(deficit(b)), 1.0f-6)
    return (;
        stray_a,
        stray_b,
        ratio,
        color_a = core_color(a),
        color_b = core_color(b),
        na,
        nb,
    )
end

function similar_enough(m; stray = 0.02, ratio = (0.85, 1.18), color_tol = 0.1)
    m.na > 0 && m.nb > 0 || return false
    m.stray_a <= stray && m.stray_b <= stray || return false
    ratio[1] <= m.ratio <= ratio[2] || return false
    return maximum(abs.(m.color_a .- m.color_b)) <= color_tol
end

# Ink bounding box in page coordinates (pt, y up): (x0, y0, x1, y1).
function ink_box(img)
    M = ink(img)
    any(M) || return nothing
    w, h = size(M)
    xs = findall(vec(any(M; dims = 2)))
    ys = findall(vec(any(M; dims = 1)))
    sx, sy = w / W, h / H
    return ((xs[1] - 1) / sx, H - ys[end] / sy, xs[end] / sx, H - (ys[1] - 1) / sy)
end

# ---------------------------------------------------------------------------
# Features: name => (draw with IpeDraw, draw the Cairo reference)
# ---------------------------------------------------------------------------

P(x, y) = point(Float64(x), Float64(y))
const MID = (100.0, 70.0)

function geometric_features()
    F = Pair{String,Tuple{Function,Function}}[]
    add!(name, ipe, ref) = push!(F, name => (ipe, ref))

    for shape in (:disk, :circle, :box, :square, :cross, :fdisk, :fsquare)
        add!(
            "mark $shape",
            c -> draw_point!(
                c,
                P(MID...);
                shape,
                size = Symbol("20"),
                stroke = :red,
                fill = :blue,
            ),
            r -> mark!(r, MID, shape, 20.0, :red, :blue),
        )
    end
    for dash in (:solid, :dashed, :dotted, Symbol("dash dotted"), Symbol("dash dot dotted"))
        add!(
            "segment dash=$dash",
            c -> draw_segment!(c, P(20, 70), P(180, 70); pen = :fat, dash),
            r -> paint_path!(
                r,
                cr -> poly!(cr, [(20, 70), (180, 70)]; close = false);
                pen = :fat,
                dash,
            ),
        )
    end
    for pen in (:normal, :heavier, :fat, :ultrafat, ipe_pen(4))
        add!(
            "segment pen=$pen",
            c -> draw_segment!(c, P(20, 20), P(180, 120); pen, stroke = :darkblue),
            r -> paint_path!(
                r,
                cr -> poly!(cr, [(20, 20), (180, 120)]; close = false);
                pen,
                stroke = :darkblue,
            ),
        )
    end
    for (arr, rarr) in
        ((:normal, :none), (:pointed, :none), (:none, :normal), (:pointed, :normal))
        add!(
            "segment arrow=$arr rarrow=$rarr",
            c -> draw_segment!(
                c,
                P(30, 40),
                P(170, 100);
                arrow = arr,
                rarrow = rarr,
                pen = :normal,
                stroke = :blue,
            ),
            r -> begin
                paint_path!(
                    r,
                    cr -> poly!(cr, [(30, 40), (170, 100)]; close = false);
                    pen = :normal,
                    stroke = :blue,
                )
                arr != :none &&
                    arrowhead!(r, (170, 100), (140, 60), arr, :blue, :normal)
                rarr != :none &&
                    arrowhead!(r, (30, 40), (-140, -60), rarr, :blue, :normal)
            end,
        )
    end
    add!(
        "draw_arrow! defaults",
        c -> draw_arrow!(c, P(30, 70), P(170, 70)),
        r -> begin
            paint_path!(
                r,
                cr -> poly!(cr, [(30, 70), (170, 70)]; close = false);
                stroke = :darkgreen,
                pen = :fat,
                dash = :dashed,
            )
            arrowhead!(r, (170, 70), (1, 0), :pointed, :darkgreen, :fat)
        end,
    )
    add!(
        "box stroke",
        c -> draw!(c, BBox(P(30, 30), P(170, 110)); stroke = :red, pen = :fat),
        r ->
            paint_path!(r, cr -> rectangle(cr, 30, 30, 140, 80); stroke = :red, pen = :fat),
    )
    add!(
        "box fill",
        c -> draw!(c, BBox(P(30, 30), P(170, 110)); stroke = :black, fill = :lightblue),
        r -> paint_path!(r, cr -> rectangle(cr, 30, 30, 140, 80); fill = :lightblue),
    )
    tri = [(30.0, 30.0), (170.0, 50.0), (90.0, 120.0)]
    add!(
        "polyline open",
        c -> draw!(c, [P(p...) for p in tri]; close = false, pen = :fat),
        r -> paint_path!(r, cr -> poly!(cr, tri; close = false); pen = :fat),
    )
    add!(
        "polygon closed filled",
        c -> draw!(c, [P(p...) for p in tri]; fill = :orange, stroke = :brown, pen = :fat),
        r -> paint_path!(
            r,
            cr -> poly!(cr, tri);
            fill = :orange,
            stroke = :brown,
            pen = :fat,
        ),
    )
    add!(
        "polygon fill_opacity 0.3",
        c -> draw!(
            c,
            [P(p...) for p in tri];
            fill = :red,
            fill_opacity = 0.3,
            stroke = :black,
        ),
        r -> paint_path!(r, cr -> poly!(cr, tri); fill = :red, opacity = 0.3),
    )
    add!(
        "absolute rgb fill and pen",
        c -> draw!(
            c,
            [P(p...) for p in tri];
            fill = ipe_rgb(0.2, 0.6, 0.9),
            stroke = ipe_rgb(0.9, 0.3, 0.1),
            pen = ipe_pen(3),
        ),
        r -> paint_path!(
            r,
            cr -> poly!(cr, tri);
            fill = ipe_rgb(0.2, 0.6, 0.9),
            stroke = ipe_rgb(0.9, 0.3, 0.1),
            pen = ipe_pen(3),
        ),
    )
    add!(
        "circle",
        c -> draw!(c, Circle(P(MID...), 50.0); stroke = :purple, pen = :fat),
        r ->
            paint_path!(r, cr -> arc(cr, MID..., 50, 0, 2pi); stroke = :purple, pen = :fat),
    )
    add!(
        "disk",
        c -> draw!(c, Circle(P(MID...), 50.0); fill = :gold, stroke = :black),
        r -> paint_path!(r, cr -> arc(cr, MID..., 50, 0, 2pi); fill = :gold),
    )
    for (a1, a2) in ((0.0, 2.0), (-1.0, 4.0), (2.5, 0.5))
        add!(
            "arc $a1 -> $a2",
            c -> draw!(c, CircleArc(P(MID...), 50.0, a1, a2); stroke = :red, pen = :fat),
            r -> paint_path!(
                r,
                cr -> arc(cr, MID..., 50, a1, a2 < a1 ? a2 + 2pi : a2);
                stroke = :red,
                pen = :fat,
            ),
        )
    end
    add!(
        "arc with arrow",
        c -> draw_arc!(
            c,
            P(MID...),
            50.0,
            0.0,
            2.0;
            arrow = :normal,
            stroke = :blue,
            pen = :normal,
        ),
        r -> begin
            paint_path!(r, cr -> arc(cr, MID..., 50, 0.0, 2.0); stroke = :blue, pen = :normal)
            arrowhead!(
                r,
                (MID[1] + 50cos(2.0), MID[2] + 50sin(2.0)),
                (-sin(2.0), cos(2.0)),
                :normal,
                :blue,
                :normal,
            )
        end,
    )
    add!(
        "arc under flip_y viewport",
        c -> (
            setup_transform!(c, BBox(P(0, 0), P(W, H)); margin = 0, flip_y = true);
            draw!(c, CircleArc(P(100, 60), 40.0, 0.0, 2.0); stroke = :red, pen = :fat)
        ),
        r -> paint_path!(
            r,
            cr -> arc_negative(cr, 100, H - 60, 40, 0.0, -2.0);
            stroke = :red,
            pen = :fat,
        ),
    )
    ell = Ellipse(P(MID...), 70.0, 35.0, 0.4)
    ellipse_path(cr; a1 = 0.0, a2 = 2pi) = (
        save(cr);
        translate(cr, MID...);
        rotate(cr, 0.4);
        scale(cr, 70, 35);
        arc(cr, 0, 0, 1, a1, a2);
        restore(cr)
    )
    add!(
        "ellipse",
        c -> draw!(c, ell; stroke = :darkcyan, pen = :fat),
        r -> paint_path!(r, ellipse_path; stroke = :darkcyan, pen = :fat),
    )
    add!(
        "ellipse filled",
        c -> draw!(c, ell; fill = :lightgreen, stroke = :black),
        r -> paint_path!(r, ellipse_path; fill = :lightgreen),
    )
    add!(
        "elliptic arc",
        c -> draw!(c, EllipticArc(ell, 0.5, 3.5); stroke = :darkmagenta, pen = :fat),
        r -> paint_path!(
            r,
            cr -> ellipse_path(cr; a1 = 0.5, a2 = 3.5);
            stroke = :darkmagenta,
            pen = :fat,
        ),
    )
    bz = ((20.0, 30.0), (60.0, 130.0), (140.0, -10.0), (180.0, 110.0))
    add!(
        "cubic bezier with arrow",
        c -> draw!(
            c,
            CubicBezier((P(p...) for p in bz)...);
            stroke = :navy,
            pen = :fat,
            arrow = :normal,
        ),
        r -> begin
            paint_path!(
                r,
                cr ->
                    (move_to(cr, bz[1]...); curve_to(cr, bz[2]..., bz[3]..., bz[4]...));
                stroke = :navy,
                pen = :fat,
            )
            arrowhead!(r, bz[4], bz[4] .- bz[3], :normal, :navy, :fat)
        end,
    )
    seg2 = ((180.0, 110.0), (190.0, 120.0), (195.0, 60.0), (170.0, 30.0))
    add!(
        "cubic spline",
        c -> draw!(
            c,
            CubicSpline([
                CubicBezier((P(p...) for p in bz)...),
                CubicBezier((P(p...) for p in seg2)...),
            ]);
            stroke = :seagreen,
            pen = :fat,
        ),
        r -> paint_path!(
            r,
            cr -> (
                move_to(cr, bz[1]...);
                curve_to(cr, bz[2]..., bz[3]..., bz[4]...);
                curve_to(cr, seg2[2]..., seg2[3]..., seg2[4]...)
            );
            stroke = :seagreen,
            pen = :fat,
        ),
    )
    ctrl = [(20.0, 20.0), (50.0, 120.0), (100.0, 20.0), (150.0, 120.0), (180.0, 20.0)]
    for closed in (false, true)
        add!(
            "bspline closed=$closed",
            c -> draw_bspline!(
                c,
                [P(p...) for p in ctrl];
                closed,
                stroke = :darkorange,
                pen = :fat,
            ),
            r -> paint_path!(
                r,
                cr -> begin
                    segs = bspline_beziers(ctrl; closed)
                    move_to(cr, segs[1][1]...)
                    foreach(s -> curve_to(cr, s[2]..., s[3]..., s[4]...), segs)
                    closed && close_path(cr)
                end;
                stroke = :darkorange,
                pen = :fat,
            ),
        )
    end
    outer = [(30.0, 20.0), (170.0, 20.0), (170.0, 120.0), (30.0, 120.0)]
    hole = [(80.0, 50.0), (120.0, 50.0), (120.0, 90.0), (80.0, 90.0)]
    add!(
        "polygon with hole",
        c -> draw_polygon_with_holes!(
            c,
            PntSeq([P(p...) for p in outer]),
            PntSeq([P(p...) for p in hole]);
            fill = :lightblue,
            stroke = :black,
        ),
        r -> paint_path!(
            r,
            cr -> (poly!(cr, outer); poly!(cr, hole));
            fill = :lightblue,
            eofill = true,
        ),
    )
    arcs = let a = CircleArc(P(100, 70), 50.0, 0.0, pi)
        CurvePolygon2D([a, Segment(P(50, 70), P(150, 70))])
    end
    add!(
        "curve polygon filled",
        c -> draw!(c, arcs; fill = :pink, stroke = :darkred, pen = :fat),
        r -> paint_path!(
            r,
            cr -> (arc(cr, 100, 70, 50, 0, pi); close_path(cr));
            fill = :pink,
            stroke = :darkred,
            pen = :fat,
        ),
    )
    θ = 0.5
    m = [cos(θ), sin(θ), -sin(θ), cos(θ), 120.0, 20.0]
    sq = [(0.0, 0.0), (60.0, 0.0), (60.0, 40.0), (0.0, 40.0)]
    add!(
        "group matrix",
        c -> ipe_group(c; matrix = m) do g
            draw!(g, [P(p...) for p in sq]; fill = :violet, stroke = :black)
        end,
        r -> (
            save(r.cr);
            translate(r.cr, m[5], m[6]);
            rotate(r.cr, θ);
            paint_path!(r, cr -> poly!(cr, sq); fill = :violet);
            restore(r.cr)
        ),
    )
    add!(
        "group opacity 50%",
        c -> ipe_group(c; opacity = Symbol("50%")) do g
            draw!(g, Circle(P(MID...), 50.0); fill = :blue, stroke = :none)
            draw_segment!(g, P(20, 20), P(180, 120); stroke = :red, pen = ipe_pen(8))
        end,
        r -> begin
            paint_path!(
                r,
                cr -> arc(cr, MID..., 50, 0, 2pi);
                stroke = :none,
                fill = :blue,
                opacity = 0.5,
            )
            paint_path!(
                r,
                cr -> poly!(cr, [(20, 20), (180, 120)]; close = false);
                stroke = :red,
                pen = ipe_pen(8),
                stroke_opacity = 0.5,
            )
        end,
    )
    add!(
        "clip_to page box",
        c -> clip_to(c, PageBox(60, 30, 80, 80)) do g
            draw!(g, Circle(P(MID...), 60.0); fill = :turquoise, stroke = :none)
        end,
        r -> (
            save(r.cr);
            rectangle(r.cr, 60, 30, 80, 80);
            clip(r.cr);
            paint_path!(
                r,
                cr -> arc(cr, MID..., 60, 0, 2pi);
                stroke = :none,
                fill = :turquoise,
            );
            restore(r.cr)
        ),
    )
    add!(
        "curved arrow (quadratic)",
        c -> draw_curved_arrow!(c, P(30, 40), P(100, 130), P(170, 40)),
        r -> begin
            p0, q, p2 = (30.0, 40.0), (100.0, 130.0), (170.0, 40.0)
            c1 = p0 .+ (2 / 3) .* (q .- p0)
            c2 = p2 .+ (2 / 3) .* (q .- p2)
            paint_path!(
                r,
                cr -> (move_to(cr, p0...); curve_to(cr, c1..., c2..., p2...));
                stroke = :blue,
                pen = :fat,
            )
            arrowhead!(r, p2, p2 .- q, :pointed, :blue, :fat)
        end,
    )
    return F
end

# Composite diagram helpers: checked for agreement between the three Ipe-based
# renderings and for ink, but without an independent Cairo reference.
function composite_features()
    return Pair{String,Function}[
        "draw_bar!"=>c->draw_bar!(
            c,
            30.0,
            170.0,
            70.0;
            label_left = "0",
            label_right = "1",
        ),
        "draw_span!"=>c->draw_span!(c, 60.0, 140.0, 70.0),
        "draw_dimension!"=>c->draw_dimension!(
            c,
            P(30, 70),
            P(170, 70);
            label = raw"\Delta",
        ),
        "legend!"=>c->legend!(
            c,
            [
                "region"=>Style(fill = :lightblue, stroke = :blue),
                "boundary"=>Style(stroke = :red),
            ];
            position = :northwest,
        ),
        "scale_bar!"=>c->(
            setup_transform!(c, BBox(P(0, 0), P(W, H)); margin = 0);
            scale_bar!(c, 50.0; label = raw"50")
        ),
        "polygon with hole, hatch tiling"=>c->draw_polygon_with_holes!(
            c,
            PntSeq([P(30, 20), P(170, 20), P(170, 120), P(30, 120)]),
            PntSeq([P(80, 50), P(120, 50), P(120, 90), P(80, 90)]);
            fill = :black,
            tiling = :hatch,
        ),
    ]
end

# Labels: (LaTeX source, style, size, anchor, color). The box is measured by LaTeX.
const LABELS = [
    (raw"x", :math, :normal, :southwest, :black),
    (raw"Text with $\alpha$ and $\beta$", :normal, :normal, :southwest, :black),
    (raw"\frac{a+b}{c+d}", :math, :normal, :southwest, :black),
    (
        raw"\sum_{i=1}^{n} x_i^2 \le \sqrt{1 + \frac{1}{n}}",
        :math,
        :normal,
        :southwest,
        :black,
    ),
    (raw"\mathbb{R}^d \times \mathcal{O}(n \log n)", :math, :normal, :southwest, :black),
    (
        raw"\int_0^1 f(x)\,dx = \left\lfloor \frac{n}{2} \right\rfloor",
        :math,
        :normal,
        :southwest,
        :black,
    ),
    (
        raw"A = \begin{pmatrix} 1 & 2 \\ 3 & 4 \end{pmatrix}",
        :math,
        :normal,
        :southwest,
        :black,
    ),
    (raw"\varepsilon\text{-net}", :math, :small, :southwest, :black),
    (raw"\varepsilon\text{-net}", :math, :large, :southwest, :black),
    (raw"\varepsilon\text{-net}", :math, :Huge, :southwest, :black),
    (raw"p_{\max}", :math, :large, :southwest, :red),
    [
        (raw"\frac{1}{2}\pi r^2", :math, :Large, anchor, :darkblue) for anchor in
        (:center, :north, :south, :east, :west, :northeast, :northwest, :southeast)
    ]...,
]

const TEXT_SIZES = Dict(
    :normal => "\\normalsize",
    :small => "\\small",
    :large => "\\large",
    :Large => "\\Large",
    :Huge => "\\Huge",
)

# (width, height, depth) in pt of each label, from one LaTeX run with the canvas preamble.
function measure_labels(dir, preamble)
    io = IOBuffer()
    println(io, "\\documentclass{article}\n", preamble, "\n\\begin{document}")
    for (i, (src, style, size, _, _)) in enumerate(LABELS)
        body = style == :math ? "\$" * src * "\$" : src
        println(
            io,
            "\\setbox0\\hbox{",
            TEXT_SIZES[size],
            " ",
            body,
            "}\\typeout{BCGLBL $i \\the\\wd0/\\the\\ht0/\\the\\dp0}",
        )
    end
    println(io, "\\end{document}")
    write(joinpath(dir, "measure.tex"), take!(io))
    log = read(Cmd(`pdflatex -interaction=nonstopmode measure.tex`; dir), String)
    boxes = Dict{Int,NTuple{3,Float64}}()
    for m in eachmatch(r"BCGLBL (\d+) ([\d.]+)pt/([\d.]+)pt/([\d.]+)pt", log)
        boxes[parse(Int, m[1])] =
            (parse(Float64, m[2]), parse(Float64, m[3]), parse(Float64, m[4])) .*
            (72 / 72.27)
    end
    return boxes
end

# Expected box (x0, y0, x1, y1) of a label at (x, y) with an IpeDraw anchor.
function label_box(x, y, anchor, (w, ht, dp))
    ha =
        anchor in (:east, :northeast, :southeast) ? :right :
        anchor in (:west, :northwest, :southwest) ? :left : :center
    va =
        anchor in (:north, :northeast, :northwest) ? :top :
        anchor in (:south, :southeast, :southwest) ? :bottom : :center
    x0 = ha == :left ? x : ha == :right ? x - w : x - w / 2
    total = ht + dp
    y0 = va == :bottom ? y : va == :top ? y - total : y - total / 2
    return (x0, y0, x0 + w, y0 + total)
end

# ---------------------------------------------------------------------------
# Rendering the document three ways
# ---------------------------------------------------------------------------

function render_all(dir, ipe, pdf, svgs, natives, npages)
    out = Vector{NamedTuple}(undef, npages)
    for k in 1:npages
        f_ipe = joinpath(dir, "ipe-$k.png")
        run(
            pipeline(
                `iperender -png -page $k -resolution $(72RES) $ipe $f_ipe`;
                stdout = devnull,
                stderr = devnull,
            ),
        )
        base = joinpath(dir, "pdf-$k")
        run(`pdftocairo -png -r $(72RES) -f $k -l $k -singlefile $pdf $base`)
        a = read_rgb(f_ipe)
        w, h = size(a[1])
        f_svg = joinpath(dir, "svg-$k.png")
        run(`rsvg-convert -b white -w $w -h $h -o $f_svg $(svgs[k])`)
        f_native = joinpath(dir, "native-$k.png")
        run(`rsvg-convert -b white -w $w -h $h -o $f_native $(natives[k])`)
        out[k] = (
            ipe = a,
            pdf = read_rgb(base * ".png"),
            svg = read_rgb(f_svg),
            native = read_rgb(f_native),
            files = (f_ipe, base * ".png", f_svg, f_native),
        )
    end
    return out
end

function save_debug(name, files, ref::Union{RefImg,Nothing})
    mkpath(DEBUG_DIR)
    slug = replace(name, r"[^A-Za-z0-9]+" => "_")
    for (tag, f) in zip(("ipe", "pdf", "svg", "native"), files)
        cp(f, joinpath(DEBUG_DIR, "$slug-$tag.png"); force = true)
    end
    ref === nothing || write_to_png(ref.surface, joinpath(DEBUG_DIR, "$slug-ref.png"))
end

# ---------------------------------------------------------------------------
# Arrowheads: checked again in a small window around each tip, where the head
# dominates the ink (on the whole page a missing head is within tolerance).
# ---------------------------------------------------------------------------

const TIP_HALF = 8.0                       # half-width of the tip window, pt
const TIP_RATIO = (0.92, 1.09)             # ink-mass bounds inside the window
const ARC_TIP = (MID[1] + 50cos(2.0), MID[2] + 50sin(2.0))
const ARC_TANGENT = (-sin(2.0), cos(2.0))

arrow_tips() = [
    "segment arrow=normal rarrow=none" => [(170.0, 100.0)],
    "segment arrow=pointed rarrow=none" => [(170.0, 100.0)],
    "segment arrow=none rarrow=normal" => [(30.0, 40.0)],
    "segment arrow=pointed rarrow=normal" => [(170.0, 100.0), (30.0, 40.0)],
    "draw_arrow! defaults" => [(170.0, 70.0)],
    "arc with arrow" => [ARC_TIP],
    "cubic bezier with arrow" => [(180.0, 110.0)],
    "curved arrow (quadratic)" => [(170.0, 40.0)],
]

# Wrong references the tip check must reject: (page, what is wrong, reference, tip).
function negative_controls()
    shaft(r) = paint_path!(
        r,
        cr -> poly!(cr, [(30, 40), (170, 100)]; close = false);
        stroke = :blue,
    )
    head(r, shape) = arrowhead!(r, (170, 100), (140, 60), shape, :blue, :normal)
    arc0(r) = paint_path!(r, cr -> arc(cr, MID..., 50, 0.0, 2.0); stroke = :blue)
    seg = "segment arrow=normal rarrow=none"
    return [
        (seg, "no arrowhead", shaft, (170.0, 100.0)),
        (seg, "pointed head", r -> (shaft(r); head(r, :pointed)), (170.0, 100.0)),
        (
            "segment arrow=pointed rarrow=none",
            "normal head",
            r -> (shaft(r); head(r, :normal)),
            (170.0, 100.0),
        ),
        ("arc with arrow", "no arrowhead", arc0, ARC_TIP),
        (
            "arc with arrow",
            "reversed arrowhead",
            r -> (arc0(r); arrowhead!(r, ARC_TIP, .-ARC_TANGENT, :normal, :blue, :normal)),
            ARC_TIP,
        ),
    ]
end

# The part of an image within TIP_HALF of page point p.
function window(img, p)
    w, h = size(img[1])
    sx, sy = w / W, h / H
    xs =
        clamp(floor(Int, (p[1]-TIP_HALF)*sx)+1, 1, w):clamp(
            ceil(Int, (p[1]+TIP_HALF)*sx),
            1,
            w,
        )
    ys =
        clamp(floor(Int, (H-p[2]-TIP_HALF)*sy)+1, 1, h):clamp(
            ceil(Int, (H-p[2]+TIP_HALF)*sy),
            1,
            h,
        )
    return map(c -> c[xs, ys], img)
end

tip_compare(a, b, p) = compare(window(a, p), window(b, p))
tip_similar(m) = similar_enough(m; stray = 0.03, ratio = TIP_RATIO)

function reference_image(draw, w, h)
    ref = RefImg(w, h)
    draw(ref)
    Cairo.flush(ref.surface)
    return ref, planes(ref.buf)
end

# A solid LaTeX rule inside a 50% group: Ipe must apply the opacity to text.
draw_text_opacity_page(c) = ipe_group(c; opacity = Symbol("50%")) do g
    draw_label!(g, P(MID...), raw"\rule{60pt}{40pt}"; style = :normal, anchor = :center)
end

function run_tests()
    geo = geometric_features()
    comp = composite_features()
    dir = mktempdir()
    rm(DEBUG_DIR; force = true, recursive = true)
    base = joinpath(dir, "features")
    preamble = Ref{String}("")
    canvas = Ref{Any}(nothing)
    figure(base * ".pdf"; svg = true, width = W, height = H) do fig
        preamble[] = fig.preamble
        canvas[] = fig
        pages = vcat(
            [f[2][1] for f in geo],
            [f[2] for f in comp],
            [
                c -> draw_label!(
                    c,
                    P(MID...),
                    l[1];
                    style = l[2],
                    size = l[3],
                    anchor = l[4],
                    stroke = l[5],
                ) for l in LABELS
            ],
            [draw_text_opacity_page],
        )
        for (k, draw) in enumerate(pages)
            k > 1 && new_page!(fig)
            # A white frame fixes the cropped page to [0, W] x [0, H].
            draw!(fig, BBox(P(0, 0), P(W, H)); stroke = :white, pen = ipe_pen(0.02))
            draw(fig)
        end
    end
    npages = length(geo) + length(comp) + length(LABELS) + 1
    svgs = [base * "-$k.svg" for k in 1:npages]
    @test all(isfile, svgs)
    # The native SVG writer, from the same canvas.
    natives = write_svg(canvas[], base * "-native")
    @test length(natives) == npages
    r = render_all(dir, base * ".ipe", base * ".pdf", svgs, natives, npages)

    refs = Dict{String,Any}()
    @testset "geometry vs Cairo reference: $name" for (k, (name, (_, ref_draw))) in
                                                      enumerate(geo)
        ref, refimg = reference_image(ref_draw, size(r[k].ipe[1])...)
        refs[name] = refimg
        ok = true
        for tag in (:ipe, :pdf, :svg, :native)
            m = compare(getfield(r[k], tag), refimg)
            pass = similar_enough(m)
            pass ||
                @info "mismatch" name tag m.stray_a m.stray_b m.ratio m.color_a m.color_b
            @test pass
            ok &= pass
        end
        ok || save_debug(name, r[k].files, ref)
    end

    page = Dict(name => k for (k, (name, _)) in enumerate(geo))
    @testset "arrowhead at $tip: $name" for (name, tips) in arrow_tips(), tip in tips
        for tag in (:ipe, :pdf, :svg, :native)
            m = tip_compare(getfield(r[page[name]], tag), refs[name], tip)
            pass = tip_similar(m)
            pass || @info "arrowhead mismatch" name tag tip m.stray_a m.stray_b m.ratio
            @test pass
        end
    end
    # The tip check must notice a missing, reversed, or wrongly shaped head.
    @testset "arrowhead check rejects: $name, $wrong" for (name, wrong, draw, tip) in
                                                          negative_controls()
        img = r[page[name]].ipe
        _, bad = reference_image(draw, size(img[1])...)
        m = tip_compare(img, bad, tip)
        @info "negative control" name wrong m.stray_a m.stray_b m.ratio
        @test !tip_similar(m)
    end

    @testset "composite, renderings agree: $name" for (j, (name, _)) in enumerate(comp)
        k = length(geo) + j
        ok = true
        for tag in (:pdf, :svg, :native)
            m = compare(getfield(r[k], tag), r[k].ipe)
            # Colors are checked on the primitive pages; mixed colors and text shift the mean.
            pass = similar_enough(m; color_tol = Inf)
            pass ||
                @info "mismatch" name tag m.stray_a m.stray_b m.ratio m.color_a m.color_b
            @test pass
            ok &= pass
        end
        ok || save_debug(name, r[k].files, nothing)
    end

    boxes = measure_labels(dir, preamble[])
    @test length(boxes) == length(LABELS)
    @testset "label $i: $(l[1]) ($(l[3]), $(l[4]))" for (i, l) in enumerate(LABELS)
        k = length(geo) + length(comp) + i
        expected = label_box(MID..., l[4], boxes[i])
        ok = true
        for tag in (:ipe, :pdf, :svg, :native)
            got = ink_box(getfield(r[k], tag))
            # Ink lies inside the LaTeX box (1 pt slack) and fills most of it.
            inside =
                got !== nothing &&
                got[1] >= expected[1] - 1 &&
                got[2] >= expected[2] - 1 &&
                got[3] <= expected[3] + 1 &&
                got[4] <= expected[4] + 1
            fills =
                got !== nothing &&
                (got[3] - got[1]) >= 0.8 * (expected[3] - expected[1]) - 1 &&
                (got[4] - got[2]) >= 0.6 * (expected[4] - expected[2]) - 1
            pass = inside && fills
            pass || @info "label box mismatch" src = l[1] tag got expected
            @test pass
            ok &= pass
        end
        # The three renderings agree with each other (no glyph lost on one path).
        for tag in (:pdf, :svg, :native)
            m = compare(getfield(r[k], tag), r[k].ipe)
            pass = similar_enough(m; color_tol = Inf)
            pass ||
                @info "label renderings differ" src = l[1] tag m.stray_a m.stray_b m.ratio
            @test pass
            ok &= pass
        end
        color = core_color(r[k].ipe)
        color_ok = maximum(abs.(color .- rgb(l[5]))) <= 0.1
        color_ok || @info "label color mismatch" src = l[1] color expected = rgb(l[5])
        @test color_ok
        ok || save_debug("label $i", r[k].files, nothing)
    end

    @testset "group opacity on text" begin
        k = npages
        for tag in (:ipe, :pdf, :svg, :native)
            color = core_color(getfield(r[k], tag))
            pass = maximum(abs.(color .- 0.5)) <= 0.1
            pass || @info "text opacity mismatch" tag color
            @test pass
        end
    end
end

# ---------------------------------------------------------------------------
# Movies in a browser: the animated SVG at mid-frame times and the HTML player at
# each frame, against a static SVG of the same frame (all rendered by chromium).
# ---------------------------------------------------------------------------

const CHROME_SCALE = 2

function chromium()
    for name in ("chromium", "chromium-browser", "google-chrome")
        exe = Sys.which(name)
        exe === nothing || return exe
    end
    return nothing
end

# Chromium puts its singleton socket under TMPDIR and aborts when that path is
# longer than the Unix socket limit, as under the test runner's TMPDIR; give it
# a short one.
function chrome_env(cmd)
    base = mkpath("/tmp/$(get(ENV, "USER", "bcg"))/BasicCompGeometry")  # tmp-exempt: short socket path for chromium
    return addenv(cmd, "TMPDIR" => mktempdir(base))
end

function chrome_shot(exe, url, out, w, h; budget = 100)
    run(
        pipeline(
            chrome_env(
                `$exe --headless --disable-gpu --hide-scrollbars --force-device-scale-factor=$CHROME_SCALE --virtual-time-budget=$budget --screenshot=$out --window-size=$w,$h $url`,
            );
            stdout = devnull,
            stderr = devnull,
        ),
    )
    return read_rgb(out)
end

# A static SVG of frame f of an encoded movie (same view box, defs, and objects).
function frame_svg(md, f)
    x0, y0, x1, y1 = md.viewbox
    io = IOBuffer()
    print(
        io,
        "<svg xmlns=\"http://www.w3.org/2000/svg\" xmlns:xlink=\"http://www.w3.org/1999/xlink\" ",
    )
    print(
        io,
        "width=\"$(x1 - x0)pt\" height=\"$(y1 - y0)pt\" viewBox=\"$x0 $(-y1) $(x1 - x0) $(y1 - y0)\">",
    )
    print(io, "<defs>", join(md.defs, '\n'), "</defs>", IpeDraw._SVG_ROOT_G)
    print(io, join(movie_frames(md)[f]), "</g></svg>")
    return String(take!(io))
end

function movie_canvas()
    c = IpeCanvas(width = W, height = H)
    for k in 1:4
        k > 1 && new_frame!(c; duration = 1.0)
        draw!(c, BBox(P(0, 0), P(W, H)); stroke = :white, pen = ipe_pen(0.02))
        draw_point!(
            c,
            P(30 + 30k, 70);
            shape = :fdisk,
            size = Symbol("12"),
            stroke = :red,
            fill = :yellow,
        )
        draw_segment!(
            c,
            P(20, 20),
            P(20 + 35k, 20 + 20k);
            arrow = :normal,
            pen = :fat,
            stroke = :blue,
        )
        isodd(k) && draw!(c, Circle(P(150, 40), 15.0); fill = :lightblue, stroke = :navy)
        draw_label!(c, P(100, 120), "\\frac{$k}{n}"; stroke = :darkgreen, size = :large)
        # Shared by rigid motions: a translated star and a rotated group.
        star = [
            P(10 * (1 + isodd(j)) * cospi(j / 5), 10 * (1 + isodd(j)) * sinpi(j / 5))
            for j in 0:9
        ]
        draw_polygon!(
            c,
            [p + P(150 + 8k, 95 - 6k) for p in star];
            fill = :orange,
            stroke = :black,
        )
        ipe_group(
            c;
            matrix = [cospi(k / 8), sinpi(k / 8), -sinpi(k / 8), cospi(k / 8), 45.0, 110.0],
        ) do g
            draw_polygon!(
                g,
                [P(-14, -8), P(14, -8), P(14, 8), P(-14, 8)];
                fill = :lightgreen,
                stroke = :darkgreen,
            )
            draw_segment!(g, P(-14, 0), P(14, 0); arrow = :normal)
        end
        caption!(c, "frame $k")
    end
    return c
end

# Labels already typeset in this session come from the cache: with Ipe and
# Poppler off the PATH, a rerun still works, while a new label fails.
function run_label_cache_test()
    marker = string(rand(UInt32))           # a label no earlier test typeset
    c = IpeCanvas(width = W, height = H)
    draw_label!(c, P(60, 60), "x_{$marker}+\\sqrt{2}")
    first_run = only(svg_pages(c))
    cached = length(IpeDraw._LABEL_CACHE)
    @test withenv(() -> only(svg_pages(c)), "PATH" => "") == first_run
    @test length(IpeDraw._LABEL_CACHE) == cached
    draw_label!(c, P(60, 30), "y_{$marker}")
    @test_throws ErrorException withenv(() -> svg_pages(c), "PATH" => "")
end

# The frames of a movie also export as an Ipe document and its PDF.
function run_movie_export_test()
    dir = mktempdir()
    r = movie(joinpath(dir, "m.html"); outputs = (:html, :ipe, :pdf)) do c
        fit!(c, BBox(point(0.0, 0.0), point(1.0, 1.0)); margin = 5)
        for k in 1:3
            k > 1 && new_frame!(c)
            draw!(c, Segment(point(0.0, 0.0), point(1.0, k / 3)))
            label!(c, point(0.5, 0.5), "\\frac{$k}{3}")
        end
    end
    @test r.frames == 3 && isfile(r.html) && isfile(r.pdf)
    @test count("<page", read(r.ipe, String)) == 3
end

# Browser checks need chromium; BCG_TEST_BROWSER=false skips them (their pixel
# thresholds are calibrated for a local chromium, not for CI browsers).
function run_movie_tests()
    exe = chromium()
    exe === nothing && return @info "Skipping browser movie tests (no chromium)"
    get(ENV, "BCG_TEST_BROWSER", "true") == "false" &&
        return @info "Skipping browser movie tests (BCG_TEST_BROWSER=false)"
    dir = mktempdir()
    md = encode_movie(movie_canvas(); fps = 1)
    @test length(md.durations) == 4
    @test count(d -> startswith(d, "<g id=\"rg"), md.defs) >= 2   # both rigid routes
    svg_file, html_file = joinpath(dir, "m.svg"), joinpath(dir, "m.html")
    write(svg_file, movie_svg(md))
    write(html_file, movie_html(md))
    @test decode_movie(svg_file) == movie_frames(md) == decode_movie(html_file)
    x0, y0, x1, y1 = md.viewbox
    wpx, hpx = ceil(Int, (x1 - x0) * 4 / 3), ceil(Int, (y1 - y0) * 4 / 3)
    @testset "movie frame $f in chromium" for f in 1:4
        static = joinpath(dir, "frame-$f.svg")
        write(static, frame_svg(md, f))
        ref = chrome_shot(exe, "file://$static", joinpath(dir, "ref-$f.png"), wpx, hpx)
        # The animated SVG half-way through frame f (frames last 1 s).
        anim = chrome_shot(
            exe,
            "file://$svg_file",
            joinpath(dir, "anim-$f.png"),
            wpx,
            hpx;
            budget = round(Int, 1000 * (f - 0.5)),
        )
        m = compare(anim, ref)
        pass = similar_enough(m)
        pass || @info "animated SVG frame mismatch" f m.stray_a m.stray_b m.ratio
        @test pass
        # The player paused at frame f: its SVG sits 17 CSS px from the page corner.
        page = chrome_shot(
            exe,
            "file://$html_file#frame=$f",
            joinpath(dir, "html-$f.png"),
            wpx + 60,
            hpx + 140,
        )
        o, s = 17 * CHROME_SCALE, CHROME_SCALE
        cw, ch =
            (floor(Int, (x1 - x0) * 4 / 3) - 1) * s, (floor(Int, (y1 - y0) * 4 / 3) - 1) * s
        crop_px = map(c -> c[(o+1):(o+cw), (o+1):(o+ch)], page)
        m = compare(crop_px, ref)
        pass = similar_enough(m)
        pass || @info "player frame mismatch" f m.stray_a m.stray_b m.ratio
        @test pass
        dom = read(
            pipeline(
                chrome_env(
                    `$exe --headless --disable-gpu --virtual-time-budget=100 --dump-dom $("file://$html_file#frame=$f")`,
                );
                stderr = devnull,
            ),
            String,
        )
        st = match(r"id=\"stage\" data-frame=\"(\d+)\" data-live=\"(\d+)\"", dom)
        @test st !== nothing && parse(Int, st[1]) == f
        @test st !== nothing && parse(Int, st[2]) == length(movie_frames(md)[f])
        @test occursin("frame $f", dom)
    end
end

end # module IpeFeatureTest

if get(ENV, "BCG_TEST_EXTERNAL_TOOLS", "false") == "true"
    @testset "IpeDraw features: Ipe, PDF and SVG vs Cairo reference" begin
        IpeFeatureTest.run_tests()
        IpeFeatureTest.run_label_cache_test()
        IpeFeatureTest.run_movie_export_test()
        IpeFeatureTest.run_movie_tests()
    end
else
    @info "Skipping IpeDraw feature rendering tests (set BCG_TEST_EXTERNAL_TOOLS=true)"
end
