#! /bin/env julia

#
# examples/bisectory/bisectory.jl
#
# Self-contained program for the polar bisectory figure of a random point set
# (points in a disk around the origin, the origin inside their hull D). Polarity is
# with respect to the unit circle: the polar of a point p is the line <p, y> = 1.
# Writes the 9-page figure as output/bisectory.ipe (editable) and output/bisectory.pdf
# (compiled from it by Ipe), from one IpeDraw program:
#   Page 1: the random points and the origin
#   Page 2: their convex hull D
#   Page 3: D and its polar polygon D⊙ in matching colors (an edge of D and its polar
#           point, a vertex of D and its polar line), with the normal cone of D at each
#           vertex drawn as a wedge in the vertex's color
#   Page 4: the circles centered at the vertices of D⊙ through the origin (the images of
#           the edge lines of D under x -> 2x/|x|^2) and their union C
#   Page 5: the images of the halved hull edges under inversion, arcs with sector fills
#   Page 6: + the full circles inverted from the halved edges' supporting lines
#   Page 7: the curve polygon CP (the boundary of C) around D⊙
#   Page 8: labelled construction: x on an edge h_x of D, its polar line x⊙ through
#           h_x⊙, the bisector ℓ of o and x, and its polar point ℓ⊙ = 2x/|x|^2 on the
#           arc of CP for that edge; the same for g on the previous edge
#   Page 9: the polygon Q inscribed in CP (three chords per arc), with spokes from each
#           vertex of D⊙ to the ends of its arc
#
# Usage: julia --project=examples examples/bisectory/bisectory.jl
# Needs Ipe (ipetoipe) and LaTeX for the PDF.
#

using BasicCompGeometry
import BasicCompGeometry: bound!
using BasicCompGeometry.IpeDraw
using LinearAlgebra

const OUTPUT_DIR =
    get(ENV, "BCG_EXAMPLE_OUTPUT_DIR", normpath(joinpath(@__DIR__, "..", "..", "output")))

"""
    supporting_lines(poly)

Compute the 2D supporting lines (hyperplanes) of each edge of a 2D convex polygon `poly`.
Returns a vector of `Plane` objects.
"""
function supporting_lines(poly)
    n = length(poly)
    lines = Plane{2,Float64}[]
    for i in 1:n
        p1 = poly[i]
        p2 = poly[mod1(i + 1, n)]
        # Normal vector orthogonal to segment p1 -> p2
        normal = point(p2[2] - p1[2], -(p2[1] - p1[1]))
        push!(lines, Plane(p1, normal))
    end
    return lines
end

"""
    bisector_polar_point(p::Point{2,Float64})

Compute the polar point of the bisector line B(t) between origin (0,0) and point p.
The bisector plane is dot(p, x) = dot(p, p)/2, so its polar point is 2*p / dot(p, p).
"""
function bisector_polar_point(p::Point{2,Float64})
    d = dot(p, p)
    return (2.0 / d) * p
end

"""
    clip_plane_line(shape, bb)

Endpoints of the part of a 2D plane or line inside bounding box `bb` (an empty
vector if they miss it).
"""
function clip_plane_line(
    shape::Union{Plane{2,Float64},Line{2,Float64}},
    bb::BBox{2,Float64},
)
    pl = shape isa Line ? Plane(shape) : shape
    nx, ny = pl.n[1], pl.n[2]
    d = dot(pl.n, pl.p)
    xmin, xmax = bb.mini[1], bb.maxi[1]
    ymin, ymax = bb.mini[2], bb.maxi[2]

    pts = Point{2,Float64}[]
    if abs(ny) > 1e-12
        y1 = (d - nx * xmin) / ny
        ymin - 1e-9 <= y1 <= ymax + 1e-9 && push!(pts, point(xmin, clamp(y1, ymin, ymax)))
        y2 = (d - nx * xmax) / ny
        ymin - 1e-9 <= y2 <= ymax + 1e-9 && push!(pts, point(xmax, clamp(y2, ymin, ymax)))
    end
    if abs(nx) > 1e-12
        x1 = (d - ny * ymin) / nx
        xmin - 1e-9 <= x1 <= xmax + 1e-9 && push!(pts, point(clamp(x1, xmin, xmax), ymin))
        x2 = (d - ny * ymax) / nx
        xmin - 1e-9 <= x2 <= xmax + 1e-9 && push!(pts, point(clamp(x2, xmin, xmax), ymax))
    end
    return length(pts) >= 2 ? pts[1:2] : Point{2,Float64}[]
end

"""
    bisectory_geometry(ps)

Hull, polar duality, inverted bisector arcs, the curve polygon `CP`, and the page
bounding boxes for the point set `ps`.
"""
function bisectory_geometry(ps::PntSeq{2,Float64})
    hull = convex_hull(ps)
    n_hull = length(hull)
    polar_pts = PntSeq([polar(l) for l in supporting_lines(hull)])
    dual_hull = convex_hull(polar_pts)
    polar_lines = [polar(p) for p in hull]

    # Inversions of the halved hull edges (arcs) and of their supporting lines (circles)
    half_edge(i) = (hull[i] / 2.0, hull[mod1(i + 1, n_hull)] / 2.0)
    inv_bisector_arcs = Union{CircleArc2F,Segment2F}[]
    inv_circles = Union{Circle2F,Line{2,Float64}}[]
    for i in 1:n_hull
        p1, p2 = half_edge(i)
        push!(inv_bisector_arcs, invert(Segment(p1, p2)))
        push!(inv_circles, invert(Line(p1, p2 - p1)))
    end

    bb12 = BBox(ps) + 0.2
    bound!(bb12, point(0.0, 0.0))

    bb3 = BBox(ps) + 0.2
    bound!(bb3, polar_pts)
    bound!(bb3, point(0.0, 0.0))
    bound!(bb3, BBox(point(-1.0, -1.0), point(1.0, 1.0)))
    bb4 = deepcopy(bb3)
    bb5 = deepcopy(bb3)
    bb3 = bb3 + 0.2
    for a in inv_bisector_arcs
        if a isa CircleArc2F
            bound!(bb4, a.center + a.radius * point(cos(a.theta1), sin(a.theta1)))
            bound!(bb4, a.center + a.radius * point(cos(a.theta2), sin(a.theta2)))
            bound!(bb4, a.center)
        else
            bound!(bb4, a.p)
            bound!(bb4, a.q)
        end
    end
    bb4 = bb4 + 0.2
    for c in inv_circles
        c isa Circle2F || continue
        r = point(c.radius, c.radius)
        bound!(bb5, BBox(c.center - r, c.center + r))
    end
    bb5 = bb5 + 0.2

    return (;
        ps,
        hull,
        n_hull,
        half_edge,
        polar_pts,
        Q = dual_hull,
        polar_lines,
        inv_bisector_arcs,
        inv_circles,
        CP = CurvePolygon2D(inv_bisector_arcs),
        bb12,
        bb3,
        bb4,
        bb5,
    )
end

# Edge colors: cyan and amber alternate; an odd last edge is magenta.
function edge_color(i::Int, n::Int)
    isodd(n) && i == n && return (0.85, 0.15, 0.70)
    return isodd(i) ? (0.0, 0.75, 0.85) : (0.95, 0.50, 0.0)
end

# Widths and radii are given in pixels of a 1000 px rendering; the Ipe pages are
# 500 pt, so they are halved.
const IPE_SIDE = 500.0
pen(px) = ipe_pen(px / 2)
rgb(c) = ipe_rgb(c)
const GREEN = ipe_rgb(0.1, 0.75, 0.2)
const ORIGIN = ipe_rgb(0.0, 0.6, 0.0)
const NAVY = ipe_rgb(0.15, 0.15, 0.5)
const LIGHT_GRAY = ipe_rgb(0.9, 0.9, 0.9)
const POLAR_LINE = ipe_rgb(0.64, 0.64, 0.88)  # (0.4, 0.4, 0.8) at 60% over white
const UNIT_CIRCLE = ipe_rgb(0.44, 0.44, 0.44)  # (0.2, 0.2, 0.2) at 70% over white

# Start the next page (or movie frame), unless the current one is still empty.
next_page!(fig) = isempty(fig.elements) || new_page!(fig)

# Start a page showing world box `bb`. The white frame fixes the cropped page
# to the whole box, so consecutive pages line up.
function start_page!(fig, bb)
    next_page!(fig)
    fit!(fig, bb; margin = 10)
    draw!(fig, bb; stroke = :white)
end

# A mark of radius `r_px` (Cairo pixels); Ipe disk marks have radius 0.6 * size.
dot!(fig, p, r_px, c; shape = :disk) = draw_point!(
    fig,
    p;
    shape,
    stroke = rgb(c),
    fill = rgb(c),
    size = Symbol(r_px / 2 / 0.6),
)
origin!(fig, side_px) = draw_point!(
    fig,
    point(0.0, 0.0);
    shape = :fsquare,
    stroke = ORIGIN,
    fill = ORIGIN,
    size = Symbol(side_px / 2),
)

function plane_line!(fig, shape, bb; kwargs...)
    pts = clip_plane_line(shape, bb)
    isempty(pts) || draw_segment!(fig, pts[1], pts[2]; kwargs...)
end

# A circular sector (center, arc, back to center) as a fillable curve polygon.
function sector(a::CircleArc2F)
    start = a.center + a.radius * point(cos(a.theta1), sin(a.theta1))
    stop = a.center + a.radius * point(cos(a.theta2), sin(a.theta2))
    return CurvePolygon2D([Segment(a.center, start), a, Segment(stop, a.center)])
end

unit_circle!(fig) = draw!(
    fig,
    Circle(point(0.0, 0.0), 1.0);
    stroke = UNIT_CIRCLE,
    pen = pen(1.5),
    dash = :dashed,
)

function hull_points_page!(fig, g; with_hull)
    start_page!(fig, g.bb12)
    with_hull && draw!(fig, g.hull; stroke = :red, pen = pen(2))
    for p in g.ps
        dot!(fig, p, 5, (0.0, 0.0, 1.0))
    end
    origin!(fig, 10)
end

# Pages 5 and 6: the inverted bisector arcs over the polar construction; page 6
# adds the full circles inverted from the halved edges' supporting lines.
function bisector_arcs_page!(fig, g; full_circles)
    bb = full_circles ? g.bb5 : g.bb4
    start_page!(fig, bb)
    layer(fig, "sectors") do f
        for (i, a) in enumerate(g.inv_bisector_arcs)
            a isa CircleArc2F || continue
            draw!(
                f,
                sector(a);
                fill = rgb(edge_color(i, g.n_hull)),
                fill_opacity = 0.3,
                stroke = :none,
            )
        end
    end
    if full_circles
        layer(fig, "circles") do f
            for c in g.inv_circles
                circle_color = ipe_rgb(0.68, 0.84, 0.96)  # (0.2, 0.6, 0.9) at 40%
                c isa Circle2F ? draw!(f, c; stroke = circle_color, pen = pen(1.5)) :
                plane_line!(f, c, bb; stroke = circle_color, pen = pen(1.5))
            end
        end
    end
    layer(fig, "polarity") do f
        unit_circle!(f)
        for pl in g.polar_lines
            plane_line!(f, pl, bb; stroke = POLAR_LINE, pen = pen(1))
        end
        draw!(f, g.Q; stroke = GREEN, pen = pen(2))
        draw!(f, g.hull; stroke = :black, pen = pen(2))
    end
    layer(fig, "arcs") do f
        for i in 1:g.n_hull
            c = rgb(edge_color(i, g.n_hull))
            draw!(f, Segment(g.half_edge(i)...); stroke = c, pen = pen(2.5))
            dot!(f, g.polar_pts[i], 6, edge_color(i, g.n_hull))
            draw!(f, g.inv_bisector_arcs[i]; stroke = c, pen = pen(3))
        end
        origin!(f, 10)
    end
end

# The curve polygon CP (light gray) with the polar polygon Q (white) inside.
function cp_and_q!(fig, g; q_stroke = true)
    draw!(fig, g.CP; fill = LIGHT_GRAY, stroke = NAVY, pen = pen(3))
    draw!(fig, g.Q; fill = :white, stroke = q_stroke ? GREEN : :none, pen = pen(2))
end

# -----------------------------------------------------------------------------
# Duality pages (3, 4, 8, 9).
# -----------------------------------------------------------------------------
# Colors of the edges of D, and of the vertices of D⊙ (their polar points).
const D_EDGE_COLORS = ((0.0, 0.0, 0.5), (0.5, 0.0, 0.0), (0.0, 0.5, 0.0))
# Colors of the vertices of D, and of the edges of D⊙ (their polar lines).
const D_VERTEX_COLORS = ((0.6, 0.15, 0.75), (0.0, 0.55, 0.65), (0.95, 0.45, 0.0))
const DUAL_GRAY = ipe_rgb(0.839, 0.839, 0.839)
const UNIT_DISK = ipe_rgb(0.879, 0.979, 0.879)
const D_FILL = ipe_rgb(1.0, 1.0, 0.8)
const DISK_BLUE = ipe_rgb(0.839, 0.929, 1.0)
const C_BOUNDARY = (0.8, 0.0, 0.5)
const WEDGE_RADIUS = 0.12   # world units; the unit circle has radius 1

# Three colors in turn; for n = 1 (mod 3) the last item takes the middle color,
# so neighbors always differ.
cycle_color(colors, i, n) =
    mod(n, 3) == 1 && i == n && n > 1 ? colors[2] : colors[mod1(i, 3)]
edge_rgb(g, i) = cycle_color(D_EDGE_COLORS, i, g.n_hull)
vertex_rgb(g, i) = cycle_color(D_VERTEX_COLORS, i, g.n_hull)

# Vertex i of D⊙ is the polar point of edge i of D (hull[i], hull[i+1]); edge i
# of D⊙ joins vertices i-1 and i, and is the polar line of hull[i].
dual_edge(g, i) = Segment(g.polar_pts[mod1(i - 1, g.n_hull)], g.polar_pts[i])

# The point at fraction t along a counterclockwise circular arc.
function arc_point(a::CircleArc2F, t::Real)
    theta = a.theta1 + t * mod(a.theta2 - a.theta1, 2pi)
    return a.center + a.radius * point(cos(theta), sin(theta))
end

# Outward unit normal of edge i of D.
function edge_normal(g, i)
    d = g.hull[mod1(i + 1, g.n_hull)] - g.hull[i]
    return point(d.y, -d.x) / norm(d)
end

# The normal cone of D at vertex i, between the outward normals of its two edges,
# as a small filled sector: the directions in which hull[i] is extreme.
function normal_wedge(g, i)
    a1 = atan(reverse(Tuple(edge_normal(g, mod1(i - 1, g.n_hull))))...)
    a2 = atan(reverse(Tuple(edge_normal(g, i)))...)
    return sector(CircleArc(g.hull[i], WEDGE_RADIUS, a1, a1 + mod(a2 - a1, 2pi)))
end

centroid(pts) = sum(pts) / length(pts)

# Labels D (inside D, toward its rightmost vertex) and D⊙ (outside the leftmost
# edge of D⊙).
function duality_labels!(fig, g)
    c = centroid(collect(g.hull))
    right = g.hull[argmax([p.x for p in g.hull])]
    label!(fig, c + 0.55 * (right - c), "D"; size = :Large)
    k = argmin([centroid([e.p, e.q]).x for e in (dual_edge(g, i) for i in 1:g.n_hull)])
    e = dual_edge(g, k)
    label!(
        fig,
        centroid([e.p, e.q]),
        raw"D^{\odot}";
        offset = (-6, 0),
        anchor = :east,
        size = :Large,
    )
end

# The polar polygon D⊙ (gray), the unit disk, and the hull D (light yellow).
function duality_fills!(fig, g; unit_stroke = :yellow, d_stroke = :none)
    draw!(fig, g.Q; fill = DUAL_GRAY, stroke = :none)
    draw!(fig, Circle(point(0.0, 0.0), 1.0); fill = UNIT_DISK, stroke = unit_stroke)
    draw!(fig, g.hull; fill = D_FILL, stroke = d_stroke, pen = pen(2))
end

# Edges of D⊙ in the colors of the vertices of D, and its vertices in the colors of
# the edges of D.
function dual_polygon!(fig, g; width, r_px)
    for i in 1:g.n_hull
        draw!(fig, dual_edge(g, i); stroke = rgb(vertex_rgb(g, i)), pen = pen(width))
    end
    foreach(i -> dot!(fig, g.polar_pts[i], r_px, edge_rgb(g, i)), 1:g.n_hull)
end

function hull_edges!(fig, g; width)
    for i in 1:g.n_hull
        e = Segment(g.hull[i], g.hull[mod1(i + 1, g.n_hull)])
        draw!(fig, e; stroke = rgb(edge_rgb(g, i)), pen = pen(width))
    end
end

# The disks bounded by the inverted circles, whose union is C.
function union_disks!(fig, g)
    for c in g.inv_circles
        c isa Circle2F && draw!(fig, c; fill = DISK_BLUE, stroke = :none)
    end
end

"""
    duality_page!(fig, g)

D and its polar polygon D⊙ in matching colors, with the normal cone of D at each
vertex drawn as a wedge in the vertex's color: its polar line is the edge of D⊙
of the same color, whose normals the wedge spans.
"""
function duality_page!(fig, g)
    start_page!(fig, g.bb3)
    duality_fills!(fig, g)
    dual_polygon!(fig, g; width = 5, r_px = 0)
    for i in 1:g.n_hull
        draw!(fig, normal_wedge(g, i); fill = rgb(vertex_rgb(g, i)), stroke = :none)
    end
    hull_edges!(fig, g; width = 4)
    foreach(i -> dot!(fig, g.polar_pts[i], 7, edge_rgb(g, i)), 1:g.n_hull)
    origin!(fig, 6)
    duality_labels!(fig, g)
end

"""
    union_circles_page!(fig, g)

The circles centered at the vertices of D⊙ through the origin (the images of the
edge lines of D under x -> 2x/|x|^2), and their union C with its boundary CP.
"""
function union_circles_page!(fig, g)
    start_page!(fig, g.bb5)
    union_disks!(fig, g)
    duality_fills!(fig, g)
    for (i, c) in enumerate(g.inv_circles)
        c isa Circle2F && draw!(fig, c; stroke = rgb(edge_rgb(g, i)), pen = pen(1))
    end
    dual_polygon!(fig, g; width = 3.5, r_px = 5)
    hull_edges!(fig, g; width = 3)
    draw!(fig, g.CP; stroke = rgb(C_BOUNDARY), pen = pen(4))
    origin!(fig, 6)
    duality_labels!(fig, g)
    k = argmin([c isa Circle2F ? c.center.x - c.radius : Inf for c in g.inv_circles])
    c = g.inv_circles[k]
    left = c.center - point(c.radius, 0.0)
    label!(
        fig,
        left,
        raw"\mathcal{C}";
        offset = (-4, 0),
        anchor = :east,
        stroke = rgb(C_BOUNDARY),
        size = :Large,
    )
end

# The polygon Q inscribed in CP: every arc of CP is cut into `pieces` equal
# chords. Returns its vertices and, per arc, the indices of its two endpoints.
function cp_inscribed(g; pieces = 3)
    verts = Point{2,Float64}[]
    ends = Tuple{Int,Int}[]
    for a in g.inv_bisector_arcs
        a isa CircleArc2F || continue
        first = length(verts) + 1
        append!(verts, arc_point(a, k / pieces) for k in 0:(pieces-1))
        push!(ends, (first, first + pieces))
    end
    m = length(verts)
    return verts, [(s, mod1(t, m)) for (s, t) in ends]
end

"""
    inscribed_polygon_page!(fig, g)

The polygon Q inscribed in the boundary of C (each arc cut into three chords),
with spokes from each vertex of D⊙ to the endpoints of its arc of CP.
"""
function inscribed_polygon_page!(fig, g)
    start_page!(fig, g.bb5)
    verts, ends = cp_inscribed(g)
    union_disks!(fig, g)
    draw!(fig, verts; fill = :red, fill_opacity = 0.2, stroke = :none)
    duality_fills!(fig, g; unit_stroke = :none, d_stroke = :black)
    arcs = [a for a in g.inv_bisector_arcs if a isa CircleArc2F]
    for (i, (s, t)) in enumerate(ends), v in (verts[s], verts[t])
        draw!(fig, Segment(arcs[i].center, v); stroke = rgb(edge_rgb(g, i)), pen = pen(1.3))
    end
    origin!(fig, 6)
    dual_polygon!(fig, g; width = 3, r_px = 5)
    draw!(fig, verts; stroke = :red, pen = pen(1.6))
    foreach(v -> dot!(fig, v, 2, (1.0, 0.0, 0.0)), verts)
    for (i, a) in enumerate(arcs)
        draw!(fig, a; stroke = rgb(edge_rgb(g, i)), pen = pen(2.5))
    end
    c = centroid(collect(g.hull))
    label!(fig, c + 0.55 * (g.hull[argmax([p.x for p in g.hull])] - c), "D"; size = :Large)
    low = verts[argmin([v.y for v in verts])]
    label!(fig, low, "Q"; offset = (0, -6), anchor = :north, stroke = :red, size = :Large)
end

# ---------------------------------------------------------------------------
# The labelled construction: a point x on edge i of D, its polar line x⊙ (which
# passes through h_x⊙, the polar point of the edge line h_x), the bisector ℓ of o
# and x, and its polar point ℓ⊙ = 2x/|x|^2, which lies on the circle of h_x⊙ (the
# arc of CP for edge i). A second point g on the previous edge plays the same
# role for g⊙ and h_g⊙.
# ---------------------------------------------------------------------------

const CON_D = (0.65, 0.0, 0.65)
const CON_DUAL = (0.0, 0.5, 0.6)
const CON_HX = (0.85, 0.4, 0.0)
const CON_ELL = (0.0, 0.6, 0.0)
const CON_RAY = (0.45, 0.25, 0.1)
const CON_X = (1.0, 0.0, 0.0)
const CON_G = (0.0, 0.0, 1.0)
const CON_BLACK = (0.0, 0.0, 0.0)

perp(v) = point(-v.y, v.x)

# The piece of the line through `foot` with direction `dir` covering the
# projections of `pts`, extended by `pad` at both ends.
function line_piece(foot, dir, pts; pad)
    u = dir / norm(dir)
    ts = [dot(p - foot, u) for p in pts]
    return Segment(foot + (minimum(ts) - pad) * u, foot + (maximum(ts) + pad) * u)
end

# The end piece (fraction `frac`) of arc `b` at the endpoint it shares with `a`.
function arc_stub(b::CircleArc2F, a::CircleArc2F; frac = 0.25)
    span = mod(b.theta2 - b.theta1, 2pi)
    d(t) = min(
        norm(arc_point(b, t) - arc_point(a, 0)),
        norm(arc_point(b, t) - arc_point(a, 1)),
    )
    d(0) < d(1) && return CircleArc(b.center, b.radius, b.theta1, b.theta1 + frac * span)
    return CircleArc(b.center, b.radius, b.theta1 + (1 - frac) * span, b.theta1 + span)
end

# The objects of the construction for edge i of D.
function construction(g)
    n = g.n_hull
    v(k) = g.hull[mod1(k, n)]
    # The edge line farthest from o has the smallest circle, so l⊙ stays close.
    i = argmax([dot(v(k), edge_normal(g, k)) for k in 1:n])
    j = mod1(i - 1, n)
    x = v(i) + 0.55 * (v(i + 1) - v(i))
    gp = v(j) + 0.6 * (v(i) - v(j))
    hx_dual, hg_dual = g.polar_pts[i], g.polar_pts[j]
    ell_dual = bisector_polar_point(x)
    return (;
        i,
        j,
        x,
        g = gp,
        hx_dual,
        hg_dual,
        ell_dual,
        d_chain = [v(k) for k in (i-2):(i+2)],
        dual_chain = [g.polar_pts[mod1(k, n)] for k in (i-2):(i+1)],
        x_polar = line_piece(x / dot(x, x), perp(x), [x / dot(x, x), hx_dual]; pad = 0.35),
        g_polar = line_piece(
            gp / dot(gp, gp),
            perp(gp),
            [gp / dot(gp, gp), hg_dual];
            pad = 0.35,
        ),
        hx = line_piece(x, v(i + 1) - v(i), [v(i), v(i + 1)]; pad = 0.15),
        hg = line_piece(gp, v(i) - v(j), [v(j), v(i)]; pad = 0.15),
        ell = line_piece(x / 2, perp(x), [x / 2]; pad = 0.55),
    )
end

function construction_box(g, c)
    bb = BBox(c.d_chain)
    bound!(bb, c.dual_chain)
    bound!(bb, [point(0.0, 0.0), c.ell_dual, c.x_polar.p, c.x_polar.q])
    bound!(bb, [c.g_polar.p, c.g_polar.q, c.ell.p, c.ell.q])
    a = g.inv_bisector_arcs[c.i]
    a isa CircleArc2F && bound!(bb, [arc_point(a, t) for t in 0:0.125:1])
    return bb + 0.15
end

# The right-angle mark of ℓ at the midpoint of o and x.
function right_angle!(fig, x; side = 0.04)
    m, u, w = x / 2, x / norm(x), perp(x) / norm(x)
    corner = m - side * u + side * w
    draw_polygon!(
        fig,
        [m - side * u, corner, m + side * w];
        close = false,
        stroke = rgb(CON_ELL),
        pen = pen(1.2),
    )
end

function construction_lines!(fig, g, c)
    th = atan(c.x.y, c.x.x)
    # Ipe arcs take no dash, so the dashed unit-circle arc is a fine polyline.
    unit_arc = [point(cos(t), sin(t)) for t in range(th - 0.9, th + 0.9, length = 61)]
    draw_polygon!(
        fig,
        unit_arc;
        close = false,
        stroke = UNIT_CIRCLE,
        pen = pen(1.6),
        dash = :dashed,
    )
    n = g.n_hull
    # The arc of CP for edge i in full, and stubs of its neighbors.
    a = g.inv_bisector_arcs[c.i]
    a isa CircleArc2F || return
    draw!(fig, a; stroke = rgb(CON_HX), pen = pen(2.5))
    for (k, col) in ((mod1(c.i + 1, n), CON_DUAL), (c.j, CON_BLACK))
        b = g.inv_bisector_arcs[k]
        b isa CircleArc2F && draw!(fig, arc_stub(b, a); stroke = rgb(col), pen = pen(2.5))
    end
    draw_polygon!(fig, c.dual_chain; close = false, stroke = rgb(CON_DUAL), pen = pen(2.2))
    draw_polygon!(fig, c.d_chain; close = false, stroke = rgb(CON_D), pen = pen(3.2))
    draw!(fig, c.hx; stroke = rgb(CON_HX), pen = pen(1.6), dash = :dashed)
    draw!(fig, c.hg; stroke = rgb(CON_BLACK), pen = pen(1.2), dash = :dotted)
    draw!(fig, c.ell; stroke = rgb(CON_ELL), pen = pen(2), dash = :dashed)
    right_angle!(fig, c.x)
    draw!(fig, c.x_polar; stroke = rgb(CON_X), pen = pen(2))
    draw!(fig, c.g_polar; stroke = rgb(CON_G), pen = pen(2))
    draw!(fig, Segment(point(0.0, 0.0), c.g); stroke = rgb(CON_G), pen = pen(1))
    draw!(fig, Segment(point(0.0, 0.0), c.ell_dual); stroke = rgb(CON_RAY), pen = pen(2.8))
end

function construction_marks!(fig, c)
    foreach(p -> dot!(fig, p, 4, CON_D), c.d_chain)
    foreach(p -> dot!(fig, p, 4, CON_DUAL), c.dual_chain)
    marks = (
        (c.x, CON_X),
        (c.g, CON_G),
        (c.hx_dual, CON_HX),
        (c.hg_dual, CON_BLACK),
        (c.ell_dual, CON_ELL),
        (point(0.0, 0.0), CON_BLACK),
    )
    foreach(((p, col),) -> dot!(fig, p, 5, col), marks)
end

function construction_labels!(fig, c)
    lab(p, t, col; anchor = :southwest, offset = (4, 3)) =
        label!(fig, p, t; stroke = rgb(col), anchor, offset)
    lab(c.x, "x", CON_X; anchor = :west, offset = (5, 0))
    lab(c.x_polar.q, raw"x^{\odot}", CON_X)
    lab(c.g, "g", CON_G; anchor = :south, offset = (0, 5))
    lab(c.g_polar.q, raw"g^{\odot}", CON_G)
    lab(c.ell.q, raw"\ell", CON_ELL)
    lab(c.ell_dual, raw"\ell^{\odot}", CON_ELL)
    lab(c.hx.q, "h_x", CON_HX)
    lab(c.hx_dual, raw"h_x^{\odot}", CON_HX)
    lab(c.hg.p, "h_g", CON_BLACK)
    lab(c.hg_dual, raw"h_g^{\odot}", CON_BLACK)
    lab(0.8 * c.d_chain[3], "D", CON_D; anchor = :center, offset = (0, 0))
    lab((c.dual_chain[2] + c.dual_chain[3]) / 2, raw"D^{\odot}", CON_DUAL)
    lab(point(0.0, 0.0), "o", CON_BLACK; anchor = :north, offset = (0, -5))
end

"""
    construction_page!(fig, g)

The labelled polarity construction for a point x on the edge of D farthest from o.
"""
function construction_page!(fig, g)
    c = construction(g)
    start_page!(fig, construction_box(g, c))
    construction_lines!(fig, g, c)
    construction_marks!(fig, c)
    construction_labels!(fig, c)
end

# -----------------------------------------------------------------------------
# The figure.
# -----------------------------------------------------------------------------

# n random points, uniform in the disk of radius 0.8 centered at (0.16, 0).
function random_points(n)
    pts = [
        1.6 * (point(0.1, 0.0) + 0.5 * sqrt(rand()) * point(cospi(2t), sinpi(2t))) for
        t in rand(n)
    ]
    return PntSeq(pts)
end

"""
    draw_bisectory(path, ps)

Write the 9-page figure for the point set `ps` to `path` (`.pdf`; the `.ipe`
source is kept next to it).
"""
function draw_bisectory(path::String, ps::PntSeq{2,Float64})
    g = bisectory_geometry(ps)
    figure(path; width = IPE_SIDE, height = IPE_SIDE) do fig
        hull_points_page!(fig, g; with_hull = false)       # 1: points and origin
        hull_points_page!(fig, g; with_hull = true)        # 2: convex hull D
        duality_page!(fig, g)                              # 3: D, D⊙, normal cones
        union_circles_page!(fig, g)                        # 4: circles and their union C
        bisector_arcs_page!(fig, g; full_circles = false)  # 5: inverted bisector arcs
        bisector_arcs_page!(fig, g; full_circles = true)   # 6: + inverted circles
        start_page!(fig, g.bb5)                            # 7: CP around D⊙
        cp_and_q!(fig, g)
        construction_page!(fig, g)                         # 8: labelled construction
        inscribed_polygon_page!(fig, g)                    # 9: Q inscribed in CP
    end
end

function main()
    mkpath(OUTPUT_DIR)
    path = joinpath(OUTPUT_DIR, "bisectory.pdf")
    draw_bisectory(path, random_points(40))
    println("Output written to ", path, " and ", replace(path, r"\.pdf$" => ".ipe"))
end

main()
