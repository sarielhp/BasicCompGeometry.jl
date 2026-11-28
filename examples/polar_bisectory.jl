#! /bin/env julia

include(joinpath(@__DIR__, "support/runtime.jl"))

using QuickEnv


#
# examples/polar_bisectory.jl
#
# Compute convex hull, polar duality, bisector inversion arcs, curve polygon representation,
# tangent line intersection functions, periodic angle plots, and staircase ray shooting.
# Writes one 13-page IpeDraw document per point set (bisectory_random, and with --all
# bisectory_square and bisectory_20) as an editable .ipe file, a PDF compiled from it, and
# one SVG per page (<name>-1.svg ... <name>-13.svg), all from the same drawing code:
#   Page 1: random point set and origin
#   Page 2: convex hull polygon, points, and origin
#   Page 3: convex hull polygon, origin, polar points, dual polygon, vertex polar lines, unit circle
#   Page 4: bisector line inversion arcs (halved hull edges) with 30% sector fills
#   Page 5: inverted full supporting circles of halved polygon edges + Page 4 elements
#   Page 6: outer shape formed by circular arcs as CurvePolygon2D CP with inner dual hull polygon Q
#   Page 7: tangent line to Q at random angle alpha, tangency point q, and intersections u (right) & v (left) on CP
#   Page 8: plots of before_tangent_to_polygon (u) and after_tangent_to_polygon (v) over alpha in [0, 2pi]
#   Page 9: periodic curve plot with vertical gray interval segments between u and v curves
#   Page 10: staircase algorithm S(x_1) with horizontal ray-shooting and self-intersection termination
#   Page 11: tangent lines to Q at the staircase walls
#   Page 12: the polygon formed by those tangent lines
#   Page 13: polar points of those lines with disks through the origin
#
# The movie modes draw pages 10, 12, and 13 with Cairo as PNG frames and an MP4 video:
# 200 PNG frame images (output/frames/%06d.png) and output/staircase*.mp4.
#

using BasicCompGeometry
import BasicCompGeometry:
    Points,
    after_tangent_to_polygon,
    before_tangent_to_polygon,
    bound!,
    cairo_draw_points,
    cairo_draw_polygon,
    cairo_draw_setup
using BasicCompGeometry.IpeDraw
using LinearAlgebra
using Cairo
using Printf

const PROJROOT = normpath(joinpath(@__DIR__, ".."))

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
    line_intersection(l1::Line{2,Float64}, l2::Line{2,Float64})

Compute 2D intersection point of two lines `l1` and `l2`.
"""
function line_intersection(l1::Line{2,Float64}, l2::Line{2,Float64})
    p1, u1 = l1.p, l1.u
    p2, u2 = l2.p, l2.u
    det = u1[1] * u2[2] - u1[2] * u2[1]
    if abs(det) < 1e-12
        return p1
    end
    dx = p2[1] - p1[1]
    dy = p2[2] - p1[2]
    t1 = (dx * u2[2] - dy * u2[1]) / det
    return p1 + t1 * u1
end

"""
    render_page_12_panel!(cr, stair_v_info, CP, Q, bb5, cw, ch)

Render Page 12 elements (new polygon formed by intersecting tangent lines) onto Cairo context `cr`.
"""
function render_page_12_panel!(cr, stair_v_info, CP, Q, bb5, cw, ch)
    s = cairo_draw_setup(cr, bb5, cw, ch, 20)

    # 1. Outer shape CP filled in light gray
    Cairo.new_path(cr)
    for c in CP.curves
        if c isa CircleArc2F
            Cairo.arc(cr, c.center[1], c.center[2], c.radius, c.theta1, c.theta2)
        elseif c isa Segment2F
            Cairo.line_to(cr, c.q[1], c.q[2])
        end
    end
    Cairo.close_path(cr)
    set_source_rgb(cr, 0.9, 0.9, 0.9)
    Cairo.fill_preserve(cr)
    set_source_rgb(cr, 0.15, 0.15, 0.5)
    set_line_width(cr, 3.0)
    Cairo.stroke(cr)

    # 2. Inner polar polygon Q (dual_hull) filled in white
    Cairo.new_path(cr)
    Cairo.move_to(cr, Q[1][1], Q[1][2])
    for i in 2:length(Q)
        Cairo.line_to(cr, Q[i][1], Q[i][2])
    end
    Cairo.close_path(cr)
    set_source_rgb(cr, 1.0, 1.0, 1.0)
    Cairo.fill(cr)

    # 3. Draw origin in green square
    set_source_rgb(cr, 0.0, 0.6, 0.0)
    draw_origin(cr, s, 20)

    # Compute new polygon formed by intersecting consecutive tangent lines in counterclockwise order
    sorted_v_info = sort(stair_v_info, by = item -> mod(item[1], 2pi))
    unique_v_info = Tuple{Float64,Tuple{Float64,Float64,Float64}}[]
    for item in sorted_v_info
        if isempty(unique_v_info) || abs(mod(item[1] - unique_v_info[end][1], 2pi)) > 1e-5
            push!(unique_v_info, item)
        end
    end

    m_v = length(unique_v_info)
    intersections = Point{2,Float64}[]
    if m_v >= 3
        lines_and_cols = [(tangent_line(Q, item[1])[1], item[2]) for item in unique_v_info]
        for j in 1:m_v
            l_curr = lines_and_cols[j][1]
            l_next = lines_and_cols[mod1(j + 1, m_v)][1]
            push!(intersections, line_intersection(l_curr, l_next))
        end
    end

    # 4. Fill new polygon with 30% opacity yellow (drawn after Q fill)
    if length(intersections) >= 3
        set_source_rgba(cr, 1.0, 0.9, 0.0, 0.30)
        Cairo.new_path(cr)
        Cairo.move_to(cr, intersections[1][1], intersections[1][2])
        for j in 2:length(intersections)
            Cairo.line_to(cr, intersections[j][1], intersections[j][2])
        end
        Cairo.close_path(cr)
        Cairo.fill(cr)
    end

    # 5. Draw boundary of inner polygon Q again (green stroke, 4.0pt)
    Cairo.new_path(cr)
    Cairo.move_to(cr, Q[1][1], Q[1][2])
    for i in 2:length(Q)
        Cairo.line_to(cr, Q[i][1], Q[i][2])
    end
    Cairo.close_path(cr)
    set_source_rgb(cr, 0.1, 0.75, 0.2)
    set_line_width(cr, 4.0)
    Cairo.stroke(cr)

    # 6. Draw boundary of the new polygon (colored edges and vertices)
    if m_v >= 3
        lines_and_cols = [(tangent_line(Q, item[1])[1], item[2]) for item in unique_v_info]
        for j in 1:m_v
            p_start = intersections[mod1(j - 1, m_v)]
            p_end = intersections[j]
            col = lines_and_cols[j][2]

            set_source_rgb(cr, col...)
            set_line_width(cr, 3.5)
            Cairo.new_path(cr)
            Cairo.move_to(cr, p_start[1], p_start[2])
            Cairo.line_to(cr, p_end[1], p_end[2])
            Cairo.stroke(cr)
        end

        set_source_rgb(cr, 0.2, 0.2, 0.2)
        cairo_draw_points(cr, intersections, 6 / s)
    end
end

"""
    render_page_13_panel!(cr, stair_v_info, hull, Q, bb_cover_global, cw, ch)

Render Page 13 elements (original polygon, polar points with disks) onto Cairo context `cr`.
"""
function render_page_13_panel!(cr, stair_v_info, hull, Q, bb_cover_global, cw, ch)
    s = cairo_draw_setup(cr, bb_cover_global, cw, ch, 20)

    # 1. Fill inner polygon (hull) in light gray FIRST
    Cairo.new_path(cr)
    Cairo.move_to(cr, hull[1][1], hull[1][2])
    for i in 2:length(hull)
        Cairo.line_to(cr, hull[i][1], hull[i][2])
    end
    Cairo.close_path(cr)
    set_source_rgb(cr, 0.85, 0.85, 0.85)
    Cairo.fill(cr)

    # 2. Draw filled disks (20% opacity) and circle boundaries centered at polar points
    for (x_i, col) in stair_v_info
        line_tan, _ = tangent_line(Q, x_i)
        p_i = polar(line_tan)
        r_i = norm(p_i)
        set_source_rgba(cr, col[1], col[2], col[3], 0.20)
        Cairo.new_path(cr)
        Cairo.arc(cr, p_i[1], p_i[2], r_i, 0, 2pi)
        Cairo.fill_preserve(cr)
        set_source_rgb(cr, col...)
        set_line_width(cr, 1.5)
        Cairo.stroke(cr)
    end

    # 3. Stroke boundary of original polygon in Black
    set_source_rgb(cr, 0.0, 0.0, 0.0)
    set_line_width(cr, 2.0)
    cairo_draw_polygon(cr, hull; close = true)

    # 4. Draw polar points in their corresponding colors
    for (x_i, col) in stair_v_info
        line_tan, _ = tangent_line(Q, x_i)
        p_i = polar(line_tan)
        set_source_rgb(cr, col...)
        cairo_draw_points(cr, [p_i], 7 / s)
    end

    # Draw a bigger circle around the point corresponding to x1 in its consistent fixed color
    if !isempty(stair_v_info)
        x1_val, col1 = stair_v_info[1]
        line_tan1, _ = tangent_line(Q, x1_val)
        p1_pt = polar(line_tan1)
        set_source_rgb(cr, col1...)
        set_line_width(cr, 2.5)
        Cairo.new_path(cr)
        Cairo.arc(cr, p1_pt[1], p1_pt[2], 16 / s, 0, 2pi)
        Cairo.stroke(cr)
    end

    # 5. Draw origin point AFTER drawing everything else
    set_source_rgb(cr, 0.0, 0.6, 0.0)
    draw_origin(cr, s, 20)
end

"""
    closed_polygon_at(poly, t::Real)

Evaluate point on the closed perimeter of convex polygon `poly` for normalized parameter `t` in `[0, 1]`.
`t=0` and `t=1` map to the starting vertex `poly[1]`.
"""
function closed_polygon_at(poly, t::Real)
    pnts = Points(poly)
    closed_pnts = pnts[1] == pnts[end] ? pnts : vcat(pnts, [pnts[1]])

    n = length(closed_pnts)
    lens = zeros(n)
    for i in 2:n
        lens[i] = lens[i-1] + norm(closed_pnts[i] - closed_pnts[i-1])
    end
    total_len = lens[end]
    target = clamp(t, 0.0, 1.0) * total_len

    if target <= 0.0
        return closed_pnts[1]
    elseif target >= total_len
        return closed_pnts[end-1]
    end

    i = searchsortedfirst(lens, target)
    i <= 1 && return closed_pnts[1]

    seg_len = lens[i] - lens[i-1]
    local_t = (target - lens[i-1]) / seg_len
    return closed_pnts[i-1] * (1.0 - local_t) + closed_pnts[i] * local_t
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
    draw_origin(cr, s, sz=20)

Draw a small filled square centered at the origin (0, 0).
`s` is the scale factor returned by `cairo_draw_setup`. `sz` is the side length in pixels.
"""
function draw_origin(cr, s::Real, sz::Real = 20)
    half_w = (sz / 2) / s
    Cairo.new_path(cr)
    Cairo.rectangle(cr, -half_w, -half_w, 2 * half_w, 2 * half_w)
    Cairo.fill(cr)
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
    draw_plane_line(cr, pl::Union{Plane{2,Float64}, Line{2,Float64}}, bb::BBox{2,Float64})

Clip a 2D plane or line to bounding box `bb` and draw the line segment across `bb`.
"""
function draw_plane_line(
    cr,
    shape::Union{Plane{2,Float64},Line{2,Float64}},
    bb::BBox{2,Float64},
)
    pts = clip_plane_line(shape, bb)
    if !isempty(pts)
        Cairo.new_path(cr)
        Cairo.move_to(cr, pts[1][1], pts[1][2])
        Cairo.line_to(cr, pts[2][1], pts[2][2])
        Cairo.stroke(cr)
    end
end

# -----------------------------------------------------------------------------
# The multi-page figure: one IpeDraw program writes the editable .ipe file; the
# PDF is compiled from it and the SVGs are converted from that PDF, so all three
# versions come from the same drawing code.
# -----------------------------------------------------------------------------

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

# The Cairo frames are 1000 px wide; the Ipe pages are 500 pt, so pixel widths
# and radii are halved.
const IPE_SIDE = 500.0
pen(px) = ipe_pen(px / 2)
rgb(c) = ipe_rgb(c)
const GREEN = ipe_rgb(0.1, 0.75, 0.2)
const ORIGIN = ipe_rgb(0.0, 0.6, 0.0)
const NAVY = ipe_rgb(0.15, 0.15, 0.5)
const LIGHT_GRAY = ipe_rgb(0.9, 0.9, 0.9)
const POLAR_LINE = ipe_rgb(0.64, 0.64, 0.88)  # (0.4, 0.4, 0.8) at 60% over white
const UNIT_CIRCLE = ipe_rgb(0.44, 0.44, 0.44)  # (0.2, 0.2, 0.2) at 70% over white

# Start a page showing world box `bb`. The white frame fixes the cropped page
# to the whole box, so consecutive pages line up.
function start_page!(fig, bb; first = false)
    first || new_page!(fig)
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

function hull_points_page!(fig, g; with_hull, first = false)
    start_page!(fig, g.bb12; first)
    with_hull && draw!(fig, g.hull; stroke = :red, pen = pen(2))
    for p in g.ps
        dot!(fig, p, 5, (0.0, 0.0, 1.0))
    end
    origin!(fig, 10)
end

function polarity_page!(fig, g)
    start_page!(fig, g.bb3)
    for pl in g.polar_lines
        plane_line!(fig, pl, g.bb3; stroke = POLAR_LINE, pen = pen(1))
    end
    unit_circle!(fig)
    draw!(fig, g.hull; stroke = :black, pen = pen(2))
    origin!(fig, 10)
    for p in g.polar_pts
        dot!(fig, p, 6, (0.5, 0.0, 0.5))
    end
    draw!(fig, g.Q; stroke = GREEN, pen = pen(2))
end

# Pages 4 and 5: the inverted bisector arcs over the polar construction; page 5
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

function tangent_page!(fig, g, alpha)
    start_page!(fig, g.bb5)
    cp_and_q!(fig, g)
    origin!(fig, 10)
    line_tan, _ = tangent_line(g.Q, alpha)
    q_pt, u_pt, _, v_pt, _ = BasicCompGeometry.tangent_intersections_cp(g.CP, g.Q, alpha)
    plane_line!(
        fig,
        line_tan,
        g.bb5;
        stroke = ipe_rgb(0.8, 0.1, 0.8),
        pen = pen(2),
        dash = :dashed,
    )
    dot!(fig, q_pt, 7, (1.0, 0.0, 0.0))
    dot!(fig, u_pt, 8, (0.0, 0.3, 0.9))
    dot!(fig, v_pt, 8, (0.95, 0.5, 0.0))
    label!(fig, u_pt, raw"u"; offset = (6, -6), anchor = :northwest)
    label!(fig, v_pt, raw"v"; offset = (6, 6), anchor = :southwest)
    label!(fig, q_pt, raw"q"; offset = (-6, 6), anchor = :southeast)
end

# Plot pages: alpha in [0, 2pi] is drawn as x = alpha / 2pi, so the plot is the
# unit square, fitted with room for the axis labels.
plot_pt(a, y) = point(a / 2pi, y)
const PLOT_BOX = BBox(point(0.0, 0.0), point(1.0, 1.0))

function plot_axes!(fig)
    fit!(fig, PLOT_BOX; margin = 45)
    layer(fig, "axes") do f
        for y in 0.0:0.2:1.0
            draw!(
                f,
                Segment(plot_pt(0, y), plot_pt(2pi, y));
                stroke = LIGHT_GRAY,
                pen = pen(1),
            )
        end
        for a in 0.0:(pi/2):2pi
            draw!(
                f,
                Segment(plot_pt(a, 0), plot_pt(a, 1));
                stroke = LIGHT_GRAY,
                pen = pen(1),
            )
        end
        draw!(f, PLOT_BOX; stroke = ipe_rgb(0.2, 0.2, 0.2), pen = pen(2))
        for y in 0.0:0.25:1.0
            label!(f, plot_pt(0, y), string(y); offset = (-5, 0), anchor = :east)
        end
        for (lbl, a) in (
            (raw"0", 0.0),
            (raw"\pi/2", pi / 2),
            (raw"\pi", pi),
            (raw"3\pi/2", 3pi / 2),
            (raw"2\pi", 2pi),
        )
            label!(f, plot_pt(a, 0), lbl; offset = (0, -6), anchor = :north)
        end
        label!(
            f,
            plot_pt(pi, 0),
            raw"\alpha \text{ (radians)}";
            offset = (0, -22),
            anchor = :north,
        )
    end
end

# A sampled function, broken at its wrap-around jumps.
function function_plot!(fig, alphas, vals, c)
    piece = [plot_pt(alphas[1], vals[1])]
    for i in 2:length(alphas)
        if abs(vals[i] - vals[i-1]) > 0.5
            draw!(fig, piece; close = false, stroke = rgb(c), pen = pen(2.5))
            piece = Point{2,Float64}[]
        end
        push!(piece, plot_pt(alphas[i], vals[i]))
    end
    draw!(fig, piece; close = false, stroke = rgb(c), pen = pen(2.5))
end

# Vertical pieces (y_a, y_b) of the interval from y_start up to y_end, wrapping
# through 1 = 0 when y_start > y_end.
wrapped(y_start, y_end) =
    y_start <= y_end ? [(y_start, y_end)] : [(y_start, 1.0), (0.0, y_end)]

function intervals!(fig, alphas, u_vals, v_vals)
    layer(fig, "intervals") do f
        for (a, u, v) in zip(alphas, u_vals, v_vals), (ya, yb) in wrapped(u, v)
            draw!(
                f,
                Segment(plot_pt(a, ya), plot_pt(a, yb));
                stroke = ipe_rgb(0.7, 0.7, 0.7),
                pen = pen(1.2),
            )
        end
    end
end

const U_COLOR = (0.0, 0.3, 0.9)
const V_COLOR = (0.95, 0.5, 0.0)

function plot_page!(fig, s; intervals)
    new_page!(fig)
    plot_axes!(fig)
    if intervals
        intervals!(fig, s.alphas, s.u_vals, s.v_vals)
    else
        function_plot!(fig, s.alphas, s.u_vals, U_COLOR)
        function_plot!(fig, s.alphas, s.v_vals, V_COLOR)
    end
end

# A vertical staircase wall; the part before the self-intersection point is dotted.
function stair_wall!(fig, x, y_start, y_end, y_int, c)
    a = mod(x, 2pi)
    seg!(ya, yb, dash) = draw!(
        fig,
        Segment(plot_pt(a, ya), plot_pt(a, yb));
        stroke = rgb(c),
        pen = pen(3),
        dash,
    )
    if y_int === nothing
        foreach(((ya, yb),) -> seg!(ya, yb, :solid), wrapped(y_start, y_end))
        return
    end
    foreach(((ya, yb),) -> seg!(ya, yb, :dotted), wrapped(y_start, y_int))
    foreach(((ya, yb),) -> seg!(ya, yb, :solid), wrapped(y_int, y_end))
end

# Pieces (a1, a2) of [x_start, x_end] cut at multiples of 2pi, in [0, 2pi].
function unwrapped(x_start, x_end)
    pieces = Tuple{Float64,Float64}[]
    x = x_start
    while x < x_end
        boundary = (floor(x / 2pi) + 1) * 2pi
        stop = min(x_end, boundary)
        push!(pieces, (mod(x, 2pi), stop == boundary ? 2pi : mod(stop, 2pi)))
        x = stop
    end
    return pieces
end

function staircase_page!(fig, s, x1)
    new_page!(fig)
    plot_axes!(fig)
    intervals!(fig, s.alphas, s.u_vals, s.v_vals)
    function_plot!(fig, s.alphas, s.u_vals, U_COLOR)
    function_plot!(fig, s.alphas, s.v_vals, V_COLOR)

    v_segs, h_segs, self_pt, f_x1 = staircase(x1, s.alphas, s.u_vals, s.v_vals)
    layer(fig, "staircase") do f
        for (i, (x, y_start, y_end)) in enumerate(v_segs)
            hit = self_pt !== nothing && abs(mod(x - self_pt[1], 2pi)) < 1e-5
            c = STAIR_COLORS[mod1(i, length(STAIR_COLORS))]
            stair_wall!(f, x, y_start, y_end, hit ? self_pt[2] : nothing, c)
        end
        for (y, x_start, x_end) in h_segs, (a1, a2) in unwrapped(x_start, x_end)
            draw!(
                f,
                Segment(plot_pt(a1, y), plot_pt(a2, y));
                stroke = ipe_rgb(0.8, 0, 0),
                pen = pen(3),
            )
        end
        dot!(f, plot_pt(mod(x1, 2pi), f_x1), 6, (0.0, 0.0, 0.0))
        if self_pt !== nothing
            p = plot_pt(mod(self_pt[1], 2pi), self_pt[2])
            draw_point!(
                f,
                p;
                shape = :fdisk,
                stroke = ipe_rgb(0.2, 0.2, 0),
                fill = ipe_rgb(1, 0.9, 0),
                size = Symbol(3.5 / 0.6),
            )
        end
        draw_label!(
            f,
            plot_pt(2pi, 0),
            string(length(v_segs));
            offset = (8, 0),
            stroke = ipe_rgb(0.8, 0, 0),
            size = :LARGE,
            halign = :left,
        )
    end
    return [
        (v[1], STAIR_COLORS[mod1(i, length(STAIR_COLORS))]) for (i, v) in enumerate(v_segs)
    ]
end

# Tangent lines to Q at the staircase walls, sorted by angle without repeats,
# and the vertices where consecutive lines meet.
function tangent_polygon(Q, stair_v_info)
    sorted = sort(stair_v_info, by = item -> mod(item[1], 2pi))
    distinct = empty(sorted)
    for item in sorted
        if isempty(distinct) || abs(mod(item[1] - distinct[end][1], 2pi)) > 1e-5
            push!(distinct, item)
        end
    end
    lines = [tangent_line(Q, x)[1] for (x, _) in distinct]
    m = length(lines)
    m >= 3 || return distinct, Point{2,Float64}[]
    return distinct, [line_intersection(lines[j], lines[mod1(j + 1, m)]) for j in 1:m]
end

function tangent_lines_page!(fig, g, stair_v_info)
    start_page!(fig, g.bb5)
    cp_and_q!(fig, g)
    origin!(fig, 10)
    for (x, c) in stair_v_info
        line_tan, q_tan = tangent_line(g.Q, x)
        plane_line!(fig, line_tan, g.bb5; stroke = rgb(c), pen = pen(2), dash = :dashed)
        dot!(fig, q_tan, 7, c)
    end
end

function tangent_polygon_page!(fig, g, stair_v_info)
    start_page!(fig, g.bb5)
    cp_and_q!(fig, g; q_stroke = false)
    origin!(fig, 10)
    distinct, corners = tangent_polygon(g.Q, stair_v_info)
    # Clip to the frame: for some inputs the polygon reaches far outside it.
    clip_to(fig, g.bb5) do f
        isempty(corners) ||
            draw!(f, corners; fill = ipe_rgb(1, 0.9, 0), fill_opacity = 0.3, stroke = :none)
        draw!(f, g.Q; stroke = GREEN, pen = pen(4))
        m = length(corners)
        for j in 1:m
            draw!(
                f,
                Segment(corners[mod1(j - 1, m)], corners[j]);
                stroke = rgb(distinct[j][2]),
                pen = pen(3.5),
            )
        end
        foreach(p -> dot!(f, p, 6, (0.2, 0.2, 0.2)), corners)
    end
end

# The polar points of the tangent lines, with disks through the origin.
function polar_disks_page!(fig, g, stair_v_info)
    polar_of(x) = polar(tangent_line(g.Q, x)[1])
    bb = BBox(g.ps) + 0.2
    bound!(bb, point(0.0, 0.0))
    for (x, _) in stair_v_info
        p = polar_of(x)
        r = point(norm(p), norm(p))
        bound!(bb, p + r)
        bound!(bb, p - r)
    end
    start_page!(fig, bb + 0.2)
    draw!(fig, g.hull; fill = ipe_rgb(0.85, 0.85, 0.85), stroke = :none)
    for (x, c) in stair_v_info
        p = polar_of(x)
        draw!(
            fig,
            Circle(p, norm(p));
            fill = rgb(c),
            fill_opacity = 0.2,
            stroke = rgb(c),
            pen = pen(1.5),
        )
    end
    draw!(fig, g.hull; stroke = :black, pen = pen(2))
    foreach(((x, c),) -> dot!(fig, polar_of(x), 7, c), stair_v_info)
    if !isempty(stair_v_info)
        x1, c1 = stair_v_info[1]
        draw_point!(
            fig,
            polar_of(x1);
            shape = :circle,
            stroke = rgb(c1),
            fill = :none,
            size = Symbol(8 / 0.6),
        )
    end
    origin!(fig, 20)
end

"""
    generate_bisectory_figure(name, ps)

Write the 13-page figure for point set `ps` as `output/<name>.ipe` (editable),
`output/<name>.pdf`, and `output/<name>-1.svg` ... `output/<name>-13.svg`, all
from one IpeDraw program.
"""
function generate_bisectory_figure(name::String, ps::PntSeq{2,Float64})
    g = bisectory_geometry(ps)
    alphas = range(0.0, 2pi, length = 800)
    samples = (;
        alphas,
        u_vals = [before_tangent_to_polygon(g.CP, g.Q, a) for a in alphas],
        v_vals = [after_tangent_to_polygon(g.CP, g.Q, a) for a in alphas],
    )
    out = example_output(name)
    figure(out * ".pdf"; svg = true, width = IPE_SIDE, height = IPE_SIDE) do fig
        hull_points_page!(fig, g; with_hull = false, first = true)  # 1: points and origin
        hull_points_page!(fig, g; with_hull = true)                 # 2: convex hull
        polarity_page!(fig, g)                                      # 3: polar points and lines
        bisector_arcs_page!(fig, g; full_circles = false)           # 4: inverted bisector arcs
        bisector_arcs_page!(fig, g; full_circles = true)            # 5: + inverted circles
        start_page!(fig, g.bb5)                                     # 6: CP around Q
        cp_and_q!(fig, g)
        tangent_page!(fig, g, 2pi * rand())                         # 7: tangent, u, v
        plot_page!(fig, samples; intervals = false)                 # 8: u and v over alpha
        plot_page!(fig, samples; intervals = true)                  # 9: intervals [u, v]
        stair_v_info = staircase_page!(fig, samples, 2pi * rand())  # 10: staircase
        tangent_lines_page!(fig, g, stair_v_info)                   # 11: tangents at walls
        tangent_polygon_page!(fig, g, stair_v_info)                 # 12: their polygon
        polar_disks_page!(fig, g, stair_v_info)                     # 13: polar disks
    end
    println("Output written to ", relpath(out, PROJROOT), ".{ipe,pdf} and -{1..13}.svg")
end

"""
    staircase(x1, alphas, u_vals, v_vals)

Run the staircase walk on the sampled tangent functions (`u_vals` below, `v_vals`
above, sampled at `alphas`), starting at `x1`. Returns the vertical segments
`(x, y_start, y_end)`, the horizontal segments `(y, x_start, x_end)`, the
self-intersection point `(x, y)` (or `nothing`), and `f(x1)`.
"""
function staircase(x1::Float64, alphas, u_vals, v_vals)
    n_samples = length(alphas)
    # --- Staircase Algorithm ---
    function eval_fg(x_val)
        rel_x = mod(x_val, 2pi)
        idx = searchsortedfirst(alphas, rel_x)
        if idx <= 1
            return u_vals[1], v_vals[1]
        elseif idx > n_samples
            return u_vals[end], v_vals[end]
        end
        f1, f2 = u_vals[idx-1], u_vals[idx]
        g1, g2 = v_vals[idx-1], v_vals[idx]

        t_loc = (rel_x - alphas[idx-1]) / (alphas[idx] - alphas[idx-1])
        f_x = abs(f2 - f1) > 0.5 ? (t_loc < 0.5 ? f1 : f2) : ((1 - t_loc) * f1 + t_loc * f2)
        g_x = abs(g2 - g1) > 0.5 ? (t_loc < 0.5 ? g1 : g2) : ((1 - t_loc) * g1 + t_loc * g2)
        return f_x, g_x
    end

    function ray_shoot_f(x_curr, y_target)
        x_curr_mod = mod(x_curr, 2pi)
        idx_curr = searchsortedfirst(alphas, x_curr_mod)
        idx_curr = clamp(idx_curr, 1, n_samples)

        for k in 1:n_samples
            i1 = mod1(idx_curr + k - 1, n_samples)
            i2 = mod1(i1 + 1, n_samples)

            f1 = u_vals[i1]
            f2 = u_vals[i2]

            # Skip jump discontinuities (wrap-around jumps > 0.5)
            if abs(f2 - f1) > 0.5
                continue
            end

            a1 = alphas[i1]
            a2 = i2 == 1 ? 2pi : alphas[i2]

            if (f1 <= y_target <= f2) || (f2 <= y_target <= f1)
                if f1 == f2
                    t_cross = 0.0
                else
                    t_cross = (y_target - f1) / (f2 - f1)
                end
                a_cross = a1 + t_cross * (a2 - a1)

                delta_a = mod(a_cross - x_curr_mod, 2pi)
                if delta_a < 1e-6
                    delta_a += 2pi
                end
                return x_curr + delta_a
            end
        end
        return x_curr + 0.1
    end

    # Generate Staircase starting at x1
    stair_v_segments = Tuple{Float64,Float64,Float64}[]
    stair_h_segments = Tuple{Float64,Float64,Float64}[]

    f_x1, g_x1 = eval_fg(x1)
    push!(stair_v_segments, (x1, f_x1, g_x1))

    x_curr = x1
    y_curr_top = g_x1
    max_steps = 100
    self_intersection_pt = nothing

    for step in 1:max_steps
        x_next = ray_shoot_f(x_curr, y_curr_top)

        earliest_intersection_x = x_next
        found_intersection = false

        for (x_v, y_start_v, y_end_v) in stair_v_segments
            dx = mod(x_v - x_curr, 2pi)
            if dx < 1e-6
                continue
            end
            if dx <= x_next - x_curr + 1e-9
                in_interval = false
                if y_start_v <= y_end_v
                    in_interval = (y_start_v - 1e-9 <= y_curr_top <= y_end_v + 1e-9)
                else
                    in_interval =
                        (y_curr_top >= y_start_v - 1e-9) || (y_curr_top <= y_end_v + 1e-9)
                end

                if in_interval
                    x_intersect = x_curr + dx
                    if x_intersect < earliest_intersection_x
                        earliest_intersection_x = x_intersect
                        found_intersection = true
                    end
                end
            end
        end

        push!(stair_h_segments, (y_curr_top, x_curr, earliest_intersection_x))

        if found_intersection
            self_intersection_pt = (earliest_intersection_x, y_curr_top)
            break
        end

        f_next, g_next = eval_fg(earliest_intersection_x)
        push!(stair_v_segments, (earliest_intersection_x, f_next, g_next))

        x_curr = earliest_intersection_x
        y_curr_top = g_next
    end

    # --- Verification of Staircase Vertices ---
    function is_on_curve(x_val, y_val)
        f_val, g_val = eval_fg(x_val)
        if abs(y_val - f_val) < 5e-2 || abs(y_val - g_val) < 5e-2
            return true
        end
        if abs(abs(y_val - f_val) - 1.0) < 5e-2 || abs(abs(y_val - g_val) - 1.0) < 5e-2
            return true
        end
        # Check if x_val is near a jump in f or g
        rel_x = mod(x_val, 2pi)
        idx = searchsortedfirst(alphas, rel_x)
        idx = clamp(idx, 2, n_samples)
        if abs(u_vals[idx] - u_vals[idx-1]) > 0.3 || abs(v_vals[idx] - v_vals[idx-1]) > 0.3
            return true
        end
        return false
    end

    for (x_val, y_start, y_end) in stair_v_segments
        @assert is_on_curve(x_val, y_start) "Vertical start vertex ($x_val, $y_start) is not on top or bottom curve"
        @assert is_on_curve(x_val, y_end) "Vertical end vertex ($x_val, $y_end) is not on top or bottom curve"
    end

    for (i, (y_val, x_start, x_end)) in enumerate(stair_h_segments)
        @assert is_on_curve(x_start, y_val) "Horizontal start vertex ($x_start, $y_val) is not on top or bottom curve"

        if i < length(stair_h_segments)
            @assert is_on_curve(x_end, y_val) "Horizontal end vertex ($x_end, $y_val) is not on top or bottom curve"
        end
    end

    return stair_v_segments, stair_h_segments, self_intersection_pt, f_x1
end

# Colors of the staircase's vertical walls, cycled; also used for the tangent
# lines and disks derived from them.
const STAIR_COLORS = [
    (0.85, 0.15, 0.15),  # Crimson Red
    (0.10, 0.45, 0.85),  # Cobalt Blue
    (0.70, 0.10, 0.70),  # Purple
    (0.95, 0.50, 0.00),  # Amber / Orange
]

function draw_page_10!(
    cr,
    x1::Float64,
    cw,
    ch,
    pad,
    plot_w,
    plot_h,
    y_tr,
    alphas,
    u_vals,
    v_vals,
    n_samples,
    map_plot,
    draw_discontinuous_plot,
    x_labels,
)
    # Background fill (white)
    set_source_rgb(cr, 1.0, 1.0, 1.0)
    Cairo.rectangle(cr, 0, 0, cw, ch)
    Cairo.fill(cr)

    # Grid lines and axes
    set_source_rgb(cr, 0.9, 0.9, 0.9)
    set_line_width(cr, 1.0)
    for y_grid in 0.0:0.2:1.0
        x1_p, y1_p = map_plot(0.0, y_grid)
        x2_p, y2_p = map_plot(2pi, y_grid)
        Cairo.move_to(cr, x1_p, y1_p)
        Cairo.line_to(cr, x2_p, y2_p)
        Cairo.stroke(cr)
    end
    for a_grid in 0.0:(pi/2):2pi
        x1_p, y1_p = map_plot(a_grid, 0.0)
        x2_p, y2_p = map_plot(a_grid, 1.0)
        Cairo.move_to(cr, x1_p, y1_p)
        Cairo.line_to(cr, x2_p, y2_p)
        Cairo.stroke(cr)
    end

    # Axes border
    set_source_rgb(cr, 0.2, 0.2, 0.2)
    set_line_width(cr, 2.0)
    Cairo.rectangle(cr, pad, y_tr, plot_w, plot_h)
    Cairo.stroke(cr)

    # Text Labels on Axes
    Cairo.select_font_face(cr, "Sans", Cairo.FONT_SLANT_NORMAL, Cairo.FONT_WEIGHT_BOLD)
    Cairo.set_font_size(cr, 18.0)

    for y_val in 0.0:0.25:1.0
        x_p, y_p = map_plot(0.0, y_val)
        Cairo.move_to(cr, x_p - 45, y_p + 6)
        Cairo.show_text(cr, string(y_val))
    end

    for (lbl, a_val) in x_labels
        x_p, y_p = map_plot(a_val, 0.0)
        Cairo.move_to(cr, x_p - 15, y_p + 30)
        Cairo.show_text(cr, lbl)
    end

    # Axis title
    Cairo.move_to(cr, cw / 2 - 40, ch - pad + 60)
    Cairo.show_text(cr, "α (radians)")

    # Draw vertical gray segments between u and v for Page 10 background
    set_source_rgba(cr, 0.5, 0.5, 0.5, 0.6)
    set_line_width(cr, 1.2)
    for i in 1:n_samples
        a_i = alphas[i]
        u_i = u_vals[i]
        v_i = v_vals[i]

        if u_i <= v_i
            x_p, y_u = map_plot(a_i, u_i)
            _, y_v = map_plot(a_i, v_i)
            Cairo.new_path(cr)
            Cairo.move_to(cr, x_p, y_u)
            Cairo.line_to(cr, x_p, y_v)
            Cairo.stroke(cr)
        else
            x_p, y_u = map_plot(a_i, u_i)
            _, y_top = map_plot(a_i, 1.0)
            Cairo.new_path(cr)
            Cairo.move_to(cr, x_p, y_u)
            Cairo.line_to(cr, x_p, y_top)
            Cairo.stroke(cr)

            _, y_bot = map_plot(a_i, 0.0)
            _, y_v = map_plot(a_i, v_i)
            Cairo.new_path(cr)
            Cairo.move_to(cr, x_p, y_bot)
            Cairo.line_to(cr, x_p, y_v)
            Cairo.stroke(cr)
        end
    end

    # Plot u_vals (before - Blue)
    draw_discontinuous_plot(cr, alphas, u_vals, (0.0, 0.3, 0.9))

    # Plot v_vals (after - Orange)
    draw_discontinuous_plot(cr, alphas, v_vals, (0.95, 0.5, 0.0))

    stair_v_segments, stair_h_segments, self_intersection_pt, f_x1 =
        staircase(x1, alphas, u_vals, v_vals)

    # Draw Staircase Vertical Segments in Alternating Colors
    v_colors = STAIR_COLORS

    set_line_width(cr, 3.0)

    for (i_v, (x_val, y_start, y_end)) in enumerate(stair_v_segments)
        col = v_colors[mod1(i_v, length(v_colors))]
        set_source_rgb(cr, col...)
        x_draw = mod(x_val, 2pi)
        is_intersect_v =
            (self_intersection_pt !== nothing) &&
            abs(mod(x_val - self_intersection_pt[1], 2pi)) < 1e-5

        if !is_intersect_v
            # Normal vertical segment (drawn solid)
            if y_start <= y_end
                x_p, y1_p = map_plot(x_draw, y_start)
                _, y2_p = map_plot(x_draw, y_end)
                Cairo.new_path(cr)
                Cairo.move_to(cr, x_p, y1_p)
                Cairo.line_to(cr, x_p, y2_p)
                Cairo.stroke(cr)
            else
                x_p, y1_p = map_plot(x_draw, y_start)
                _, y_top = map_plot(x_draw, 1.0)
                Cairo.new_path(cr)
                Cairo.move_to(cr, x_p, y1_p)
                Cairo.line_to(cr, x_p, y_top)
                Cairo.stroke(cr)

                _, y_bot = map_plot(x_draw, 0.0)
                _, y2_p = map_plot(x_draw, y_end)
                Cairo.new_path(cr)
                Cairo.move_to(cr, x_p, y_bot)
                Cairo.line_to(cr, x_p, y2_p)
                Cairo.stroke(cr)
            end
        else
            # Vertical segment containing the yellow self-intersection point
            y_int = self_intersection_pt[2]

            if y_start <= y_end
                # Portion from bottom vertex (y_start) to yellow point (y_int): DOTTED
                x_p, y1_p = map_plot(x_draw, y_start)
                _, y_int_p = map_plot(x_draw, y_int)
                Cairo.set_dash(cr, [3.0, 4.0], 0.0)
                Cairo.new_path(cr)
                Cairo.move_to(cr, x_p, y1_p)
                Cairo.line_to(cr, x_p, y_int_p)
                Cairo.stroke(cr)
                Cairo.set_dash(cr, Float64[], 0.0)

                # Portion from yellow point (y_int) to top vertex (y_end): SOLID
                _, y2_p = map_plot(x_draw, y_end)
                Cairo.new_path(cr)
                Cairo.move_to(cr, x_p, y_int_p)
                Cairo.line_to(cr, x_p, y2_p)
                Cairo.stroke(cr)
            else
                # Wrap-around case: y_start > y_end
                if y_int >= y_start
                    # Dotted from y_start to y_int
                    x_p, y1_p = map_plot(x_draw, y_start)
                    _, y_int_p = map_plot(x_draw, y_int)
                    Cairo.set_dash(cr, [3.0, 4.0], 0.0)
                    Cairo.new_path(cr)
                    Cairo.move_to(cr, x_p, y1_p)
                    Cairo.line_to(cr, x_p, y_int_p)
                    Cairo.stroke(cr)
                    Cairo.set_dash(cr, Float64[], 0.0)

                    # Solid from y_int to 1.0
                    _, y_top = map_plot(x_draw, 1.0)
                    Cairo.new_path(cr)
                    Cairo.move_to(cr, x_p, y_int_p)
                    Cairo.line_to(cr, x_p, y_top)
                    Cairo.stroke(cr)

                    # Solid from 0.0 to y_end
                    _, y_bot = map_plot(x_draw, 0.0)
                    _, y2_p = map_plot(x_draw, y_end)
                    Cairo.new_path(cr)
                    Cairo.move_to(cr, x_p, y_bot)
                    Cairo.line_to(cr, x_p, y2_p)
                    Cairo.stroke(cr)
                else
                    # Dotted from y_start to 1.0, and from 0.0 to y_int
                    x_p, y1_p = map_plot(x_draw, y_start)
                    _, y_top = map_plot(x_draw, 1.0)
                    Cairo.set_dash(cr, [3.0, 4.0], 0.0)
                    Cairo.new_path(cr)
                    Cairo.move_to(cr, x_p, y1_p)
                    Cairo.line_to(cr, x_p, y_top)
                    Cairo.stroke(cr)

                    _, y_bot = map_plot(x_draw, 0.0)
                    _, y_int_p = map_plot(x_draw, y_int)
                    Cairo.new_path(cr)
                    Cairo.move_to(cr, x_p, y_bot)
                    Cairo.line_to(cr, x_p, y_int_p)
                    Cairo.stroke(cr)
                    Cairo.set_dash(cr, Float64[], 0.0)

                    # Solid from y_int to y_end
                    _, y2_p = map_plot(x_draw, y_end)
                    Cairo.new_path(cr)
                    Cairo.move_to(cr, x_p, y_int_p)
                    Cairo.line_to(cr, x_p, y2_p)
                    Cairo.stroke(cr)
                end
            end
        end
    end

    # Draw Staircase Horizontal Segments in Bold Crimson
    set_source_rgb(cr, 0.8, 0.0, 0.0)
    set_line_width(cr, 3.0)
    for (y_val, x_start, x_end) in stair_h_segments
        k_start = floor(Int, x_start / (2pi))
        k_end = floor(Int, x_end / (2pi))

        if k_start == k_end
            a1 = mod(x_start, 2pi)
            a2 = mod(x_end, 2pi)
            if a2 == 0.0 && x_end > x_start
                a2 = 2pi
            end
            x1_p, y_p = map_plot(a1, y_val)
            x2_p, _ = map_plot(a2, y_val)
            Cairo.new_path(cr)
            Cairo.move_to(cr, x1_p, y_p)
            Cairo.line_to(cr, x2_p, y_p)
            Cairo.stroke(cr)
        else
            curr_x = x_start
            while curr_x < x_end
                next_boundary = (floor(curr_x / (2pi)) + 1) * 2pi
                seg_end = min(x_end, next_boundary)

                a1 = mod(curr_x, 2pi)
                a2 = seg_end == next_boundary ? 2pi : mod(seg_end, 2pi)

                x1_p, y_p = map_plot(a1, y_val)
                x2_p, _ = map_plot(a2, y_val)
                Cairo.new_path(cr)
                Cairo.move_to(cr, x1_p, y_p)
                Cairo.line_to(cr, x2_p, y_p)
                Cairo.stroke(cr)

                curr_x = seg_end
            end
        end
    end

    # Print number of vertical segments to the right of the bottom of the curve in large red font
    num_v_segs = length(stair_v_segments)
    set_source_rgb(cr, 0.8, 0.0, 0.0)
    Cairo.select_font_face(cr, "Sans", Cairo.FONT_SLANT_NORMAL, Cairo.FONT_WEIGHT_BOLD)
    Cairo.set_font_size(cr, 32.0)
    x_bot_r, y_bot_r = map_plot(2pi, 0.0)
    Cairo.move_to(cr, x_bot_r + 15, y_bot_r + 5)
    Cairo.show_text(cr, string(num_v_segs))

    # Draw starting point (x1, f(x1)) as a black dot
    x1_draw = mod(x1, 2pi)
    x1_p, y1_p = map_plot(x1_draw, f_x1)
    set_source_rgb(cr, 0.0, 0.0, 0.0) # Black dot
    Cairo.new_path(cr)
    Cairo.arc(cr, x1_p, y1_p, 6.0, 0, 2pi)
    Cairo.fill(cr)

    # Draw self-intersection point as a yellow dot with outline
    if self_intersection_pt !== nothing
        x_int_draw = mod(self_intersection_pt[1], 2pi)
        x_int_p, y_int_p = map_plot(x_int_draw, self_intersection_pt[2])
        set_source_rgb(cr, 1.0, 0.9, 0.0) # Yellow fill
        Cairo.new_path(cr)
        Cairo.arc(cr, x_int_p, y_int_p, 7.0, 0, 2pi)
        Cairo.fill_preserve(cr)

        set_source_rgb(cr, 0.2, 0.2, 0.0) # Dark outline
        set_line_width(cr, 1.5)
        Cairo.stroke(cr)
    end

    return [
        (v[1], v_colors[mod1(i_v, length(v_colors))]) for
        (i_v, v) in enumerate(stair_v_segments)
    ]
end

"""
    generate_staircase_movie(ps::PntSeq{2,Float64}; num_frames=200, fps=10)

Generate 200 PNG frames of Page 10 for alpha1 in [0, 2π], saved in output/frames/%06d.png,
and render an MP4 movie output/staircase.mp4 using ImageMagick / convert at 10 fps.
"""
function generate_staircase_movie(ps::PntSeq{2,Float64}; num_frames = 200, fps = 10)
    # Pre-calculate convex hull, CP, Q, and functions before/after
    hull = convex_hull(ps)
    n_hull = length(hull)

    inv_bisector_arcs = Union{CircleArc2F,Segment2F}[]
    for i in 1:n_hull
        p1 = hull[i] / 2.0
        p2 = hull[mod1(i + 1, n_hull)] / 2.0
        seg_half = Segment(p1, p2)
        push!(inv_bisector_arcs, invert(seg_half))
    end
    CP = CurvePolygon2D(inv_bisector_arcs)

    slines = supporting_lines(hull)
    polar_pts = PntSeq([polar(l) for l in slines])
    dual_hull = convex_hull(polar_pts)
    Q = dual_hull

    # Pre-sample f and g with 800 values
    n_samples = 800
    alphas = range(0.0, 2pi, length = n_samples)
    u_vals = [before_tangent_to_polygon(CP, Q, a) for a in alphas]
    v_vals = [after_tangent_to_polygon(CP, Q, a) for a in alphas]

    cw, ch = 1000, 1000
    pad = 80.0
    plot_w = cw - 2 * pad
    plot_h = ch - 2 * pad

    function map_plot(a_val, y_val)
        x_px = pad + (a_val / 2pi) * plot_w
        y_px = ch - (pad + y_val * plot_h)
        return x_px, y_px
    end
    _, y_tr = map_plot(2pi, 1.0)

    function draw_discontinuous_plot(cr, alphas, vals, color)
        set_source_rgb(cr, color...)
        set_line_width(cr, 2.5)
        Cairo.new_path(cr)
        x0, y0 = map_plot(alphas[1], vals[1])
        Cairo.move_to(cr, x0, y0)
        for i in 2:length(alphas)
            xi, yi = map_plot(alphas[i], vals[i])
            if abs(vals[i] - vals[i-1]) > 0.5
                Cairo.stroke(cr)
                Cairo.new_path(cr)
                Cairo.move_to(cr, xi, yi)
            else
                Cairo.line_to(cr, xi, yi)
            end
        end
        Cairo.stroke(cr)
    end

    x_labels = [("0", 0.0), ("π/2", pi/2), ("π", pi), ("3π/2", 3pi/2), ("2π", 2pi)]

    outdir = example_output()
    frames_dir = joinpath(outdir, "frames")
    mkpath(frames_dir)

    alpha_list = range(0.0, 2pi * (1.0 - 1.0 / num_frames), length = num_frames)

    println(
        "Generating ",
        num_frames,
        " PNG frames in ",
        relpath(frames_dir, PROJROOT),
        "...",
    )
    for (idx, a1_val) in enumerate(alpha_list)
        img_surface = CairoARGBSurface(cw, ch)
        cr = CairoContext(img_surface)

        draw_page_10!(
            cr,
            a1_val,
            cw,
            ch,
            pad,
            plot_w,
            plot_h,
            y_tr,
            alphas,
            u_vals,
            v_vals,
            n_samples,
            map_plot,
            draw_discontinuous_plot,
            x_labels,
        )

        frame_file = joinpath(frames_dir, @sprintf("%06d.png", idx))
        write_to_png(img_surface, frame_file)
        Cairo.finish(img_surface)
    end

    mp4_path = joinpath(outdir, "staircase.mp4")
    gif_path = joinpath(outdir, "staircase.gif")
    println("Assembling movie (fps=", fps, ")...")

    # Try ffmpeg for MP4 video assembly
    ffmpeg_cmd = `ffmpeg -y -framerate $fps -i $(joinpath(frames_dir, "%06d.png")) -c:v libx264 -pix_fmt yuv420p $mp4_path`
    try
        run(ffmpeg_cmd)
        println("MP4 movie generated successfully at: ", relpath(mp4_path, PROJROOT))
    catch
        # Fallback to ImageMagick convert if ffmpeg is not installed
        try
            delay_val = round(Int, 100 / fps)
            frame_files = sort(readdir(frames_dir, join = true))
            run(`convert -delay $delay_val $frame_files $gif_path`)
            println("Animated GIF movie generated at: ", relpath(gif_path, PROJROOT))
        catch e
            println("Could not assemble movie: ", e)
        end
    end
end

"""
    generate_staircase_movie_12(ps::PntSeq{2,Float64}; num_frames=200, fps=10)

Generate 200 PNG frames of Page 12 for alpha1 in [0, 2π], saved in output/frames_12/%06d.png,
and render an MP4 movie output/staircase_12.mp4 using ffmpeg / convert at 10 fps.
"""
function generate_staircase_movie_12(ps::PntSeq{2,Float64}; num_frames = 200, fps = 10)
    # Pre-calculate convex hull, CP, Q, and functions before/after
    hull = convex_hull(ps)
    n_hull = length(hull)

    inv_bisector_arcs = Union{CircleArc2F,Segment2F}[]
    for i in 1:n_hull
        p1 = hull[i] / 2.0
        p2 = hull[mod1(i + 1, n_hull)] / 2.0
        seg_half = Segment(p1, p2)
        push!(inv_bisector_arcs, invert(seg_half))
    end
    CP = CurvePolygon2D(inv_bisector_arcs)

    slines = supporting_lines(hull)
    polar_pts = PntSeq([polar(l) for l in slines])
    dual_hull = convex_hull(polar_pts)
    Q = dual_hull

    # Pre-sample f and g with 800 values
    n_samples = 800
    alphas = range(0.0, 2pi, length = n_samples)
    u_vals = [before_tangent_to_polygon(CP, Q, a) for a in alphas]
    v_vals = [after_tangent_to_polygon(CP, Q, a) for a in alphas]

    bb5 = BBox(ps) + 0.2
    bound!(bb5, polar_pts)
    bound!(bb5, point(0.0, 0.0))
    bound!(bb5, BBox(point(-1.0, -1.0), point(1.0, 1.0)))

    for inv_obj in [
        invert(Line(hull[i]/2.0, hull[mod1(i+1, n_hull)]/2.0 - hull[i]/2.0)) for
        i in 1:n_hull
    ]
        if inv_obj isa Circle2F
            c_min = inv_obj.center - point(inv_obj.radius, inv_obj.radius)
            c_max = inv_obj.center + point(inv_obj.radius, inv_obj.radius)
            bound!(bb5, BBox(c_min, c_max))
        end
    end
    bb5 = bb5 + 0.2

    cw, ch = 1000, 1000
    pad = 80.0
    plot_w = cw - 2 * pad
    plot_h = ch - 2 * pad

    function map_plot(a_val, y_val)
        x_px = pad + (a_val / 2pi) * plot_w
        y_px = ch - (pad + y_val * plot_h)
        return x_px, y_px
    end
    _, y_tr = map_plot(2pi, 1.0)

    function draw_discontinuous_plot(cr, alphas, vals, color)
        set_source_rgb(cr, color...)
        set_line_width(cr, 2.5)
        Cairo.new_path(cr)
        x0, y0 = map_plot(alphas[1], vals[1])
        Cairo.move_to(cr, x0, y0)
        for i in 2:length(alphas)
            xi, yi = map_plot(alphas[i], vals[i])
            if abs(vals[i] - vals[i-1]) > 0.5
                Cairo.stroke(cr)
                Cairo.new_path(cr)
                Cairo.move_to(cr, xi, yi)
            else
                Cairo.line_to(cr, xi, yi)
            end
        end
        Cairo.stroke(cr)
    end

    x_labels = [("0", 0.0), ("π/2", pi/2), ("π", pi), ("3π/2", 3pi/2), ("2π", 2pi)]

    outdir = example_output()
    frames_dir = joinpath(outdir, "frames_12")
    mkpath(frames_dir)

    alpha_list = range(0.0, 2pi * (1.0 - 1.0 / num_frames), length = num_frames)

    println(
        "Generating ",
        num_frames,
        " PNG frames for Page 12 movie in ",
        relpath(frames_dir, PROJROOT),
        "...",
    )
    for (idx, a1_val) in enumerate(alpha_list)
        img_surface = CairoARGBSurface(cw, ch)
        cr = CairoContext(img_surface)

        # Compute staircase for a1_val via draw_page_10!
        stair_v_info = draw_page_10!(
            cr,
            a1_val,
            cw,
            ch,
            pad,
            plot_w,
            plot_h,
            y_tr,
            alphas,
            u_vals,
            v_vals,
            n_samples,
            map_plot,
            draw_discontinuous_plot,
            x_labels,
        )

        # Now render Page 12
        Cairo.destroy(cr)
        img_surface = CairoARGBSurface(cw, ch)
        cr = CairoContext(img_surface)

        # Solid white background
        set_source_rgb(cr, 1.0, 1.0, 1.0)
        Cairo.rectangle(cr, 0, 0, cw, ch)
        Cairo.fill(cr)

        s = cairo_draw_setup(cr, bb5, cw, ch, 20)

        # 1. Outer shape CP filled in light gray
        Cairo.new_path(cr)
        for c in CP.curves
            if c isa CircleArc2F
                Cairo.arc(cr, c.center[1], c.center[2], c.radius, c.theta1, c.theta2)
            elseif c isa Segment2F
                Cairo.line_to(cr, c.q[1], c.q[2])
            end
        end
        Cairo.close_path(cr)
        set_source_rgb(cr, 0.9, 0.9, 0.9)
        Cairo.fill_preserve(cr)
        set_source_rgb(cr, 0.15, 0.15, 0.5)
        set_line_width(cr, 3.0)
        Cairo.stroke(cr)

        # 2. Inner polar polygon Q (dual_hull) filled in white
        Cairo.new_path(cr)
        Cairo.move_to(cr, Q[1][1], Q[1][2])
        for i in 2:length(Q)
            Cairo.line_to(cr, Q[i][1], Q[i][2])
        end
        Cairo.close_path(cr)
        set_source_rgb(cr, 1.0, 1.0, 1.0)
        Cairo.fill(cr)

        # 3. Draw origin in green square
        set_source_rgb(cr, 0.0, 0.6, 0.0)
        draw_origin(cr, s, 10)

        # Compute new polygon formed by intersecting consecutive tangent lines in counterclockwise order
        sorted_v_info = sort(stair_v_info, by = item -> mod(item[1], 2pi))
        unique_v_info = Tuple{Float64,Tuple{Float64,Float64,Float64}}[]
        for item in sorted_v_info
            if isempty(unique_v_info) ||
               abs(mod(item[1] - unique_v_info[end][1], 2pi)) > 1e-5
                push!(unique_v_info, item)
            end
        end

        m_v = length(unique_v_info)
        intersections = Point{2,Float64}[]
        if m_v >= 3
            lines_and_cols =
                [(tangent_line(Q, item[1])[1], item[2]) for item in unique_v_info]
            for j in 1:m_v
                l_curr = lines_and_cols[j][1]
                l_next = lines_and_cols[mod1(j + 1, m_v)][1]
                push!(intersections, line_intersection(l_curr, l_next))
            end
        end

        # 4. Fill new polygon with 30% opacity yellow (drawn after Q fill)
        if length(intersections) >= 3
            set_source_rgba(cr, 1.0, 0.9, 0.0, 0.30)
            Cairo.new_path(cr)
            Cairo.move_to(cr, intersections[1][1], intersections[1][2])
            for j in 2:length(intersections)
                Cairo.line_to(cr, intersections[j][1], intersections[j][2])
            end
            Cairo.close_path(cr)
            Cairo.fill(cr)
        end

        # 5. Draw boundary of inner polygon Q again (green stroke, 4.0pt)
        Cairo.new_path(cr)
        Cairo.move_to(cr, Q[1][1], Q[1][2])
        for i in 2:length(Q)
            Cairo.line_to(cr, Q[i][1], Q[i][2])
        end
        Cairo.close_path(cr)
        set_source_rgb(cr, 0.1, 0.75, 0.2)
        set_line_width(cr, 4.0)
        Cairo.stroke(cr)

        # 6. Draw boundary of the new polygon (colored edges and vertices)
        if m_v >= 3
            lines_and_cols =
                [(tangent_line(Q, item[1])[1], item[2]) for item in unique_v_info]
            for j in 1:m_v
                p_start = intersections[mod1(j - 1, m_v)]
                p_end = intersections[j]
                col = lines_and_cols[j][2]

                set_source_rgb(cr, col...)
                set_line_width(cr, 3.5)
                Cairo.new_path(cr)
                Cairo.move_to(cr, p_start[1], p_start[2])
                Cairo.line_to(cr, p_end[1], p_end[2])
                Cairo.stroke(cr)
            end

            set_source_rgb(cr, 0.2, 0.2, 0.2)
            cairo_draw_points(cr, intersections, 6 / s)
        end

        frame_file = joinpath(frames_dir, @sprintf("%06d.png", idx))
        write_to_png(img_surface, frame_file)
        Cairo.finish(img_surface)
    end

    mp4_path = joinpath(outdir, "staircase_12.mp4")
    gif_path = joinpath(outdir, "staircase_12.gif")
    println("Assembling Page 12 movie (fps=", fps, ")...")

    ffmpeg_cmd = `ffmpeg -y -framerate $fps -i $(joinpath(frames_dir, "%06d.png")) -c:v libx264 -pix_fmt yuv420p $mp4_path`
    try
        run(ffmpeg_cmd)
        println(
            "Page 12 MP4 movie generated successfully at: ",
            relpath(mp4_path, PROJROOT),
        )
    catch
        try
            delay_val = round(Int, 100 / fps)
            frame_files = sort(readdir(frames_dir, join = true))
            run(`convert -delay $delay_val $frame_files $gif_path`)
            println(
                "Page 12 Animated GIF movie generated at: ",
                relpath(gif_path, PROJROOT),
            )
        catch e
            println("Could not assemble Page 12 movie: ", e)
        end
    end
end

"""
    generate_staircase_movie_cover(ps::PntSeq{2,Float64}; num_frames=200, fps=10)

Generate 200 PNG frames of Page 13 for alpha1 in [0, 2π], saved in output/frames_cover/%06d.png,
and render an MP4 movie output/staircase_cover.mp4 using ffmpeg / convert at 10 fps.
"""
function generate_staircase_movie_cover(ps::PntSeq{2,Float64}; num_frames = 200, fps = 10)
    # Pre-calculate convex hull, CP, Q, and functions before/after
    hull = convex_hull(ps)
    n_hull = length(hull)

    inv_bisector_arcs = Union{CircleArc2F,Segment2F}[]
    for i in 1:n_hull
        p1 = hull[i] / 2.0
        p2 = hull[mod1(i + 1, n_hull)] / 2.0
        seg_half = Segment(p1, p2)
        push!(inv_bisector_arcs, invert(seg_half))
    end
    CP = CurvePolygon2D(inv_bisector_arcs)

    slines = supporting_lines(hull)
    polar_pts = PntSeq([polar(l) for l in slines])
    dual_hull = convex_hull(polar_pts)
    Q = dual_hull

    # Pre-sample f and g with 800 values
    n_samples = 800
    alphas = range(0.0, 2pi, length = n_samples)
    u_vals = [before_tangent_to_polygon(CP, Q, a) for a in alphas]
    v_vals = [after_tangent_to_polygon(CP, Q, a) for a in alphas]

    cw, ch = 1000, 1000
    pad = 80.0
    plot_w = cw - 2 * pad
    plot_h = ch - 2 * pad

    function map_plot(a_val, y_val)
        x_px = pad + (a_val / 2pi) * plot_w
        y_px = ch - (pad + y_val * plot_h)
        return x_px, y_px
    end
    _, y_tr = map_plot(2pi, 1.0)

    function draw_discontinuous_plot(cr, alphas, vals, color)
        set_source_rgb(cr, color...)
        set_line_width(cr, 2.5)
        Cairo.new_path(cr)
        x0, y0 = map_plot(alphas[1], vals[1])
        Cairo.move_to(cr, x0, y0)
        for i in 2:length(alphas)
            xi, yi = map_plot(alphas[i], vals[i])
            if abs(vals[i] - vals[i-1]) > 0.5
                Cairo.stroke(cr)
                Cairo.new_path(cr)
                Cairo.move_to(cr, xi, yi)
            else
                Cairo.line_to(cr, xi, yi)
            end
        end
        Cairo.stroke(cr)
    end

    x_labels = [("0", 0.0), ("π/2", pi/2), ("π", pi), ("3π/2", 3pi/2), ("2π", 2pi)]

    outdir = example_output()
    frames_dir = joinpath(outdir, "frames_cover")
    mkpath(frames_dir)

    alpha_list = range(0.0, 2pi * (1.0 - 1.0 / num_frames), length = num_frames)

    println(
        "Pre-computing global bounding box across all ",
        num_frames,
        " frames for movie_cover...",
    )
    bb_cover_global = BBox(ps) + 0.2
    bound!(bb_cover_global, point(0.0, 0.0))

    all_stair_v_info =
        Vector{Vector{Tuple{Float64,Tuple{Float64,Float64,Float64}}}}(undef, num_frames)

    for (idx, a1_val) in enumerate(alpha_list)
        img_dummy = CairoARGBSurface(1, 1)
        cr_dummy = CairoContext(img_dummy)
        stair_v_info = draw_page_10!(
            cr_dummy,
            a1_val,
            cw,
            ch,
            pad,
            plot_w,
            plot_h,
            y_tr,
            alphas,
            u_vals,
            v_vals,
            n_samples,
            map_plot,
            draw_discontinuous_plot,
            x_labels,
        )
        Cairo.destroy(cr_dummy)
        Cairo.finish(img_dummy)

        all_stair_v_info[idx] = stair_v_info

        for (x_i, _) in stair_v_info
            line_tan, _ = tangent_line(Q, x_i)
            p_i = polar(line_tan)
            r_i = norm(p_i)
            bound!(bb_cover_global, p_i + point(r_i, r_i))
            bound!(bb_cover_global, p_i - point(r_i, r_i))
        end
    end
    bb_cover_global = bb_cover_global + 0.2

    println(
        "Generating ",
        num_frames,
        " PNG frames for Page 13 movie (movie_cover) in ",
        relpath(frames_dir, PROJROOT),
        "...",
    )
    for (idx, a1_val) in enumerate(alpha_list)
        stair_v_info = all_stair_v_info[idx]

        img_surface = CairoARGBSurface(cw, ch)
        cr = CairoContext(img_surface)

        # Solid white background
        set_source_rgb(cr, 1.0, 1.0, 1.0)
        Cairo.rectangle(cr, 0, 0, cw, ch)
        Cairo.fill(cr)

        s = cairo_draw_setup(cr, bb_cover_global, cw, ch, 20)

        # 1. Fill inner polygon (hull) in light gray FIRST
        Cairo.new_path(cr)
        Cairo.move_to(cr, hull[1][1], hull[1][2])
        for i in 2:length(hull)
            Cairo.line_to(cr, hull[i][1], hull[i][2])
        end
        Cairo.close_path(cr)
        set_source_rgb(cr, 0.85, 0.85, 0.85) # Gray fill
        Cairo.fill(cr)

        # 2. Draw filled disks (20% opacity) and circle boundaries centered at polar points
        for (x_i, col) in stair_v_info
            line_tan, _ = tangent_line(Q, x_i)
            p_i = polar(line_tan)
            r_i = norm(p_i)
            set_source_rgba(cr, col[1], col[2], col[3], 0.20)
            Cairo.new_path(cr)
            Cairo.arc(cr, p_i[1], p_i[2], r_i, 0, 2pi)
            Cairo.fill_preserve(cr)
            set_source_rgb(cr, col...)
            set_line_width(cr, 1.5)
            Cairo.stroke(cr)
        end

        # 3. Stroke boundary of original polygon in Black
        set_source_rgb(cr, 0.0, 0.0, 0.0)
        set_line_width(cr, 2.0)
        cairo_draw_polygon(cr, hull; close = true)

        # 4. Draw polar points in their corresponding colors
        for (x_i, col) in stair_v_info
            line_tan, _ = tangent_line(Q, x_i)
            p_i = polar(line_tan)
            set_source_rgb(cr, col...)
            cairo_draw_points(cr, [p_i], 7 / s)
        end

        # Draw a bigger circle around the point corresponding to x1 in its consistent fixed color
        if !isempty(stair_v_info)
            x1_val, col1 = stair_v_info[1]
            line_tan1, _ = tangent_line(Q, x1_val)
            p1_pt = polar(line_tan1)
            set_source_rgb(cr, col1...)
            set_line_width(cr, 2.5)
            Cairo.new_path(cr)
            Cairo.arc(cr, p1_pt[1], p1_pt[2], 16 / s, 0, 2pi)
            Cairo.stroke(cr)
        end

        # 5. Draw origin point AFTER drawing everything else
        set_source_rgb(cr, 0.0, 0.6, 0.0)
        draw_origin(cr, s, 20)

        frame_file = joinpath(frames_dir, @sprintf("%06d.png", idx))
        write_to_png(img_surface, frame_file)
        Cairo.finish(img_surface)
    end

    mp4_path = joinpath(outdir, "staircase_cover.mp4")
    gif_path = joinpath(outdir, "staircase_cover.gif")
    println("Assembling Page 13 movie (fps=", fps, ")...")

    ffmpeg_cmd = `ffmpeg -y -framerate $fps -i $(joinpath(frames_dir, "%06d.png")) -c:v libx264 -pix_fmt yuv420p $mp4_path`
    try
        run(ffmpeg_cmd)
        println(
            "Page 13 MP4 movie generated successfully at: ",
            relpath(mp4_path, PROJROOT),
        )
    catch
        try
            delay_val = round(Int, 100 / fps)
            frame_files = sort(readdir(frames_dir, join = true))
            run(`convert -delay $delay_val $frame_files $gif_path`)
            println(
                "Page 13 Animated GIF movie generated at: ",
                relpath(gif_path, PROJROOT),
            )
        catch e
            println("Could not assemble Page 13 movie: ", e)
        end
    end
end

"""
    generate_staircase_movie_all(ps::PntSeq{2,Float64}; num_frames=200, fps=10)

Generate a 1000-frame combined MP4 movie (output/staircase_all.mp4) at 2000x1000 resolution, consisting of 5 parts:
  Part 1 (frames 1..200): Page 10 alone
  Part 2 (frames 201..400): Page 10 & Page 12 side-by-side
  Part 3 (frames 401..600): Page 12 alone
  Part 4 (frames 601..800): Page 12 & Page 13 side-by-side
  Part 5 (frames 801..1000): Page 13 alone
"""
function generate_staircase_movie_all(ps::PntSeq{2,Float64}; num_frames = 200, fps = 10)
    hull = convex_hull(ps)
    n_hull = length(hull)

    inv_bisector_arcs = Union{CircleArc2F,Segment2F}[]
    for i in 1:n_hull
        p1 = hull[i] / 2.0
        p2 = hull[mod1(i + 1, n_hull)] / 2.0
        seg_half = Segment(p1, p2)
        push!(inv_bisector_arcs, invert(seg_half))
    end
    CP = CurvePolygon2D(inv_bisector_arcs)

    slines = supporting_lines(hull)
    polar_pts = PntSeq([polar(l) for l in slines])
    dual_hull = convex_hull(polar_pts)
    Q = dual_hull

    n_samples = 800
    alphas = range(0.0, 2pi, length = n_samples)
    u_vals = [before_tangent_to_polygon(CP, Q, a) for a in alphas]
    v_vals = [after_tangent_to_polygon(CP, Q, a) for a in alphas]

    bb5 = BBox(ps) + 0.2
    bound!(bb5, polar_pts)
    bound!(bb5, point(0.0, 0.0))
    bound!(bb5, BBox(point(-1.0, -1.0), point(1.0, 1.0)))

    for inv_obj in [
        invert(Line(hull[i]/2.0, hull[mod1(i+1, n_hull)]/2.0 - hull[i]/2.0)) for
        i in 1:n_hull
    ]
        if inv_obj isa Circle2F
            c_min = inv_obj.center - point(inv_obj.radius, inv_obj.radius)
            c_max = inv_obj.center + point(inv_obj.radius, inv_obj.radius)
            bound!(bb5, BBox(c_min, c_max))
        end
    end
    bb5 = bb5 + 0.2

    cw, ch = 1000, 1000
    pad = 80.0
    plot_w = cw - 2 * pad
    plot_h = ch - 2 * pad

    function map_plot(a_val, y_val)
        x_px = pad + (a_val / 2pi) * plot_w
        y_px = ch - (pad + y_val * plot_h)
        return x_px, y_px
    end
    _, y_tr = map_plot(2pi, 1.0)

    function draw_discontinuous_plot(cr, alphas, vals, color)
        set_source_rgb(cr, color...)
        set_line_width(cr, 2.5)
        Cairo.new_path(cr)
        x0, y0 = map_plot(alphas[1], vals[1])
        Cairo.move_to(cr, x0, y0)
        for i in 2:length(alphas)
            xi, yi = map_plot(alphas[i], vals[i])
            if abs(vals[i] - vals[i-1]) > 0.5
                Cairo.stroke(cr)
                Cairo.new_path(cr)
                Cairo.move_to(cr, xi, yi)
            else
                Cairo.line_to(cr, xi, yi)
            end
        end
        Cairo.stroke(cr)
    end

    x_labels = [("0", 0.0), ("π/2", pi/2), ("π", pi), ("3π/2", 3pi/2), ("2π", 2pi)]

    alpha_list = range(0.0, 2pi * (1.0 - 1.0 / num_frames), length = num_frames)

    println("Pre-computing global bounding box for Page 13 panels across all frames...")
    bb_cover_global = BBox(ps) + 0.2
    bound!(bb_cover_global, point(0.0, 0.0))

    all_stair_v_info =
        Vector{Vector{Tuple{Float64,Tuple{Float64,Float64,Float64}}}}(undef, num_frames)

    for (idx, a1_val) in enumerate(alpha_list)
        img_dummy = CairoARGBSurface(1, 1)
        cr_dummy = CairoContext(img_dummy)
        stair_v_info = draw_page_10!(
            cr_dummy,
            a1_val,
            cw,
            ch,
            pad,
            plot_w,
            plot_h,
            y_tr,
            alphas,
            u_vals,
            v_vals,
            n_samples,
            map_plot,
            draw_discontinuous_plot,
            x_labels,
        )
        Cairo.destroy(cr_dummy)
        Cairo.finish(img_dummy)

        all_stair_v_info[idx] = stair_v_info

        for (x_i, _) in stair_v_info
            line_tan, _ = tangent_line(Q, x_i)
            p_i = polar(line_tan)
            r_i = norm(p_i)
            bound!(bb_cover_global, p_i + point(r_i, r_i))
            bound!(bb_cover_global, p_i - point(r_i, r_i))
        end
    end
    bb_cover_global = bb_cover_global + 0.2

    cw_video, ch_video = 2000, 1000
    outdir = example_output()
    frames_dir = joinpath(outdir, "frames_all")
    mkpath(frames_dir)

    total_video_frames = 5 * num_frames
    println(
        "Generating ",
        total_video_frames,
        " PNG frames (2000x1000) for movie_all in ",
        relpath(frames_dir, PROJROOT),
        "...",
    )

    global_frame_idx = 0

    # Part 1: Page 10 alone (centered at x = 500)
    for (idx, a1_val) in enumerate(alpha_list)
        global_frame_idx += 1
        img_surface = CairoARGBSurface(cw_video, ch_video)
        cr = CairoContext(img_surface)
        set_source_rgb(cr, 1.0, 1.0, 1.0)
        Cairo.rectangle(cr, 0, 0, cw_video, ch_video)
        Cairo.fill(cr)

        Cairo.save(cr)
        Cairo.translate(cr, 500.0, 0.0)
        draw_page_10!(
            cr,
            a1_val,
            cw,
            ch,
            pad,
            plot_w,
            plot_h,
            y_tr,
            alphas,
            u_vals,
            v_vals,
            n_samples,
            map_plot,
            draw_discontinuous_plot,
            x_labels,
        )
        Cairo.restore(cr)

        frame_file = joinpath(frames_dir, @sprintf("%06d.png", global_frame_idx))
        write_to_png(img_surface, frame_file)
        Cairo.finish(img_surface)
    end

    # Part 2: Page 10 (left, x=0) and Page 12 (right, x=1000) side-by-side
    for (idx, a1_val) in enumerate(alpha_list)
        global_frame_idx += 1
        img_surface = CairoARGBSurface(cw_video, ch_video)
        cr = CairoContext(img_surface)
        set_source_rgb(cr, 1.0, 1.0, 1.0)
        Cairo.rectangle(cr, 0, 0, cw_video, ch_video)
        Cairo.fill(cr)

        # Left: Page 10
        Cairo.save(cr)
        stair_v_info = draw_page_10!(
            cr,
            a1_val,
            cw,
            ch,
            pad,
            plot_w,
            plot_h,
            y_tr,
            alphas,
            u_vals,
            v_vals,
            n_samples,
            map_plot,
            draw_discontinuous_plot,
            x_labels,
        )
        Cairo.restore(cr)

        # Right: Page 12
        Cairo.save(cr)
        Cairo.translate(cr, 1000.0, 0.0)
        render_page_12_panel!(cr, stair_v_info, CP, Q, bb5, cw, ch)
        Cairo.restore(cr)

        # Separator line
        set_source_rgb(cr, 0.8, 0.8, 0.8)
        set_line_width(cr, 2.0)
        Cairo.move_to(cr, 1000.0, 0.0)
        Cairo.line_to(cr, 1000.0, 1000.0)
        Cairo.stroke(cr)

        frame_file = joinpath(frames_dir, @sprintf("%06d.png", global_frame_idx))
        write_to_png(img_surface, frame_file)
        Cairo.finish(img_surface)
    end

    # Part 3: Page 12 alone (centered at x = 500)
    for (idx, a1_val) in enumerate(alpha_list)
        global_frame_idx += 1
        stair_v_info = all_stair_v_info[idx]

        img_surface = CairoARGBSurface(cw_video, ch_video)
        cr = CairoContext(img_surface)
        set_source_rgb(cr, 1.0, 1.0, 1.0)
        Cairo.rectangle(cr, 0, 0, cw_video, ch_video)
        Cairo.fill(cr)

        Cairo.save(cr)
        Cairo.translate(cr, 500.0, 0.0)
        render_page_12_panel!(cr, stair_v_info, CP, Q, bb5, cw, ch)
        Cairo.restore(cr)

        frame_file = joinpath(frames_dir, @sprintf("%06d.png", global_frame_idx))
        write_to_png(img_surface, frame_file)
        Cairo.finish(img_surface)
    end

    # Part 4: Page 12 (left, x=0) and Page 13 (right, x=1000) side-by-side
    for (idx, a1_val) in enumerate(alpha_list)
        global_frame_idx += 1
        stair_v_info = all_stair_v_info[idx]

        img_surface = CairoARGBSurface(cw_video, ch_video)
        cr = CairoContext(img_surface)
        set_source_rgb(cr, 1.0, 1.0, 1.0)
        Cairo.rectangle(cr, 0, 0, cw_video, ch_video)
        Cairo.fill(cr)

        # Left: Page 12
        Cairo.save(cr)
        render_page_12_panel!(cr, stair_v_info, CP, Q, bb5, cw, ch)
        Cairo.restore(cr)

        # Right: Page 13
        Cairo.save(cr)
        Cairo.translate(cr, 1000.0, 0.0)
        render_page_13_panel!(cr, stair_v_info, hull, Q, bb_cover_global, cw, ch)
        Cairo.restore(cr)

        # Separator line
        set_source_rgb(cr, 0.8, 0.8, 0.8)
        set_line_width(cr, 2.0)
        Cairo.move_to(cr, 1000.0, 0.0)
        Cairo.line_to(cr, 1000.0, 1000.0)
        Cairo.stroke(cr)

        frame_file = joinpath(frames_dir, @sprintf("%06d.png", global_frame_idx))
        write_to_png(img_surface, frame_file)
        Cairo.finish(img_surface)
    end

    # Part 5: Page 13 alone (centered at x = 500)
    for (idx, a1_val) in enumerate(alpha_list)
        global_frame_idx += 1
        stair_v_info = all_stair_v_info[idx]

        img_surface = CairoARGBSurface(cw_video, ch_video)
        cr = CairoContext(img_surface)
        set_source_rgb(cr, 1.0, 1.0, 1.0)
        Cairo.rectangle(cr, 0, 0, cw_video, ch_video)
        Cairo.fill(cr)

        Cairo.save(cr)
        Cairo.translate(cr, 500.0, 0.0)
        render_page_13_panel!(cr, stair_v_info, hull, Q, bb_cover_global, cw, ch)
        Cairo.restore(cr)

        frame_file = joinpath(frames_dir, @sprintf("%06d.png", global_frame_idx))
        write_to_png(img_surface, frame_file)
        Cairo.finish(img_surface)
    end

    mp4_path = joinpath(outdir, "staircase_all.mp4")
    gif_path = joinpath(outdir, "staircase_all.gif")
    println("Assembling combined movie (fps=", fps, ")...")

    ffmpeg_cmd = `ffmpeg -y -framerate $fps -i $(joinpath(frames_dir, "%06d.png")) -c:v libx264 -pix_fmt yuv420p $mp4_path`
    try
        run(ffmpeg_cmd)
        println(
            "Combined MP4 movie generated successfully at: ",
            relpath(mp4_path, PROJROOT),
        )
    catch
        try
            delay_val = round(Int, 100 / fps)
            frame_files = sort(readdir(frames_dir, join = true))
            run(`convert -delay $delay_val $frame_files $gif_path`)
            println(
                "Combined Animated GIF movie generated at: ",
                relpath(gif_path, PROJROOT),
            )
        catch e
            println("Could not assemble combined movie: ", e)
        end
    end
end

function wrap_text(text::String, width::Int, indent::Int)
    words = split(text)
    lines = String[]
    current_line = ""
    max_w = max(width - indent, 20)
    for word in words
        if isempty(current_line)
            current_line = String(word)
        elseif length(current_line) + 1 + length(word) <= max_w
            current_line *= " " * word
        else
            push!(lines, current_line)
            current_line = String(word)
        end
    end
    if !isempty(current_line)
        push!(lines, current_line)
    end
    return lines
end

function print_option(cmd::String, desc::String, term_w::Int; desc_offset::Int = 24)
    cmd_colored = "\e[1m\e[36m" * cmd * "\e[0m" # Bold Cyan
    pad_len = max(1, desc_offset - 2 - length(cmd))

    desc_lines = wrap_text(desc, term_w, desc_offset)

    print("  ", cmd_colored, " "^pad_len)
    if !isempty(desc_lines)
        println("\e[37m", desc_lines[1], "\e[0m")
        for line in desc_lines[2:end]
            println(" "^desc_offset, "\e[37m", line, "\e[0m")
        end
    else
        println()
    end
end

function print_usage()
    term_w = try
        w = displaysize(stdout)[2]
        max(w, 40)
    catch
        80
    end

    println(
        "\e[1m\e[33mUsage:\e[0m \e[1m\e[32mjulia --project=examples examples/polar_bisectory.jl\e[0m \e[1m\e[36m[OPTION]\e[0m\n",
    )
    println("\e[1m\e[33mCommand Line Options:\e[0m")

    print_option(
        "default",
        "Generate the 13-page figure for a random point set: bisectory_random.ipe, .pdf, and -1.svg ... -13.svg.",
        term_w,
    )
    print_option(
        "-all, --all",
        "Generate the figure (Ipe, PDF, SVG) for 3 point sets: bisectory_random (random points), bisectory_square (square centered at origin), bisectory_20 (regular 20-gon).",
        term_w,
    )
    print_option(
        "movie",
        "Generate 200-frame MP4 movie of Page 10 (output/staircase.mp4).",
        term_w,
    )
    print_option(
        "movie_12",
        "Generate 200-frame MP4 movie of Page 12 (output/staircase_12.mp4).",
        term_w,
    )
    print_option(
        "movie_cover",
        "Generate 200-frame MP4 movie of Page 13 (output/staircase_cover.mp4).",
        term_w,
    )
    print_option(
        "movie_all",
        "Generate 1000-frame 5-part combined MP4 movie (output/staircase_all.mp4).",
        term_w,
    )
    print_option("-h, --help", "Display this detailed usage message.", term_w)
    println()
end

function main(args = ARGS)
    if isempty(args) || any(a -> a in ("-h", "--help", "help"), args)
        print_usage()
        return
    end

    do_default = any(a -> a in ("default", "-default", "--default"), args)
    do_all = "-all" in args || "--all" in args
    do_movie12 =
        any(a -> a in ("movie_12", "-movie_12", "--movie_12", "movie12", "-movie12"), args)
    do_cover = any(
        a -> a in (
            "movie_cover",
            "-movie_cover",
            "--movie_cover",
            "moviecover",
            "-moviecover",
        ),
        args,
    )
    do_movieall = any(
        a -> a in ("movie_all", "-movie_all", "--movie_all", "movieall", "-movieall"),
        args,
    )
    do_movie = any(a -> a in ("movie", "-movie", "--movie", "staircase"), args)

    # 1. Random points example (bisectory_random.pdf)
    n = example_size(20, 8)
    pts = Point{2,Float64}[]
    c_disk = point(0.1, 0.0)
    for _ in 1:n
        angle = 2pi * rand()
        radius = 0.5 * sqrt(rand()) # uniform distribution in disk
        p = c_disk + point(radius * cos(angle), radius * sin(angle))
        push!(pts, p * 1.6)
    end
    ps_random = PntSeq(pts)

    if do_default || do_all
        generate_bisectory_figure("bisectory_random", ps_random)
    end

    if do_all
        # 2. Square of sidelength 0.8 centered at origin (bisectory_square.pdf)
        s_half = 0.8 / 2.0
        sq_pts = [
            point(-s_half, -s_half),
            point(s_half, -s_half),
            point(s_half, s_half),
            point(-s_half, s_half),
        ]
        ps_square = PntSeq(sq_pts)
        generate_bisectory_figure("bisectory_square", ps_square)

        # 3. Regular 20-gon on circle of radius 0.8 centered at origin (bisectory_20.pdf)
        r20_pts = [point(0.8 * cos(2pi * i / 20), 0.8 * sin(2pi * i / 20)) for i in 0:19]
        ps_20 = PntSeq(r20_pts)
        generate_bisectory_figure("bisectory_20", ps_20)
    end

    # 4. Generate PNG frames and MP4 movie of Page 10 for random points
    if do_movie
        generate_staircase_movie(ps_random; num_frames = example_size(200, 2), fps = 10)
    end

    # 5. Generate PNG frames and MP4 movie of Page 12 for random points
    if do_movie12
        generate_staircase_movie_12(ps_random; num_frames = example_size(200, 2), fps = 10)
    end

    # 6. Generate PNG frames and MP4 movie of Page 13 for random points (movie_cover)
    if do_cover
        generate_staircase_movie_cover(
            ps_random;
            num_frames = example_size(200, 2),
            fps = 10,
        )
    end

    # 7. Generate 1000-frame combined movie for movie_all
    if do_movieall
        generate_staircase_movie_all(ps_random; num_frames = example_size(200, 2), fps = 10)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
