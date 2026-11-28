# Native SVG writer, frames, and movie encoding: the parts that need no external
# tools (rendering fidelity is tested in test_ipe_features.jl).

using Test
using BasicCompGeometry
using BasicCompGeometry.IpeDraw
import BasicCompGeometry.IpeDraw:
    ipe_path_segments, bspline_to_beziers, ipe_objects, SvgWriter, svg_page_objects

@testset "IpeDraw frames" begin
    c = IpeCanvas(width = 100.0, height = 100.0)
    fit!(c, BBox(Point(0.0, 0.0), Point(10.0, 10.0)); margin = 0)
    draw_point!(c, Point(1.0, 1.0))
    vp = c.viewport
    new_frame!(c; duration = 0.5)
    @test c.viewport === vp && isempty(c.elements) && c.duration == 0.5
    draw_point!(c, Point(2.0, 2.0))
    new_page!(c)
    @test c.viewport === nothing && c.duration === nothing
    ps = pages(c)
    @test length(ps) == 3 == page_count(c)
    @test ps[1].duration === nothing && ps[2].duration == 0.5
    @test ps[1].viewport === vp === ps[2].viewport
    @test length(ps[1].elements) == 1 && length(ps[2].elements) == 1
    @test_throws ArgumentError new_frame!(c; duration = 0)
    add_view!(c, ["alpha"])
    @test_throws ArgumentError new_frame!(c)
end

@testset "Ipe path operators to SVG segments" begin
    ops(body) = join(s.op for s in ipe_path_segments(body))
    @test ops("0 0 m 1 0 l 1 1 l h") == "MLLZ"
    @test ops("0 0 m 1 1 2 0 c") == "MQ"          # two points: quadratic
    @test ops("0 0 m 1 1 2 1 3 0 c") == "MC"
    @test ops("2 0 0 2 5 5 e") == "MCCCCZ"        # full ellipse
    # Arc of radius 2 about (0, 0) from (2, 0) counterclockwise to (0, 2): one quarter.
    segs = ipe_path_segments("2 0 m 2 0 0 2 0 0 0 2 a")
    @test join(s.op for s in segs) == "MC"
    c = segs[2].pts
    @test c[3] == (0.0, 2.0)
    # The cubic's midpoint lies on the circle.
    p0, p1, p2, p3 = (2.0, 0.0), c[1], c[2], c[3]
    mid = 0.125 .* p0 .+ 0.375 .* p1 .+ 0.375 .* p2 .+ 0.125 .* p3
    @test isapprox(hypot(mid...), 2.0; atol = 1e-3)
    # A flipped matrix (determinant < 0) runs clockwise in page coordinates.
    segs = ipe_path_segments("2 0 m 2 0 0 -2 0 0 0 -2 a")
    @test length(segs) == 2 && segs[2].pts[3] == (0.0, -2.0)
    @test_throws ArgumentError ipe_path_segments("0 0 m 1 1 q")
end

@testset "uniform B-spline to Bezier" begin
    P = [(0.0, 0.0), (1.0, 2.0), (3.0, 2.0), (4.0, 0.0)]
    open = bspline_to_beziers(P)
    @test length(open) == 5                              # n + 4 - 3 pieces
    @test open[1][1] == P[1] && open[end][4] == P[end]    # clamped ends interpolate
    for k in 1:(length(open)-1)                           # C0 joins
        @test all(isapprox.(open[k][4], open[k+1][1]))
    end
    closed = bspline_to_beziers(P; closed = true)
    @test length(closed) == 4
    @test all(isapprox.(closed[end][4], closed[1][1]))   # periodic
end

@testset "stylesheet parsing" begin
    xml = """
<ipestyle name="a"><color name="c" value="1 0 0"/><pen name="p" value="2"/>
<dashstyle name="d" value="[4 2] 1"/><tiling name="t" angle="45" step="4" width="0.5"/>
<symbol name="mark/x(sx)"><path fill="sym-stroke">0 0 m 1 0 l h</path></symbol></ipestyle>
<ipestyle name="b"><color name="c" value="0.5"/><arrowsize name="large" value="10"/></ipestyle>
"""
    st = parse_stylesheet(xml)
    @test st.colors["c"] == (0.5, 0.5, 0.5)                # later definition wins
    @test st.pens["p"] == 2.0 && st.pens["normal"] == 0.4  # built-in kept
    @test st.dashes["d"] == ([4.0, 2.0], 1.0)
    @test st.tilings["t"] == (45.0, 4.0, 0.5)
    @test st.arrowsizes["large"] == 10.0 && st.arrowsizes["normal"] == 7.0
    @test haskey(st.symbols, "mark/x(sx)") && haskey(st.symbols, "arrow/normal(spx)")
end

@testset "native SVG of a page without labels" begin
    c = IpeCanvas(width = 200.0, height = 100.0)
    draw_segment!(c, Point(10.0, 10.0), Point(110.0, 10.0); stroke = :red, arrow = :normal)
    draw_point!(c, Point(50.0, 50.0); shape = :fdisk, stroke = :blue, fill = :yellow)
    ipe_group(c; matrix = [1.0, 0.0, 0.0, 1.0, 100.0, 0.0]) do g
        draw!(g, BBox(Point(0.0, 20.0), Point(20.0, 40.0)); fill = :green, stroke = :none)
    end
    clip_to(c, PageBox(0, 0, 30, 30)) do g
        draw!(g, Circle(Point(0.0, 0.0), 100.0); fill = :gray, stroke = :none)
    end
    @test length(ipe_objects(c.elements)) == 4
    doc = only(svg_pages(c))
    @test occursin("<svg ", doc) && occursin("viewBox=", doc)
    @test occursin("stroke=\"#ff0000\"", doc)                  # resolved named color
    @test occursin("fill=\"#ffff00\"", doc)                    # mark fill color
    @test occursin("transform=\"matrix(1 0 0 1 100 0)\"", doc) # group matrix
    @test occursin("<clipPath id=", doc) && occursin("clip-path=\"url(#", doc)
    @test !occursin("sym-", doc)                               # parameters substituted
    # Crop: from the clipped disk's corner (0, 0) to the group's box edge (120, 50.9).
    objs = svg_page_objects(
        SvgWriter(parse_stylesheet(read(IpeDraw.DEFAULT_STYLE_FILE, String))),
        pages(c)[1],
    )
    box = foldl(IpeDraw._box_union, (o.box for o in objs))
    @test box[1] ≈ 0 && box[2] ≈ 0 && box[3] ≈ 120
    bad = IpeCanvas()
    draw_segment!(bad, Point(0.0, 0.0), Point(1.0, 1.0); stroke = :nosuchcolor)
    @test_throws ArgumentError svg_pages(bad)
end

@testset "movie placements keep every frame's paint order" begin
    assign = IpeDraw._assign_placements
    rng_state = UInt64(12345)
    rnd(n) = (
        rng_state = rng_state * 6364136223846793005 + 1442695040888963407;
        Int(rng_state >> 33) % n + 1
    )
    for trial in 1:200
        nframes = rnd(8)
        frames = Vector{Int}[]
        cur = [rnd(6) for _ in 1:rnd(6)]
        for f in 1:nframes
            # Mutate: delete, insert, swap (reorder), or duplicate objects.
            for _ in 1:rnd(3)
                op = rnd(4)
                if op == 1 && !isempty(cur)
                    deleteat!(cur, rnd(length(cur)))
                elseif op == 2
                    insert!(cur, rnd(length(cur) + 1), rnd(6))
                elseif op == 3 && length(cur) >= 2
                    i, j = rnd(length(cur)), rnd(length(cur))
                    cur[i], cur[j] = cur[j], cur[i]
                elseif !isempty(cur)
                    push!(cur, cur[rnd(length(cur))])
                end
            end
            push!(frames, copy(cur))
        end
        objs, ranges = assign(frames)
        decoded =
            [[o for (o, r) in zip(objs, ranges) if any(x -> f in x, r)] for f in 1:nframes]
        @test decoded == frames
    end
end

@testset "movie encoding round trip (no labels)" begin
    c = IpeCanvas(width = 100.0, height = 100.0)
    fit!(c, BBox(Point(-1.0, -1.0), Point(1.0, 1.0)); margin = 0)
    for k in 0:5
        k > 0 && new_frame!(c; duration = k == 3 ? 0.5 : nothing)
        draw!(c, Circle(Point(0.0, 0.0), 1.0); stroke = :gray)        # in every frame
        draw_point!(c, Point(cos(k), sin(k)); shape = :fdisk, fill = :yellow)
        isodd(k) && draw_segment!(c, Point(0.0, 0.0), Point(1.0, 0.0); arrow = :normal)
        caption!(c, "frame $k")
    end
    md = encode_movie(c; fps = 10)
    @test md.durations == [0.1, 0.1, 0.1, 0.5, 0.1, 0.1]
    @test md.captions == ["frame $k" for k in 0:5]
    frames = movie_frames(md)
    @test length(frames) == 6
    @test all(f -> length(f) == (isodd(findfirst(==(f), frames) - 1) ? 3 : 2), frames)
    @test count(p -> p[2] == 0, md.placements) == 1                # the circle
    # The odd-frame segment is one object, placed several times.
    @test length(md.objects) == 1 + 6 + 1
    svg = movie_svg(md)
    @test decode_movie(svg) == frames
    @test decode_movie(movie_html(md; title = "t")) == frames
    @test occursin("@keyframes a1{", svg) && occursin("step-end infinite", svg)
    @test occursin("<use xlink:href=\"#o", svg)                     # reused object
    @test !occursin("{{", movie_html(md))                           # template filled
    once = encode_movie(c; loop = false, viewbox = :paper)
    @test once.viewbox == (0.0, 0.0, 100.0, 100.0)
    @test occursin("step-end 1 forwards", movie_svg(once))
    j = IpeDraw._parse_json(sprint(IpeDraw._json, (a = [1, 2.5, "x\"<y"], b = true)))
    @test j == Dict("a" => Any[1, 2.5, "x\"<y"], "b" => true)
    @test_throws ArgumentError movie("x.mp4") do c
    end
end
