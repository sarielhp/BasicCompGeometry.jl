# Native SVG writer, frames, and movie encoding: the parts that need no external
# tools (rendering fidelity is tested in test_ipe_features.jl).

using Test
using BasicCompGeometry
using BasicCompGeometry.IpeDraw
import BasicCompGeometry.IpeDraw:
    ipe_path_segments,
    bspline_to_beziers,
    ipe_objects,
    SvgWriter,
    svg_page_objects,
    _shift_fragment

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

@testset "rigid sharing of movie objects" begin
    pad = " stroke=\"#000000\" stroke-width=\"0.4\" stroke-dasharray=\"4 2 1 2\" stroke-linejoin=\"round\" fill=\"#ffa500\""   # long enough to share
    star(x, y) = "<path d=\"M $x $y L $(x + 10) $y L $(x + 5) $(y + 8.5) Z\"$pad/>"
    inner = "<path d=\"M -5 -3 L 5 -3 L 5 3 L -5 3 Z\"$pad/>"
    turned(t) = "<g transform=\"matrix($t 1 -1 $t 30 40)\">$inner</g>"
    objects = [
        star(10, 20),
        star(30.5, 5),
        turned(0),
        turned(1),
        "<g transform=\"matrix(1 0 0 1 0 0)\">$inner</g><g transform=\"matrix(1 0 0 1 1 1)\">$inner</g>",
        "<path d=\"M 1 1 L 2 2\" clip-path=\"url(#c1)\"$pad/>",
        "<path d=\"M 9 9 L 12 12\" clip-path=\"url(#c1)\"$pad/>",
        "<path d=\"M 0 0 L 1 1\"/>",
    ]
    original = copy(objects)
    defs = String[]
    @test share_rigid!(objects, defs) == 2
    @test objects[1] == "<use xlink:href=\"#rg1\" transform=\"translate(10 20)\"/>"
    @test objects[2] == "<use xlink:href=\"#rg1\" transform=\"translate(30.5 5)\"/>"
    @test defs[1] == "<g id=\"rg1\">$(star(0, 0))</g>"
    @test objects[3] == "<use xlink:href=\"#rg2\" transform=\"matrix(0 1 -1 0 30 40)\"/>"
    @test defs[2] == "<g id=\"rg2\">$inner</g>"
    @test objects[5:end] == original[5:end]    # two roots, url() references, short
    # Translation is exact: shifting the definition back gives the object.
    @test _shift_fragment(star(0, 0), 30.5, 5.0) == star(30.5, 5)
    # Content under a transform is local and does not move.
    nested = "<g transform=\"matrix(1 0 0 1 3 4)\"><path d=\"M 1 1 L 2 2\"/></g><path d=\"M 0 0 L 1 0\"/>"
    @test _shift_fragment(nested, 1.0, 2.0) ==
          "<g transform=\"matrix(1 0 0 1 4 6)\"><path d=\"M 1 1 L 2 2\"/></g><path d=\"M 1 2 L 2 2\"/>"
    @test _shift_fragment("<use x=\"3\" y=\"4\"/>", 1.0, 1.0) === nothing
end

@testset "movie writers: class runs, rigid frames, size warning" begin
    c = IpeCanvas(width = 120.0, height = 80.0)
    tri = [
        Point(9.0 * (1 + isodd(j)) * cospi(j / 5), 9.0 * (1 + isodd(j)) * sinpi(j / 5))
        for j in 0:9
    ]
    for k in 1:4
        k > 1 && new_frame!(c)
        draw_box!(c, 0.0, 0.0, 120.0, 80.0; stroke = :gray)
        draw_polygon!(
            c,
            [p + Point(10.0k, 30.0) for p in tri];
            fill = :orange,
            stroke = :black,
        )
        k <= 2 && draw_point!(c, Point(5.0, 5.0); shape = :fdisk, fill = :red)
        k <= 2 && draw_point!(c, Point(9.0, 5.0); shape = :fdisk, fill = :blue)
    end
    plain, shared = encode_movie(c; rigid = false), encode_movie(c)
    @test length(shared.placements) == length(plain.placements)
    @test any(d -> startswith(d, "<g id=\"rg"), shared.defs)
    # Expanding every shared <use> gives back exactly the frames without sharing.
    body = Dict(
        String(m[1]) => String(m[2]) for
        m in (match(r"^<g id=\"(rg\d+)\">(.*)</g>$"s, d) for d in shared.defs) if
        m !== nothing
    )
    function expand(frag)
        m = match(
            r"^<use xlink:href=\"#(rg\d+)\" transform=\"translate\((\S+) (\S+)\)\"/>$",
            frag,
        )
        m === nothing && return frag
        return _shift_fragment(body[m[1]], parse(Float64, m[2]), parse(Float64, m[3]))
    end
    @test [expand.(fr) for fr in movie_frames(shared)] == movie_frames(plain)
    svg = movie_svg(shared)
    @test !occursin(r"<g id=\"o\d+\" class=", svg)                  # class on the run
    @test count("<g class=\"a", svg) <= length(shared.classes) + 1
    @test decode_movie(svg) == movie_frames(shared)
    dir = mktempdir()
    @test_logs (:warn, r"consider the HTML player") write_movie_svg(
        shared,
        joinpath(dir, "m.svg");
        warn_bytes = 100,
    )
    @test_logs write_movie_svg(c, joinpath(dir, "q.svg"))
    path = write_movie_html(c, joinpath(dir, "sub", "q.html"); fps = 2)
    @test isfile(path) && decode_movie(path) == movie_frames(encode_movie(c; fps = 2))
end

@testset "player logic in node (random movies)" begin
    node = Sys.which("node")
    if node === nothing
        @info "Skipping player logic tests (no node)"
    else
        rng_state = UInt64(987654321)
        rnd(n) = (
            rng_state = rng_state * 6364136223846793005 + 1442695040888963407;
            Int(rng_state >> 33) % n + 1
        )
        fixtures = String[]
        for trial in 1:60
            frames = [[rnd(7) for _ in 1:rnd(6)] for _ in 1:rnd(9)]
            placements, classes = IpeDraw._classify_placements(frames)
            md = MovieData(
                fill(0.1, length(frames)),
                (0.0, 0.0, 1.0, 1.0),
                String[],
                ["<g data-o=\"$k\"/>" for k in 1:7],
                placements,
                classes,
                fill("", length(frames)),
                true,
            )
            @test movie_frames(md) == [["<g data-o=\"$k\"/>" for k in fr] for fr in frames]
            push!(
                fixtures,
                "{\"movie\":$(IpeDraw._player_json(md)),\"frames\":" *
                sprint(IpeDraw._json, movie_frames(md)) *
                "}",
            )
        end
        dir = mktempdir()
        fixture = joinpath(dir, "player_fixtures.json")
        write(fixture, "[" * join(fixtures, ",") * "]")
        script = joinpath(@__DIR__, "js", "player_test.js")
        out = IOBuffer()
        ok = success(pipeline(`$node $script $fixture`; stdout = out, stderr = out))
        ok || @error "player logic test failed" String(take!(out))
        @test ok
    end
end
