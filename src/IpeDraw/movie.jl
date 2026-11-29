# -----------------------------------------------------------------------------
# Vector movies: the frames of a canvas encoded once as a dictionary of SVG objects
# with visibility intervals, written as a standalone animated SVG (CSS keyframes)
# or as a self-contained HTML player.
# -----------------------------------------------------------------------------

"""
    MovieData

An encoded movie: frame durations (seconds), the view box `(x0, y0, x1, y1)` in page
coordinates, the shared SVG definitions, the distinct objects (one SVG fragment each),
the placements in global paint order as `(object, class)` pairs, the visibility class
of each placement as frame ranges (class 0: visible in every frame), and the frame
captions.
"""
struct MovieData
    durations::Vector{Float64}
    viewbox::NTuple{4,Float64}
    defs::Vector{String}
    objects::Vector{String}
    placements::Vector{Tuple{Int,Int}}
    classes::Vector{Vector{UnitRange{Int}}}
    captions::Vector{String}
    loop::Bool
end

# Matched index into `a` (0: none) for each element of `b`, along a longest common
# subsequence; common prefix and suffix first, a greedy match for huge middles.
function _lcs_match(a::Vector{Int}, b::Vector{Int})
    m = zeros(Int, length(b))
    na, nb = length(a), length(b)
    s = 0
    while s < min(na, nb) && a[s+1] == b[s+1]
        s += 1
        m[s] = s
    end
    e = 0
    while e < min(na, nb) - s && a[na-e] == b[nb-e]
        m[nb-e] = na - e
        e += 1
    end
    A, B = view(a, (s+1):(na-e)), view(b, (s+1):(nb-e))
    (isempty(A) || isempty(B)) && return m
    sub = length(A) * length(B) <= 4_000_000 ? _lcs_dp(A, B) : _lcs_greedy(A, B)
    for (j, i) in enumerate(sub)
        i > 0 && (m[s+j] = s + i)
    end
    return m
end

function _lcs_dp(A, B)
    na, nb = length(A), length(B)
    L = zeros(Int32, na + 1, nb + 1)
    for i in na:-1:1, j in nb:-1:1
        L[i, j] = A[i] == B[j] ? L[i+1, j+1] + 1 : max(L[i+1, j], L[i, j+1])
    end
    m = zeros(Int, nb)
    i, j = 1, 1
    while i <= na && j <= nb
        if A[i] == B[j]
            m[j] = i
            i += 1
            j += 1
        elseif L[i+1, j] >= L[i, j+1]
            i += 1
        else
            j += 1
        end
    end
    return m
end

function _lcs_greedy(A, B)
    where = Dict{Int,Vector{Int}}()
    for (i, x) in enumerate(A)
        push!(get!(where, x, Int[]), i)
    end
    m = zeros(Int, length(B))
    last = 0
    for (j, x) in enumerate(B)
        pos = get(where, x, nothing)
        pos === nothing && continue
        k = searchsortedfirst(pos, last + 1)
        k <= length(pos) && (last = pos[k]; m[j] = last)
    end
    return m
end

# Placements of the objects of each frame (`frames[f]`: object ids in paint order)
# in one global paint order. An object continuing from the previous frame keeps its
# placement; a new one is inserted right after the placement painted before it in
# its frame, which keeps every frame's order. Returns (placement objects in global
# order, their visible frame ranges).
function _assign_placements(frames::Vector{Vector{Int}})
    obj = Int[]
    ranges = Vector{UnitRange{Int}}[]
    next = Dict{Int,Int}(0 => -1)       # linked list from the head 0; -1 ends it
    prev = Int[]
    for (f, seq) in enumerate(frames)
        match = _lcs_match([obj[p] for p in prev], seq)
        cur = Int[]
        for (j, o) in enumerate(seq)
            if match[j] > 0
                p = prev[match[j]]
                r = ranges[p][end]
                ranges[p][end] = first(r):f
            else
                push!(obj, o)
                push!(ranges, [f:f])
                p = length(obj)
                after = isempty(cur) ? 0 : cur[end]
                next[p] = next[after]
                next[after] = p
            end
            push!(cur, p)
        end
        prev = cur
    end
    order = Int[]
    p = next[0]
    while p != -1
        push!(order, p)
        p = next[p]
    end
    return [obj[p] for p in order], [ranges[p] for p in order]
end

# Placements `(object, class)` in paint order for frames given as object index
# sequences, and the classes (distinct frame-range sets; class 0: every frame).
function _classify_placements(frames::Vector{Vector{Int}})
    objs, ranges = _assign_placements(frames)
    n = length(frames)
    class_of = Dict{Vector{UnitRange{Int}},Int}()
    classes = Vector{UnitRange{Int}}[]
    placements = map(zip(objs, ranges)) do (o, r)
        r == [1:n] && return (o, 0)
        (o, get!(() -> (push!(classes, r); length(classes)), class_of, r))
    end
    return placements, classes
end

"""
    encode_movie(canvas; fps=20, viewbox=:union, loop=true, rigid=true) -> MovieData

Encode the pages of `canvas` as movie frames (see [`new_frame!`](@ref)). Each frame
lasts its own `duration` or `1/fps` seconds. `viewbox = :union` frames the union of
all frames' contents; `:paper` uses the paper box of the canvas. With `rigid`,
objects that are the same drawing under different transforms (moved groups, labels,
or translated shapes) share one definition (see [`share_rigid!`](@ref)).
"""
function encode_movie(
    canvas::IpeCanvas;
    fps::Real = 20,
    viewbox::Symbol = :union,
    loop::Bool = true,
    rigid::Bool = true,
)
    fps > 0 || throw(ArgumentError("fps must be positive"))
    viewbox in (:union, :paper) || throw(ArgumentError("viewbox must be :union or :paper"))
    ps = pages(canvas)
    any(p -> !isempty(p.views), ps) &&
        throw(ArgumentError("movie frames cannot have views"))
    w = SvgWriter(parse_stylesheet(_template_xml(canvas)))
    typeset_labels!(w, canvas, ps)
    index = Dict{String,Int}()
    objects = String[]
    frames = Vector{Int}[]
    box = _EMPTY_BOX
    for p in ps
        seq = Int[]
        for o in svg_page_objects(w, p)
            frag = replace(o.svg, "\n" => "")
            push!(seq, get!(() -> (push!(objects, frag); length(objects)), index, frag))
            box = _box_union(box, o.box)
        end
        push!(frames, seq)
    end
    viewbox == :paper && (box = (0.0, 0.0, canvas.width, canvas.height))
    _box_empty(box) && (box = (0.0, 0.0, 1.0, 1.0))
    placements, classes = _classify_placements(frames)
    defs = copy(w.defs)
    rigid && share_rigid!(objects, defs)
    durations = [p.duration === nothing ? 1 / fps : p.duration for p in ps]
    captions = [p.caption for p in ps]
    return MovieData(durations, box, defs, objects, placements, classes, captions, loop)
end

# -----------------------------------------------------------------------------
# JSON (the movie index), written and read without dependencies
# -----------------------------------------------------------------------------

function _json(io::IO, s::AbstractString)
    write(io, '"')
    for c in s
        if c == '"' || c == '\\'
            write(io, '\\', c)
        elseif c == '\n'
            write(io, "\\n")
        elseif c == '<'
            write(io, "\\u003c")   # keeps "</script>" and "]]>" out of embedded JSON
        elseif c < ' '
            write(io, @sprintf("\\u%04x", UInt32(c)))
        else
            write(io, c)
        end
    end
    write(io, '"')
end
_json(io::IO, x::Integer) = print(io, x)
_json(io::IO, x::AbstractFloat) =
    write(io, isinteger(x) ? string(Int(x)) : @sprintf("%.9g", x))
_json(io::IO, x::Bool) = print(io, x)
function _json(io::IO, v::Union{AbstractVector,Tuple})
    write(io, '[')
    for (k, x) in enumerate(v)
        k > 1 && write(io, ',')
        _json(io, x)
    end
    write(io, ']')
end
function _json(io::IO, nt::NamedTuple)
    write(io, '{')
    for (k, (name, x)) in enumerate(pairs(nt))
        k > 1 && write(io, ',')
        _json(io, String(name))
        write(io, ':')
        _json(io, x)
    end
    write(io, '}')
end

# A minimal JSON reader for the movie index (objects, arrays, strings, numbers,
# booleans).
mutable struct _JsonReader
    s::String
    i::Int
end

function _skip_ws!(r::_JsonReader)
    while r.i <= ncodeunits(r.s) && r.s[r.i] in (' ', '\n', '\t', '\r')
        r.i = nextind(r.s, r.i)
    end
end

function _read_json_string!(r::_JsonReader)
    io = IOBuffer()
    r.i += 1
    while (c = r.s[r.i]) != '"'
        if c == '\\'
            e = r.s[r.i+1]
            if e == 'u'
                write(io, Char(parse(UInt32, r.s[(r.i+2):(r.i+5)]; base = 16)))
                r.i += 6
                continue
            end
            write(io, get(Dict('n' => '\n', 't' => '\t', 'r' => '\r'), e, e))
            r.i += 2
        else
            write(io, c)
            r.i = nextind(r.s, r.i)
        end
    end
    r.i += 1
    return String(take!(io))
end

# One member of a JSON array or object.
function _read_json_member!(r::_JsonReader, out)
    if out isa Dict
        key = (_skip_ws!(r); _read_json_string!(r))
        _skip_ws!(r)
        r.i += 1  # ':'
        out[key] = _read_json!(r)
    else
        push!(out, _read_json!(r))
    end
    return out
end

function _read_json_container!(r::_JsonReader, c::Char)
    close = c == '[' ? ']' : '}'
    out = c == '[' ? Any[] : Dict{String,Any}()
    r.i += 1
    _skip_ws!(r)
    r.s[r.i] == close && (r.i += 1; return out)
    while true
        _read_json_member!(r, out)
        _skip_ws!(r)
        sep = r.s[r.i]
        r.i += 1
        sep == close && return out
    end
end

function _read_json!(r::_JsonReader)
    _skip_ws!(r)
    c = r.s[r.i]
    c == '"' && return _read_json_string!(r)
    (c == '[' || c == '{') && return _read_json_container!(r, c)
    m = match(r"^(true|false|-?\d+(\.\d+)?([eE][-+]?\d+)?)", SubString(r.s, r.i))
    m === nothing && throw(ArgumentError("invalid JSON at $(r.i)"))
    r.i += ncodeunits(m.match)
    m.match == "true" && return true
    m.match == "false" && return false
    return something(tryparse(Int, m.match), parse(Float64, m.match))
end

_parse_json(s::AbstractString) = _read_json!(_JsonReader(String(s), 1))

# The movie index shared by the SVG and HTML outputs (the HTML adds the objects).
_movie_index(md::MovieData) = (
    version = 1,
    durations = md.durations,
    viewbox = md.viewbox,
    loop = md.loop,
    placements = [[o, c] for (o, c) in md.placements],
    classes = [[[first(r), last(r)] for r in rs] for rs in md.classes],
    captions = md.captions,
)

# -----------------------------------------------------------------------------
# Standalone animated SVG
# -----------------------------------------------------------------------------

_frame_starts(md::MovieData) = cumsum(vcat(0.0, md.durations))

# CSS keyframes switching `visibility` at the frame boundaries of `ranges`.
function _keyframes(io::IO, name::String, ranges, starts::Vector{Float64})
    total = starts[end]
    stops = Dict{Float64,Bool}(0.0 => false)
    for r in ranges
        stops[starts[first(r)]/total] = true
        e = starts[last(r)+1] / total
        e < 1 && (stops[e] = false)
    end
    stops[1.0] = get(stops, 1.0, any(r -> last(r) == length(starts) - 1, ranges))
    write(io, "@keyframes ", name, "{")
    for t in sort!(collect(keys(stops)))
        write(
            io,
            @sprintf("%.4f", 100t),
            "%{visibility:",
            stops[t] ? "visible" : "hidden",
            "}",
        )
    end
    write(io, "}\n")
end

"""
    movie_svg(md::MovieData) -> String

The standalone animated SVG of an encoded movie: every object is written once, each
placement switches its visibility with CSS keyframes (`step-end`), and the movie loops
unless `md.loop` is false. Renderers without CSS animation show the first frame. The
movie index is embedded in `<metadata>` (see [`decode_movie`](@ref)).
"""
function movie_svg(md::MovieData)
    x0, y0, x1, y1 = md.viewbox
    wd, ht = x1 - x0, y1 - y0
    uses = zeros(Int, length(md.objects))
    foreach(((o, _),) -> uses[o] += 1, md.placements)
    starts = _frame_starts(md)
    io = IOBuffer()
    write(io, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n")
    write(
        io,
        "<svg xmlns=\"http://www.w3.org/2000/svg\" xmlns:xlink=\"http://www.w3.org/1999/xlink\" ",
    )
    write(io, "width=\"", _fnum(wd), "pt\" height=\"", _fnum(ht), "pt\" ")
    write(
        io,
        "viewBox=\"",
        _fnum(x0),
        ' ',
        _fnum(-y1),
        ' ',
        _fnum(wd),
        ' ',
        _fnum(ht),
        "\">\n",
    )
    write(io, "<metadata id=\"bcg-movie\"><![CDATA[")
    _json(io, _movie_index(md))
    write(io, "]]></metadata>\n<defs>\n")
    foreach(d -> write(io, d, '\n'), md.defs)
    for (o, frag) in enumerate(md.objects)
        uses[o] > 1 && write(io, "<g id=\"o", string(o), "\">", frag, "</g>\n")
    end
    write(io, "</defs>\n<style><![CDATA[\n")
    timing = md.loop ? "infinite" : "1 forwards"
    for (c, ranges) in enumerate(md.classes)
        _keyframes(io, "a$c", ranges, starts)
        first_visible = any(r -> first(r) == 1, ranges)
        write(io, ".a", string(c), "{visibility:", first_visible ? "visible" : "hidden")
        write(
            io,
            ";animation:a",
            string(c),
            ' ',
            @sprintf("%.6g", starts[end]),
            "s step-end ",
            timing,
            "}\n",
        )
    end
    write(io, "]]></style>\n", _SVG_ROOT_G, "\n")
    _write_placements(io, md, uses)
    write(io, "</g>\n</svg>\n")
    return String(take!(io))
end

# The placements in paint order; consecutive placements of one class share a
# `<g class>` wrapper, so the class and its animation are written once per run.
function _write_placements(io::IO, md::MovieData, uses::Vector{Int})
    open = 0
    for (o, c) in md.placements
        if c != open
            open == 0 || write(io, "</g>\n")
            c == 0 || write(io, "<g class=\"a", string(c), "\">\n")
            open = c
        end
        if uses[o] > 1
            write(io, "<use xlink:href=\"#o", string(o), "\"/>\n")
        else
            write(io, "<g id=\"o", string(o), "\">", md.objects[o], "</g>\n")
        end
    end
    open == 0 || write(io, "</g>\n")
end

"""
    write_movie_svg(md_or_canvas, path; warn_bytes=4_000_000, kwargs...) -> path

Write the standalone animated SVG of an encoded movie, or of the frames of a canvas
(encoded with `kwargs`, see [`encode_movie`](@ref)), to `path`. Warns when the file
is larger than `warn_bytes`, which browsers load slowly;
the HTML player ([`write_movie_html`](@ref)) suits long movies.
"""
function write_movie_svg(
    md::MovieData,
    path::AbstractString;
    warn_bytes::Integer = _MOVIE_SVG_WARN_BYTES,
)
    svg = movie_svg(md)
    ncodeunits(svg) > warn_bytes && @warn(
        "Animated SVG $path is $(round(ncodeunits(svg) / 1e6; digits = 1)) MB; " *
        "browsers load large SVGs slowly, so consider the HTML player (.html)",
    )
    mkpath(dirname(abspath(path)))
    write(path, svg)
    return path
end
write_movie_svg(
    canvas::IpeCanvas,
    path::AbstractString;
    warn_bytes::Integer = _MOVIE_SVG_WARN_BYTES,
    kwargs...,
) = write_movie_svg(encode_movie(canvas; kwargs...), path; warn_bytes)

"""
    write_movie_html(md_or_canvas, path; title, kwargs...) -> path

Write the HTML player of an encoded movie, or of the frames of a canvas (encoded
with the other `kwargs`), to `path` (see [`movie_html`](@ref)).
"""
function write_movie_html(
    md::MovieData,
    path::AbstractString;
    title::AbstractString = splitext(basename(path))[1],
)
    mkpath(dirname(abspath(path)))
    write(path, movie_html(md; title))
    return path
end
function write_movie_html(
    canvas::IpeCanvas,
    path::AbstractString;
    title::AbstractString = splitext(basename(path))[1],
    kwargs...,
)
    return write_movie_html(encode_movie(canvas; kwargs...), path; title)
end

"""
    decode_movie(path_or_text) -> Vector{Vector{String}}

Decode a movie written by [`movie`](@ref) (`.svg` or `.html`): for each frame, the SVG
fragments of the objects shown, in paint order. Mainly for tests:
`decode_movie(movie_svg(md))` reproduces the frames that were encoded.
"""
function decode_movie(src::AbstractString)
    text = startswith(lstrip(src), "<") ? String(src) : read(src, String)
    if occursin("<metadata id=\"bcg-movie\">", text)
        index = _parse_json(
            _cap(
                _must_match(r"<metadata id=\"bcg-movie\"><!\[CDATA\[(.*?)\]\]>"s, text),
                1,
            ),
        )
        objects = Dict{Int,String}()
        for m in eachmatch(r"^<g id=\"o(\d+)\"[^>]*>(.*)</g>$"m, text)
            objects[parse(Int, _cap(m, 1))] = _cap(m, 2)
        end
    else
        data = match(
            r"<script type=\"application/json\" id=\"bcg-movie\">(.*?)</script>"s,
            text,
        )
        data === nothing && throw(ArgumentError("not a BasicCompGeometry movie"))
        index = _parse_json(_cap(data, 1))
        objects = Dict(k => String(s) for (k, s) in enumerate(index["objects"]))
    end
    n = length(index["durations"])
    classes = [[r[1]:r[2] for r in rs] for rs in index["classes"]]
    visible(c, f) = c == 0 || any(r -> f in r, classes[c])
    return [[objects[o] for (o, c) in index["placements"] if visible(c, f)] for f in 1:n]
end

"""
    movie_frames(md::MovieData) -> Vector{Vector{String}}

The frames of an encoded movie, as [`decode_movie`](@ref) returns them.
"""
movie_frames(md::MovieData) = [
    [
        md.objects[o] for
        (o, c) in md.placements if c == 0 || any(r -> f in r, md.classes[c])
    ] for f in eachindex(md.durations)
]

# -----------------------------------------------------------------------------
# HTML player and the movie entry point
# -----------------------------------------------------------------------------

const PLAYER_TEMPLATE = normpath(joinpath(@__DIR__, "..", "..", "assets", "player.html"))

_html_escape(s::AbstractString) =
    replace(s, "&" => "&amp;", "<" => "&lt;", ">" => "&gt;", "\"" => "&quot;")

# The movie as the player reads it: the index plus definitions and objects.
_player_json(md::MovieData) =
    sprint(_json, merge(_movie_index(md), (defs = md.defs, objects = md.objects)))

"""
    movie_html(md::MovieData; title="Movie") -> String

A self-contained HTML page that plays an encoded movie: play/pause, step, scrub,
speed, loop, and the frame captions. The page keeps only the current frame's objects
in its SVG and creates each object on first use, so long movies stay light. Opening
it with `#frame=k` appended to the URL shows frame `k`, paused.
"""
function movie_html(md::MovieData; title::AbstractString = "Movie")
    template = read(PLAYER_TEMPLATE, String)
    return replace(
        template,
        "{{TITLE}}" => _html_escape(title),
        "{{MOVIE_JSON}}" => _player_json(md),
    )
end

const _MOVIE_OPTIONS = (:fps, :loop, :viewbox, :title, :rigid)
const _MOVIE_SVG_WARN_BYTES = 4_000_000
const _MOVIE_OUTPUTS = (:svg, :html, :ipe, :pdf)

"""
    movie(f, path; outputs=nothing, fps=20, loop=true, viewbox=:union, title, canvas_kwargs...)

Draw a movie: `f(canvas)` draws the first frame, calls [`new_frame!`](@ref) between
frames, and may set captions with [`caption!`](@ref). A `.svg` path writes the
standalone animated SVG ([`movie_svg`](@ref)), a `.html` path the HTML player
([`movie_html`](@ref)); `outputs` (a subset of `(:svg, :html, :ipe, :pdf)`) writes
several of them, all from the same drawing, with `:ipe`/`:pdf` holding one page per
frame. `fps` sets the duration of frames without their own; `viewbox = :paper` frames
the paper box instead of the union of the frames. The remaining keywords construct
the [`IpeCanvas`](@ref). Returns the written paths as a named tuple.
"""
function movie(f::Function, path::String; outputs = nothing, kwargs...)
    base, ext = splitext(path)
    ext in (".svg", ".html") || throw(ArgumentError("movie target must be .svg or .html"))
    requested = Set(outputs === nothing ? (Symbol(ext[2:end]),) : Symbol.(outputs))
    all(in(_MOVIE_OUTPUTS), requested) ||
        throw(ArgumentError("movie outputs may contain only :svg, :html, :ipe, and :pdf"))
    opts = Dict(k => v for (k, v) in kwargs if k in _MOVIE_OPTIONS)
    canvas = IpeCanvas(; (k => v for (k, v) in kwargs if !(k in _MOVIE_OPTIONS))...)
    f(canvas)
    md = encode_movie(
        canvas;
        fps = get(opts, :fps, 20),
        viewbox = get(opts, :viewbox, :union),
        loop = get(opts, :loop, true),
        rigid = get(opts, :rigid, true),
    )
    svg = :svg in requested ? write_movie_svg(md, base * ".svg") : nothing
    html =
        :html in requested ?
        write_movie_html(md, base * ".html"; title = get(opts, :title, basename(base))) :
        nothing
    doc = filter(in((:ipe, :pdf)), requested)
    files = isempty(doc) ? nothing : export_figure(canvas, base; outputs = Tuple(doc))
    return (
        svg = svg,
        html = html,
        ipe = files === nothing ? nothing : files.ipe,
        pdf = files === nothing ? nothing : files.pdf,
        frames = length(md.durations),
    )
end
