# -----------------------------------------------------------------------------
# Native SVG writer: translates the canvas's own Ipe element strings to SVG.
#
# The element strings are the single source: the writer tokenizes the small Ipe
# grammar that IpeDraw itself emits (paths, marks, labels, groups), resolves
# named styles from the canvas's stylesheet, and writes SVG with stable ids.
# LaTeX labels are typeset by Ipe (see svg_labels.jl).
# -----------------------------------------------------------------------------

const _P2 = NTuple{2,Float64}
const _Mat = NTuple{6,Float64}          # Ipe/SVG matrix (a b c d e f)
const _IDENTITY = (1.0, 0.0, 0.0, 1.0, 0.0, 0.0)

_apply(m::_Mat, p::_P2) =
    (m[1] * p[1] + m[3] * p[2] + m[5], m[2] * p[1] + m[4] * p[2] + m[6])
_compose(m::_Mat, n::_Mat) = (
    m[1] * n[1] + m[3] * n[2],
    m[2] * n[1] + m[4] * n[2],
    m[1] * n[3] + m[3] * n[4],
    m[2] * n[3] + m[4] * n[4],
    m[1] * n[5] + m[3] * n[6] + m[5],
    m[2] * n[5] + m[4] * n[6] + m[6],
)
function _invert(m::_Mat)
    det = m[1] * m[4] - m[2] * m[3]
    det == 0 && throw(ArgumentError("singular Ipe matrix"))
    a, b, c, d = m[4] / det, -m[2] / det, -m[3] / det, m[1] / det
    return (a, b, c, d, -(a * m[5] + c * m[6]), -(b * m[5] + d * m[6]))
end

_parse_floats(s::AbstractString) = [parse(Float64, t) for t in split(s)]
_parse_matrix(s::AbstractString) = Tuple(_parse_floats(s))::_Mat

function _fnum(x::Real)
    r = round(Float64(x); digits = 3)
    r == 0 && return "0"
    s = @sprintf("%.3f", r)
    return rstrip(rstrip(s, '0'), '.')
end

# Capture `k` of a regex match whose pattern always sets it (typed for inference).
_cap(m::RegexMatch, k::Int) = something(m.captures[k])

# The match of `re` in `s`, which the caller's input format guarantees.
function _must_match(re::Regex, s::AbstractString)
    m = match(re, s)
    m === nothing && throw(ArgumentError("unexpected input: no match for $re"))
    return m
end

_xml_attrs(s::AbstractString) = Dict{String,String}(
    _cap(m, 1) => _cap(m, 2) for m in eachmatch(r"([\w:-]+)=\"([^\"]*)\"", s)
)

# -----------------------------------------------------------------------------
# Stylesheet
# -----------------------------------------------------------------------------

"""
    IpeStyleSheet

Named Ipe style values (colors, pens, dash styles, opacities, arrow and symbol
sizes, tilings, and symbol definitions) parsed from an Ipe stylesheet, with
later definitions overriding earlier ones as in Ipe.
"""
struct IpeStyleSheet
    colors::Dict{String,NTuple{3,Float64}}
    pens::Dict{String,Float64}
    dashes::Dict{String,Tuple{Vector{Float64},Float64}}
    opacities::Dict{String,Float64}
    arrowsizes::Dict{String,Float64}
    symbolsizes::Dict{String,Float64}
    tilings::Dict{String,NTuple{3,Float64}}
    symbols::Dict{String,String}
end

# Ipe's built-in values, which stylesheets do not repeat.
const _BUILTIN_SYMBOLS = Dict("arrow/normal(spx)" => """
                          <path stroke="sym-stroke" fill="sym-stroke" pen="sym-pen">
                          0 0 m
                          -1 0.333 l
                          -1 -0.333 l
                          h
                          </path>""")

function _parse_rgb(v::AbstractString)
    x = _parse_floats(v)
    length(x) == 1 && return (x[1], x[1], x[1])
    length(x) == 3 && return (x[1], x[2], x[3])
    throw(ArgumentError("invalid Ipe color value \"$v\""))
end

function _parse_dash(v::AbstractString)
    m = match(r"\[([^\]]*)\]\s*([-\d.]*)", v)
    m === nothing && throw(ArgumentError("invalid Ipe dash style \"$v\""))
    offset = isempty(_cap(m, 2)) ? 0.0 : parse(Float64, _cap(m, 2))
    return (_parse_floats(_cap(m, 1)), offset)
end

function _add_style_value!(st::IpeStyleSheet, kind::AbstractString, a::Dict{String,String})
    name = a["name"]
    if kind == "color"
        st.colors[name] = _parse_rgb(a["value"])
    elseif kind == "pen"
        st.pens[name] = parse(Float64, a["value"])
    elseif kind == "dashstyle"
        st.dashes[name] = _parse_dash(a["value"])
    elseif kind == "opacity"
        st.opacities[name] = parse(Float64, a["value"])
    elseif kind == "arrowsize"
        st.arrowsizes[name] = parse(Float64, a["value"])
    elseif kind == "symbolsize"
        st.symbolsizes[name] = parse(Float64, a["value"])
    else  # tiling
        st.tilings[name] = (
            parse(Float64, a["angle"]),
            parse(Float64, a["step"]),
            parse(Float64, a["width"]),
        )
    end
    return st
end

"""
    parse_stylesheet(xml) -> IpeStyleSheet

Parse the style definitions of an Ipe document or stylesheet (all `<ipestyle>`
blocks, in order).
"""
function parse_stylesheet(xml::AbstractString)
    st = IpeStyleSheet(
        Dict("black" => (0.0, 0.0, 0.0), "white" => (1.0, 1.0, 1.0)),
        Dict("normal" => 0.4),
        Dict("normal" => (Float64[], 0.0), "solid" => (Float64[], 0.0)),
        Dict("opaque" => 1.0),
        Dict("normal" => 7.0),
        Dict("normal" => 3.0),
        Dict{String,NTuple{3,Float64}}(),
        copy(_BUILTIN_SYMBOLS),
    )
    pat = r"<(color|pen|dashstyle|opacity|arrowsize|symbolsize|tiling)\b([^>]*)/>"
    for m in eachmatch(pat, xml)
        _add_style_value!(st, _cap(m, 1), _xml_attrs(_cap(m, 2)))
    end
    for m in eachmatch(r"<symbol\b([^>]*)>(.*?)</symbol>"s, xml)
        st.symbols[_xml_attrs(_cap(m, 1))["name"]] = _cap(m, 2)
    end
    return st
end

function _style_value(table::Dict{String,Float64}, v::AbstractString, what::String)
    x = get(table, v, nothing)
    x === nothing || return x
    y = tryparse(Float64, v)
    y === nothing && throw(ArgumentError("unknown Ipe $what \"$v\""))
    return y
end

function _svg_color(st::IpeStyleSheet, v::AbstractString)
    rgb = get(st.colors, v, nothing)
    if rgb === nothing
        all(t -> tryparse(Float64, t) !== nothing, split(v)) ||
            throw(ArgumentError("unknown Ipe color \"$v\""))
        rgb = _parse_rgb(v)
    end
    hex(x) = string(round(Int, clamp(x, 0, 1) * 255); base = 16, pad = 2)
    return "#" * hex(rgb[1]) * hex(rgb[2]) * hex(rgb[3])
end

_pen(st::IpeStyleSheet, v::AbstractString) = _style_value(st.pens, v, "pen")
_opacity(st::IpeStyleSheet, v::AbstractString) = _style_value(st.opacities, v, "opacity")

# -----------------------------------------------------------------------------
# Path geometry: Ipe path operators -> M/L/Q/C/Z segments
# -----------------------------------------------------------------------------

struct _Seg
    op::Char                 # 'M', 'L', 'Q', 'C', 'Z'
    pts::Vector{_P2}
end

_pairs(x::Vector{Float64}) = [(x[2i-1], x[2i]) for i in 1:(length(x)÷2)]
_lerp(a::_P2, b::_P2, t::Real) = (a[1] + t * (b[1] - a[1]), a[2] + t * (b[2] - a[2]))

# Cubic Bézier pieces of a uniform cubic B-spline: open with clamped ends (Ipe `s`,
# the first and last control points tripled) or closed periodic (Ipe `u`).
function bspline_to_beziers(P::AbstractVector{_P2}; closed::Bool = false)
    Q = closed ? collect(P) : vcat([P[1], P[1]], P, [P[end], P[end]])
    n = length(Q)
    out = NTuple{4,_P2}[]
    for i in 1:(closed ? n : n-3)
        p0, p1, p2, p3 =
            Q[mod1(i, n)], Q[mod1(i + 1, n)], Q[mod1(i + 2, n)], Q[mod1(i + 3, n)]
        b1 = _lerp(p1, p2, 1 / 3)
        b2 = _lerp(p1, p2, 2 / 3)
        b0 = _lerp(_lerp(p0, p1, 2 / 3), b1, 0.5)
        b3 = _lerp(b2, _lerp(p2, p3, 1 / 3), 0.5)
        push!(out, (b0, b1, b2, b3))
    end
    return out
end

# Cubic pieces (at most 90 degrees each) of the unit circle from angle t1 to t2,
# mapped by m.
function _unit_arc!(segs::Vector{_Seg}, m::_Mat, t1::Float64, t2::Float64)
    n = max(1, ceil(Int, abs(t2 - t1) / (pi / 2) - 1e-9))
    dt = (t2 - t1) / n
    k = 4 / 3 * tan(dt / 4)
    for i in 0:(n-1)
        a, b = t1 + i * dt, t1 + (i + 1) * dt
        p0 = (cos(a), sin(a))
        p3 = (cos(b), sin(b))
        c1 = (p0[1] - k * p0[2], p0[2] + k * p0[1])
        c2 = (p3[1] + k * p3[2], p3[2] - k * p3[1])
        push!(segs, _Seg('C', [_apply(m, c1), _apply(m, c2), _apply(m, p3)]))
    end
    return segs
end

# Ipe arc `a`: counterclockwise (in the matrix's unit-circle frame) from the current
# point to `stop` on the ellipse m(unit circle).
function _ipe_arc!(segs::Vector{_Seg}, m::_Mat, cur::_P2, stop::_P2)
    inv = _invert(m)
    u1, u2 = _apply(inv, cur), _apply(inv, stop)
    t1, t2 = atan(u1[2], u1[1]), atan(u2[2], u2[1])
    t2 <= t1 + 1e-9 && (t2 += 2pi)
    _unit_arc!(segs, m, t1, t2)
    segs[end] = _Seg('C', [segs[end].pts[1], segs[end].pts[2], stop])
    return segs
end

# The current point: the end of the last segment, or the subpath start after `h`.
function _current_point(segs::Vector{_Seg})
    isempty(segs) && return (0.0, 0.0)
    segs[end].op == 'Z' || return segs[end].pts[end]
    k = findlast(s -> s.op == 'M', segs)
    return k === nothing ? (0.0, 0.0) : segs[k].pts[1]
end

function _op_line!(segs::Vector{_Seg}, op::AbstractString, x::Vector{Float64})
    if op == "m"
        push!(segs, _Seg('M', [(x[1], x[2])]))
    elseif op == "l"
        foreach(p -> push!(segs, _Seg('L', [p])), _pairs(x))
    else  # h
        push!(segs, _Seg('Z', _P2[]))
    end
    return segs
end

function _op_curve!(segs::Vector{_Seg}, x::Vector{Float64})
    pts = _pairs(x)
    length(pts) in (2, 3) ||
        throw(ArgumentError("unsupported Ipe curve with $(length(pts)) points"))
    return push!(segs, _Seg(length(pts) == 2 ? 'Q' : 'C', pts))
end

function _op_conic!(segs::Vector{_Seg}, op::AbstractString, x::Vector{Float64})
    m = Tuple(x[1:6])::_Mat
    op == "a" && return _ipe_arc!(segs, m, _current_point(segs), (x[7], x[8]))
    push!(segs, _Seg('M', [_apply(m, (1.0, 0.0))]))
    _unit_arc!(segs, m, 0.0, 2pi)
    return push!(segs, _Seg('Z', _P2[]))
end

function _op_spline!(segs::Vector{_Seg}, op::AbstractString, x::Vector{Float64})
    closed = op == "u"
    P = closed ? _pairs(x) : vcat([_current_point(segs)], _pairs(x))
    bz = bspline_to_beziers(P; closed)
    closed && push!(segs, _Seg('M', [bz[1][1]]))
    foreach(b -> push!(segs, _Seg('C', [b[2], b[3], b[4]])), bz)
    closed && push!(segs, _Seg('Z', _P2[]))
    return segs
end

function _path_op!(segs::Vector{_Seg}, op::AbstractString, x::Vector{Float64})
    op in ("m", "l", "h") && return _op_line!(segs, op, x)
    op == "c" && return _op_curve!(segs, x)
    op in ("e", "a") && return _op_conic!(segs, op, x)
    op in ("s", "u") && return _op_spline!(segs, op, x)
    throw(ArgumentError("unsupported Ipe path operator \"$op\""))
end

"""
    ipe_path_segments(body) -> Vector

Parse the body of an Ipe `<path>` (operators `m l c e a s u h`) into SVG-style
segments (`M L Q C Z`, absolute coordinates).
"""
function ipe_path_segments(body::AbstractString)
    segs = _Seg[]
    nums = Float64[]
    for tok in split(body)
        x = tryparse(Float64, tok)
        if x === nothing
            _path_op!(segs, tok, nums)
            empty!(nums)
        else
            push!(nums, x)
        end
    end
    return segs
end

_transform(segs::Vector{_Seg}, m::_Mat) =
    m === _IDENTITY ? segs : [_Seg(s.op, [_apply(m, p) for p in s.pts]) for s in segs]

function _svg_d(segs::Vector{_Seg})
    io = IOBuffer()
    for s in segs
        position(io) > 0 && write(io, ' ')
        write(io, s.op)
        for p in s.pts
            write(io, ' ', _fnum(p[1]), ' ', _fnum(p[2]))
        end
    end
    return String(take!(io))
end

# Direction of the path at its end (forward) and at its start (backward).
function _end_tangent(segs::Vector{_Seg})
    k = findlast(s -> s.op != 'Z' && s.op != 'M', segs)
    k === nothing && return nothing
    s = segs[k]
    prev = segs[k-1].pts[end]
    cands = vcat(reverse(s.pts[1:(end-1)]), [prev])
    tip = s.pts[end]
    for c in cands
        d = (tip[1] - c[1], tip[2] - c[2])
        hypot(d...) > 1e-9 && return (tip, d)
    end
    return nothing
end

function _start_tangent(segs::Vector{_Seg})
    length(segs) >= 2 && segs[1].op == 'M' || return nothing
    tip = segs[1].pts[1]
    for c in segs[2].pts
        d = (tip[1] - c[1], tip[2] - c[2])
        hypot(d...) > 1e-9 && return (tip, d)
    end
    return nothing
end

# -----------------------------------------------------------------------------
# Bounding boxes (page coordinates)
# -----------------------------------------------------------------------------

const _EMPTY_BOX = (Inf, Inf, -Inf, -Inf)
_box_union(a, b) = (min(a[1], b[1]), min(a[2], b[2]), max(a[3], b[3]), max(a[4], b[4]))
_box_intersect(a, b) = (max(a[1], b[1]), max(a[2], b[2]), min(a[3], b[3]), min(a[4], b[4]))
_box_empty(b) = !(b[1] <= b[3] && b[2] <= b[4])

# Parameters in (0, 1) where one coordinate of a cubic Bézier is extremal.
function _cubic_extrema(a::Float64, b::Float64, c::Float64, d::Float64)
    # derivative / 3: (b - a)(1-t)^2 + 2(c - b)t(1-t) + (d - c)t^2 = A t^2 + B t + C
    A = (b - a) - 2 * (c - b) + (d - c)
    B = 2 * ((c - b) - (b - a))
    C = b - a
    ts = Float64[]
    if abs(A) < 1e-12
        abs(B) > 1e-12 && push!(ts, -C / B)
    else
        disc = B^2 - 4 * A * C
        disc >= 0 && append!(ts, ((-B + sqrt(disc)) / (2A), (-B - sqrt(disc)) / (2A)))
    end
    return filter(t -> 0 < t < 1, ts)
end

_cubic_at(p0, p1, p2, p3, t) =
    (1 - t)^3 .* p0 .+ 3 * (1 - t)^2 * t .* p1 .+ 3 * (1 - t) * t^2 .* p2 .+ t^3 .* p3

# Tight box of the path (curve extrema, not control points) under m, grown by `grow`.
function _segs_box(segs::Vector{_Seg}, m::_Mat, grow::Float64 = 0.0)
    pts = _P2[]
    cur = (0.0, 0.0)
    for s in segs
        if s.op == 'C' || s.op == 'Q'
            p0 = _apply(m, cur)
            q = [_apply(m, p) for p in s.pts]
            p1, p2, p3 =
                s.op == 'C' ? (q[1], q[2], q[3]) :
                (p0 .+ (2 / 3) .* (q[1] .- p0), q[2] .+ (2 / 3) .* (q[1] .- q[2]), q[2])
            push!(pts, p3)
            for k in 1:2, t in _cubic_extrema(p0[k], p1[k], p2[k], p3[k])
                push!(pts, _cubic_at(p0, p1, p2, p3, t))
            end
        else
            foreach(p -> push!(pts, _apply(m, p)), s.pts)
        end
        isempty(s.pts) || (cur = s.pts[end])
    end
    b = _EMPTY_BOX
    for q in pts
        b = _box_union(b, (q[1] - grow, q[2] - grow, q[1] + grow, q[2] + grow))
    end
    return b
end

function _box_transform(b, m::_Mat)
    _box_empty(b) && return b
    corners = ((b[1], b[2]), (b[3], b[2]), (b[1], b[4]), (b[3], b[4]))
    return foldl(
        _box_union,
        ((q = _apply(m, c); (q[1], q[2], q[1], q[2])) for c in corners),
    )
end

# -----------------------------------------------------------------------------
# Writer state and element translation
# -----------------------------------------------------------------------------

"""
    SvgLabel

A typeset label cut out for SVG: its fragment (to be placed at the label position)
and its ink box relative to that position.
"""
struct SvgLabel
    body::String
    box::NTuple{4,Float64}
end

"""
    SvgWriter

State of a native SVG translation: the stylesheet, the shared `<defs>`
(clip paths, tiling patterns, label glyphs) with deduplicated ids, and the typeset
labels.
"""
mutable struct SvgWriter
    style::IpeStyleSheet
    defs::Vector{String}
    def_ids::Dict{String,String}
    labels::Dict{String,SvgLabel}
    prefix::String
end

SvgWriter(style::IpeStyleSheet; prefix::AbstractString = "") = SvgWriter(
    style,
    String[],
    Dict{String,String}(),
    Dict{String,SvgLabel}(),
    String(prefix),
)

# Register a definition (`content` contains the placeholder `ID`); returns its id.
function _def_id!(w::SvgWriter, content::String)
    get!(w.def_ids, content) do
        id = "$(w.prefix)d$(length(w.def_ids) + 1)"
        push!(w.defs, replace(content, "ID" => id))
        id
    end
end

function _tiling_fill!(w::SvgWriter, name::String, color::String)
    t = get(w.style.tilings, name, nothing)
    t === nothing && throw(ArgumentError("unknown Ipe tiling \"$name\""))
    angle, step, width = t
    id = _def_id!(
        w,
        "<pattern id=\"ID\" patternUnits=\"userSpaceOnUse\" width=\"$(_fnum(step))\" " *
        "height=\"$(_fnum(step))\" patternTransform=\"rotate($(_fnum(angle)))\">" *
        "<rect x=\"0\" y=\"0\" width=\"$(_fnum(step))\" height=\"$(_fnum(width))\" " *
        "fill=\"$color\"/></pattern>",
    )
    return "url(#$id)"
end

# The paint attributes of a path, after substituting symbol parameters.
function _paint_attrs(w::SvgWriter, a::Dict{String,String})
    st = w.style
    io = IOBuffer()
    stroke, fill = get(a, "stroke", nothing), get(a, "fill", nothing)
    stroke === nothing && fill === nothing && (stroke = "black")
    if fill !== nothing
        color = _svg_color(st, fill)
        tiling = get(a, "tiling", nothing)
        write(
            io,
            " fill=\"",
            tiling === nothing ? color : _tiling_fill!(w, tiling, color),
            '"',
        )
        get(a, "fillrule", "eofill") == "wind" || write(io, " fill-rule=\"evenodd\"")
        haskey(a, "opacity") &&
            write(io, " fill-opacity=\"", _fnum(_opacity(st, a["opacity"])), '"')
    end
    pen = 0.0
    if stroke !== nothing
        pen = _pen(st, get(a, "pen", "normal"))
        write(
            io,
            " stroke=\"",
            _svg_color(st, stroke),
            "\" stroke-width=\"",
            _fnum(pen),
            '"',
        )
        dash = get(a, "dash", "normal")
        if !startswith(dash, "[") && haskey(st.dashes, dash)
            pattern, offset = st.dashes[dash]
        else
            pattern, offset = _parse_dash(dash)
        end
        if !isempty(pattern)
            write(io, " stroke-dasharray=\"", join(_fnum.(pattern), ' '), '"')
            offset == 0 || write(io, " stroke-dashoffset=\"", _fnum(offset), '"')
        end
        haskey(a, "stroke-opacity") &&
            write(io, " stroke-opacity=\"", _fnum(_opacity(st, a["stroke-opacity"])), '"')
    end
    return String(take!(io)), pen
end

const _Box = NTuple{4,Float64}

# Output state while translating one object: the stream, the writer, and the stack
# of open groups (their transformation to page coordinates, box so far, and clip box).
struct _Emit{I<:IO}
    io::I
    w::SvgWriter
    ctms::Vector{_Mat}
    boxes::Vector{_Box}
    clips::Vector{Union{Nothing,_Box}}
end

_Emit(io::IO, w::SvgWriter) =
    _Emit(io, w, [_IDENTITY], [_EMPTY_BOX], Union{Nothing,_Box}[nothing])
_ctm(e::_Emit) = e.ctms[end]
_add_box!(e::_Emit, b) = (e.boxes[end] = _box_union(e.boxes[end], b))

_symbol_subs(a::Dict{String,String}) = Dict(
    "sym-stroke" => get(a, "stroke", "black"),
    "sym-fill" => get(a, "fill", "white"),
    "sym-pen" => get(a, "pen", "normal"),
)

_substitute(a::Dict{String,String}, subs::Dict{String,String}) =
    Dict(k => get(subs, v, v) for (k, v) in a)

# Write a symbol (mark or arrowhead) whose definition is drawn through matrix m.
function _symbol!(e::_Emit, name::String, m::_Mat, subs::Dict{String,String})
    body = get(e.w.style.symbols, name, nothing)
    body === nothing && throw(ArgumentError("unknown Ipe symbol \"$name\""))
    box = _EMPTY_BOX
    for el in eachmatch(r"<path\b([^>]*)>(.*?)</path>"s, body)
        box = _box_union(
            box,
            _path!(e, _substitute(_xml_attrs(_cap(el, 1)), subs), _cap(el, 2), m),
        )
    end
    return box
end

function _arrow!(e::_Emit, spec::String, tangent, a::Dict{String,String})
    tangent === nothing && return _EMPTY_BOX
    shape, sizename = occursin('/', spec) ? split(spec, '/'; limit = 2) : (spec, "normal")
    size = _style_value(e.w.style.arrowsizes, sizename, "arrow size")
    tip, d = tangent
    len = hypot(d...)
    c, s = d[1] / len, d[2] / len
    m = (size * c, size * s, -size * s, size * c, tip[1], tip[2])
    return _symbol!(e, "arrow/$(shape)(spx)", m, _symbol_subs(a))
end

# Write one path (geometry mapped by m); returns its box in page coordinates.
function _path!(e::_Emit, a::Dict{String,String}, body, m::_Mat)
    segs = _transform(ipe_path_segments(body), m)
    paint, pen = _paint_attrs(e.w, a)
    write(e.io, "<path d=\"", _svg_d(segs), '"', paint, "/>\n")
    box = _segs_box(segs, _ctm(e), pen / 2)
    haskey(a, "arrow") &&
        (box = _box_union(box, _arrow!(e, a["arrow"], _end_tangent(segs), a)))
    haskey(a, "rarrow") &&
        (box = _box_union(box, _arrow!(e, a["rarrow"], _start_tangent(segs), a)))
    return box
end

function _mark!(e::_Emit, a::Dict{String,String})
    pos = Tuple(_parse_floats(a["pos"]))::_P2
    size = _style_value(e.w.style.symbolsizes, get(a, "size", "normal"), "symbol size")
    m = (size, 0.0, 0.0, size, pos[1], pos[2])
    return _symbol!(e, a["name"], m, _symbol_subs(a))
end

# Key identifying a label independently of its position and layer.
label_key(element::AbstractString) = replace(element, r" (layer|pos)=\"[^\"]*\"" => "")

function _label!(e::_Emit, element::AbstractString, a::Dict{String,String})
    lab = get(e.w.labels, label_key(element), nothing)
    lab === nothing && throw(ArgumentError("label was not typeset: $element"))
    x, y = _parse_floats(a["pos"])
    write(e.io, "<g transform=\"matrix(1 0 0 -1 ", _fnum(x), ' ', _fnum(y), ")\">")
    write(e.io, lab.body, "</g>\n")
    b = lab.box
    return _box_transform((b[1] + x, b[2] + y, b[3] + x, b[4] + y), _ctm(e))
end

function _open_group!(e::_Emit, a::Dict{String,String})
    m = haskey(a, "matrix") ? _parse_matrix(a["matrix"]) : _IDENTITY
    ctm = _compose(_ctm(e), m)
    write(e.io, "<g")
    m === _IDENTITY || write(e.io, " transform=\"matrix(", join(_fnum.(m), ' '), ")\"")
    clip = nothing
    if haskey(a, "clip")
        segs = ipe_path_segments(a["clip"])
        id = _def_id!(e.w, "<clipPath id=\"ID\"><path d=\"$(_svg_d(segs))\"/></clipPath>")
        write(e.io, " clip-path=\"url(#", id, ")\"")
        clip = _segs_box(segs, ctm)
    end
    write(e.io, ">\n")
    push!(e.ctms, ctm)
    push!(e.boxes, _EMPTY_BOX)
    push!(e.clips, clip)
    return e
end

function _close_group!(e::_Emit)
    length(e.ctms) > 1 || throw(ArgumentError("unbalanced </group> in Ipe object"))
    write(e.io, "</g>\n")
    b, clip = pop!(e.boxes), pop!(e.clips)
    pop!(e.ctms)
    clip === nothing || (b = _box_intersect(b, clip))
    _box_empty(b) || _add_box!(e, b)
    return e
end

const _TAG = r"^<(\w+)([^>]*?)(/?)>"s

function _split_element(el::AbstractString)
    m = match(_TAG, el)
    m === nothing && throw(ArgumentError("not an Ipe element: $(first(el, 60))"))
    tag = _cap(m, 1)
    body = _cap(m, 3) == "/" ? "" : el[(length(m.match)+1):(end-length(tag)-3)]
    return tag, _xml_attrs(_cap(m, 2)), body
end

"""
    svg_object!(io, writer, tokens) -> box

Translate one top-level Ipe object (a single element string, or a group from
`<group ...>` to its matching `</group>`) to SVG; returns its bounding box
`(x0, y0, x1, y1)` in page coordinates.
"""
function svg_object!(io::IO, w::SvgWriter, tokens::AbstractVector{<:AbstractString})
    e = _Emit(io, w)
    for el in tokens
        startswith(el, "</group>") && (_close_group!(e); continue)
        tag, a, body = _split_element(el)
        if tag == "group"
            _open_group!(e, a)
        elseif tag == "path"
            _add_box!(e, _path!(e, a, body, _IDENTITY))
        elseif tag == "use"
            _add_box!(e, _mark!(e, a))
        elseif tag == "text"
            _add_box!(e, _label!(e, el, a))
        else
            throw(ArgumentError("unsupported Ipe element <$tag>"))
        end
    end
    length(e.ctms) == 1 || throw(ArgumentError("unclosed <group> in Ipe object"))
    return e.boxes[1]
end

"""
    ipe_objects(elements) -> Vector{UnitRange{Int}}

Split a page's element strings into top-level objects: single elements, or whole
groups from `<group ...>` to the matching `</group>`.
"""
function ipe_objects(elements::AbstractVector{<:AbstractString})
    out = UnitRange{Int}[]
    depth, first = 0, 1
    for (k, el) in enumerate(elements)
        depth == 0 && (first = k)
        if startswith(el, "<group")
            depth += 1
        elseif startswith(el, "</group>")
            depth -= 1
            depth < 0 && throw(ArgumentError("unbalanced </group>"))
        end
        depth == 0 && push!(out, first:k)
    end
    depth == 0 || throw(ArgumentError("unclosed <group>"))
    return out
end

"""
    SvgObject

One top-level object of a page translated to SVG: its layer, its SVG fragment,
and its bounding box in page coordinates.
"""
struct SvgObject
    layer::String
    svg::String
    box::NTuple{4,Float64}
end

"""
    svg_page_objects(writer, page) -> Vector{SvgObject}

Translate every top-level object of an [`IpePage`](@ref). An object without a
`layer` attribute (a group) is on the layer of the object before it, as in Ipe.
"""
function svg_page_objects(w::SvgWriter, page::IpePage)
    layer = isempty(page.layers) ? "alpha" : page.layers[1]
    out = SvgObject[]
    for r in ipe_objects(page.elements)
        tokens = @view page.elements[r]
        m = match(r" layer=\"([^\"]*)\"", first(_must_match(_TAG, tokens[1]).match, 400))
        m === nothing || (layer = String(_cap(m, 1)))
        io = IOBuffer()
        box = svg_object!(io, w, tokens)
        push!(out, SvgObject(layer, String(take!(io)), box))
    end
    return out
end

# The layers shown by each view of a page (one view with all layers if none).
function _view_layers(page::IpePage)
    isempty(page.views) && return [page.layers]
    return [split(_cap(_must_match(r"layers=\"([^\"]*)\"", v), 1)) for v in page.views]
end

function _svg_document(w::SvgWriter, body::AbstractString, box)
    _box_empty(box) && (box = (0.0, 0.0, 1.0, 1.0))
    x0, y0, x1, y1 = box
    wd, ht = x1 - x0, y1 - y0
    io = IOBuffer()
    write(io, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n")
    write(io, "<svg xmlns=\"http://www.w3.org/2000/svg\" ")
    write(io, "xmlns:xlink=\"http://www.w3.org/1999/xlink\" ")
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
    isempty(w.defs) || write(io, "<defs>\n", join(w.defs, '\n'), "\n</defs>\n")
    write(io, _SVG_ROOT_G, "\n", body, "</g>\n</svg>\n")
    return String(take!(io))
end

const _SVG_ROOT_G = "<g transform=\"scale(1 -1)\" fill=\"none\" stroke-linecap=\"butt\" stroke-linejoin=\"round\" stroke-miterlimit=\"10\">"

"""
    svg_pages(canvas) -> Vector{String}

Translate every page of `canvas` to standalone SVG documents with the native
writer: one per view of each page, in the order of the compiled PDF pages. Each is
cropped to the objects of its page, or to those visible in its view when the view
includes the `VIEWBBOX` layer. LaTeX labels are typeset with Ipe.
"""
function svg_pages(canvas::IpeCanvas)
    w = SvgWriter(parse_stylesheet(_template_xml(canvas)))
    all_pages = pages(canvas)
    typeset_labels!(w, canvas, all_pages)
    out = String[]
    for page in all_pages
        objs = svg_page_objects(w, page)
        page_box = foldl(_box_union, (o.box for o in objs); init = _EMPTY_BOX)
        for layers in _view_layers(page)
            visible = [o for o in objs if o.layer in layers]
            box =
                VIEWBBOX_LAYER in layers ?
                foldl(_box_union, (o.box for o in visible); init = _EMPTY_BOX) : page_box
            push!(out, _svg_document(w, join(o.svg for o in visible), box))
        end
    end
    return out
end

"""
    write_svg(canvas, base_path) -> Vector{String}

Write the native SVG translation of `canvas` (see [`svg_pages`](@ref)): one file per
view of each page, named like [`compile_svg`](@ref) names them.
"""
function write_svg(canvas::IpeCanvas, base_path::String)
    docs = svg_pages(canvas)
    mkpath(dirname(abspath(base_path)))
    paths = [
        length(docs) == 1 ? base_path * ".svg" : "$(base_path)-$(k).svg" for
        k in eachindex(docs)
    ]
    foreach(((p, d),) -> write(p, d), zip(paths, docs))
    return paths
end
