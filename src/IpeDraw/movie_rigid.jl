# -----------------------------------------------------------------------------
# Rigid sharing for movies: distinct objects that are the same drawing under a
# different transformation share one definition, and each becomes a `<use>` with
# its own transform. Two routes:
#   - explicit: an object that is one transformed group (`ipe_group(...; matrix)`,
#     labels, marks) is its content placed by the group's transform;
#   - detected translations: the object's top-level coordinates are shifted so its
#     first path starts at the origin. The shift is verified by shifting back and
#     comparing the strings, so a shared object reproduces the original exactly.
# -----------------------------------------------------------------------------

# Objects shorter than this are cheaper to write out than to share.
const _RIGID_MIN_BYTES = 120

const _SVG_TAG = r"<(/?)(\w+)([^>]*?)(/?)>"s

# True if the fragment's first element encloses all of it.
function _single_root(frag::AbstractString)
    depth = 0
    for m in eachmatch(_SVG_TAG, frag)
        _cap(m, 4) == "/" && continue
        depth += _cap(m, 1) == "/" ? -1 : 1
        depth == 0 && return m.offset + length(m.match) - 1 == ncodeunits(frag)
    end
    return false
end

# Explicit route: (content, transform) of a fragment that is one transformed group.
function _group_route(frag::AbstractString)
    m = match(r"^<g transform=\"([^\"]*)\">(.*)</g>$"s, frag)
    (m === nothing || !_single_root(frag)) && return nothing
    return String(_cap(m, 2)), String(_cap(m, 1))
end

# The path data `d` shifted by (dx, dy); `nothing` unless it is absolute M/L/C/Q/Z
# data with coordinate pairs.
function _shift_d(d::AbstractString, dx::Float64, dy::Float64)
    out = String[]
    k = 0
    for t in split(d)
        if length(t) == 1 && t[1] in "MLCQZ"
            isodd(k) && return nothing
            push!(out, t)
            continue
        end
        v = tryparse(Float64, t)
        v === nothing && return nothing
        push!(out, _fnum(v + (iseven(k) ? dx : dy)))
        k += 1
    end
    return isodd(k) ? nothing : join(out, ' ')
end

# The transform attribute value shifted by (dx, dy) in page coordinates.
function _shift_transform(t::AbstractString, dx::Float64, dy::Float64)
    m = match(r"^(matrix|translate)\(([^)]*)\)$", t)
    m === nothing && return nothing
    parsed = tryparse.(Float64, split(_cap(m, 2)))
    any(isnothing, parsed) && return nothing
    v = Float64[something(x) for x in parsed]
    n = length(v)
    (_cap(m, 1) == "matrix" ? n == 6 : n == 2) || return nothing
    v[n-1] += dx
    v[n] += dy
    return _cap(m, 1) * "(" * join(_fnum.(v), ' ') * ")"
end

# Shift one top-level start tag's attributes; `nothing` if it has positional
# attributes this shift does not handle.
function _shift_tag_attrs(attrs::AbstractString, dx::Float64, dy::Float64)
    occursin(r"\s(x|y|cx|cy|x1|y1|x2|y2|points|width|height)=", attrs) && return nothing
    a = attrs
    tm = match(r" transform=\"([^\"]*)\"", a)
    if tm !== nothing
        t = _shift_transform(_cap(tm, 1), dx, dy)
        t === nothing && return nothing
        return replace(a, tm.match => " transform=\"$t\"")
    end
    dm = match(r" d=\"([^\"]*)\"", a)
    dm === nothing && return a
    d = _shift_d(_cap(dm, 1), dx, dy)
    return d === nothing ? nothing : replace(a, dm.match => " d=\"$d\"")
end

# The fragment translated by (dx, dy): top-level path data and transforms move;
# content under a transform is local and stays.
function _shift_fragment(frag::AbstractString, dx::Float64, dy::Float64)
    io = IOBuffer()
    local_depth = Bool[]   # per open element: under (or carrying) a transform
    pos = 1
    for m in eachmatch(_SVG_TAG, frag)
        write(io, SubString(frag, pos, m.offset - 1))
        pos = m.offset + ncodeunits(m.match)
        closing, attrs = _cap(m, 1) == "/", _cap(m, 3)
        if closing
            isempty(local_depth) || pop!(local_depth)
            write(io, m.match)
            continue
        end
        inside = !isempty(local_depth) && local_depth[end]
        new_attrs = inside ? attrs : _shift_tag_attrs(attrs, dx, dy)
        new_attrs === nothing && return nothing
        write(io, '<', _cap(m, 2), new_attrs, _cap(m, 4), '>')
        _cap(m, 4) == "/" || push!(local_depth, inside || occursin(" transform=", attrs))
    end
    write(io, SubString(frag, pos))
    return String(take!(io))
end

# Detected route: (content moved to the origin, translate transform), verified.
function _translation_route(frag::AbstractString)
    occursin("url(", frag) && return nothing   # referenced defs do not move
    m = match(r" d=\"M (-?[\d.]+) (-?[\d.]+)", frag)
    m === nothing && return nothing
    dx, dy = parse(Float64, _cap(m, 1)), parse(Float64, _cap(m, 2))
    canon = _shift_fragment(frag, -dx, -dy)
    (canon === nothing || _shift_fragment(canon, dx, dy) != frag) && return nothing
    return canon, "translate($(_fnum(dx)) $(_fnum(dy)))"
end

_rigid_route(frag::AbstractString) =
    something(_group_route(frag), _translation_route(frag), Some(nothing))

"""
    share_rigid!(objects, defs) -> Int

Replace movie objects that are the same drawing under different transforms by
`<use>` elements of one shared definition (appended to `defs`), in place. Returns
the number of shared definitions.
"""
function share_rigid!(objects::Vector{String}, defs::Vector{String})
    groups = Dict{String,Vector{Tuple{Int,String}}}()
    order = String[]
    for (k, frag) in enumerate(objects)
        ncodeunits(frag) >= _RIGID_MIN_BYTES || continue
        r = _rigid_route(frag)
        r === nothing && continue
        canon, transform = r
        list = get!(() -> (push!(order, canon); Tuple{Int,String}[]), groups, canon)
        push!(list, (k, transform))
    end
    shared = 0
    for canon in order
        list = groups[canon]
        length(list) >= 2 || continue
        shared += 1
        id = "rg$shared"
        push!(defs, "<g id=\"$id\">$canon</g>")
        for (k, transform) in list
            objects[k] = "<use xlink:href=\"#$id\" transform=\"$transform\"/>"
        end
    end
    return shared
end
