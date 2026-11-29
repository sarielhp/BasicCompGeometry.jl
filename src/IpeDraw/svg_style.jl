# -----------------------------------------------------------------------------
# Ipe stylesheets for the native SVG writer: the cascade of named values and symbols.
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
