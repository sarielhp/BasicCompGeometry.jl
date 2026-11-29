# -----------------------------------------------------------------------------
# LaTeX labels for the native SVG writer, typeset by Ipe itself.
#
# Each distinct label (its `<text>` element without position and layer) is put on
# its own page of an auxiliary Ipe document, anchored at the page center with a
# full-page frame so the page is not cropped. One `ipetoipe` run typesets them all;
# each page is converted with `pdftocairo -svg`, and the label is cut out of it.
# Metrics and alignment are therefore Ipe's own.
# -----------------------------------------------------------------------------

const _LABEL_PAGE = 2000.0
const _LABEL_ANCHOR = 1000.0
const _LABEL_FRAME = "<path layer=\"alpha\" stroke=\"white\" pen=\"0.02\">\n0 0 m\n2000 0 l\n2000 2000 l\n0 2000 l\nh\n</path>"

# Raw page SVGs of typeset labels, keyed by hash of (stylesheet, preamble, label).
const _LABEL_CACHE = Dict{UInt64,String}()

function _typeset_with_ipe(canvas::IpeCanvas, keys::Vector{String})
    for tool in ("ipetoipe", "pdftocairo")
        Sys.which(tool) === nothing &&
            throw(ErrorException("$tool is required to typeset labels for SVG output"))
    end
    template = canvas.stylesheet_template
    aux_canvas(t) = IpeCanvas(;
        width = _LABEL_PAGE,
        height = _LABEL_PAGE,
        preamble = canvas.preamble,
        template = t,
        layer = "alpha",
    )
    # Split the Union so each constructor call dispatches statically.
    aux = template === nothing ? aux_canvas(nothing) : aux_canvas(template)
    pos = " layer=\"alpha\" pos=\"$(_fnum(_LABEL_ANCHOR)) $(_fnum(_LABEL_ANCHOR))\""
    for (i, k) in enumerate(keys)
        i > 1 && new_page!(aux)
        push!(aux.elements, _LABEL_FRAME)
        push!(aux.elements, replace(k, "<text" => "<text" * pos; count = 1))
    end
    dir = mktempdir()  # tmp-exempt: library scratch, removed below
    try
        ipe, pdf = joinpath(dir, "labels.ipe"), joinpath(dir, "labels.pdf")
        save_ipe(aux, ipe)
        log = IOBuffer()
        ok = success(pipeline(`ipetoipe -pdf $ipe $pdf`; stdout = log, stderr = log))
        ok || throw(
            ErrorException("Ipe could not typeset the labels:\n" * String(take!(log))),
        )
        return map(eachindex(keys)) do i
            out = joinpath(dir, "label-$i.svg")
            run(`pdftocairo -svg -f $i -l $i $pdf $out`)
            read(out, String)
        end
    finally
        rm(dir; force = true, recursive = true)
    end
end

function _d_box(d::AbstractString, m::_Mat = _IDENTITY)
    x = [parse(Float64, t.match) for t in eachmatch(r"-?\d+(?:\.\d+)?(?:e-?\d+)?", d)]
    return _segs_box([_Seg('L', _pairs(x))], m)
end

# The `<defs>` content and the drawing of a label page, without the page frame.
function _label_page_parts(raw::String)
    defs_m = match(r"<defs>(.*)</defs>"s, raw)
    defs = defs_m === nothing ? "" : String(_cap(defs_m, 1))
    body_start = defs_m === nothing ? _must_match(r"<svg\b[^>]*>", raw) : defs_m
    body =
        raw[(body_start.offset+length(body_start.match)):(findlast("</svg>", raw).start-1)]
    frame = match(r"<path\b[^>]*/>", body)
    frame !== nothing && occursin("L 2000 0", frame.match) ||
        throw(ErrorException("unexpected label page layout from pdftocairo"))
    return defs, body[1:(frame.offset-1)] * body[(frame.offset+length(frame.match)):end]
end

# Register the glyphs of a label page with the writer (identical glyphs share one
# definition). Returns old id => new id, new id => glyph outline box, and the
# remaining definitions.
function _register_glyphs!(w::SvgWriter, defs::String)
    ids = Dict{String,String}()
    glyph_box = Dict{String,_Box}()
    for g in eachmatch(r"<g id=\"(glyph-[^\"]+)\">(.*?)</g>"s, defs)
        content = strip(_cap(g, 2))
        id = _def_id!(w, "<g id=\"ID\">$content</g>")
        ids[_cap(g, 1)] = id
        dm = match(r" d=\"([^\"]*)\"", content)
        glyph_box[id] = dm === nothing ? _EMPTY_BOX : _d_box(_cap(dm, 1))
    end
    rest = replace(defs, r"<g id=\"glyph-[^\"]+\">.*?</g>"s => "")
    return ids, glyph_box, replace(rest, r"^\s*<g>\s*</g>\s*"s => "")
end

# Rename ids (and references to them) by the table `ids`.
_relink(s::AbstractString, ids::Dict{String,String}) = replace(
    replace(
        s,
        r"id=\"([^\"]+)\"" =>
            (m -> "id=\"" * get(ids, m[5:(end-1)], m[5:(end-1)]) * "\""),
    ),
    r"#([\w.-]+)" => (m -> "#" * get(ids, m[2:end], m[2:end])),
)

_svg_matrix(t::AbstractString) = Tuple(
    parse.(
        Float64,
        split(_cap(_must_match(r"matrix\(([^)]*)\)", t), 1), r"[ ,]+"; keepempty = false),
    ),
)::_Mat

# Ink box of a label page drawing (page SVG coordinates, y down).
function _label_ink_box(body::AbstractString, glyph_box::Dict{String,_Box})
    box = _EMPTY_BOX
    for u in eachmatch(r"<use\b[^>]*/>", body)
        a = _xml_attrs(u.match)
        gb = get(
            glyph_box,
            lstrip(get(a, "xlink:href", get(a, "href", "")), '#'),
            _EMPTY_BOX,
        )
        _box_empty(gb) && continue
        x, y = parse(Float64, get(a, "x", "0")), parse(Float64, get(a, "y", "0"))
        box = _box_union(box, (gb[1] + x, gb[2] + y, gb[3] + x, gb[4] + y))
    end
    for p in eachmatch(r"<path\b[^>]*/>", body)
        a = _xml_attrs(p.match)
        haskey(a, "d") || continue
        m = haskey(a, "transform") ? _svg_matrix(a["transform"]) : _IDENTITY
        box = _box_union(box, _d_box(a["d"], m))
    end
    return box
end

# Cut the label out of its page SVG: register its glyphs (shared across labels) and
# other definitions (ids prefixed) with the writer, and return the label.
function _cut_label!(w::SvgWriter, raw::String, index::Int)
    defs, body = _label_page_parts(raw)
    ids, glyph_box, rest = _register_glyphs!(w, defs)
    prefix = "$(w.prefix)L$(index)-"
    for m in eachmatch(r"id=\"([^\"]+)\"", rest)
        ids[_cap(m, 1)] = prefix * _cap(m, 1)
    end
    rest = strip(_relink(rest, ids))
    isempty(rest) || push!(w.defs, rest)
    body = _relink(body, ids)
    box = _label_ink_box(body, glyph_box)
    # Page SVG coordinates are y-down; labels are placed relative to the anchor.
    c = _LABEL_ANCHOR
    local_box =
        _box_empty(box) ? (0.0, 0.0, 0.0, 0.0) :
        (box[1] - c, c - box[4], box[3] - c, c - box[2])
    return SvgLabel("<g transform=\"translate(-1000 -1000)\">$body</g>", local_box)
end

"""
    typeset_labels!(writer, canvas, pages)

Typeset every distinct label of `pages` with Ipe (one LaTeX run for the labels not
yet cached in this session) and register them with `writer`.
"""
function typeset_labels!(w::SvgWriter, canvas::IpeCanvas, all_pages)
    keys = String[]
    seen = Set{String}()
    for p in all_pages, el in p.elements
        startswith(el, "<text") || continue
        k = label_key(el)
        k in seen || (push!(seen, k); push!(keys, k))
    end
    isempty(keys) && return w
    salt = hash((_template_xml(canvas), canvas.preamble))
    todo = [k for k in keys if !haskey(_LABEL_CACHE, hash(k, salt))]
    if !isempty(todo)
        for (k, raw) in zip(todo, _typeset_with_ipe(canvas, todo))
            _LABEL_CACHE[hash(k, salt)] = raw
        end
    end
    for k in keys
        haskey(w.labels, k) || (
            w.labels[k] =
                _cut_label!(w, _LABEL_CACHE[hash(k, salt)], length(w.labels) + 1)
        )
    end
    return w
end
