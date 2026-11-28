# -----------------------------------------------------------------------------
# XML Generation & Compilation Pipelines
# -----------------------------------------------------------------------------

const DEFAULT_FALLBACK_IPESTYLE = raw"""<ipestyle name="basic">
<symbol name="mark/disk(sx)" transformations="translations">
<path fill="sym-stroke">
0.6 0 0 0.6 0 0 e
</path>
</symbol>
<symbol name="mark/circle(sx)" transformations="translations">
<path fill="sym-fill" stroke="sym-stroke">
0.6 0 0 0.6 0 0 e
</path>
</symbol>
<symbol name="mark/box(sx)" transformations="translations">
<path fill="sym-fill" stroke="sym-stroke">
-0.6 -0.6 m
0.6 -0.6 l
0.6 0.6 l
-0.6 0.6 l
h
</path>
</symbol>
<symbol name="arrow/pointed(spx)">
<path stroke="sym-stroke" fill="sym-stroke" pen="sym-pen">
0 0 m
-1 0.333 l
-0.8 0 l
-1 -0.333 l
h
</path>
</symbol>
<symbol name="arrow/normal(spx)">
<path stroke="sym-stroke" fill="sym-stroke" pen="sym-pen">
0 0 m
-1 0.333 l
-1 -0.333 l
h
</path>
</symbol>
<color name="red" value="1 0 0"/>
<color name="green" value="0 1 0"/>
<color name="blue" value="0 0 1"/>
<color name="yellow" value="1 1 0"/>
<color name="darkred" value="0.7 0 0"/>
<color name="darkgreen" value="0 0.5 0"/>
<color name="darkblue" value="0 0 0.6"/>
<color name="lightgreen" value="0.8 1 0.8"/>
<color name="lightblue" value="0.85 0.9 1"/>
<color name="lightred" value="1 0.85 0.85"/>
<color name="lightgray" value="0.9 0.9 0.9"/>
<color name="gray1" value="0.1 0.1 0.1"/>
<color name="gray2" value="0.2 0.2 0.2"/>
<color name="gray3" value="0.3 0.3 0.3"/>
<color name="gray4" value="0.4 0.4 0.4"/>
<color name="gray5" value="0.5 0.5 0.5"/>
<color name="gray6" value="0.6 0.6 0.6"/>
<color name="gray7" value="0.88 0.88 0.88"/>
<color name="gray8" value="0.8 0.8 0.8"/>
<color name="gray9" value="0.9 0.9 0.9"/>
<pen name="extra thin" value="0.05"/>
<pen name="thin" value="0.2"/>
<pen name="heavier" value="0.8"/>
<pen name="fat" value="1.2"/>
<pen name="ultrafat" value="2"/>
<pen name="ultrafat 4.0" value="4"/>
<pen name="ultrathin 0.5" value="0.5"/>
<pen name="ultrathin 0.25" value="0.25"/>
<opacity name="10%" value="0.1"/>
<opacity name="20%" value="0.2"/>
<opacity name="30%" value="0.3"/>
<opacity name="40%" value="0.4"/>
<opacity name="50%" value="0.5"/>
<opacity name="60%" value="0.6"/>
<opacity name="70%" value="0.7"/>
<opacity name="80%" value="0.8"/>
<opacity name="90%" value="0.9"/>
<textsize name="Huge" value="\Huge"/>
<textsize name="LARGE" value="\LARGE"/>
<textsize name="Large" value="\Large"/>
<textsize name="large" value="\large"/>
<textsize name="small" value="\small"/>
<textsize name="tiny" value="\tiny"/>
<textsize name="footnote" value="\footnotesize"/>
<tiling name="falling" angle="-60" step="4" width="1"/>
<tiling name="rising" angle="30" step="4" width="1"/>
<tiling name="hatch" angle="45" step="4" width="0.5"/>
<tiling name="crosshatch" angle="45" step="4" width="0.5"/>
<tiling name="vertical" angle="90" step="4" width="0.5"/>
<tiling name="horizontal" angle="0" step="4" width="0.5"/>
<layout paper="576 504" origin="0 0" frame="576 504" crop="yes"/>
</ipestyle>"""

# Serialize one page (layers, views, elements) as one `<page>` element.
function _page_xml(page::IpePage)
    buf = IOBuffer()
    println(buf, "<page>")
    for layer in page.layers
        println(buf, "<layer name=\"$layer\"/>")
    end
    if isempty(page.views)
        println(
            buf,
            "<view layers=\"$(join(page.layers, " "))\" active=\"$(page.active_layer)\"/>",
        )
    else
        for v in page.views
            println(buf, v)
        end
    end
    for elem in page.elements
        println(buf, elem)
    end
    println(buf, "</page>")
    return String(take!(buf))
end

# The current page as an `IpePage` (sharing its vectors with the canvas).
_current_page(canvas::IpeCanvas) = IpePage(
    canvas.layers,
    canvas.active_layer,
    canvas.views,
    canvas.elements,
    canvas.viewport,
    canvas.duration,
    canvas.caption,
)

"""
    new_page!(canvas; layer=nothing)

Finish the current page and start an empty one, producing a multi-page Ipe
document; each page becomes at least one PDF page. The new page starts with a
single layer (`layer`, by default the canvas's initial layer), no views, no
elements, and no world transformation: call `fit!` or `setup_transform!` again.
Paper size, preamble, stylesheet, and the active style carry over.
"""
function new_page!(canvas::IpeCanvas; layer::Union{AbstractString,Nothing} = nothing)
    push!(canvas.finished_pages, _current_page(canvas))
    name = layer === nothing ? canvas.default_layer : String(layer)
    canvas.layers = [name]
    canvas.active_layer = name
    canvas.views = String[]
    canvas.elements = String[]
    canvas.viewport = nothing
    canvas.duration = nothing
    canvas.caption = ""
    return canvas
end

"""
    new_frame!(canvas; duration=nothing)

Finish the current movie frame and start the next one. Unlike [`new_page!`](@ref),
the world transformation and the layers carry over, so consecutive frames share one
coordinate system and do not re-fit. `duration` (seconds) sets how long the new
frame is shown; by default a frame lasts `1/fps` of the movie (see [`movie`](@ref)).
Movie frames cannot have views.
"""
function new_frame!(canvas::IpeCanvas; duration::Union{Real,Nothing} = nothing)
    isempty(canvas.views) || throw(ArgumentError("movie frames cannot have views"))
    duration === nothing ||
        duration > 0 ||
        throw(ArgumentError("frame duration must be positive"))
    push!(canvas.finished_pages, _current_page(canvas))
    canvas.layers = copy(canvas.layers)
    canvas.elements = String[]
    canvas.duration = duration === nothing ? nothing : Float64(duration)
    canvas.caption = ""
    return canvas
end

"""
    caption!(canvas, text)

Set the caption of the current page or movie frame. The HTML movie player shows it
under the figure; other outputs ignore it.
"""
caption!(canvas::IpeCanvas, text::AbstractString) = (canvas.caption = String(text); canvas)

"""
    page_count(canvas)

Number of Ipe pages (or movie frames) in `canvas`, including the current one.
"""
page_count(canvas::IpeCanvas) = length(canvas.finished_pages) + 1

"""
    pages(canvas) -> Vector{IpePage}

All pages (or movie frames) of `canvas`, the current one last.
"""
pages(canvas::IpeCanvas) = vcat(canvas.finished_pages, _current_page(canvas))

# The Ipe document template of the canvas: its stylesheet file, the bundled
# default, or a minimal fallback.
function _template_xml(canvas::IpeCanvas)
    stylesheet = canvas.stylesheet_template
    stylesheet !== nothing && isfile(stylesheet) && return read(stylesheet, String)
    isfile(DEFAULT_STYLE_FILE) && return read(DEFAULT_STYLE_FILE, String)
    return "<?xml version=\"1.0\"?>\n<!DOCTYPE ipe SYSTEM \"ipe.dtd\">\n<ipe version=\"70218\">\n<info tex=\"pdflatex\"/>\n" *
           DEFAULT_FALLBACK_IPESTYLE *
           "\n<page/>\n</ipe>"
end

"""
    to_xml(canvas)

Generate the complete, self-contained Ipe 7 XML document string.
"""
function to_xml(canvas::IpeCanvas)
    template = _template_xml(canvas)

    # 1. Ensure bbox="cropbox" in info tag
    if occursin(r"<info\b", template)
        if !occursin("bbox=", template)
            template =
                replace(template, r"<info\b([^>]*)/>" => s"<info\1 bbox=\"cropbox\"/>")
        end
    end

    # 2. Ensure layout has crop="yes" and canvas paper sizing
    if occursin(r"<layout\b[^>]*/>", template)
        template = replace(
            template,
            r"<layout\b[^>]*/>" => "<layout paper=\"$(canvas.paper)\" origin=\"0 0\" frame=\"$(canvas.paper)\" crop=\"yes\"/>",
        )
    elseif occursin(r"</ipestyle>\s*<page>", template)
        style_layout = "<ipestyle name=\"page_layout\">\n<layout paper=\"$(canvas.paper)\" origin=\"0 0\" frame=\"$(canvas.paper)\" crop=\"yes\"/>\n</ipestyle>"
        template = replace(
            template,
            r"</ipestyle>\s*<page>" => "</ipestyle>\n" * style_layout * "\n<page>",
        )
    end

    # 3. Enhanced preamble
    preamble_xml = "<preamble>\n$(canvas.preamble)\n</preamble>"
    if occursin(r"<preamble>.*?</preamble>"s, template)
        template = replace(template, r"<preamble>.*?</preamble>"s => preamble_xml)
    end

    # 4. Build page content: finished pages, then the current one
    page_xml = join(_page_xml(p) for p in pages(canvas))

    # Replace <page>...</page> block using a function to avoid backslash escape issues
    result = replace(template, r"<page>.*?</page>"s => (m -> page_xml))
    return result
end

"""
    save_ipe(canvas, filename)

Save the canvas content to an `.ipe` XML file.
"""
function save_ipe(canvas::IpeCanvas, filename::String)
    mkpath(dirname(abspath(filename)))
    xml_data = to_xml(canvas)
    write(filename, xml_data)
    return filename
end

"""
    compile_pdf(canvas_or_file, output_pdf=nothing)

Compile the canvas or an `.ipe` file to a cropped vector PDF using `ipetoipe -pdf`.
"""
function compile_pdf(canvas::IpeCanvas, output_pdf::String)
    if Sys.which("ipetoipe") === nothing
        @warn "ipetoipe command not found in PATH. Please install Ipe 7 to compile PDF figures."
        return false
    end
    mkpath(dirname(abspath(output_pdf)))
    ipe_temp = tempname() * ".ipe"  # tmp-exempt: library scratch in the caller's process; Julia removes it at exit
    save_ipe(canvas, ipe_temp)
    success = run(`ipetoipe -pdf $ipe_temp $output_pdf`).exitcode == 0
    rm(ipe_temp, force = true)
    return success
end

function compile_pdf(
    ipe_file::String,
    output_pdf::String = replace(ipe_file, r"\.ipe$" => ".pdf"),
)
    if Sys.which("ipetoipe") === nothing
        @warn "ipetoipe command not found in PATH. Please install Ipe 7 to compile PDF figures."
        return false
    end
    mkpath(dirname(abspath(output_pdf)))
    run(`ipetoipe -pdf $ipe_file $output_pdf`).exitcode == 0
end

# Number of views of each page of an Ipe XML document (a page without
# explicit views has one).
function _views_per_page(xml::AbstractString)
    return [max(1, count("<view ", m.match)) for m in eachmatch(r"<page\b.*?</page>"s, xml)]
end

"""
    compile_svg(canvas_or_file, base_path; pdf=nothing) -> Vector{String}

Write one SVG per PDF page of the figure (every view of every page, in order).
A one-page figure writes `<base_path>.svg`; otherwise the files are
`<base_path>-1.svg`, `<base_path>-2.svg`, and so on. The SVGs are converted
from the PDF with `pdftocairo -svg`, so each matches its PDF page, including
per-view cropping. `pdf` names an already compiled PDF of the same document;
otherwise a temporary one is made with `ipetoipe`. Returns the written paths, or
an empty vector (with a warning) when a required tool is not on `PATH`.
"""
function compile_svg(
    ipe_file::String,
    base_path::String = replace(ipe_file, r"\.ipe$" => "");
    pdf::Union{String,Nothing} = nothing,
)
    if Sys.which("pdftocairo") === nothing
        @warn "pdftocairo command not found in PATH. Please install Poppler to render SVG figures."
        return String[]
    end
    pdf_file = pdf === nothing ? tempname() * ".pdf" : pdf  # tmp-exempt: library scratch, removed below
    pdf === nothing && !compile_pdf(ipe_file, pdf_file) && return String[]
    mkpath(dirname(abspath(base_path)))
    n = sum(_views_per_page(read(ipe_file, String)))
    paths = [n == 1 ? base_path * ".svg" : "$(base_path)-$(k).svg" for k in 1:n]
    try
        for (k, out) in enumerate(paths)
            run(`pdftocairo -svg -f $k -l $k $pdf_file $out`)
        end
    finally
        pdf === nothing && rm(pdf_file; force = true)
    end
    return paths
end

function compile_svg(canvas::IpeCanvas, base_path::String)
    ipe_temp = tempname() * ".ipe"  # tmp-exempt: library scratch in the caller's process; Julia removes it at exit
    save_ipe(canvas, ipe_temp)
    try
        return compile_svg(ipe_temp, base_path)
    finally
        rm(ipe_temp; force = true)
    end
end

"""
    save_figure_tex(filename; figure_name, caption="", label="")

Emit a standalone companion LaTeX figure fragment (`_fig.tex`) ready for `\\input`.
"""
function save_figure_tex(
    filename::String;
    figure_name::String = replace(basename(filename), r"(_fig)?\.tex$" => ""),
    caption::String = "",
    label::String = figure_name,
)
    mkpath(dirname(abspath(filename)))
    tex = """
\\begin{figure}[t]
    \\centering
    \\IncludeGraphics{\\File{figs/$(figure_name)}}
    \\caption{$(caption)}
    \\figlab{$(label)}
\\end{figure}
"""
    write(filename, tex)
    return filename
end

# SVG output of export_figure (the .ipe file is already saved; `pdf` is the compiled
# PDF, if any).
function _export_svg(canvas::IpeCanvas, base_path::String, engine::Symbol, pdf)
    engine == :native && return write_svg(canvas, base_path)
    engine == :pdftocairo ||
        throw(ArgumentError("svg_engine must be :pdftocairo or :native"))
    return compile_svg(base_path * ".ipe", base_path; pdf = pdf)
end

# The set of requested outputs (`:svg_native` counted as `:svg`) and the SVG engine.
function _requested_outputs(outputs)
    requested = Set(Symbol.(outputs isa Symbol ? (outputs,) : outputs))
    all(output in (:ipe, :pdf, :svg, :svg_native, :tex) for output in requested) || throw(
        ArgumentError("outputs may contain only :ipe, :pdf, :svg, :svg_native, and :tex"),
    )
    :svg_native in requested || return requested, :pdftocairo
    return push!(requested, :svg), :native
end

"""
    export_figure(canvas, base_path; caption="", label="")

Export the companion artifacts in one call: `<base_path>.ipe`, `<base_path>.pdf`,
and `<base_path>_fig.tex` by default. Add `:svg` to `outputs` to also render
SVG files (one per PDF page); the `svg` field of the result is then the vector of
written paths. `:svg` converts the compiled PDF with [`compile_svg`](@ref);
`:svg_native` instead uses the native writer [`write_svg`](@ref), which translates
the drawing directly (labels typeset by Ipe).
"""
function export_figure(
    canvas::IpeCanvas,
    base_path::String;
    caption::String = "",
    label::String = replace(basename(base_path), "_" => ":"),
    outputs = (:ipe, :pdf, :tex),
)
    requested, svg_engine = _requested_outputs(outputs)
    ipe_path = base_path * ".ipe"
    pdf_path = base_path * ".pdf"
    tex_path = base_path * "_fig.tex"

    if :ipe in requested || :pdf in requested || :svg in requested
        save_ipe(canvas, ipe_path)
    end
    compiled = :pdf in requested ? compile_pdf(ipe_path, pdf_path) : true
    pdf_ready = compiled && :pdf in requested
    svg_paths =
        :svg in requested ?
        _export_svg(canvas, base_path, svg_engine, pdf_ready ? pdf_path : nothing) : nothing
    :tex in requested && save_figure_tex(
        tex_path;
        figure_name = basename(base_path),
        caption = caption,
        label = label,
    )
    if !compiled
        @warn "PDF compilation failed; preserving Ipe source" path=ipe_path
        throw(ErrorException("PDF output was requested, but Ipe compilation failed"))
    elseif !(:ipe in requested)
        rm(ipe_path; force = true)
    end

    return (
        ipe = :ipe in requested ? ipe_path : nothing,
        pdf = :pdf in requested ? pdf_path : nothing,
        tex = :tex in requested ? tex_path : nothing,
        svg = svg_paths,
    )
end

"""
    open_ipe(base_path; caption="", label="", preview=false, kwargs...) do canvas
        ...
    end

Convenient block syntax to construct, save, compile, and generate LaTeX fragments
in one go. With `preview=true`, open the retained `.ipe` source in Ipe.
"""
function open_ipe(
    f::Function,
    base_path::String;
    caption::String = "",
    label::String = "",
    outputs = (:ipe, :pdf, :tex),
    fit = nothing,
    margin::Real = 30.0,
    flip_y::Bool = false,
    preview::Bool = false,
    svg_engine::Symbol = :pdftocairo,
    kwargs...,
)
    requested = Set(Symbol.(outputs isa Symbol ? (outputs,) : outputs))
    preview &&
        !(:ipe in requested) &&
        throw(ArgumentError("preview=true requires :ipe in outputs"))
    clean_base = replace(base_path, r"(\.ipe|\.pdf|_fig\.tex)$" => "")
    canvas = IpeCanvas(; kwargs...)
    fit === nothing || fit!(canvas, fit; margin = margin, flip_y = flip_y)
    f(canvas)
    lbl = isempty(label) ? replace(basename(clean_base), "_" => ":") : label
    svg_engine in (:pdftocairo, :native) ||
        throw(ArgumentError("svg_engine must be :pdftocairo or :native"))
    if svg_engine == :native && :svg in requested
        outputs = Tuple(o == :svg ? :svg_native : o for o in requested)
    end
    artifacts =
        export_figure(canvas, clean_base; caption = caption, label = lbl, outputs = outputs)
    ipe_file = artifacts.ipe
    if preview && ipe_file !== nothing
        edit_ipe(ipe_file)
    end
    return artifacts
end

"""
    figure(f, path; keep_source=true, svg=false, source=:ipe, preview=false, kwargs...)

Generate a figure from geometry. A `.pdf` target is rendered through Ipe so that
geometry and LaTeX labels remain vector content. A `.svg` target is rendered
as one SVG per PDF page (see [`compile_svg`](@ref)). The editable
`.ipe` source is retained by default. `svg=true` adds SVG output to a `.pdf`
target, so one call writes the `.ipe`, `.pdf`, and `.svg` versions of the same
(possibly multi-page, see [`new_page!`](@ref)) figure. `svg_engine = :native`
writes the SVGs with the native writer instead of converting the PDF (see
[`export_figure`](@ref)).
Set `preview=true` to retain and open the editable source after generation.
"""
function figure(
    f::Function,
    path::String;
    keep_source::Bool = true,
    svg::Bool = false,
    source::Symbol = :ipe,
    preview::Bool = false,
    kwargs...,
)
    source == :ipe || throw(ArgumentError("the only supported figure source is :ipe"))
    base, extension = splitext(path)
    isempty(extension) && (base = path; extension = ".pdf")
    extension in (".pdf", ".ipe", ".svg") ||
        throw(ArgumentError("figure target must have extension .pdf, .ipe, or .svg"))
    keep = keep_source || preview || extension == ".ipe"
    outputs = Symbol[]
    keep && push!(outputs, :ipe)
    extension == ".pdf" && push!(outputs, :pdf)
    (svg || extension == ".svg") && push!(outputs, :svg)
    return open_ipe(f, base; outputs = Tuple(outputs), preview = preview, kwargs...)
end

"""
    edit_ipe(filename::String)

Launch the Ipe GUI editor on `filename` in the background.
"""
function edit_ipe(filename::String)
    if Sys.which("ipe") === nothing
        @warn "ipe executable not found in PATH. Please install Ipe 7."
        return nothing
    end
    run(`ipe $filename`, wait = false)
end
