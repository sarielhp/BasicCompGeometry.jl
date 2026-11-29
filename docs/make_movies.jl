# Regenerate the animated SVGs shown in the documentation (docs/figs/*_movie.svg).
# They are committed, like the other figures in docs/figs, so the docs build needs
# no Ipe or LaTeX. Run from the repository root:
#
#   julia --project=examples docs/make_movies.jl
#
# Needs Ipe (ipetoipe), LaTeX, and Poppler (pdftocairo) for the staircase labels.

using Random
include(joinpath(@__DIR__, "..", "examples", "bisectory", "polar_bisectory.jl"))
using BasicCompGeometry.IpeDraw

const FIGS = joinpath(@__DIR__, "figs")

# The guide's example (docs/src/figures.md, "Movies"): a mark orbiting a circle.
movie(joinpath(FIGS, "orbit_movie.svg"); fps = 10, width = 160, height = 160) do fig
    fit!(fig, BBox(point(-1.0, -1.0), point(1.0, 1.0)); margin = 10)
    for k in 0:39
        k > 0 && new_frame!(fig)
        draw!(fig, Circle(point(0.0, 0.0), 1.0); stroke = :gray)
        mark!(fig, point(cospi(k / 20), sinpi(k / 20)))
        caption!(fig, "step $k")
    end
end

# The polar bisectory example's page 14, as x_1 sweeps [0, 2pi) in 48 steps.
Random.seed!(3)
ps = PntSeq([
    (point(0.1, 0.0) + 0.5 * sqrt(rand()) * point(cospi(2t), sinpi(2t))) * 1.6 for
    t in rand(20)
])
generate_staircase_movie("docs_staircase", ps, :staircase; num_frames = 48)
cp(
    example_output("docs_staircase") * ".svg",
    joinpath(FIGS, "staircase_movie.svg");
    force = true,
)
println("Wrote docs/figs/orbit_movie.svg and docs/figs/staircase_movie.svg")
