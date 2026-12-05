"""
    MultisignPlot

An SVG visualization returned by [`visualize`](@ref). Displays inline in Julia
frontends supporting `image/svg+xml`; use [`saveviz`](@ref) to write an SVG file.
"""
struct MultisignPlot
    svg::String
end
Base.show(io::IO, ::MIME"image/svg+xml", p::MultisignPlot) = print(io, p.svg)
Base.show(io::IO, p::MultisignPlot) = print(io, "MultisignPlot (SVG; use display or saveviz)")

_svg_escape(s) = replace(string(s), '&' => "&amp;", '<' => "&lt;", '>' => "&gt;",
                         '"' => "&quot;", '\'' => "&apos;")
_svg_num(x) = string(round(x; digits=3))
_svg_short(s, n=64) = length(s) > n ? first(s, n-1) * "…" : s
const _SIGN_COLORS = ("#2563eb", "#b45309", "#047857", "#9333ea", "#be123c", "#0e7490")
_sign_color(d) = d == 0 ? "#475569" : _SIGN_COLORS[mod1(d, length(_SIGN_COLORS))]

# Normalize before converting to Float64 so even very large/small exact
# magnitudes can be plotted without overflowing their coordinates.
function _viz_position(x::Multisign{S}, limit) where S
    iszero(x) && return (250.0, 285.0)
    r = 170 * Float64(BigFloat(x.mag) / BigFloat(limit))
    theta = 2pi * ((x.label - 1) / S) - pi/2
    (250 + r * cos(theta), 285 + r * sin(theta))
end

"""
    visualize(x; kwargs...)
    visualize(xs::AbstractVector{<:Multisign{S}};
              labels=nothing, title="Multisign numbers", max_magnitude=nothing)

Plot one element or a finite vector on S rays. Sign 1 points upward; remaining
signs follow clockwise. Distance from the shared origin represents magnitude.
The radial limit defaults to the largest magnitude (or 1 for zero/empty input).
A supplied max_magnitude must be finite, positive, and contain every point.

Optional labels supply one name per input. Numbered marks match the legend;
coincident identical elements share a mark. Hover titles retain full labels
and exact magnitudes. Empty typed vectors (including empty solver results)
show an empty diagram. Inputs must share a sign count. Best for small S.

This is a categorical ray embedding, not a complex plane or vector-addition
construction: angles and cross-ray Euclidean distances have no algebraic
meaning. Coordinates are approximate; legend magnitudes retain their values.
No plotting dependency is needed.
"""
function visualize(xs::AbstractVector{<:Multisign{S}};
                   labels=nothing, title="Multisign numbers", max_magnitude=nothing) where S
    names = labels === nothing ? ["x$i" for i in 1:length(xs)] : string.(collect(labels))
    length(names) == length(xs) || throw(ArgumentError("provide one label per element"))
    peak = isempty(xs) ? 0 : maximum(magnitude, xs)
    limit = max_magnitude === nothing ? (iszero(peak) ? 1 : peak) : max_magnitude
    limit isa Real && isfinite(limit) && limit > 0 ||
        throw(ArgumentError("max_magnitude must be a finite positive real"))
    limit >= peak || throw(ArgumentError("max_magnitude must contain every point"))
    height = max(560, 150 + 52length(xs))
    io = IOBuffer()
    print(io, """<svg xmlns="http://www.w3.org/2000/svg" width="900" height="$height" viewBox="0 0 900 $height" role="img">
    <title>""", _svg_escape(title), """</title>
    <rect width="900" height="$height" rx="12" fill="#ffffff"/>
    <g font-family="system-ui, sans-serif" font-size="14" fill="#172033">
    <text x="32" y="38" font-size="22" font-weight="500">""", _svg_escape(_svg_short(string(title), 70)), """</text>
    """)
    for fraction in (0.25, 0.5, 0.75, 1.0)
        print(io, "<circle cx=\"250\" cy=\"285\" r=\"", 170fraction,
              "\" fill=\"none\" stroke=\"#e2e8f0\"/>")
    end
    for d in 1:S
        theta = 2pi * ((d-1)/S) - pi/2
        dx, dy = cos(theta), sin(theta)
        print(io, "<line x1=\"250\" y1=\"285\" x2=\"", _svg_num(250+170dx),
              "\" y2=\"", _svg_num(285+170dy), "\" stroke=\"#94a3b8\"/>")
        print(io, "<text x=\"", _svg_num(250+200dx), "\" y=\"", _svg_num(290+200dy),
              "\" text-anchor=\"middle\">sign ", d, "</text>")
    end
    print(io, "<circle cx=\"250\" cy=\"285\" r=\"3\" fill=\"#475569\"/>",
          "<text x=\"236\" y=\"306\">0</text>",
          "<text x=\"32\" y=\"522\" fill=\"#475569\"><title>", _svg_escape(limit),
          "</title>Outer ring: ", _svg_escape(_svg_short(string(limit), 48)), "</text>")
    if isempty(xs)
        print(io, "<text x=\"530\" y=\"135\">No elements</text>")
    end
    groups = Dict{Tuple{Int,Real},Vector{Int}}()
    for (i, x) in enumerate(xs)
        push!(get!(groups, (x.label, x.mag), Int[]), i)
        y = 130 + 52(i-1)
        detail = "$(names[i]): sign $(x.label), magnitude $(x.mag)"
        print(io, "<g><title>", _svg_escape(detail), "</title>",
              "<circle cx=\"542\" cy=\"", y-5, "\" r=\"6\" fill=\"", _sign_color(x.label), "\"/>",
              "<text x=\"560\" y=\"", y, "\">", i, ". ", _svg_escape(_svg_short(names[i], 32)), "</text>",
              "<text x=\"560\" y=\"", y+21, "\" fill=\"#475569\">sign ", x.label,
              " · magnitude ", _svg_escape(_svg_short(string(x.mag), 26)), "</text></g>")
    end
    # Stable input order makes the generated file reproducible.
    for indices in sort!(collect(values(groups)); by=first)
        x = xs[firstindex(xs) + first(indices) - 1]
        px, py = _viz_position(x, limit)
        detail = join(["$(names[i]): sign $(x.label), magnitude $(x.mag)" for i in indices], "; ")
        print(io, "<g><title>", _svg_escape(detail), "</title><circle cx=\"", _svg_num(px),
              "\" cy=\"", _svg_num(py), "\" r=\"7\" fill=\"", _sign_color(x.label),
              "\" stroke=\"#ffffff\" stroke-width=\"2\"/>",
              "<text x=\"", _svg_num(px+11), "\" y=\"", _svg_num(py-10), "\">",
              _svg_escape(_svg_short(join(indices, ", "), 20)), "</text></g>")
    end
    print(io, "</g></svg>")
    MultisignPlot(String(take!(io)))
end

visualize(x::Multisign; kwargs...) = visualize([x]; kwargs...)

"""
    saveviz(path, plot::MultisignPlot)

Write an SVG plot to path and return the path. Existing files are overwritten.
Example: `saveviz("roots.svg", visualize(solve_add(u, v)))`.
"""
function saveviz(path::AbstractString, plot::MultisignPlot)
    open(path, "w") do io
        show(io, MIME"image/svg+xml"(), plot)
    end
    path
end
