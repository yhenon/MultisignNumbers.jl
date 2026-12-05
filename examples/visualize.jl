using MultisignNumbers

# Solve x + u = v, then display u, v, and every root together.
u = Multisign{3}(1, 5)
v = Multisign{3}(1, 2)
roots = solve_add(u, v)
plot = visualize([u, v, roots...];
    labels=["u", "v", ["root $i" for i in eachindex(roots)]...],
    title="Solutions of x + u = v")
display(plot)
saveviz(joinpath(@__DIR__, "addition.svg"), plot)
