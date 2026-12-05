using Test, MultisignNumbers

@testset "Construction and boundaries" begin
    @test !(Multisign{3,Int} <: Number)
    @test Multisign(3, 2, 0) === Multisign{3}(0, 0)
    @test signlabel(Multisign{3}(1, -0.0)) == 0
    @test nsigns(Multisign{4}(2, 3)) == 4
    @test_throws ArgumentError Multisign{1}(1, 2)
    @test_throws ArgumentError Multisign{3}(4, 2)
    @test_throws ArgumentError Multisign{3}(0, 2)
    for m in (-1, Inf, NaN)
        @test_throws DomainError Multisign{3}(1, m)
    end
    @test_throws MethodError Multisign{3}(1, 1) + Multisign{4}(1, 1)
    @test_throws MethodError -Multisign{3}(1, 1)
    @test_throws DomainError inv(Multisign{3}(0, 0))
    @test_throws DomainError Multisign{3}(1, 1) / Multisign{3}(0, 0)
    @test length(Set([Multisign{3}(1, 2), Multisign{3}(1, 2.0)])) == 1
    @test Multisign{3}(1, 2) .+ [Multisign{3}(2, 1)] == [Multisign{3}(1, 1)]
end

@testset "Paper examples and grouping" begin
    a, b, c = [Multisign{3}(d, 1) for d in 1:3]
    @test (a + b) + c == c
    @test a + (b + c) == a
    @test foldl(+, [a, b, c]) == c
    @test foldr(+, [a, b, c]) == a
    @test Multisign{3}(1, 3) + Multisign{3}(2, 2) == a
    @test Multisign{3}(1, 2) + Multisign{3}(1, 3) == Multisign{3}(1, 5)
    @test magnitude(a + Multisign{3}(1, 0.5)) === 1.5
end

@testset "Exact algebraic laws" begin
    for s in 2:5
        xs = [Multisign(s, d, m//1) for d in 1:s for m in 0:2]
        for x in xs
            @test x + zero(x) == x
            @test x * one(x) == x
            @test length(additive_inverses(x)) == (iszero(x) ? 1 : s-1)
            @test all(y -> iszero(x + y) && iszero(y + x), additive_inverses(x))
            if !iszero(x)
                @test x * inv(x) == one(x)
                @test x / x == one(x)
            end
        end
        for x in xs, y in xs, z in xs
            @test x + y == y + x
            @test x * y == y * x
            @test (x * y) * z == x * (y * z)
            @test x * (y + z) == (x * y) + (x * z)
            if length(Set(signlabel(t) for t in (x,y,z) if !iszero(t))) <= 2
                @test (x + y) + z == x + (y + z)
            end
        end
    end
end

@testset "Solver examples and result contract" begin
    u, v = Multisign{4}(1, 5), Multisign{4}(1, 2)
    @test solve_add(u, v) == [Multisign{4}(d, 3) for d in 2:4]
    @test solve_add(u, Multisign{4}(2, 2)) == [Multisign{4}(2, 7)]
    @test solve_add(u, zero(u)) == additive_inverses(u)
    @test solve_add(u, u) == [zero(u)]
    @test solve_add(zero(u), v) == [v]
    @test solve_mul(Multisign{4}(2, 3), Multisign{4}(1, 1)) ==
        [Multisign{4}(4, 1//3)]
    @test magnitude(only(solve_mul(u, v))) isa Rational{BigInt}
    @test magnitude(only(solve_add(u, Multisign{4}(2, typemax(Int))))) ==
        big(typemax(Int)) + 5
    @test solve_mul(zero(u), zero(u)) isa AllSolutions{4}
    @test isempty(solve_mul(zero(u), v))
    @test solve_affine(zero(u), u, u) isa AllSolutions{4}
    @test isempty(solve_affine(zero(u), u, v))
    @test u in AllSolutions{4}()
    @test !(Multisign{3}(1, 5) in AllSolutions{4}())
    @test !(3 in AllSolutions{4}())
    @test_throws ArgumentError AllSolutions{1}()
    @test_throws MethodError solve_add(u, Multisign{3}(1, 1))
    @test_throws MethodError solve_mul(u, Multisign{3}(1, 1))
    @test_throws MethodError solve_affine(u, v, Multisign{3}(1, 1))
    @test solve_add(Multisign{3}(1, 0.5), Multisign{3}(2, 1)) == [Multisign{3}(2, 1.5)]
    @test solve_mul(Multisign{3}(2, 2.0), Multisign{3}(1, 1//1)) == [Multisign{3}(3, 0.5)]
    @test magnitude(only(solve_mul(Multisign{3}(2, big"2.0"), Multisign{3}(1, 1)))) isa BigFloat
end

@testset "Solver soundness and completeness" begin
    for s in 2:4
        coeffs = unique([Multisign(s, d, big(m)//1) for d in 1:s for m in 0:2])
        # Every possible finite root for these coefficients has magnitude at
        # most 4, and is an integer or half-integer, so this grid is exhaustive.
        candidates = unique([Multisign(s, d, big(m)//2) for d in 1:s for m in 0:8])
        for u in coeffs, v in coeffs
            roots = solve_add(u, v)
            @test all(x -> x + u == v, roots)
            @test length(roots) == length(Set(roots))
            @test length(roots) in (1, s-1)
            for x in candidates
                @test (x in roots) == (x + u == v)
            end
        end
        for a in coeffs, b in coeffs
            roots = solve_mul(a, b)
            if roots isa AbstractVector
                @test all(x -> a * x == b, roots)
            end
            for x in candidates
                @test (x in roots) == (a * x == b)
            end
        end
        for a in coeffs, u in coeffs, v in coeffs
            roots = solve_affine(a, u, v)
            if roots isa AbstractVector
                @test all(x -> (a * x) + u == v, roots)
                @test issorted(signlabel.(roots))
                @test length(roots) == length(Set(roots))
            end
            for x in candidates
                @test (x in roots) == ((a * x) + u == v)
            end
        end
    end
end

@testset "Visualization" begin
    a, b = Multisign{2}(1, 2), Multisign{2}(2, 1)
    p = visualize([a, b]; labels=["a < b & \"quoted\"", "b"], title="A & B")
    svg = repr(MIME"image/svg+xml"(), p)
    @test p isa MultisignPlot
    @test occursin("A &amp; B", svg)
    @test occursin("a &lt; b &amp; &quot;quoted&quot;", svg)
    # Two signs form opposite rays; distances use a common scale.
    @test MultisignNumbers._viz_position(a, 2) == (250.0, 115.0)
    @test MultisignNumbers._viz_position(b, 2) == (250.0, 370.0)
    @test MultisignNumbers._viz_position(zero(a), 2) == (250.0, 285.0)
    @test MultisignNumbers._viz_position(a, 4) == (250.0, 200.0)
    @test occursin("No elements", repr(MIME"image/svg+xml"(), visualize(typeof(a)[])))
    @test occursin("Outer ring: 1", repr(MIME"image/svg+xml"(), visualize(zero(a))))
    @test_throws ArgumentError visualize([a]; labels=[])
    for limit in (0, -1, Inf, NaN, 1)
        @test_throws ArgumentError visualize(a; max_magnitude=limit)
    end
    # Normalization must happen before conversion to machine floats.
    huge = Multisign{2}(1, big(10)^1000)
    @test MultisignNumbers._viz_position(huge, huge.mag) == (250.0, 115.0)
    tiny = Multisign{2}(1, 1//big(10)^1000)
    @test MultisignNumbers._viz_position(tiny, tiny.mag) == (250.0, 115.0)
    @test occursin(">1, 2</text>", repr(MIME"image/svg+xml"(), visualize([a, a])))
    roots = solve_add(Multisign{4}(1, 5), Multisign{4}(1, 2))
    @test visualize(roots) isa MultisignPlot
    @test visualize(solve_mul(zero(a), a)) isa MultisignPlot
    mktempdir() do dir
        path = joinpath(dir, "plot.svg")
        @test saveviz(path, p) == path
        @test read(path, String) == svg
    end
end
