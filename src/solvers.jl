"""
    AllSolutions{S}()

Every multisign element with S signs is a solution. This symbolic result
supports membership (`x in result`), but cannot be enumerated. The magnitude
domain is not restricted to the storage type of the equation's coefficients.
"""
struct AllSolutions{S}
    function AllSolutions{S}() where S
        S isa Int && S >= 2 || throw(ArgumentError("number of signs must be an Int ≥ 2"))
        new{S}()
    end
end
Base.in(::Any, ::AllSolutions) = false
Base.in(::Multisign{S}, ::AllSolutions{R}) where {S,R} = S == R

# Solve over the rational field for exact inputs, even when coefficients were
# stored as integers. BigInt avoids fixed-width overflow in solver arithmetic.
_solver_magnitude(m::Union{Integer,Rational}) = Rational{BigInt}(m)
_solver_magnitude(m::Real) = m
function _solver_inputs(xs::Vararg{Multisign{S},N}) where {S,N}
    mags = promote(map(x -> _solver_magnitude(x.mag), xs)...)
    map((x, m) -> Multisign{S}(x.label, m), xs, mags)
end

# Proposition 3.39: solve by cases, without selecting an additive inverse.
function _solve_add(u::Multisign{S}, v::Multisign{S}) where S
    iszero(u) && return [v]
    iszero(v) && return additive_inverses(u)
    if u.label != v.label
        return [Multisign{S}(v.label, u.mag + v.mag)]
    elseif v.mag > u.mag
        return [Multisign{S}(u.label, v.mag - u.mag)]
    elseif v.mag == u.mag
        return [zero(u)]
    else
        return [Multisign{S}(d, u.mag - v.mag) for d in 1:S if d != u.label]
    end
end

"""
    solve_add(u, v)

Return all solutions of `x + u == v` (equivalently `u + x == v`) as a vector
in ascending sign-label order. There are either one or S-1 solutions.
Integer/rational inputs are promoted to Rational{BigInt}; other real inputs
use magnitude promotion and may give approximate solutions. All inputs must
have the same sign count. No tolerance-based cancellation is applied.
"""
solve_add(u::Multisign{S}, v::Multisign{S}) where S = _solve_add(_solver_inputs(u, v)...)

function _solve_mul(a::Multisign{S}, b::Multisign{S}) where S
    if iszero(a)
        return iszero(b) ? AllSolutions{S}() : typeof(b)[]
    end
    [b / a]
end

"""
    solve_mul(a, b)

Solve `a * x == b`. Return a singleton vector when a is nonzero, an empty
vector when a is zero and b is nonzero, or AllSolutions{S}() when both are
zero. Integer/rational inputs are solved over Rational{BigInt}, not restricted
to integer solutions. Floating-point results are approximate.
"""
solve_mul(a::Multisign{S}, b::Multisign{S}) where S = _solve_mul(_solver_inputs(a, b)...)

"""
    solve_affine(a, u, v)

Solve the explicitly grouped equation `(a * x) + u == v`. For nonzero a,
solve `y + u == v` and divide each y by a. For zero a, return AllSolutions{S}()
if u == v, otherwise an empty vector. Finite solutions are ordered by sign
label. Numeric promotion follows solve_add and solve_mul.

This does not solve equations containing multiple occurrences of x or
arbitrarily parenthesized sums.
"""
function solve_affine(a::Multisign{S}, u::Multisign{S}, v::Multisign{S}) where S
    a, u, v = _solver_inputs(a, u, v)
    if iszero(a)
        return u == v ? AllSolutions{S}() : typeof(v)[]
    end
    sort!([y / a for y in _solve_add(u, v)]; by=signlabel)
end
