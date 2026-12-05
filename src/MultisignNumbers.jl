module MultisignNumbers

export Multisign, nsigns, signlabel, magnitude, additive_inverses
export solve_add, solve_mul, solve_affine, AllSolutions
export visualize, saveviz, MultisignPlot

"""
    Multisign{S}(label, magnitude)
    Multisign(S, label, magnitude)

A multisign element with `S ≥ 2` nonzero signs. Labels are `1:S`;
label `0` is reserved for zero. Magnitudes must be finite nonnegative reals.
Every zero magnitude is canonicalized to label 0. No implicit real embedding,
subtraction, or unary negation is provided. Addition is nonassociative for S > 2.
Use Rational or BigInt magnitudes when exact arithmetic is required.
"""
struct Multisign{S,T<:Real}
    label::Int
    mag::T
    function Multisign{S,T}(label::Integer, mag::Real) where {S,T<:Real}
        S isa Int && S >= 2 || throw(ArgumentError("number of signs must be an Int ≥ 2"))
        0 <= label <= S || throw(ArgumentError("sign label must lie in 0:S"))
        isfinite(mag) && mag >= 0 || throw(DomainError(mag, "magnitude must be finite and nonnegative"))
        m = convert(T, mag)
        isfinite(m) && m >= 0 || throw(DomainError(m, "converted magnitude must be finite and nonnegative"))
        iszero(m) && !iszero(mag) && throw(ArgumentError("conversion loses a nonzero magnitude"))
        label == 0 && !iszero(m) && throw(ArgumentError("label 0 requires zero magnitude"))
        new{S,T}(iszero(m) ? 0 : Int(label), iszero(m) ? zero(T) : m)
    end
end

Multisign{S}(d::Integer, m::T) where {S,T<:Real} = Multisign{S,T}(d, m)
Multisign(s::Int, d::Integer, m::Real) = Multisign{s}(d, m)
nsigns(::Multisign{S}) where S = S
signlabel(x::Multisign) = x.label
magnitude(x::Multisign) = x.mag
Base.abs(x::Multisign) = magnitude(x)
Base.iszero(x::Multisign) = iszero(x.mag)
Base.zero(::Type{Multisign{S,T}}) where {S,T} = Multisign{S,T}(0, zero(T))
Base.zero(x::Multisign) = zero(typeof(x))
Base.one(::Type{Multisign{S,T}}) where {S,T} = Multisign{S,T}(1, one(T))
Base.one(x::Multisign) = one(typeof(x))
Base.isone(x::Multisign) = x.label == 1 && isone(x.mag)
Base.broadcastable(x::Multisign) = Ref(x)

Base.:(==)(x::Multisign{S}, y::Multisign{R}) where {S,R} =
    S == R && x.label == y.label && x.mag == y.mag
Base.isequal(x::Multisign{S}, y::Multisign{R}) where {S,R} =
    S == R && x.label == y.label && isequal(x.mag, y.mag)
Base.hash(x::Multisign{S}, h::UInt) where S = hash((S, x.label, x.mag), h)
Base.show(io::IO, x::Multisign{S}) where S =
    print(io, "Multisign{", S, "}(", x.label, ", ", repr(x.mag), ")")

function Base.:+(x::Multisign{S}, y::Multisign{S}) where S
    a, b = promote(x.mag, y.mag)
    if x.label == y.label
        Multisign{S}(x.label, a + b)
    elseif a > b
        Multisign{S}(x.label, a - b)
    elseif b > a
        Multisign{S}(y.label, b - a)
    else
        Multisign{S}(0, zero(a))
    end
end

# Use BigInt for label arithmetic so even large sign counts cannot overflow.
function Base.:*(x::Multisign{S}, y::Multisign{S}) where S
    m = x.mag * y.mag
    d = iszero(x) || iszero(y) ? 0 : Int(mod(big(x.label) + y.label - 2, S)) + 1
    Multisign{S}(d, m)
end

function Base.inv(x::Multisign{S}) where S
    iszero(x) && throw(DomainError(x, "zero has no multiplicative inverse"))
    Multisign{S}(mod(1 - x.label, S) + 1, inv(x.mag))
end

function Base.:/(x::Multisign{S}, y::Multisign{S}) where S
    iszero(y) && throw(DomainError(y, "division by zero"))
    d = iszero(x) ? 0 : Int(mod(big(x.label) - y.label, S)) + 1
    Multisign{S}(d, x.mag / y.mag)
end

"""
    additive_inverses(x)

All elements y with x + y == zero(x). Zero has only itself as an inverse;
a nonzero element has S-1 inverses, in ascending sign-label order.
"""
additive_inverses(x::Multisign{S}) where S = iszero(x) ? [zero(x)] :
    [Multisign{S}(d, x.mag) for d in 1:S if d != x.label]


include("solvers.jl")
include("visualization.jl")

end
