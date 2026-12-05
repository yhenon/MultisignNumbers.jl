# MultisignNumbers.jl

A small Julia implementation of the concrete multisign algebra
in [Aliaga-Rojas et al., arXiv:2512.05421v3](https://arxiv.org/html/2512.05421v3)

Requires Julia 1.10 or later.

From this directory, start `julia --project=.`:

```julia
using MultisignNumbers

x = Multisign{3}(1, 3//1) # three signs; label 1; magnitude 3
z = Multisign(3, 2, 2//1) # runtime constructor
x + z                     # Multisign{3}(1, 1//1)
x * z                     # Multisign{3}(2, 6//1)
x / z                     # Multisign{3}(3, 3//2)
additive_inverses(x)      # labels 2 and 3, each with magnitude 3
```


## Equation solvers

The solvers return **all** solutions, rather than choosing an additive inverse:

| Call | Equation | Result |
| --- | --- | --- |
| `solve_add(u, v)` | `x + u == v` | Vector with one or `S-1` solutions |
| `solve_mul(a, b)` | `a * x == b` | Vector with zero or one solution, or `AllSolutions{S}()` |
| `solve_affine(a, u, v)` | `(a * x) + u == v` | Vector with zero, one, or `S-1` solutions, or `AllSolutions{S}()` |

```julia
u = Multisign{3}(1, 5)
v = Multisign{3}(1, 2)
solve_add(u, v) # labels 2 and 3, each with magnitude 3

roots = solve_affine(Multisign{3}(2, 2), u, v)
all(x -> (Multisign{3}(2, 2) * x) + u == v, roots) # true

solve_mul(zero(u), v)       # empty vector: no solutions
allroots = solve_mul(zero(u), zero(u)) # AllSolutions{3}()
u in allroots              # true
```

Notes:
- Finite results are sorted by sign label.
- `AllSolutions{S}()` is a symbolic
result with membership testing and is not iterable.
- The solution domain is not restricted to the coefficients' storage type.
Integer and rational magnitudes are promoted to `Rational{BigInt}` inside the
solvers, so `solve_mul(Multisign{3}(1, 3), Multisign{3}(1, 1))` returns magnitude
`1//3` exactly. 

## Example

The example in `examples/` demonstrates how one would solve `x+u=v`with a multisign number:

```julia
u = Multisign{3}(1, 5)
v = Multisign{3}(1, 2)
roots = solve_add(u, v)

plot = visualize([u, v, roots...];
    labels=["u", "v", "root 1", "root 2"],
    title="Solutions of x + u = v")
display(plot) # inline in Julia frontends supporting SVG, such as notebooks
saveviz("addition.svg", plot) # view in a browser; overwrites an existing file

visualize(u)     # one element
visualize(roots) # all finite solutions
```
With S=3, we get two roots:
![Three-sign diagram showing u at magnitude 5 and v at magnitude 2 on sign 1, with the two solutions at magnitude 3 on signs 2 and 3.](examples/addition.svg)

The two roots lie on distinct signs: either one added to `u` gives `v`.

Run `julia --project=. examples/visualize.jl` to generate this example SVG.


### Why this is not a subtype of Number

Julia allows custom `Number` subtypes and does not enforce associativity.
Nevertheless, opting into broad numeric dispatch would suggest compatibility
with algorithms this algebra cannot generally support. As such, we deliberately inherit
from `Any`, and implement binary `+`, `*`, `/`, `inv`, `abs`, equality, hashing,
`zero`, `one`, and scalar broadcasting explicitly.

For more than two signs, addition is nonassociative:

```julia
a, b, c = [Multisign{3}(d, 1) for d in 1:3]
(a + b) + c == c # true
a + (b + c) == a # true
foldl(+, [a, b, c]) == c # explicitly left-associated
foldr(+, [a, b, c]) == a # explicitly right-associated
```

Avoid `sum` and `reduce(+, ...)`: Julia does not guarantee their grouping.
Remaining outside `Number` does not prevent generic functions from accepting
these objects.