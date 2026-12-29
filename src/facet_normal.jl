### FACET NORMAL ###

"""
    FacetNormal(Γ::BoundaryPiece)

The outward unit normal of the boundary piece `Γ`, as an operator that gives its components.
`FacetNormal(Γ)(d)` is the symbolic term for component `d`, printed `n_<name>(d)`, where `d`
is a position in `indvars(v)`, the spatial independent variables of the system in their
declared order, as for the gradient slots of the strong-form analysis. Use
[`normal`](@ref PDEBase.normal)`(Γ)` to get all components as a vector.

A component is an opaque real scalar for Symbolics: `isequal` and `hash` compare the pieces,
it carries no derivative and counts as order 0. Do not differentiate it: Symbolics evaluates
`Differential(x)(n_Γ(1))` to `0`, so PDEBase rejects it in boundary conditions.

In a boundary condition on `Γ` each component becomes the normal slot `N[d]` of the
strong-form analysis, or the numeric `±1` or `0` when `Γ` is a face of a box. A Cartesian
derivative of a trace on a piece, such as `Dx(E(t, Γ))`, is admitted only in a condition that
also contains a facet normal of that piece.

# Fields
- `piece`: The boundary piece whose outward normal this is.
"""
struct FacetNormal <: SymbolicUtils.Operator
    piece::BoundaryPiece
end

function (n::FacetNormal)(d::Integer)
    dim = DomainSets.dimension(parent(n.piece))
    1 <= d <= dim || throw(
        ArgumentError(
            "component $(d) of the normal of $(n.piece), which is a piece of a $(dim)-dimensional domain; " *
                "valid components are 1:$(dim)"
        )
    )
    return Num(SymbolicUtils.term(n, Int(d); type = Real))
end
SymbolicUtils.isbinop(::FacetNormal) = false

Base.:(==)(a::FacetNormal, b::FacetNormal) = isequal(a, b)
Base.isequal(a::FacetNormal, b::FacetNormal) = isequal(a.piece, b.piece)
Base.hash(a::FacetNormal, h::UInt) = hash(a.piece, hash(FacetNormal, h))
Base.show(io::IO, n::FacetNormal) = print(io, "n_", n.piece.name)

"The component index `d` of the facet-normal term `ex`."
_normal_component(ex) = Int(unwrap_const(only(arguments(unwrap(ex)))))

_is_facet_normal(ex) = iscall(ex) && operation(ex) isa FacetNormal

"Does `ex` hold a facet normal anywhere? With `piece`, one of that piece only."
function _has_facet_normal(ex, test = _ -> true)
    ex = safe_unwrap(ex)
    iscall(ex) || return false
    _is_facet_normal(ex) && test(operation(ex).piece) && return true
    operation(ex) isa Differential && _has_facet_normal(operation(ex).x, test) && return true
    return any(a -> _has_facet_normal(a, test), arguments(ex))
end

"Reject a `Differential` node `ex` whose operand holds a facet normal: the normal is not a field to differentiate."
function _check_normal_not_differentiated(ex)
    _has_facet_normal(ex) && error(
        "derivative of an expression containing the facet normal is not supported in a boundary condition: $(Symbolics.wrap(ex))"
    )
    return nothing
end

"""
Throw if a condition that held a facet normal has no derivative left in its residual, unless the
residual is identically zero there (a zero natural condition, as `x * n[1] * Dx(u) ~ 0` at `x = 0`).
"""
function _check_normal_has_derivative(had_normal, has_derivative, residual_zero, label)
    had_normal && !has_derivative && !residual_zero && _normal_without_derivative_error(label)
    return nothing
end

"The error for a facet normal in a gradient-free (essential) condition `label`."
_normal_without_derivative_error(label) = error(
    "the condition $label contains the facet normal but no derivative of a trace; the normal can appear only in a natural or Robin-type condition"
)

"The facet-normal terms in `ex`."
function _normal_terms!(terms, ex)
    ex = safe_unwrap(ex)
    iscall(ex) || return terms
    _is_facet_normal(ex) && push!(terms, ex)
    operation(ex) isa Differential && _normal_terms!(terms, operation(ex).x)
    foreach(a -> _normal_terms!(terms, a), arguments(ex))
    return terms
end

# `ex` with its derivatives evaluated, before the face values make an operand a constant. Every dependent variable of
# `v` gets its declared variables first, so that the derivative of a trace stays and one trace has one spelling, and
# mixed partials get one order.
function _evaluate_derivatives(v, ex)
    rules = filter!(rule -> !_is_facet_normal(first(rule)), _box_rules!(Dict{Any, Any}(), v, ex; declared = true))
    evaluated = Symbolics.expand_derivatives(Num(substitute_traces(ex, rules)))
    partials = Dict{Any, Any}(node => _canonical_derivative(v, node) for node in _spatial_derivatives!(Any[], evaluated, v))
    return safe_unwrap(substitute_traces(evaluated, partials))
end

# Throw an `ArgumentError` if a side of the condition `label`, or a term of one, is the literal `Inf` or `NaN`. A
# literal inside a function, as in `clamp(y, 0, Inf)`, is no data.
function _check_literal_data(sides, label)
    for side in map(safe_unwrap, sides)
        terms = iscall(side) && operation(side) === (+) ? arguments(side) : (side,)
        for value in map(unwrap_const, terms)
            value isa Number && !isfinite(value) &&
                throw(ArgumentError("the condition $label has the data $value, which is not finite"))
        end
    end
    return nothing
end

# The number `ex` takes when the symbols in `rules` get their values, or `nothing` if it also holds other
# symbols. Evaluated bottom-up on the written tree, so no simplification can cancel a pole first.
function _numeric_value(ex, rules)
    ex = safe_unwrap(ex)
    haskey(rules, ex) && return rules[ex]
    c = unwrap_const(ex)
    c isa Number && return c
    iscall(ex) && !(operation(ex) isa Differential) || return nothing
    values = map(a -> _numeric_value(a, rules), arguments(ex))
    operation(ex) === (*) && any(v -> v isa Number && iszero(v), values) && return 0
    any(isnothing, values) && return nothing
    return try
        operation(ex)(values...)
    catch e
        e isa MethodError && return nothing
        e isa Union{DomainError, DivideError, ArgumentError} || rethrow()
        NaN
    end
end

"""
Throw an `ArgumentError` if a written side of the condition `label` divides by zero, or is not finite, once
`rules` (the numeric facet normal and the face coordinate) give values to its symbols. Each side is checked on
its own and as written, so a pole cannot cancel against the other side or against itself (`x / (x + n[2])`).
Derivatives are evaluated first, with the variables of `v`.
"""
function _check_sides_finite(v, sides, rules, label)
    undefined(why) = throw(ArgumentError("the condition $label is undefined on this face: $why"))
    function vanishes(den)
        den = _evaluate_derivatives(v, den)
        value = _numeric_value(den, rules)
        value isa Number && return iszero(value)
        # zero for every value of the other symbols, as `y * n[1] + y` on a lower face
        return isequal(Symbolics.simplify(Symbolics.expand(Symbolics.substitute(Num(den), rules))), 0)
    end
    function walk(ex)
        ex = safe_unwrap(ex)
        iscall(ex) || return nothing
        op, args = operation(ex), arguments(ex)
        den = op === (/) ? args[2] :
            op === (^) && (e = unwrap_const(safe_unwrap(args[2]))) isa Real && e < 0 ? args[1] : nothing
        den !== nothing && vanishes(den) && undefined("it divides by $(Symbolics.wrap(den)), which is zero there")
        evaluated = _evaluate_derivatives(v, ex)
        value = _numeric_value(evaluated, rules)
        value isa Number && !isfinite(value) && undefined("$(Symbolics.wrap(ex)) is $value there")
        # the poles of a derivative of data are those of its value
        op isa Differential && !(iscall(evaluated) && operation(evaluated) isa Differential) && return walk(evaluated)
        if op === ifelse && (selected = _numeric_value(args[1], rules)) isa Bool
            return foreach(walk, (args[1], selected ? args[2] : args[3]))
        end
        return foreach(walk, args)
    end
    foreach(walk, map(unwrap, sides))
    return nothing
end

# The ends `lo` and `hi` of the real domain of a function, and whether they are open: `log(0)` is not finite.
const _REAL_DOMAINS = Dict{Any, Tuple{Int, Union{Int, Nothing}, Bool}}(
    sqrt => (0, nothing, false), log => (0, nothing, true), log2 => (0, nothing, true), log10 => (0, nothing, true),
    log1p => (-1, nothing, true), acosh => (1, nothing, false), asin => (-1, 1, false), acos => (-1, 1, false),
    atanh => (-1, 1, true),
)

function _constants!(constants, ex)
    ex = safe_unwrap(ex)
    c = unwrap_const(ex)
    c isa Number && return push!(constants, c)
    iscall(ex) && foreach(a -> _constants!(constants, a), arguments(ex))
    return constants
end

# `c` as an exact number, or `nothing` if it may be a rounded one: a machine float counts only as a small integer.
_exact_constant(c) = nothing
_exact_constant(c::Integer) = BigInt(c)
_exact_constant(c::Rational) = iszero(denominator(c)) ? nothing : Rational{BigInt}(c)
_exact_constant(c::Union{Float16, Float32, Float64}) =
    isinteger(c) && abs(c) < maxintfloat(typeof(c)) ? BigInt(c) : nothing

# The operations `_normal_lower_bound` reads. Any other could decide on a rounded value once face values go in.
const _BOUND_OPERATIONS = (+, *, /, ^, abs, exp, log)

# The operations the data-domain check looks through: each is defined only where all its arguments are. Any other,
# as a derivative or an integral, can be defined where its argument is not.
const _STRICT_OPERATIONS = (
    +, -, *, /, ^, <, <=, >, >=, ==, !=, !, &, |, abs, sign, min, max, sqrt, cbrt, exp, exp2, exp10, expm1,
    log, log2, log10, log1p, sin, cos, tan, asin, acos, atan, sinh, cosh, tanh, asinh, acosh, atanh,
)

# The largest power an exact proof takes, nested powers multiplied: exact powers grow with their exponent.
const _MAX_PROOF_EXPONENT = 64

# `ex` with every constant exact, to be done before any arithmetic on it. Throws if that cannot be done, or if `ex`
# raises to a higher power than `_MAX_PROOF_EXPONENT`; `degree` is that of the powers around `ex`.
function _exact(ex, degree = 1)
    ex = safe_unwrap(ex)
    c = unwrap_const(ex)
    c isa Number && return something(_exact_constant(c))
    iscall(ex) && !_is_facet_normal(ex) && operation(ex) !== getindex || return ex
    operation(ex) in _BOUND_OPERATIONS || throw(ArgumentError("no exact bound for $(operation(ex))"))
    op, args = operation(ex), arguments(ex)
    inner_degree = degree
    if op === (^)
        e = unwrap_const(safe_unwrap(args[2]))
        # two comparisons, as `abs(typemin(Int))` is negative
        e isa Real && -_MAX_PROOF_EXPONENT <= e <= _MAX_PROOF_EXPONENT && (inner_degree *= max(abs(e), 1)) <= _MAX_PROOF_EXPONENT ||
            throw(ArgumentError("no exact bound for a power above $_MAX_PROOF_EXPONENT"))
    end
    return maketerm(typeof(ex), op, map(a -> _exact(a, inner_degree), args), metadata(ex))
end

# `f()`, or `nothing` if it throws: a proof that cannot be run proves nothing.
function _if_provable(f)
    return try
        f()
    catch e
        e isa InterruptException && rethrow()
        nothing
    end
end

"""
Throw an `ArgumentError` if a written side of the condition `label` applies a function where it has no finite real value
for every unit normal and every value of the real `coordinates`, as `sqrt(-1 - n[1]^2)`.
`rules` holds the numeric normal and the face coordinate on a box face and is empty on any other piece. The
facets of such a piece are not known here, so `log(n[1])`, which is defined where `n[1] > 0`, is accepted.
Only exact arithmetic proves anything: with any other constant, or a power above `_MAX_PROOF_EXPONENT`, the data is
accepted. A function is looked for only through the operations of `_STRICT_OPERATIONS` and the guard of `ifelse`.
"""
function _check_data_domains(sides, rules, coordinates, label)
    # every facet normal of a condition is that of one piece
    n = normal(operation(first(foldl(_normal_terms!, sides; init = Any[]))).piece)
    # a face value that is not exact stays a symbol, and a proof then covers all its values
    exact_rules = Dict{Any, Any}(key => _exact_constant(value) for (key, value) in rules)
    filter!(rule -> last(rule) !== nothing, exact_rules)
    # is `ex` above `limit`, or with `open` at least `limit`, everywhere?
    function exceeds(ex, limit, open)
        bound = StrongForm._normal_lower_bound(ex, n, coordinates)
        return bound !== nothing && (bound > limit || open && bound == limit)
    end
    # is the argument `a` outside the domain `(lo, hi, open)` everywhere?
    function outside(a, (lo, hi, open))
        arg = Symbolics.substitute(Num(_exact(a)), exact_rules)
        # putting in the face values can itself round, as `exp(x)` does
        all(c -> c isa Union{Integer, Rational} && isfinite(c), _constants!(Number[], arg)) || return false
        return exceeds(-arg, -lo, open) || hi !== nothing && exceeds(arg, hi, open)
    end
    function walk(ex)
        ex = safe_unwrap(ex)
        iscall(ex) || return nothing
        op, args = operation(ex), arguments(ex)
        # only the guard is sure to be evaluated
        op === ifelse && return walk(args[1])
        # a derivative of data, for one, can be defined where the data is not
        op in _STRICT_OPERATIONS || return nothing
        foreach(walk, args)
        exponent = op === (^) ? unwrap_const(safe_unwrap(args[2])) : nothing
        fractional = exponent isa Rational && denominator(exponent) > 1
        domain = fractional ? (0, nothing, false) : get(_REAL_DOMAINS, op, nothing)
        domain === nothing && return nothing
        _if_provable(() -> outside(args[1], domain)) === true &&
            throw(ArgumentError("the condition $label is undefined for every value of its facet normal and coordinates: $(Symbolics.wrap(ex)) has no finite real value"))
        return nothing
    end
    foreach(walk, sides)
    return nothing
end
