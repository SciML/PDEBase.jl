"""
    NONSMOOTH_FUNCTIONS

Functions that are not differentiable in the symbolic sense. Their Symbolics derivatives are 0 or
`ifelse(...)`, so a product-rule correction built from them would vanish silently (spec §5.1, M1).
Comparisons and Bool operators are included; they only occur inside `ifelse` conditions. A
derivative that comes out piecewise or `NaN` is rejected as well, catching functions not listed.
"""
const NONSMOOTH_FUNCTIONS = (
    ifelse, abs, max, min, sign, floor, ceil, round, trunc, signbit, clamp,
    mod, rem, mod1, rem2pi, div, fld, cld,
    <, <=, >, >=, ==, !=, &, |, !, xor,
)

const ORDINALS = ("first", "second", "third", "fourth", "fifth", "sixth", "seventh", "eighth", "ninth")
ordinal(n) = n <= length(ORDINALS) ? ORDINALS[n] : "$(n)th"

depends_on(ex, x) = isequal(ex, x) || iscall(ex) && any(a -> depends_on(a, x), arguments(ex))

is_spatial_derivative(ex, sivs) =
    iscall(ex) && operation(ex) isa Differential && any(isequal(operation(ex).x), sivs)

"Total spatial order of the deepest derivative chain in `ex`, read from `Differential.order`."
function spatial_order(ex, sivs)
    iscall(ex) || return 0
    own = is_spatial_derivative(ex, sivs) ? operation(ex).order : 0
    return own + maximum((spatial_order(a, sivs) for a in arguments(ex)); init = 0)
end

"""
    distribute_derivatives(ex)

Rewrite every `D(a + b)` in `ex` as `D(a) + D(b)`, expanding derivative arguments first, so that
each additive term of the result is a product of factors. Never derivative-expands, so it is
safe on expressions holding traces.
"""
function distribute_derivatives(ex)
    ex = unwrap(ex)
    iscall(ex) || return ex
    op = operation(ex)
    args = map(distribute_derivatives, arguments(ex))
    op isa Differential || return maketerm(typeof(ex), op, args, metadata(ex))
    terms = filter(t -> !(unwrap_const(t) isa Number), addterms(unwrap(Symbolics.expand(only(args)))))
    return unwrap(sum(op, terms; init = Num(0)))
end

"""
    DISCONTINUOUS_FUNCTIONS

The [`NONSMOOTH_FUNCTIONS`](@ref) that can jump: all of them except the continuous `abs`, `max`,
`min` and `clamp`. A derivative that gets expanded may act on a continuous non-smooth function
(the result is correct almost everywhere) but not on a jump, whose delta it would drop.
"""
const DISCONTINUOUS_FUNCTIONS = Tuple(f for f in NONSMOOTH_FUNCTIONS if f ∉ (abs, max, min, clamp))

"""
Is `c`, as a function of `x`, built only from functions with symbolic derivatives and none of
`excluded`?
"""
function is_smooth(c, x, excluded = NONSMOOTH_FUNCTIONS)
    depends_on(c, x) || return true
    iscall(c) || return true
    op, args = operation(c), arguments(c)
    any(f -> op === f, excluded) && return false
    op isa Function && op !== getindex &&
        !has_derivative_rules(op, args, a -> depends_on(a, x)) && return false
    return all(a -> is_smooth(a, x, excluded), args)
end

has_nan(ex) = iscall(ex) ? any(has_nan, arguments(ex)) :
    (v = unwrap_const(ex); v isa AbstractFloat && isnan(v))

"Does `ex` hold an `ifelse` depending on `x`, or a `NaN`, as derivatives of jumps do?"
function is_piecewise(ex, x)
    iscall(ex) || return has_nan(ex)
    operation(ex) === ifelse && depends_on(ex, x) && return true
    return any(a -> is_piecewise(a, x), arguments(ex))
end

not_in_divergence_form(term) =
    error("second derivative not in a divergence-compatible position: $term")

function not_differentiable(c, depvars)
    what = is_state(c, depvars) ? "expression" : "coefficient"
    return error("$what $c is not differentiable; write the equation in divergence form or register the derivative")
end

derivative_in(c, x) = Symbolics.expand_derivatives(Differential(x)(c))

"Smooth enough for a product-rule correction: free of every [`NONSMOOTH_FUNCTIONS`](@ref)."
differentiable_in(c, x) = is_smooth(c, x) && !is_piecewise(derivative_in(c, x), x)

"Continuous enough to be differentiated a.e.: free of [`DISCONTINUOUS_FUNCTIONS`](@ref)."
continuous_in(c, x) = is_smooth(c, x, DISCONTINUOUS_FUNCTIONS) && !has_nan(derivative_in(c, x))

const COMPARISONS = (<, <=, >, >=, ==, !=)

function jump_depends_on(ex, x, cache)
    return get!(cache.dependencies, ex) do
        isequal(ex, x) || iscall(ex) &&
            any(arg -> jump_depends_on(arg, x, cache), arguments(ex))
    end
end

is_boundary_zero(ex) = (v = unwrap_const(ex); v isa Real && iszero(v))
is_exact_boundary_number(v) = v isa Union{Integer, Rational, AbstractFloat} && isfinite(v)

contains_operation(ex, op) = SymbolicUtils.query(node -> iscall(node) && operation(node) === op, ex)

function boundary_value(ex, rules)
    try
        value = Symbolics.substitute(ex, rules; fold = Val(true))
        return unwrap_const(SymbolicUtils.simplify(value; expand = true, simplify_fractions = false))
    catch err
        # Trial substitution can leave the domain of a coefficient.
        if err isa Union{DomainError, DivideError} ||
                (
                err isa MethodError && contains_operation(ex, err.f) &&
                    all(v -> v isa Real, err.args) && !applicable(err.f, err.args...)
            )
            return nothing
        end
        rethrow()
    end
end

function boundary_float_type(ex)
    if !iscall(ex)
        v = unwrap_const(ex)
        return v isa AbstractFloat ? typeof(v) : nothing
    end
    for arg in arguments(ex)
        t = boundary_float_type(arg)
        t === nothing || return t
    end
    return nothing
end

function boundary_callback_value(op, values, float_type)
    length(values) == 1 || return nothing
    callable = typeof(op)
    allowed = Union{
        Tuple{callable, Num}, Tuple{callable, Float16}, Tuple{callable, Float32},
        Tuple{callable, Float64},
    }
    numeric = Tuple{callable, Real}
    for method in methods(op)
        typeintersect(method.sig, numeric) <: allowed || return nothing
    end
    result = nothing
    for T in (float_type, Float16, Float32, Float64)
        hasmethod(op, Tuple{T}) || continue
        converted = map(T, values)
        all(i -> isfinite(converted[i]) && Rational{BigInt}(converted[i]) == Rational{BigInt}(values[i]), eachindex(values)) || return nothing
        value = try
            op(converted...)
        catch err
            err isa Union{DomainError, DivideError} || rethrow()
            return nothing
        end
        is_exact_boundary_number(value) || return nothing
        result === nothing || value == result || return nothing
        result = value
    end
    return result
end

function prepare_boundary_calls(ex, rules, float_type)
    memo = IdDict{SymbolicUtils.BasicSymbolic, Union{Nothing, Number, SymbolicUtils.BasicSymbolic}}()
    return prepare_boundary_calls(ex, rules, float_type, memo)
end

function prepare_boundary_calls(ex, rules, float_type, memo)
    iscall(ex) || return ex
    return get!(memo, ex) do
        op, args = operation(ex), arguments(ex)
        children = map(arg -> prepare_boundary_calls(arg, rules, float_type, memo), args)
        any(isnothing, children) && return nothing
        if op isa Function && !(op in (+, -, *, /, ^, inv, ifelse, COMPARISONS..., &, |, !, xor))
            values = map(arg -> boundary_value(arg, rules), children)
            if all(is_exact_boundary_number, values) && !applicable(op, values...)
                value = boundary_callback_value(op, values, float_type)
                value === nothing && return nothing
                return unwrap(value)
            end
        end
        all(i -> children[i] === args[i], eachindex(args)) && return ex
        return maketerm(typeof(ex), op, children, metadata(ex))
    end
end

function unsafe_denominator(ex, rules, checked, float_type = nothing)
    iscall(ex) || return false
    return get!(checked, ex) do
        op, args = operation(ex), arguments(ex)
        if op === (/) || op === inv
            den = last(args)
            v = rules === nothing ? unwrap_const(den) : boundary_value_for_trial(den, rules, float_type)
            v isa Real && isfinite(v) && !iszero(v) || return true
        end
        return any(arg -> unsafe_denominator(arg, rules, checked, float_type), args)
    end
end

function boundary_value_for_trial(ex, rules, float_type)
    value = boundary_value(ex, rules)
    (value !== nothing || float_type === nothing) && return value
    prepared = prepare_boundary_calls(ex, rules, float_type)
    prepared === nothing && return nothing
    return boundary_value(prepared, rules)
end

function boundary_zero(g, rules, float_type = nothing)
    v = boundary_value_for_trial(g, rules, float_type)
    return v isa Real && iszero(v)
end

function boundary_coefficients(f, s)
    coeffs, constant = Symbolics.semipolynomial_form(f, [s], 2; consts = false)
    return unwrap_const(get(coeffs, s^2, 0)), unwrap_const(get(coeffs, s, 0)), constant
end

function boundary_roots(f, s, x)
    a, b, constant = boundary_coefficients(f, s)
    c = unwrap_const(constant)
    if is_boundary_zero(a) && !is_exact_boundary_number(c)
        # A nonconstant slope can vanish and introduce another component.
        return b isa Real && isfinite(b) && !iszero(b) && !depends_on(constant, s) ?
            (-constant / b,) : nothing
    end
    all(is_exact_boundary_number, (a, b, c)) || return nothing
    a, b, c = Rational{BigInt}.((a, b, c))
    iszero(a) && return iszero(b) ? nothing : (-c / b,)
    d = b^2 - 4a * c
    d < 0 && return ()
    # A double root of the coordinate has the same comparison on either side.
    iszero(d) && return isequal(s, x) ? () : (-b / (2a),)
    p, q = isqrt(numerator(d)), isqrt(denominator(d))
    p^2 == numerator(d) && q^2 == denominator(d) || return nothing
    r = p // q
    return ((-b - r) / (2a), (-b + r) / (2a))
end

function boundary_truth(c, leaf, root, side, checked)
    return get!(checked, c) do
        iscall(c) || return (v = unwrap_const(c); v isa Bool ? v : nothing)
        op, args = operation(c), arguments(c)
        if op in COMPARISONS
            lhs, rhs = args
            f = unwrap(Num(lhs) - Num(rhs))
            a, b, d = boundary_coefficients(f, leaf)
            coeffs = (a, b, unwrap_const(d))
            all(is_exact_boundary_number, coeffs) || return nothing
            a, b, d = Rational{BigInt}.(coeffs)
            v = (a * root + b) * root + d
            if iszero(v)
                iszero(side) && return nothing
                slope = 2a * root + b
                v = iszero(slope) ? a : side * slope
            end
            return op(v, 0)
        end
        op in (&, |, !, xor) || return nothing
        values = map(arg -> boundary_truth(arg, leaf, root, side, checked), args)
        op === (&) && any(isequal(false), values) && return false
        op === (|) && any(isequal(true), values) && return true
        return all(v -> v isa Bool, values) ? op(values...) : nothing
    end
end

function is_masked_switch(cond, comparison, leaf, root, x)
    cond === comparison && return false
    root isa Rational || return false
    checked = IdDict{typeof(cond), Union{Nothing, Bool}}()
    # A state can stay at its root over an interval, so only use sided signs for x itself.
    isequal(leaf, x) || return boundary_truth(cond, leaf, root, 0, checked) !== nothing
    left = boundary_truth(cond, leaf, root, -1, checked)
    left === nothing && return false
    empty!(checked)
    return left === boundary_truth(cond, leaf, root, 1, checked)
end

function polynomial_factor(ex, checked)
    return get!(checked, ex) do
        if !iscall(ex)
            v = unwrap_const(ex)
            return !(v isa Number) || is_exact_boundary_number(v)
        end
        op, args = operation(ex), arguments(ex)
        op in (+, *) && return all(arg -> polynomial_factor(arg, checked), args)
        if op === (/)
            d = unwrap_const(args[2])
            return is_exact_boundary_number(d) && !iszero(d) && polynomial_factor(args[1], checked)
        end
        op === (^) || return false
        exp = unwrap_const(args[2])
        return exp isa Integer && exp >= 0 && polynomial_factor(args[1], checked)
    end
end

function is_boundary_multiple(g, f)
    iscall(g) || return false
    q = SymbolicUtils.simplify_fractions(g / f)
    polynomial_factor(q, IdDict{typeof(g), Bool}()) || return false
    return is_boundary_zero(Symbolics.expand(g - q * f))
end

# Every factor can supply a switching surface.
function vanishes_where_zero(f, comparison, proof)
    (; g, x, cache, cond, safe_denominators) = proof
    jump_depends_on(f, x, cache) || return true
    for leaf in Symbolics.get_variables(f)
        jump_depends_on(leaf, x, cache) || continue
        roots = boundary_roots(f, leaf, x)
        roots === nothing && continue
        all(roots) do root
            is_masked_switch(cond, comparison, leaf, root, x) && return true
            rules = Dict(leaf => root)
            float_type = boundary_float_type(comparison)
            return (safe_denominators || !unsafe_denominator(g, rules, IdDict{typeof(g), Bool}(), float_type)) &&
                boundary_zero(g, rules, float_type)
        end && return true
    end
    if iscall(f)
        op, args = operation(f), arguments(f)
        if op === (*)
            return all(arg -> vanishes_where_zero(arg, comparison, proof), args)
        end
        if op === (^) && (p = unwrap_const(args[2]); p isa Integer && p > 0)
            return vanishes_where_zero(args[1], comparison, proof)
        end
    end
    return false
end

function abstract_boundary_branches(ex, memo)
    iscall(ex) || return ex
    return get!(memo, ex) do
        op, args = operation(ex), arguments(ex)
        if op === ifelse
            typ = SymbolicUtils.symtype(ex)
            (typ <: Real && typ !== Bool) || return nothing
            a = abstract_boundary_branches(args[2], memo)
            b = abstract_boundary_branches(args[3], memo)
            (a === nothing || b === nothing) && return nothing
            a = SymbolicUtils.simplify(a; expand = true, simplify_fractions = false)
            b = SymbolicUtils.simplify(b; expand = true, simplify_fractions = false)
            isequal(a, b) && return a
            cond = abstract_boundary_branches(args[1], memo)
            cond === nothing && return nothing
            cond = unwrap_const(SymbolicUtils.simplify(cond; expand = true, simplify_fractions = false))
            cond isa Bool && return cond ? a : b
            return unwrap(Symbolics.variable(gensym(:branch)))
        end
        children = map(arg -> abstract_boundary_branches(arg, memo), args)
        any(isnothing, children) && return nothing
        all(i -> children[i] === args[i], eachindex(args)) && return ex
        return maketerm(typeof(ex), op, children, metadata(ex))
    end
end

# Check every comparison that can switch.
function switching_agrees(c, proof, checked)
    (; g, x, cache, safe_denominators) = proof
    return get!(checked, c) do
        jump_depends_on(c, x, cache) || return true
        iscall(c) || return false
        op, args = operation(c), arguments(c)
        if any(f -> f === op, COMPARISONS)
            lhs, rhs = args
            any(arg -> has_jump(arg, x, cache), args) && return false
            f = unwrap(Num(lhs) - Num(rhs))
            is_boundary_zero(f) && return true
            shared_branches = SymbolicUtils.query(node -> iscall(node) && operation(node) === ifelse, g)
            if safe_denominators
                for (from, to) in ((lhs, rhs), (rhs, lhs))
                    jump_depends_on(from, x, cache) || continue
                    (shared_branches && !SymbolicUtils.query(isequal(from), g)) && continue
                    boundary_zero(g, Dict(from => to)) && return true
                end
            end
            deferred_branches = shared_branches
            if safe_denominators && shared_branches
                memo = IdDict{SymbolicUtils.BasicSymbolic, Union{Nothing, Number, SymbolicUtils.BasicSymbolic}}()
                abstracted = abstract_boundary_branches(g, memo)
                if abstracted === nothing
                    deferred_branches = false
                    for (from, to) in ((lhs, rhs), (rhs, lhs))
                        jump_depends_on(from, x, cache) || continue
                        SymbolicUtils.query(isequal(from), g) && continue
                        boundary_zero(g, Dict(from => to)) && return true
                    end
                else
                    boundary_zero(abstracted, Dict()) && return true
                end
            end
            vanishes_where_zero(f, c, proof) && return true
            if safe_denominators && deferred_branches
                for (from, to) in ((lhs, rhs), (rhs, lhs))
                    jump_depends_on(from, x, cache) || continue
                    SymbolicUtils.query(isequal(from), g) && continue
                    boundary_zero(g, Dict(from => to)) && return true
                end
            end
            return safe_denominators && is_boundary_multiple(g, f)
        end
        any(f -> f === op, (&, |, !, xor)) || return false
        return all(arg -> switching_agrees(arg, proof, checked), args)
    end
end

const BoundaryInterval = Tuple{Union{Nothing, Rational{BigInt}}, Bool, Union{Nothing, Rational{BigInt}}, Bool}

function intersect_boundary_interval(a::BoundaryInterval, b::BoundaryInterval)
    lower_a, lower_closed_a, upper_a, upper_closed_a = a
    lower_b, lower_closed_b, upper_b, upper_closed_b = b
    lo, lc = if lower_a === nothing || (lower_b !== nothing && lower_b > lower_a)
        lower_b, lower_closed_b
    elseif lower_b === nothing || lower_a > lower_b
        lower_a, lower_closed_a
    else
        lower_a, lower_closed_a && lower_closed_b
    end
    hi, hc = if upper_a === nothing || (upper_b !== nothing && upper_b < upper_a)
        upper_b, upper_closed_b
    elseif upper_b === nothing || upper_a < upper_b
        upper_a, upper_closed_a
    else
        upper_a, upper_closed_a && upper_closed_b
    end
    return (lo, lc, hi, hc)
end

function empty_boundary_interval(interval::BoundaryInterval)
    lo, lc, hi, hc = interval
    return lo !== nothing && hi !== nothing && (lo > hi || (lo == hi && !(lc && hc)))
end

function restrict_boundary_interval(interval::BoundaryInterval, cond, x, selected::Bool)
    iscall(cond) || return interval
    op, args = operation(cond), arguments(cond)
    op in (<, <=, >, >=) || return interval
    f = unwrap(Num(args[1]) - Num(args[2]))
    a, b, constant = boundary_coefficients(f, x)
    c = unwrap_const(constant)
    is_boundary_zero(a) && is_exact_boundary_number(b) && is_exact_boundary_number(c) || return interval
    iszero(b) && return interval
    root = -Rational{BigInt}(c) / Rational{BigInt}(b)
    upper = (op in (<, <=)) == (b > 0)
    closed = op in (<=, >=)
    if !selected
        upper = !upper
        closed = !closed
    end
    constraint = upper ? (nothing, false, root, closed) : (root, closed, nothing, false)
    return intersect_boundary_interval(interval, constraint)
end

function simplify_masked_branches(c, x, interval::BoundaryInterval, memo)
    iscall(c) || return c
    return get!(memo, (c, interval)) do
        op, args = operation(c), arguments(c)
        if op === ifelse
            cond, a, b = args
            yes = restrict_boundary_interval(interval, cond, x, true)
            no = restrict_boundary_interval(interval, cond, x, false)
            empty_boundary_interval(yes) && return simplify_masked_branches(b, x, no, memo)
            empty_boundary_interval(no) && return simplify_masked_branches(a, x, yes, memo)
            aa = simplify_masked_branches(a, x, yes, memo)
            bb = simplify_masked_branches(b, x, no, memo)
            aa === a && bb === b && return c
            return maketerm(typeof(c), op, [cond, aa, bb], metadata(c))
        end
        children = map(arg -> simplify_masked_branches(arg, x, interval, memo), args)
        all(i -> children[i] === args[i], eachindex(args)) && return c
        return maketerm(typeof(c), op, children, metadata(c))
    end
end

function has_jump(c, x)
    cache = (; dependencies = IdDict{typeof(x), Bool}(), jumps = IdDict{typeof(x), Bool}())
    has_jump(c, x, cache) || return false
    interval = (nothing, false, nothing, false)
    memo = Dict{Tuple{typeof(x), BoundaryInterval}, typeof(x)}()
    simplified = simplify_masked_branches(c, x, interval, memo)
    return simplified === c || has_jump(simplified, x, cache)
end

function has_jump(c, x, cache)
    return get!(cache.jumps, c) do
        jump_depends_on(c, x, cache) && iscall(c) || return false
        op, args = operation(c), arguments(c)
        if op === ifelse
            cond, a, b = args
            (has_jump(a, x, cache) || has_jump(b, x, cache)) && return true
            jump_depends_on(cond, x, cache) || return false
            g = unwrap(Num(a) - Num(b))
            is_boundary_zero(g) && return false
            safe_denominators = !unsafe_denominator(g, nothing, IdDict{typeof(x), Bool}())
            proof = (; g, x, cache, cond, safe_denominators)
            return !switching_agrees(cond, proof, IdDict{typeof(x), Bool}())
        end
        any(f -> f === op, DISCONTINUOUS_FUNCTIONS) && return true
        return any(arg -> has_jump(arg, x, cache), args)
    end
end

"""
    check_expandable(ex, sivs, depvars = ())

Error unless every spatial derivative in `ex`, all of which get expanded when `ex` is put into
slots, acts on an argument without jumps: a jump's delta would be dropped silently.
"""
function check_expandable(ex, sivs, depvars = ())
    ex = unwrap(ex)
    iscall(ex) || return nothing
    if is_spatial_derivative(ex, sivs)
        arg = only(arguments(ex))
        continuous_in(arg, operation(ex).x) || not_differentiable(arg, depvars)
    end
    foreach(a -> check_expandable(a, sivs, depvars), arguments(ex))
    return nothing
end

"""
    split_divergence(spatial, sivs, policy::IBPPolicy = ProductRule(); depvars = ()) -> (G, R, corrected)

Stage b of the strong-form analysis. Writes the sum of the spatial terms from [`split_time`](@ref)
as `Σᵢ ∂ᵢG[i] + sum(R)` over the spatial variables `sivs`. A term without a second-order factor
goes to `R` unchanged. A term `c⋅Dᵢ(w′)` with one second-order factor adds `c⋅w′` to `G[i]` and,
when `c` depends on `xᵢ`, the product-rule correction `-(Dᵢc)⋅w′` to `R`, unless the corrections
of all terms simplify to zero together; `corrected` reports whether corrections were added.
Under `Reject()` a nonzero correction is an error.

Errors on operators of order three or more (naming the highest order present, so that the error
does not depend on the term order), on second derivatives outside a divergence-compatible
position (inside a nonlinearity, two in one product, or a coefficient depending on `∇u`), and on a
non-differentiable coefficient that would need the product rule (any of
[`NONSMOOTH_FUNCTIONS`](@ref)), and on a jump ([`DISCONTINUOUS_FUNCTIONS`](@ref)) under any other
derivative that will be expanded (first-order terms, the inner `w′`): only `c⋅w′` in the flux
stays undifferentiated, so a jump is accepted there alone. `depvars` only words the messages.
"""
function split_divergence(spatial, sivs, policy::IBPPolicy = ProductRule(); depvars = ())
    sivs = unwrap.(sivs)
    G = Num[0 for _ in sivs]
    R = Num[]
    needy, corrections = Num[], Num[]
    terms = unwrap.(spatial)
    orders = [spatial_order(term, sivs) for term in terms]
    n, k = isempty(orders) ? (0, 0) : findmax(orders)
    n > 2 && error("$(ordinal(n))-order operator needs a mixed or C¹ formulation: $(terms[k])")
    for term in terms
        fs = factors(term)
        idx = findall(f -> is_spatial_derivative(f, sivs) && spatial_order(f, sivs) >= 2, fs)
        if isempty(idx)
            spatial_order(term, sivs) >= 2 && not_in_divergence_form(term)
            check_expandable(term, sivs, depvars)
            push!(R, term)
            continue
        end
        length(idx) == 1 || not_in_divergence_form(term)
        Dw = fs[only(idx)]
        c = prod(fs[j] for j in eachindex(fs) if j != only(idx); init = 1)
        spatial_order(c, sivs) == 0 || not_in_divergence_form(term)
        op, w = operation(Dw), only(arguments(Dw))
        inner = op.order == 1 ? w : unwrap(Differential(op.x, op.order - 1)(w))
        check_expandable(inner, sivs, depvars)
        G[findfirst(isequal(op.x), sivs)] += c * inner
        depends_on(c, op.x) || continue
        differentiable_in(c, op.x) || not_differentiable(c, depvars)
        push!(needy, term)
        push!(corrections, -Symbolics.expand_derivatives(Differential(op.x)(c)) * inner)
    end
    # Corrections of terms split apart by `expand` may cancel, as for (sin² + cos²)⋅Δu.
    isequal(Symbolics.simplify(sum(corrections; init = Num(0))), Num(0)) && return G, R, false
    policy isa Reject &&
        error("$(sum(needy)) needs the product rule, which the Reject() integration-by-parts policy forbids")
    return G, vcat(R, corrections), true
end
