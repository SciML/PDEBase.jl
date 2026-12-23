"""
    unitindices(N::Int)

Create one unit `CartesianIndex` for each of the `N` dimensions.

# Arguments
- `N::Int`: The number of dimensions.

# Returns
- A vector of `CartesianIndex` values, or `CartesianIndex()` when `N == 0`.

# Examples
```julia
unitindices(2) == [CartesianIndex(1, 0), CartesianIndex(0, 1)]
```
"""
function unitindices(N::Int) #create unit CartesianIndex for each dimension
    null = zeros(Int, N)
    if N == 0
        return CartesianIndex()
    else
        return map(1:N) do i
            unit_i = copy(null)
            unit_i[i] = 1
            CartesianIndex(Tuple(unit_i))
        end
    end
end

"""
    unitindex(N, j)

Create a unit `CartesianIndex` in dimension `j` of an `N`-dimensional index.

# Arguments
- `N`: The number of dimensions.
- `j`: The dimension containing the unit entry.

# Returns
- `CartesianIndex`: An index with one in dimension `j` and zero elsewhere.
"""
unitindex(N, j) = CartesianIndex(ntuple(i -> i == j, N))

function remove(args, t)
    return filter(x -> t === nothing || !isequal(safe_unwrap(x), safe_unwrap(t)), args)
end
remove(v::AbstractVector, a::Number) = filter(x -> !isequal(x, a), v)

"""
    d_orders(x, pdeeqs)
    d_orders(x, pdeeqs, v::VariableMap)

Return derivative orders with respect to independent variable `x` that appear
in the PDE equations or boundary conditions `pdeeqs`.

A `NormalDerivative` counts as order 1 when `x` is its [`BoundaryPiece`](@ref),
and, given the variable map `v`, when its piece is the box face on which `x` is fixed.
Without `v` it does not count for an independent variable.

# Arguments
- `x`: The independent variable to inspect.
- `pdeeqs`: An iterable of `Equation` or `Pair` values.

# Returns
- A descending vector of unique derivative orders.

# Examples
```julia
d_orders(x, [Dx(Dx(u)) ~ 0]) == [2]
```
"""
function d_orders(x, pdeeqs, v = nothing)
    # Handle both Equation (has lhs, rhs) and Pair (has first, second) types
    _get_rhs(pde) = safe_unwrap(pde isa Pair ? pde.second : pde.rhs)
    _get_lhs(pde) = safe_unwrap(pde isa Pair ? pde.first : pde.lhs)
    orders = Set{Int}()
    for pde in pdeeqs
        union!(orders, differential_order(_get_rhs(pde), safe_unwrap(x), v))
        union!(orders, differential_order(_get_lhs(pde), safe_unwrap(x), v))
    end
    return sort!(collect(orders); rev = true)
end

insert(args...) = insert!(args[1], args[2:end]...)

# the symbolics `SymbolicUtils.add_worker` can add, which leaves out `TreeReal`
const SymRealTerm = SymbolicUtils.BasicSymbolic{SymbolicUtils.SymReal}
const SafeRealTerm = SymbolicUtils.BasicSymbolic{SymbolicUtils.SafeReal}

@inline function sym_dot(a, b)
    _unmergeable(a, b) && return _long_sym_dot(a, b)
    return mapreduce((+), zip(a, b)) do (a_, b_)
        a_ * b_
    end
end

# Adding symbolic terms one at a time rebuilds the sum at every step, which is quadratic in the
# number of terms, as for a row of a dense spectral differentiation matrix. Adding them all at
# once orders the arithmetic differently, so it is only done when no two products can merge and
# there is no type to promote: floating-point weights of one type, times distinct `Real` variables.
# `b` is read more than once, so only containers that are known to return the same terms each
# time are accepted. `a` may be any vector, such as the `SVector` of a stencil.
const ArrayOrView{T} = Union{Vector{T}, SubArray{T, 1, <:Array}}

_unmergeable(a, b) = false
function _unmergeable(
        a::AbstractVector{T}, b::Union{ArrayOrView{SymRealTerm}, ArrayOrView{SafeRealTerm}},
    ) where {T <: AbstractFloat}
    isconcretetype(T) && axes(a) == axes(b) && !Base.has_offset_axes(b) || return false
    length(b) > 8 || return false
    # a repeat among the first terms is found by comparison, before a set is allocated
    for i in 1:8
        _isvariable(b[i]) && !any(j -> isequal(b[j], b[i]), 1:(i - 1)) || return false
    end
    seen = sizehint!(Set{eltype(b)}(), length(b))
    for x in b
        _isvariable(x) && !(x in seen) || return false
        push!(seen, x)
    end
    return true
end

# a variable, or one called or indexed, as in `u(t)` and `u[1]`
function _isvariable(x)
    SymbolicUtils.symtype(x) === Real || return false
    SymbolicUtils.issym(x) && return true
    SymbolicUtils.isterm(x) || return false
    op = SymbolicUtils.operation(x)
    return op === getindex || op isa SymbolicUtils.BasicSymbolic
end

# `add_worker` is what `+(terms...)` calls, without compiling a method for each length of `terms`
function _long_sym_dot(a, b)
    terms = [a_ * b_ for (a_, b_) in zip(a, b)]
    return SymbolicUtils.add_worker(SymbolicUtils.vartype(eltype(b)), terms)
end

show_verbosemode(x) = false

vcat!(a::AbstractArray, b::AbstractArray) = append!(a, b)
vcat!(a::AbstractArray, b...) = append!(a, vcat(b...))
vcat!(a::AbstractArray, b) = push!(a, b)
