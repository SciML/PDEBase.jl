using PDEBase
using PDEBase: sym_dot
using SymbolicUtils
using Symbolics
using Symbolics: unwrap
using Test

pairwise(a, b) = mapreduce(((a_, b_),) -> a_ * b_, +, zip(a, b))

@testset "sym_dot of $n terms" for n in (8, 9, 40)
    @variables q[1:n] V(..)[1:3]
    v = [unwrap(q[i]) for i in 1:n]
    weights = [(-1.0)^i / i for i in 1:n]
    inputs = (
        "variables" => v,
        "repeated and cancelling" => [v[mod1(i, 3)] for i in 1:n],
        "expressions" => [v[i] + v[mod1(i + 1, n)] + i for i in 1:n],
        "a number among them" => Any[i == n ? 2.0 : v[i] for i in 1:n],
        "arrays" => fill(unwrap(V(q[1])), n),
        "Num" => Num.(v),
        "numbers" => weights,
    )
    @testset "$label" for (label, b) in inputs
        for a in (weights, zeros(n))
            @test isequal(sym_dot(a, b), pairwise(a, b))
            @test typeof(sym_dot(a, b)) === typeof(pairwise(a, b))
        end
    end
end

# a vector whose `all` calls the predicate once, as `FillArrays.Fill` does
struct Constant{T} <: AbstractVector{T}
    value::T
    n::Int
end
Base.size(v::Constant) = (v.n,)
Base.getindex(v::Constant, ::Int) = v.value
Base.all(f::Function, v::Constant) = f(v.value)

@testset "sym_dot looks at every term for a repeat" begin
    @variables x q[1:40]
    # `Float16` rounds differently when the weights are added up first
    a = ones(Float16, 2052)
    a[1:2] .= 0.5
    for b in (Constant(unwrap(x), 2052), fill(unwrap(x), 2052))
        @test isequal(sym_dot(a, b), pairwise(a, b))
    end

    distinct = [unwrap(q[i]) for i in 1:40]
    @test PDEBase._unmergeable(ones(40), distinct)
    @test PDEBase._unmergeable(ones(40), view(distinct, 1:40))
    @test !any(2:40) do i
        b = copy(distinct)
        b[i] = b[i - 1]
        PDEBase._unmergeable(ones(40), b)
    end
    @test !any(2:40) do i
        b = copy(distinct)
        b[i] = b[1]
        PDEBase._unmergeable(ones(40), b)
    end
end

# the value and its type, or the type of the error
function outcome(f)
    return try
        x = f()
        (x, typeof(x))
    catch e
        typeof(e)
    end
end

@testset "sym_dot by vartype" begin
    sym(V, name) = SymbolicUtils.Sym{V}(name; type = Real)
    x, y = sym(SymbolicUtils.TreeReal, :x), sym(SymbolicUtils.SymReal, :y)
    z = sym(SymbolicUtils.SafeReal, :z)
    n = 9
    weights = ones(n)
    inputs = (
        "SafeReal" => (weights, [sym(SymbolicUtils.SafeReal, Symbol(:z, i)) for i in 1:n]),
        "repeated SafeReal" => (weights, fill(z, n)),
        "TreeReal" => (weights, fill(x, n)),
        "SymReal and TreeReal" => (weights, [fill(y, n - 1); x]),
        "SymReal and SafeReal" => (weights, [fill(y, n - 1); z]),
        "TreeReal times SymReal" => (fill(x, n), fill(y, n)),
        "SafeReal times SymReal" => (fill(z, n), fill(y, n)),
    )
    @testset "$label" for (label, (a, b)) in inputs
        @test isequal(outcome(() -> sym_dot(a, b)), outcome(() -> pairwise(a, b)))
    end
    # nine distinct variables are added at once
    @test PDEBase._unmergeable(inputs[1][2]...)
end

# only distinct variables with floating-point weights of one type are added at once
@testset "sym_dot of products that could merge" begin
    @variables x y q[1:9] u(..)
    same = fill(unwrap(x), 9)
    distinct = [unwrap(q[i]) for i in 1:9]
    inputs = (
        "mixed weight types" => (Real[0.5, -0.5, 2^53 + 1, -2^53, 1, 1, -1, -1, 0], same),
        "abstract float weights" => (AbstractFloat[0.5, -0.5, big(2)^60, -big(2)^60, 1, 1, -1, -1, 0], same),
        "repeated variable" => ([1.0e16, 1.0, -1.0e16, 1.0, 0.1, 0.2, 0.3, -0.6, 1.0], same),
        "sums" => (ones(9), [i * unwrap(x) + unwrap(y) for i in 1:9]),
        "products" => (ones(9), [i * unwrap(x) for i in 1:9]),
        "called variables" => ([1.0 / i for i in 1:9], [unwrap(u(i)) for i in 1:9]),
        "offset weights" => (view(ones(11), Base.IdentityUnitRange(2:10)), distinct),
        "offset weights, repeated variable" => (view(ones(11), Base.IdentityUnitRange(2:10)), same),
        "offset variables" => (ones(9), view([distinct; distinct], Base.IdentityUnitRange(2:10))),
        "more weights than variables" => (ones(10), distinct),
        "more variables than weights" => (ones(9), [distinct; unwrap(x)]),
        "shorter view of weights" => (view(ones(11), Base.IdentityUnitRange(1:9)), [distinct; unwrap(x)]),
        "view of weights" => (view(ones(11), Base.IdentityUnitRange(1:9)), distinct),
        "narrow symtype after a zero weight" => (
            [0.0; ones(8)],
            [SymbolicUtils.Sym{SymbolicUtils.SymReal}(Symbol(:i, i); type = Int8) for i in 1:9],
        ),
    )
    @testset "$label" for (label, (a, b)) in inputs
        @test isequal(outcome(() -> sym_dot(a, b)), outcome(() -> pairwise(a, b)))
    end
end
