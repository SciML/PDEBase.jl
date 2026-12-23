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
        "SafeReal" => (weights, fill(z, n)),
        "TreeReal" => (weights, fill(x, n)),
        "SymReal and TreeReal" => (weights, [fill(y, n - 1); x]),
        "SymReal and SafeReal" => (weights, [fill(y, n - 1); z]),
        "TreeReal times SymReal" => (fill(x, n), fill(y, n)),
        "SafeReal times SymReal" => (fill(z, n), fill(y, n)),
    )
    @testset "$label" for (label, (a, b)) in inputs
        @test isequal(outcome(() -> sym_dot(a, b)), outcome(() -> pairwise(a, b)))
    end
end
