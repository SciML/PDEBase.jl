using PDEBase
using ModelingToolkit
using SymbolicUtils: SymbolicUtils
using Symbolics
using Test

@testset "subs_alleqs! replaces terms under a Differential" begin
    @variables x y u(..) w(..)
    Dx = Differential(x)
    Dy = Differential(y)

    # A derivative rule applies inside a longer derivative chain.
    eqs = [Dx(Dy(Dx(u(x, y)))) ~ 1]
    subs_alleqs!(eqs, [], Dx(u(x, y)) => w(x, y))
    @test isequal(eqs[1], Dx(Dy(w(x, y))) ~ 1)

    # A rule on a nonlinear term applies under a derivative.
    eqs = [Dx(u(x, y)^2) ~ 1]
    subs_alleqs!(eqs, [], u(x, y)^2 => w(x, y))
    @test isequal(eqs[1], Dx(w(x, y)) ~ 1)

    # A vector of rules and a `Dict` of rules behave the same, on both sides.
    eqs = [1 ~ Dx(u(x, y)^2) + u(x, y)]
    subs_alleqs!(eqs, [u(x, y)^2 => w(x, y), u(x, y) => 3])
    @test isequal(eqs[1], 1 ~ Dx(w(x, y)) + 3)
    eqs = [1 ~ Dx(u(x, y)^2) + u(x, y)]
    subs_alleqs!(eqs, Dict(u(x, y)^2 => w(x, y), u(x, y) => 3))
    @test isequal(eqs[1], 1 ~ Dx(w(x, y)) + 3)

    # Equations and boundary conditions are both rewritten.
    eqs = [Dx(u(x, y)^2) ~ 1]
    bcs = [u(x, y)^2 ~ 0]
    subs_alleqs!(eqs, bcs, u(x, y)^2 => w(x, y))
    @test isequal(eqs[1], Dx(w(x, y)) ~ 1)
    @test isequal(bcs[1], w(x, y) ~ 0)
end

@testset "ex2term returns an unwrapped term" begin
    @parameters t x
    @variables u(..)
    Dt = Differential(t)
    Dx = Differential(x)
    eq = Dt(u(t, x)) ~ Dx(u(t, x)^2)
    bcs = [u(0, x) ~ x, u(t, 0) ~ 0]
    domains = [t ∈ (0.0, 1.0), x ∈ (0.0, 1.0)]
    @named pdesys = PDESystem(eq, bcs, domains, [t, x], [u(t, x)])
    v = VariableMap(pdesys)

    term = Symbolics.unwrap(u(t, x)^2)
    newvar = ex2term(term, v)
    @test !(newvar isa Num)
    @test SymbolicUtils.iscall(newvar)
    @test isequal(collect(SymbolicUtils.arguments(newvar)), Symbolics.unwrap.([t, x]))
    @test nameof(SymbolicUtils.operation(newvar)) == Symbol("⟦" * string(term) * "⟧")
end
