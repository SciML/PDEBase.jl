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

@testset "subs_alleqs! substitutes constants under a Differential" begin
    @variables x u(..)
    Dx = Differential(x)
    for value in (1 + 2im, 1.0 + 0.0im, 1 // 2)
        @testset "$(typeof(value))" begin
            eq = Dx(u(x)) ~ u(x)
            eqs = [eq]
            subs_alleqs!(eqs, u(x) => value)
            constant = convert(typeof(eq.lhs), value)
            @test isequal(eqs[1], Dx(constant) ~ constant)
            expanded = expand_derivatives(eqs[1].lhs)
            @test isequal(SymbolicUtils.unwrap_const(expanded), 0)
        end
    end

    value = [1.0, 2.0]
    eq = Dx(u(x)) ~ u(x)
    eqs = [eq]
    subs_alleqs!(eqs, u(x) => value)
    constant = convert(typeof(eq.lhs), value)
    @test isequal(only(eqs), Dx(constant) ~ constant)

    # Symbolics expands derivatives of the vector's scalar components.
    lhs = only(eqs).lhs
    op = SymbolicUtils.operation(lhs)
    arg = only(SymbolicUtils.arguments(lhs))
    expanded = [SymbolicUtils.unwrap_const(expand_derivatives(op(arg[i]))) for i in eachindex(value)]
    @test isequal(expanded, [0, 0])
end

@testset "pde_substitute preserves derivative rewriting" begin
    @variables x y u(..)
    Dx = Differential(x)
    derivative = Symbolics.unwrap(Dx(u(x)))
    @test pde_substitute(derivative, Dict(y => 0)) === derivative
    @test isequal(pde_substitute(derivative, [x => 0]), Symbolics.unwrap(Dx(u(0))))
    @test isequal(
        pde_substitute(derivative, u(x) => Dx(u(x))),
        Symbolics.unwrap((Dx^2)(u(x)))
    )

    eqs = fill(u(x) ~ u(x), 2)
    subs_alleqs!(eqs, u(x) => nothing)
    @test all(
        eq -> SymbolicUtils.unwrap_const(eq.lhs) === nothing &&
            SymbolicUtils.unwrap_const(eq.rhs) === nothing, eqs
    )
    eqs = [u(x) ~ u(x)]
    subs_alleqs!(eqs, u(x) => y)
    @test isequal(only(eqs), y ~ y)
end

@testset "subs_alleqs! shares work across a symbolic DAG" begin
    @variables x y
    expr, expected = x, y
    for _ in 1:14
        expr = sin(expr) + cos(expr)
        expected = sin(expected) + cos(expected)
    end
    template = [expr ~ sin(expr)]
    rules = [x => y]
    subs_alleqs!(copy(template), rules)
    eqs = copy(template)
    bytes = @allocated subs_alleqs!(eqs, rules)
    @test isequal(only(eqs), expected ~ sin(expected))
    @test bytes < 4_000_000
end

@testset "subs_alleqs! shares a large set of rules across equations" begin
    @variables x
    xs = [Symbolics.variable(:a, i) for i in 1:200]
    ys = [Symbolics.variable(:b, i) for i in 1:200]
    expr, expected = sum(sin, xs), sum(sin, ys)
    template = [expr + i * x ~ expr - i * x for i in 1:20]
    rules = xs .=> ys
    subs_alleqs!(copy(template), rules)
    eqs = copy(template)
    bytes = @allocated subs_alleqs!(eqs, rules)
    @test isequal(eqs, [expected + i * x ~ expected - i * x for i in 1:20])
    @test bytes < 1_000_000
end

@testset "subs_alleqs! preserves identity-keyed rules" begin
    @variables x
    a = setmetadata(Symbolics.unwrap(x), Int, 11)
    b = setmetadata(Symbolics.unwrap(x), Int, 22)
    @test isequal(a, b)
    @test a !== b
    eqs = [a ~ b]
    subs_alleqs!(eqs, IdDict(a => 1, b => 2))
    @test isequal(only(eqs), Equation(1, 2))
end

@testset "subs_alleqs! reconstructs complex equation sides" begin
    @variables x y
    eqs = [x ~ y]
    subs_alleqs!(eqs, [x => 1 + 2im, y => 3 + 4im])
    @test only(eqs) isa Equation
    @test isequal(SymbolicUtils.unwrap_const(only(eqs).lhs), 1 + 2im)
    @test isequal(SymbolicUtils.unwrap_const(only(eqs).rhs), 3 + 4im)
end

@testset "subs_alleqs! avoids rebuilding wide unchanged expressions" begin
    @variables x y z
    xs = [Symbolics.variable(:wide, i) for i in 1:10_000]
    expr = sum(sin, xs)
    template = [expr ~ x]
    rules = [y => z]
    subs_alleqs!(copy(template), rules)
    eqs = copy(template)
    bytes = @allocated subs_alleqs!(eqs, rules)
    @test isequal(eqs, template)
    @test bytes < 4_000_000

    empty_rules = Pair[]
    subs_alleqs!(copy(template), empty_rules)
    empty_eqs = copy(template)
    empty_bytes = @allocated subs_alleqs!(empty_eqs, empty_rules)
    @test isequal(empty_eqs, template)
    @test empty_bytes < 100_000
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
