using PDEBase
using PDEBase.StrongForm
using PDEBase: BoxFace
using PDEBase.StrongForm: ProductRule, Reject, SlotContext, Weighted, check_evaluable,
    expand_strong_derivatives, has_jump, split_divergence
using IntervalSets: var".."
using ModelingToolkit: @named, @parameters, PDESystem, get_bcs
using Symbolics
using SymbolicUtils: operation
using Test

include(joinpath(@__DIR__, "shared", "strongform_identity.jl"))

struct TimeDiscretization <: PDEBase.AbstractEquationSystemDiscretization
    time::Any
end
PDEBase.get_time(d::TimeDiscretization) = d.time

function prepared(eqs, dvs, ivs; t = nothing, ps = Num[], bcs = Equation[], interval = (0.1 .. 1.0))
    @named sys = PDESystem(eqs, bcs, [iv ∈ interval for iv in ivs], ivs, dvs, ps)
    # The preprocessing `symbolic_discretize` applies before the discretizer hooks.
    PDEBase.cardinalize_eqs!(sys)
    sys, replaced = PDEBase.make_pdesys_compatible(sys)
    return sys, PDEBase.VariableMap(sys, TimeDiscretization(t); replaced_vars = replaced)
end

function analysed(eqs, dvs, ivs; ibp = Dict(), kw...)
    sys, v = prepared(eqs, dvs, ivs; kw...)
    return analyse(sys, v, Dict(); ibp), v
end

same(a, b) = isequal(Symbolics.expand(Num(a) - Num(b)), Num(0))

opaque_coefficient(x) = 1 + x^2
@register_symbolic opaque_coefficient(x)

float_coefficient(x::Float64) = x^2 - 0.25
@register_symbolic float_coefficient(x)
@register_derivative float_coefficient(x) 1 2x

mixed_float_coefficient(x::Float64) = x^2 - 0.25
mixed_float_coefficient(x::Float32) = x^2 + 0.75f0
@register_symbolic mixed_float_coefficient(x)
@register_derivative mixed_float_coefficient(x) 1 2x

uniform_float_coefficient(x::Float64) = x^2 - 0.25
uniform_float_coefficient(x::Float32) = x^2 - 0.25f0
@register_symbolic uniform_float_coefficient(x)
@register_derivative uniform_float_coefficient(x) 1 2x

float32_coefficient(x::Float32) = x^2 - 0.25f0
@register_symbolic float32_coefficient(x)
@register_derivative float32_coefficient(x) 1 2x

forbidden_trial(x::Float64) = error("unexpected trial evaluation")
@register_symbolic forbidden_trial(x)

@parameters k
@variables t x y
@variables u(..) w(..) a(..)
Dt, Dx, Dy = Differential(t), Differential(x), Differential(y)
U, W = u(t, x, y), w(t, x, y)

@testset "Cases (i), (ii), (ii-b), (ii-c) in slot form" begin
    # (i) constant coefficient
    an, _ = @test_logs analysed([Dt(U) ~ Dx(k * Dx(U)) + Dy(k * Dy(U)) + x * y + 1], [U], [t, x, y]; t, ps = [k])
    s = an.slots
    X, G, N, P = s.X, s.G, s.N, s.P
    @test (an.nfields, an.dim) == (1, 2)
    @test same(an.mass[1], s.Ud[1])
    @test all(same.(an.flux[1], [-P[1] * G[1], -P[1] * G[2]]))
    @test same(an.remainder[1], -X[1] * X[2] - 1)
    @test all(same.(an.conormal[1], [-P[1] * N[1], -P[1] * N[2]]))
    @test same(an.strong[1], s.Ud[1] - P[1] * s.H[1] - P[1] * s.H[4] - X[1] * X[2] - 1)
    @test reconstruction_error(an, 1) < 1.0e-12

    # (ii) variable coefficient in divergence form
    kxy = 1 + x^2 * y
    an, _ = @test_logs analysed([Dt(U) ~ Dx(kxy * Dx(U)) + Dy(kxy * Dy(U)) + x * y + 1], [U], [t, x, y]; t)
    X, G = an.slots.X, an.slots.G
    @test all(same.(an.flux[1], -(1 + X[1]^2 * X[2]) .* G))
    @test same(an.remainder[1], -X[1] * X[2] - 1)
    @test reconstruction_error(an, 1) < 1.0e-12

    # (ii-b) non-divergence a(x, y)Δu with advection and reaction: the product rule adds ∇a⋅∇u
    axy = 1 + x^2 + y
    eq = Dt(U) ~ axy * (Dx(Dx(U)) + Dy(Dy(U))) - 0.7 * Dx(U) - 0.3 * Dy(U) - 2.5 * U + x * y + 1
    an, _ = @test_logs (:warn, r"equations 1 \(ProductRule\), so .* non-symmetric") analysed([eq], [U], [t, x, y]; t)
    s = an.slots
    X, G = s.X, s.G
    @test all(same.(an.flux[1], -(1 + X[1]^2 + X[2]) .* G))
    @test same(an.remainder[1], 2X[1] * G[1] + G[2] + 0.7G[1] + 0.3G[2] + 2.5s.U[1] - X[1] * X[2] - 1)
    @test reconstruction_error(an, 1) < 1.0e-12
    @test_throws r"needs the product rule, which the Reject\(\) integration-by-parts policy forbids" analysed(
        [eq], [U], [t, x, y]; t, ibp = Dict(1 => Reject())
    )

    # (ii-c) anisotropic tensor with cross terms
    k11, k12, k22 = 2 + x, 0.4 + 0.1y, 1 + y^2
    eq = Dt(U) ~ Dx(k11 * Dx(U) + k12 * Dy(U)) + Dy(k12 * Dx(U) + k22 * Dy(U)) + x * y + 1
    an, _ = @test_logs analysed([eq], [U], [t, x, y]; t, ibp = Dict(eq => Reject()))
    X, G = an.slots.X, an.slots.G
    K11, K12, K22 = 2 + X[1], 0.4 + 0.1X[2], 1 + X[2]^2
    @test all(same.(an.flux[1], [-(K11 * G[1] + K12 * G[2]), -(K12 * G[1] + K22 * G[2])]))
    @test reconstruction_error(an, 1) < 1.0e-12
end

@testset "Case (iii) and the collocation strong kernel at the exact solution" begin
    V = u(x, y)
    ustar = sin(π * x) * cos(π * y) + x^2 * y
    kstar = 1 + ustar^2
    f = expand_derivatives(-(Dx(kstar * Dx(ustar)) + Dy(kstar * Dy(ustar))))
    an, _ = analysed([0 ~ Dx((1 + V^2) * Dx(V)) + Dy((1 + V^2) * Dy(V)) + f], [V], [x, y])
    s = an.slots
    @test all(same.(an.flux[1], -(1 + s.U[1]^2) .* s.G))
    @test isequal(an.mass[1], Num(0))
    @test reconstruction_error(an, 1) < 1.0e-12

    d(ex, ivs...) = foldl((acc, iv) -> expand_derivatives(Differential(iv)(acc)), ivs; init = ex)
    exact = [ustar, d(ustar, x), d(ustar, y), d(ustar, x, x), d(ustar, x, y), d(ustar, y, x), d(ustar, y, y)]
    worst = maximum(1:20) do _
        point = Dict(x => rand(), y => rand())
        u0, gx, gy, hxx, hxy, hyx, hyy = [slot_value(substitute(ex, point), Dict()) for ex in exact]
        vals = Dict(
            s.X[1] => point[x], s.X[2] => point[y], s.U[1] => u0, s.G[1] => gx, s.G[2] => gy,
            s.H[1] => hxx, s.H[2] => hxy, s.H[3] => hyx, s.H[4] => hyy,
        )
        abs(slot_value(an.strong[1], vals))
    end
    @test worst <= 1.0e-13
end

@testset "Appendix A accepted rows" begin
    # Second-order mixed partials
    an, _ = analysed([Dt(U) ~ Dx(Dy(U)) + Dx(Dx(U)) + Dy(Dy(U))], [U], [t, x, y]; t)
    G = an.slots.G
    @test all(same.(an.flux[1], [-G[2] - G[1], -G[2]]))
    @test reconstruction_error(an, 1) < 1.0e-12

    # Multi-field with a coupled flux ∇⋅(D_u∇u + χ∇w)
    @parameters du χ
    eqs = [
        Dt(U) ~ Dx(du * Dx(U) + χ * Dx(W)) + Dy(du * Dy(U) + χ * Dy(W)),
        Dt(W) ~ Dx(Dx(W)) + Dy(Dy(W)) - U * W,
    ]
    an, v = analysed(eqs, [U, W], [t, x, y]; t, ps = [du, χ])
    s = an.slots
    fu, fw = 1, 2  # declared order
    gu, gw = s.G[(2fu - 1):(2fu)], s.G[(2fw - 1):(2fw)]
    @test an.nfields == 2
    @test all(same.(an.flux[1], -s.P[1] .* gu .- s.P[2] .* gw))
    @test same(an.mass[1], s.Ud[fu]) && same(an.mass[2], s.Ud[fw])
    @test length(an.conormal[1]) == 4
    @test all(e -> reconstruction_error(an, e) < 1.0e-12, 1:2)

    # Algebraic row and wave equation as a first-order system, in one dimension
    U1, W1 = u(t, x), w(t, x)
    an, v = analysed([Dt(U1) ~ Dx(Dx(U1)) + W1, 0 ~ Dx(Dx(W1)) + exp(-t) * sin(x)], [U1, W1], [t, x]; t)
    @test isequal(an.mass[2], Num(0))
    @test same(an.remainder[2], -exp(-an.slots.T) * sin(an.slots.X[1]))
    an, v = analysed([Dt(U1) ~ W1, Dt(W1) ~ Dx(Dx(U1))], [U1, W1], [t, x]; t)
    s = an.slots
    @test same(an.mass[1], s.Ud[1]) && same(an.mass[2], s.Ud[2])
    @test same(only(an.flux[2]), -s.G[1])
    @test all(e -> reconstruction_error(an, e) < 1.0e-12, 1:2)

    # Time-dependent coefficient D(t, x)Δu: a timedep flux and a product-rule correction
    an, _ = @test_logs (:warn,) analysed([Dt(U1) ~ (1 + t * x^2) * Dx(Dx(U1))], [U1], [t, x]; t)
    s = an.slots
    @test same(only(an.flux[1]), -(1 + s.T * s.X[1]^2) * s.G[1])
    @test same(an.remainder[1], 2s.T * s.X[1] * s.G[1])

    # ifelse coefficient in divergence form: the flux may jump, and `strong` must not
    # expand that jump into a classical derivative that drops the interface term.
    an, _ = @test_logs analysed([Dt(U1) ~ Dx(ifelse(x < 0.5, 1.0, 3.0) * Dx(U1))], [U1], [t, x]; t)
    @test same(only(an.flux[1]), -ifelse(an.slots.X[1] < 0.5, 1.0, 3.0) * an.slots.G[1])
    @test check_evaluable(only(an.flux[1])) === nothing
    @test_throws r"unevaluated derivative Differential\(X₁, 1\)" check_evaluable(an.strong[1])
end

@testset "Continuous ifelse coefficients keep an evaluable strong residual" begin
    U1 = u(t, x)
    # strong = ∂ₜu - ∂ₓ(c ∂ₓu) = ∂ₜu - c′ ∂ₓu - c ∂ₓ²u, with c and c′ taken from each branch.
    function check_continuous(c, cfun, cprime, xs; ivs = [t, x], U = U1, y0 = 0.3)
        an, _ = @test_logs analysed([Dt(U) ~ Dx(c * Dx(U))], [U], ivs; t)
        @test check_evaluable(an.strong[1]) === nothing
        s = an.slots
        for xv in xs
            vals = random_slot_values(an)
            vals[s.X[1]] = xv
            length(s.X) > 1 && (vals[s.X[2]] = y0)
            expected = vals[s.Ud[1]] - cprime(xv) * vals[s.G[1]] - cfun(xv) * vals[s.H[1]]
            @test slot_value(an.strong[1], vals) ≈ expected
        end
        return an
    end

    # A kink: continuous, with a jump only in the derivative.
    check_continuous(ifelse(x < 0, x, 2x), xv -> xv < 0 ? xv : 2xv, xv -> xv < 0 ? 1.0 : 2.0, (-0.7, 0.6))
    # A kink at a shifted point, with the comparison written the other way around.
    check_continuous(ifelse(x >= 0.5, 3x - 1, x), xv -> xv >= 0.5 ? 3xv - 1 : xv, xv -> xv >= 0.5 ? 3.0 : 1.0, (0.2, 0.8))
    check_continuous(
        ifelse(x < 0, (1 + y)^2 + x, 1 + 2y + y^2),
        xv -> 2.25 + min(xv, 0), xv -> xv < 0 ? 1.0 : 0.0,
        (-0.5, 0.5); ivs = [t, x, y], U = U, y0 = 0.5
    )
    check_continuous(
        ifelse(x^2 < 1, 1 - x^2, 0),
        xv -> abs(xv) < 1 ? 1 - xv^2 : 0.0,
        xv -> abs(xv) < 1 ? -2xv : 0.0,
        (-0.5, 0.5, 2.0)
    )
    check_continuous(
        ifelse(x^2 < 1, ifelse(x < 0, 1 + x, 1 - x), 0),
        xv -> max(1 - abs(xv), 0),
        xv -> abs(xv) < 1 ? -sign(xv) : 0.0,
        (-2.0, -0.5, 0.5, 2.0)
    )
    check_continuous(
        ifelse(x^2 < 1, ifelse(y < 0.5, 1 - x^2, 2 - 2x^2), 0),
        xv -> abs(xv) < 1 ? 1 - xv^2 : 0.0,
        xv -> abs(xv) < 1 ? -2xv : 0.0,
        (-0.5, 0.5, 2.0); ivs = [t, x, y], U = U
    )
    for cond in ((x < 0.5) & (x < 0.75), (x < 0.5) | (x < 0.25))
        check_continuous(
            ifelse(cond, x - 0.5, 0), xv -> min(xv - 0.5, 0), xv -> xv < 0.5 ? 1 : 0,
            (0.2, 0.6, 0.8)
        )
    end
    check_continuous(
        ifelse((x > 0) & (x < 1) & (x < 2), x * (1 - x), 0),
        xv -> 0 < xv < 1 ? xv * (1 - xv) : 0, xv -> 0 < xv < 1 ? 1 - 2xv : 0,
        (-0.2, 0.5, 1.5, 2.5)
    )
    for cond in ((x - 1)^2 < 0, (x < 0.5) & (x >= 0.5))
        check_continuous(ifelse(cond, x, 0), _ -> 0, _ -> 0, (0.0, 0.5, 1.0, 2.0))
    end
    check_continuous(
        ifelse(x^2 < 2, x^3 - 2x, 0),
        xv -> abs(xv) < sqrt(2) ? xv^3 - 2xv : 0,
        xv -> abs(xv) < sqrt(2) ? 3xv^2 - 2 : 0,
        (0.5, 1.0, 2.0)
    )
    check_continuous(
        ifelse(x^2 < 2, x^4 - 2x^2, 0),
        xv -> abs(xv) < sqrt(2) ? xv^4 - 2xv^2 : 0,
        xv -> abs(xv) < sqrt(2) ? 4xv^3 - 4xv : 0,
        (0.5, 1.0, 2.0)
    )
    check_continuous(
        ifelse(x^2 + y^2 < 1, 2 * (x^2 + y^2 - 1), 0),
        xv -> min(2 * (xv^2 + 0.5^2 - 1), 0), xv -> xv^2 + 0.5^2 < 1 ? 4xv : 0,
        (0.3, 0.9); ivs = [t, x, y], U = U, y0 = 0.5
    )
    check_continuous(
        ifelse(x^2 < 2, sin(y)^2 + cos(y)^2 - 1, 0),
        _ -> 0, _ -> 0, (0.5, 2.0); ivs = [t, x, y], U = U
    )
    check_continuous(
        ifelse(x^2 < 2, sin(ifelse(y < 0, 1, 2))^2 + cos(ifelse(y < 0, 1, 2))^2 - 1, 0),
        _ -> 0, _ -> 0, (0.5, 2.0); ivs = [t, x, y], U = U
    )
    # Equal branches.
    check_continuous(ifelse(x < 0.5, 1 + x^2, 1 + x^2), xv -> 1 + xv^2, xv -> 2xv, (0.2, 0.8))
    # A condition on another coordinate: the coefficient does not jump in x.
    check_continuous(
        ifelse(y < 0.5, x, 2x), xv -> xv, xv -> 1.0, (0.3, 0.9); ivs = [t, x, y], U = u(t, x, y)
    )
    check_continuous(
        ifelse(y < 0.5, x, 2x), xv -> 2xv, xv -> 2.0, (0.3, 0.9); ivs = [t, x, y], U = u(t, x, y), y0 = 0.9
    )
    # A kink between a field and a coordinate.
    U2 = u(t, x)
    an, _ = analysed([Dt(U2) ~ Dx(ifelse(U2 < 0, U2, 2U2) * Dx(U2))], [U2], [t, x]; t)
    @test check_evaluable(an.strong[1]) === nothing

    # A jump inside a branch is still a jump, however the outer condition is written.
    an, _ = analysed([Dt(U) ~ Dx(ifelse(y < 0.5, ifelse(x < 0.5, 1.0, 3.0), 2x) * Dx(U))], [U], [t, x, y]; t)
    @test_throws r"unevaluated derivative Differential\(X₁, 1\)" check_evaluable(an.strong[1])
    # Branches that meet nowhere on the switching surface jump.
    an, _ = analysed([Dt(U1) ~ Dx(ifelse(x < 0, x, 2x + 1) * Dx(U1))], [U1], [t, x]; t)
    @test_throws r"unevaluated derivative Differential\(X₁, 1\)" check_evaluable(an.strong[1])
end

@testset "Masked nested switches and registered coefficients" begin
    U1 = u(t, x)
    for c in (
            ifelse(x < 0, ifelse(x < 0, 1, 3), 1),
            ifelse(x < 0, 1, ifelse(x < 0, 3, 1)),
        )
        an, _ = analysed([Dt(U1) ~ Dx(c * Dx(U1))], [U1], [t, x]; t, interval = (-2.0 .. 2.0))
        @test check_evaluable(an.strong[1]) === nothing
        s = an.slots
        for xv in (-1.0, 0.0, 1.0)
            vals = Dict(s.X[1] => xv, s.Ud[1] => 3.0, s.G[1] => 2.0, s.H[1] => 4.0)
            @test slot_value(an.strong[1], vals) ≈ -1.0
        end
    end
    c = ifelse(x <= 0, ifelse(x < 0, 1, 3), 1)
    an, _ = analysed([Dt(U1) ~ Dx(c * Dx(U1))], [U1], [t, x]; t)
    @test_throws r"unevaluated derivative Differential\(X₁, 1\)" check_evaluable(an.strong[1])
    c = ifelse(x < 0.5, ifelse(x < 0.75, x - 0.5, 2x), 0)
    an, _ = analysed([Dt(U1) ~ Dx(c * Dx(U1))], [U1], [t, x]; t)
    @test check_evaluable(an.strong[1]) === nothing
    s = an.slots
    for (xv, expected) in ((0.2, 2.2), (0.6, 3.0), (0.8, 3.0))
        vals = Dict(s.X[1] => xv, s.Ud[1] => 3.0, s.G[1] => 2.0, s.H[1] => 4.0)
        @test slot_value(an.strong[1], vals) ≈ expected
    end
    c = ifelse(x < 0.5, ifelse(x < 0.25, x - 0.5, 2x), 0)
    an, _ = analysed([Dt(U1) ~ Dx(c * Dx(U1))], [U1], [t, x]; t)
    @test_throws r"unevaluated derivative Differential\(X₁, 1\)" check_evaluable(an.strong[1])

    for (offset, continuous) in ((0, true), (1, false))
        c = ifelse(x^2 < 0.25, float_coefficient(x) + offset, 0)
        an, _ = analysed([Dt(U1) ~ Dx(c * Dx(U1))], [U1], [t, x]; t)
        @test check_evaluable(only(an.flux[1])) === nothing
        if continuous
            @test check_evaluable(an.strong[1]) === nothing
            s = an.slots
            for (xv, expected) in ((0.25, 2.75), (0.75, 3.0))
                vals = Dict(s.X[1] => xv, s.Ud[1] => 3.0, s.G[1] => 2.0, s.H[1] => 4.0)
                @test slot_value(an.strong[1], vals) ≈ expected
            end
        else
            @test_throws r"unevaluated derivative Differential\(X₁, 1\)" check_evaluable(an.strong[1])
        end
    end
    c = ifelse(x < 0, float_coefficient(x) + 0.25, 0)
    an, _ = analysed([Dt(U1) ~ Dx(c * Dx(U1))], [U1], [t, x]; t, interval = (-2.0 .. 2.0))
    @test check_evaluable(an.strong[1]) === nothing
    s = an.slots
    for (xv, expected) in ((-0.5, 4.0), (0.5, 3.0))
        vals = Dict(s.X[1] => xv, s.Ud[1] => 3.0, s.G[1] => 2.0, s.H[1] => 4.0)
        @test slot_value(an.strong[1], vals) ≈ expected
    end
    c = ifelse(x^2 < 0.25, mixed_float_coefficient(x), 0)
    an, _ = analysed([Dt(U1) ~ Dx(c * Dx(U1))], [U1], [t, x]; t)
    @test check_evaluable(only(an.flux[1])) === nothing
    s = an.slots
    @test slot_value(only(an.flux[1]), Dict(s.X[1] => 0.25f0, s.G[1] => 1.0f0)) == -0.8125
    @test slot_value(only(an.flux[1]), Dict(s.X[1] => 0.75f0, s.G[1] => 1.0f0)) == 0
    @test_throws r"unevaluated derivative Differential\(X₁, 1\)" check_evaluable(an.strong[1])
    for (callback, points) in (
            (uniform_float_coefficient, (0.25, 0.25f0, 0.75)),
            (float32_coefficient, (0.25f0, 0.75f0)),
        )
        c = ifelse(x^2 < 0.25, callback(x), 0)
        an, _ = analysed([Dt(U1) ~ Dx(c * Dx(U1))], [U1], [t, x]; t)
        @test check_evaluable(an.strong[1]) === nothing
        s = an.slots
        for xv in points
            T = typeof(xv)
            vals = Dict(s.X[1] => xv, s.Ud[1] => T(3), s.G[1] => T(2), s.H[1] => T(4))
            expected = xv < 0.5 ? 2.75 : 3.0
            @test slot_value(an.strong[1], vals) ≈ expected
        end
    end
    identity = sin(forbidden_trial(x))^2 + cos(forbidden_trial(x))^2 - 1
    @test !has_jump(Symbolics.unwrap(ifelse(x^2 < 0.25, identity, 0)), Symbolics.unwrap(x))
    v = forbidden_trial(x) + ifelse(y < 0, 1, 2)
    identity = sin(v)^2 + cos(v)^2 - 1
    @test !has_jump(Symbolics.unwrap(ifelse(x^2 < 0.25, identity, 0)), Symbolics.unwrap(x))
    v = ifelse(y < 0, sin(y)^2 + cos(y)^2, 1)
    identity = forbidden_trial(x) * (v - 1)
    @test !has_jump(Symbolics.unwrap(ifelse(x^2 < 0.25, identity, 0)), Symbolics.unwrap(x))
    c = ifelse(3x < 1.0, float_coefficient(x), 0)
    an, _ = analysed([Dt(U1) ~ Dx(c * Dx(U1))], [U1], [t, x]; t)
    @test_throws r"unevaluated derivative Differential\(X₁, 1\)" check_evaluable(an.strong[1])
end

@testset "Continuity must hold at every switching root" begin
    U1 = u(t, x)
    c = ifelse(x * U1 < 0, U1, 2U1)
    an, _ = analysed([Dt(U1) ~ Dx(c * Dx(U1))], [U1], [t, x]; t)
    s, flux = an.slots, only(an.flux[1])
    @test check_evaluable(flux) === nothing
    for (xv, value) in ((-0.5, -2.0), (0.5, -4.0))
        vals = Dict(s.X[1] => xv, s.U[1] => 2.0, s.G[1] => 1.0)
        @test slot_value(flux, vals) == value
    end
    @test_throws r"unevaluated derivative Differential\(X₁, 1\)" check_evaluable(an.strong[1])

    for c in (ifelse(x * U1 < 0, x, 2x), ifelse(x^2 < 1, 1 - x, 0))
        an, _ = analysed([Dt(U1) ~ Dx(c * Dx(U1))], [U1], [t, x]; t)
        @test_throws r"unevaluated derivative Differential\(X₁, 1\)" check_evaluable(an.strong[1])
    end

    c = ifelse(x * U1 < 0, x * U1, 2x * U1)
    an, _ = analysed([Dt(U1) ~ Dx(c * Dx(U1))], [U1], [t, x]; t)
    @test check_evaluable(an.strong[1]) === nothing
end

@testset "Undefined values at candidate switching roots" begin
    U1 = u(t, x)
    for (branch, expected) in ((sqrt(x), sqrt(0.25)), (log(x), log(0.25)))
        c = ifelse(x^2 < 0.25, branch, 1)
        an, _ = analysed([Dt(U1) ~ Dx(c * Dx(U1))], [U1], [t, x]; t)
        s, flux = an.slots, only(an.flux[1])
        @test check_evaluable(flux) === nothing
        @test slot_value(flux, Dict(s.X[1] => 0.25, s.G[1] => 1.0)) ≈ -expected
        @test slot_value(flux, Dict(s.X[1] => 0.75, s.G[1] => 1.0)) == -1
        @test_throws r"unevaluated derivative Differential\(X₁, 1\)" check_evaluable(an.strong[1])
    end
    c = ifelse(x^2 < 0.25, sqrt(x) - sqrt(0.5), 0)
    an, _ = analysed([Dt(U1) ~ Dx(c * Dx(U1))], [U1], [t, x]; t)
    @test check_evaluable(only(an.flux[1])) === nothing
end

@testset "Partly cancelled quotients can jump" begin
    U1 = u(t, x)
    for c in (
            ifelse(x^2 < 0.25, (x^2 - 0.25) / (x + 0.5), 0),
            ifelse(x^2 < 0.25, (x^2 - 0.25) / (x - 0.5), 0),
            ifelse(sin(x) < 0.5, (sin(x) - 0.5) / (x - π / 6), 0),
            ifelse(x^2 < 2, 1 - x^2, 0),
        )
        an, _ = analysed([Dt(U1) ~ Dx(c * Dx(U1))], [U1], [t, x]; t, interval = (-2.0 .. 2.0))
        @test check_evaluable(only(an.flux[1])) === nothing
        @test_throws r"unevaluated derivative Differential\(X₁, 1\)" check_evaluable(an.strong[1])
    end
    c = ifelse((x < 0.5) & (x > 0.25), x - 0.5, 0)
    an, _ = analysed([Dt(U1) ~ Dx(c * Dx(U1))], [U1], [t, x]; t)
    @test_throws r"unevaluated derivative Differential\(X₁, 1\)" check_evaluable(an.strong[1])
end

@testset "Shared ifelse branches have bounded jump analysis" begin
    c = x
    for i in 1:15
        c = ifelse(x < i, c, c + x - i)
    end
    ex, var = Symbolics.unwrap(c), Symbolics.unwrap(x)
    @test !has_jump(ex, var)
    @test (@allocated has_jump(ex, var)) < 1_000_000

    branch = x
    for i in 1:14
        branch = ifelse(y < i, branch, branch + x - i)
    end
    callback_branch = Symbolics.unwrap(ifelse(x^2 < 0.25, float_coefficient(x) * branch, 0))
    @test !has_jump(callback_branch, var)
    @test (@allocated has_jump(callback_branch, var)) < 5_000_000

    shared = Symbolics.unwrap(x + x^2)
    variables = Symbolics.unwrap.((x, y, x))
    dependencies = map(variables) do variable
        cache = (; dependencies = IdDict{typeof(variable), Bool}())
        PDEBase.StrongForm.jump_depends_on(shared, variable, cache)
    end
    @test dependencies == (true, false, true)

    for coefficient in (1 + x^2, c)
        residual = Symbolics.unwrap(Dx(coefficient * Dx(u(t, x))))
        sivs = [var]
        same_expansion = isequal(expand_strong_derivatives(residual, sivs), Symbolics.expand_derivatives(residual))
        @test same_expansion
        @test isequal(expand_strong_derivatives(residual, sivs), expand_strong_derivatives(residual, sivs))
        reference = @allocated Symbolics.expand_derivatives(residual)
        @test (@allocated expand_strong_derivatives(residual, sivs)) < 2reference + 1_000_000
    end
end

@testset "Rejections" begin
    U1 = u(t, x)
    reject(eq; kw...) = analysed([eq], [U1], [t, x]; t, kw...)
    @test_throws r"^third-order operator needs a mixed or C¹ formulation" reject(
        Dt(U1) + U1 * Dx(U1) + Dx(Dx(Dx(U1))) ~ 0
    )
    @test_throws r"^fourth-order operator needs a mixed or C¹ formulation" reject(Dt(U1) ~ -Dx(Dx(Dx(Dx(U1)))))
    msg = "second derivative not in a divergence-compatible position"
    @test_throws msg reject(Dt(U1) ~ sin(Dx(Dx(U1))))
    @test_throws msg reject(Dt(U1) ~ Dx(U1) * Dx(Dx(U1)))
    @test_throws msg analysed([Dt(U) ~ Dx(Dx(U)) * Dy(Dy(U))], [U], [t, x, y]; t)
    @test_throws r"is not differentiable; write the equation in divergence form or register the derivative" reject(
        Dt(U1) ~ ifelse(x < 0.5, 1.0, 3.0) * Dx(Dx(U1))
    )
    @test_throws r"unresolved symbols .* register the derivative" reject(Dt(U1) ~ a(x) * Dx(Dx(U1)))

    # The true order wins over the divergence-position message.
    @test_throws r"^third-order operator" reject(Dt(U1) ~ sin(Dx(Dx(Dx(U1)))))
    @test_throws r"^third-order operator" reject(Dt(U1) ~ Dx(Dx(U1)) * Dx(Dx(Dx(U1))))

    # Discontinuous coefficients, listed or caught through a piecewise or NaN derivative.
    for c in (mod(x, 0.5), rem(x, 0.5), clamp(x, 0.2, 0.8))
        @test_throws "is not differentiable" reject(Dt(U1) ~ c * Dx(Dx(U1)))
    end
    # A jump under a derivative that gets expanded would lose its delta; only the flux keeps it.
    jump = ifelse(x < 0.5, 1.0, 3.0)
    for rhs in (Dx(jump * U1), Dx(jump) * Dx(U1), Dx(Dx(jump * U1)))
        @test_throws "is not differentiable; write the equation in divergence form" reject(Dt(U1) ~ rhs)
    end
    @test reject(Dt(U1) ~ Dx(jump * Dx(U1)))[1] isa StrongFormAnalysis
    # The same holds for a mass coefficient.
    @test_throws "is not differentiable" reject(Dx(jump) * Dt(U1) ~ Dx(Dx(U1)))
    @test_throws "is not differentiable" reject(Dt(U1) + Dx(jump) * Dt(U1) ~ 0)
    @test_throws r"^expression .* is not differentiable" reject(Dt(U1) ~ Dx(sign(U1)) + Dx(Dx(U1)))
    # Continuous non-smooth coefficients still cannot take the product rule (M1).
    @test_throws r"^coefficient .* is not differentiable" reject(Dt(U1) ~ abs(x - 0.5) * Dx(Dx(U1)))
    # Continuous non-smooth fluxes of the state may be differentiated; correct almost everywhere.
    for flux in (abs(U1), U1 * abs(U1), max(U1, 0)^2)
        an, _ = @test_logs reject(Dt(U1) ~ Dx(flux) + Dx(Dx(U1)))
        @test reconstruction_error(an, 1) < 1.0e-12
    end
    is_piecewise = PDEBase.StrongForm.is_piecewise
    # `mod` is recognised by name, not by the shape of Symbolics' derivative, which varies between versions.
    @test !PDEBase.StrongForm.is_smooth(Symbolics.unwrap(mod(x, 0.5)), Symbolics.unwrap(x))
    @test !PDEBase.StrongForm.is_smooth(Symbolics.unwrap(rem(x, 0.5)), Symbolics.unwrap(x))
    @test !is_piecewise(Symbolics.unwrap(Symbolics.derivative(sin(x) * ifelse(y < 0.5, 1, 2), x)), Symbolics.unwrap(x))
end

@testset "Weighted(r²) gives the symmetric spherical form" begin
    @variables r
    @variables q(..)
    Dr = Differential(r)
    Q = q(t, r)
    eq = Dt(Q) ~ 1 / r^2 * Dr(r^2 * Dr(Q))
    an, _ = @test_logs analysed([eq], [Q], [t, r]; t, ibp = Dict(eq => Weighted(r^2)))
    s = an.slots
    @test same(an.mass[1], s.X[1]^2 * s.Ud[1])
    @test same(only(an.flux[1]), -s.X[1]^2 * s.G[1])
    @test isequal(an.remainder[1], Num(0))
    an, _ = @test_logs (:warn, r"ProductRule") analysed([eq], [Q], [t, r]; t)
    @test same(only(an.flux[1]), -an.slots.G[1])
    @test same(an.remainder[1] * an.slots.X[1], -2an.slots.G[1])
end

@testset "Integration-by-parts policies keyed through preprocessing" begin
    U1 = u(t, x)
    eq = Dt(U1) ~ (1 + x^2) * Dx(Dx(U1))
    @test_throws "Reject() integration-by-parts policy forbids" analysed([eq], [U1], [t, x]; t, ibp = Dict(eq => Reject()))
    flipped = (1 + x^2) * Dx(Dx(U1)) ~ Dt(U1)
    @test_throws "Reject()" analysed([eq], [U1], [t, x]; t, ibp = Dict(flipped => Reject()))
    @test_throws "matches no equation of the system" analysed(
        [eq], [U1], [t, x]; t, ibp = Dict((Dt(U1) ~ Dx(Dx(U1))) => Reject())
    )
    @test_throws "matches no equation of the system" analysed([eq], [U1], [t, x]; t, ibp = Dict(2 => Reject()))
    @test_throws "ibp keys must be Equations or integer indices" analysed(
        [eq], [U1], [t, x]; t, ibp = Dict((Dt(U1) - (1 + x^2) * Dx(Dx(U1))) => Reject())
    )

    # A coefficient whose derivative simplifies to zero needs no correction.
    eq = Dt(U1) ~ (sin(x)^2 + cos(x)^2) * Dx(Dx(U1))
    an, _ = @test_logs analysed([eq], [U1], [t, x]; t, ibp = Dict(eq => Reject()))
    @test isequal(an.remainder[1], Num(0))
    G, R, corrected = split_divergence([(sin(x)^2 + cos(x)^2) * Dx(Dx(U1))], [x])
    @test isempty(R) && !corrected
end

@testset "More integration-by-parts cases" begin
    U1 = u(t, x)
    # Mixed partial whose coefficient depends on the outer differentiation variable.
    an, _ = @test_logs (:warn,) analysed([Dt(U) ~ x * Dx(Dy(U))], [U], [t, x, y]; t)
    s = an.slots
    @test all(same.(an.flux[1], [-s.X[1] * s.G[2], Num(0)]))
    @test same(an.remainder[1], s.G[2])
    @test reconstruction_error(an, 1) < 1.0e-12

    # The warning names the policy that generated the correction.
    eq = Dt(U1) ~ (1 + x^2) * Dx(Dx(U1))
    @test_logs (:warn, r"equations 1 \(Weighted") analysed([eq], [U1], [t, x]; t, ibp = Dict(eq => Weighted(x)))

    # Conflicting keys for one equation.
    @test_throws "matched by ibp keys with different policies" analysed(
        [eq], [U1], [t, x]; t, ibp = Dict(eq => Reject(), 1 => ProductRule())
    )
    @test_logs (:warn,) analysed([eq], [U1], [t, x]; t, ibp = Dict(eq => Weighted(x^2), 1 => Weighted(x^2)))

    # Keys written with array-variable fields match after flattening.
    @variables (q(..))[1:2]
    Q1, Q2 = q(t, x)[1], q(t, x)[2]
    eqs = [Dt(Q1) ~ (1 + x^2) * Dx(Dx(Q1)), Dt(Q2) ~ Dx(Dx(Q2))]
    @test_throws "Reject()" analysed(eqs, [q(t, x)], [t, x]; t, ibp = Dict(eqs[1] => Reject()))

    # Derivatives of constants are dropped when distributing.
    @test isequal(PDEBase.StrongForm.distribute_derivatives(Dx(U1 + 2)), Symbolics.unwrap(Dx(U1)))
end

@testset "Opaque coefficients in divergence form" begin
    U1 = u(t, x)
    an, _ = @test_logs analysed([Dt(U1) ~ Dx(opaque_coefficient(x) * Dx(U1))], [U1], [t, x]; t)
    s = an.slots
    @test same(only(an.flux[1]), -opaque_coefficient(s.X[1]) * s.G[1])
    @test isequal(an.remainder[1], Num(0))
    # The strong residual keeps the derivative of the opaque coefficient, in slot coordinates.
    rebuilt = an.mass[1] + total_derivative(only(an.flux[1]), 1, s, 1) + an.remainder[1]
    @test same(an.strong[1], rebuilt)
    @test_throws r"unevaluated derivative Differential\(X₁, 1\)\(.*opaque_coefficient\(X₁\)\)" check_evaluable(
        an.strong[1]
    )
    @test check_evaluable(only(an.flux[1])) === nothing
    @test all(ex -> check_evaluable(ex) === nothing, vcat(an.mass, an.remainder, an.conormal...))
    # In non-divergence form the product rule would need its derivative.
    @test_throws "is not differentiable" analysed([Dt(U1) ~ opaque_coefficient(x) * Dx(Dx(U1))], [U1], [t, x]; t)
end

@testset "Fields follow the declared order, not the order of discovery" begin
    U1, W1 = u(t, x), w(t, x)
    eqs = [Dt(W1) ~ Dx(Dx(W1)) + U1, Dt(U1) ~ Dx(2 * Dx(U1))]
    # Whichever order `depvars` discovers the fields in, one of the two declarations differs from it.
    for declared in ([U1, W1], [W1, U1])
        an, v = analysed(eqs, declared, [t, x]; t)
        @test Set(operation.(Symbolics.unwrap.(depvars(v)))) == Set(operation.(Symbolics.unwrap.(declared)))
        s = an.slots
        iu, iw = findfirst(isequal(U1), declared), findfirst(isequal(W1), declared)
        @test same(an.mass[1], s.Ud[iw]) && same(an.mass[2], s.Ud[iu])
        @test same(only(an.flux[1]), -s.G[iw]) && same(only(an.flux[2]), -2s.G[iu])
        @test same(an.remainder[1], -s.U[iu])
        @test all(e -> reconstruction_error(an, e) < 1.0e-12, 1:2)
    end

    # Array variables keep their declared element order after flattening.
    @variables (q(..))[1:2]
    Q1, Q2 = q(t, x)[1], q(t, x)[2]
    an, _ = analysed([Dt(Q2) ~ Dx(Dx(Q2)) + Q1, Dt(Q1) ~ Dx(Dx(Q1))], [q(t, x)], [t, x]; t)
    s = an.slots
    @test same(an.mass[1], s.Ud[2]) && same(an.remainder[1], -s.U[1])
    @test all(e -> reconstruction_error(an, e) < 1.0e-12, 1:2)
end

@testset "Array parameters get one slot per element" begin
    U1 = u(t, x)
    @parameters ap[1:2]
    an, _ = analysed([Dt(U1) ~ ap[1] * Dx(Dx(U1)) + ap[2] * k], [U1], [t, x]; t, ps = [k, ap])
    s = an.slots
    @test length(s.P) == 3
    @test same(only(an.flux[1]), -s.P[2] * s.G[1])
    @test same(an.remainder[1], -s.P[3] * s.P[1])
    @test reconstruction_error(an, 1) < 1.0e-12
end

@testset "split_divergence on its own" begin
    G, R, corrected = split_divergence([Dx(Dx(U)), x * Dy(Dy(U))], [x, y])
    @test isequal(G, [Dx(U), x * Dy(U)])
    @test isempty(R) && !corrected
end

function analysed_with_bcs(eqs, dvs, ivs, bcs; ibp = Dict(), kw...)
    sys, v = prepared(eqs, dvs, ivs; bcs, kw...)
    orders = Dict(iv => PDEBase.d_orders(iv, get_bcs(sys)) for iv in PDEBase.all_ivs(v))
    return analyse(sys, v, PDEBase.parse_bcs(get_bcs(sys), v, orders); ibp), v
end

face(iv, side) = BoxFace(Symbolics.unwrap(iv), side)
param_slot(an, v, p) = an.slots.P[findfirst(isequal(Symbolics.unwrap(p)), SlotContext(nothing, v; fields = depvars(v)).params)]

@testset "Boundary conditions through analyse" begin
    U1, W1 = u(t, x), w(t, x)

    # 1D heat, Dirichlet at both ends
    an, v = analysed_with_bcs(
        [Dt(U1) ~ Dx(Dx(U1))], [U1], [t, x], [u(0.1, x) ~ 0, u(t, 0.1) ~ sin(t), u(t, 1.0) ~ 2]; t
    )
    @test an isa StrongFormAnalysis{BoxFace}
    @test isempty(an.natural) && isempty(an.periodic)
    ess = Dict(b.piece => b for b in an.essential)
    @test same(ess[face(x, :lo)].g, sin(an.slots.T)) && same(ess[face(x, :hi)].g, 2)
    @test all(b -> b.field == 1, an.essential)
    @test reconstruction_error(an, 1) < 1.0e-12

    # 2D heat with k: Dirichlet, Neumann rescaled to -k h, Robin as facet bilinear plus source
    @parameters h
    bcs = [
        u(0.1, x, y) ~ 0, u(t, 0.1, y) ~ 0, Dx(u(t, 1.0, y)) ~ h,
        -k * Dy(u(t, x, 0.1)) + 2u(t, x, 0.1) ~ 3,
    ]
    an, v = analysed_with_bcs(
        [Dt(U) ~ Dx(k * Dx(U)) + Dy(k * Dy(U))], [U], [t, x, y], bcs; t, ps = [k, h]
    )
    K, H = param_slot(an, v, k), param_slot(an, v, h)
    @test length(an.essential) == 1 && same(only(an.essential).g, 0)
    nat = Dict(b.piece => b for b in an.natural)
    @test same(nat[face(x, :hi)].Φ, -K * H)
    @test same(nat[face(y, :lo)].Φ, 2an.slots.U[1] - 3)
    @test reconstruction_error(an, 1) < 1.0e-12

    # spherical-like, weighted by r²: Neumann at the inner radius, Dirichlet at the outer
    @variables r
    @variables q(..)
    Dr = Differential(r)
    Q = q(t, r)
    eq = Dt(Q) ~ 1 / r^2 * Dr(r^2 * Dr(Q))
    an, v = analysed_with_bcs(
        [eq], [Q], [t, r], [q(0.1, r) ~ 0, Dr(q(t, 0.1)) ~ 2, q(t, 1.0) ~ 1];
        t, ibp = Dict(eq => Weighted(r^2))
    )
    # the conormal on r = 0.1 is r² ∂ₙq, so Dr(q) ~ 2 there contributes 0.1² ⋅ 2
    @test only(an.natural).piece == face(r, :lo)
    @test slot_value(only(an.natural).Φ, Dict()) ≈ 0.02
    @test only(an.essential).piece == face(r, :hi) && same(only(an.essential).g, 1)
    @test reconstruction_error(an, 1) < 1.0e-12

    # periodic
    an, v = analysed_with_bcs(
        [Dt(U1) ~ Dx(Dx(U1))], [U1], [t, x], [u(0.1, x) ~ 0, u(t, 0.1) ~ u(t, 1.0)]; t
    )
    p = only(an.periodic)
    @test (p.master, p.mirror, p.field) == (face(x, :lo), face(x, :hi), 1)
    @test p.shift ≈ 0.9
    @test isempty(an.essential) && isempty(an.natural)

    # two fields: the Neumann condition on w routes to the w equation, rescaled by its 2
    eqs = [Dt(U1) ~ Dx(Dx(U1)), Dt(W1) ~ Dx(2 * Dx(W1)) + U1]
    bcs = [u(0.1, x) ~ 0, w(0.1, x) ~ 0, u(t, 0.1) ~ 0, Dx(w(t, 1.0)) ~ 1]
    an, v = analysed_with_bcs(eqs, [U1, W1], [t, x], bcs; t)
    @test only(an.essential).field == 1 && only(an.essential).piece == face(x, :lo)
    nat = only(an.natural)
    @test nat.eq == 2 && nat.piece == face(x, :hi) && same(nat.Φ, -2)
    @test all(e -> reconstruction_error(an, e) < 1.0e-12, 1:2)

    # Keller–Segel: no-flux on u and Dirichlet on w share a face, in either order
    eqs = [Dt(U1) ~ Dx(Dx(U1) - U1 * Dx(W1)), Dt(W1) ~ Dx(Dx(W1)) + U1 - W1]
    noflux = Dx(u(t, 0.1)) - u(t, 0.1) * Dx(w(t, 0.1)) ~ 0
    for bcs in (
            [u(0.1, x) ~ 1, w(0.1, x) ~ 0, w(t, 0.1) ~ 0, noflux],
            [u(0.1, x) ~ 1, w(0.1, x) ~ 0, noflux, w(t, 0.1) ~ 0],
        )
        an, v = analysed_with_bcs(eqs, [U1, W1], [t, x], bcs; t)
        @test only(an.essential).field == 2
        nat = only(an.natural)
        @test nat.eq == 1 && nat.piece == face(x, :lo) && same(nat.Φ, 0)
    end

    # outputs follow the order of the system's bcs, not the boundary map's
    bcs = [
        u(0.1, x, y) ~ 0, u(t, x, 1.0) ~ 1, u(t, 0.1, y) ~ 2, u(t, x, 0.1) ~ 3, u(t, 1.0, y) ~ 4,
    ]
    an, v = analysed_with_bcs([Dt(U) ~ Dx(Dx(U)) + Dy(Dy(U))], [U], [t, x, y], bcs; t)
    @test [b.piece for b in an.essential] == [face(y, :hi), face(x, :lo), face(y, :lo), face(x, :hi)]
    @test all(same.([b.g for b in an.essential], 1:4))

    # equation errors come before boundary errors
    @test_throws "third-order" analysed_with_bcs(
        [Dt(U1) ~ Dx(Dx(Dx(U1)))], [U1], [t, x], [u(0.1, x) ~ 0, u(t, 0.1)^2 ~ 1]; t
    )
    @test_throws "Dirichlet data must be linear in one field" analysed_with_bcs(
        [Dt(U1) ~ Dx(Dx(U1))], [U1], [t, x], [u(0.1, x) ~ 0, u(t, 0.1)^2 ~ 1]; t
    )
end
