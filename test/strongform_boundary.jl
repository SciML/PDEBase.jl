using PDEBase, ModelingToolkit, Symbolics, Test
using DomainSets: Interval, Rectangle, (..)
using PDEBase: BoxFace
using PDEBase.StrongForm: analyse, Weighted, StateSlots, SlotContext, EssentialBC, NaturalBC, PeriodicBC,
    match_flux, slot_condition, route_natural, essential_condition, periodic_condition,
    boundary_conditions, pair_equations

struct TimeDisc <: PDEBase.AbstractEquationSystemDiscretization
    t::Any
end
PDEBase.get_time(d::TimeDisc) = d.t

bcdata(y) = y^3
Symbolics.@register_symbolic bcdata(y)
customcoef(y) = abs(y - 20)
Symbolics.@register_symbolic customcoef(y)

symeq(a, b) = isequal(Symbolics.simplify(Num(a) - Num(b)), 0)

# Variable map, slot context and parse_bcs boundary map of a system.
function boxsetup(eqs, bcs, domains, ivs, dvs, ps, t)
    @named sys = PDESystem(eqs, bcs, domains, ivs, dvs, ps)
    v = VariableMap(sys, TimeDisc(t))
    orders = Dict(x => d_orders(x, bcs) for x in all_ivs(v))
    return sys, v, PDEBase.parse_bcs(bcs, v, orders)
end

@testset "match_flux: natural-condition matching table (test_misc.out)" begin
    s = StateSlots(1, 2, 1)
    G, N, U, k = s.G, s.N, s.U[1], s.P[1]
    @variables h
    dn = N[1] * G[1] + N[2] * G[2]
    @test symeq(match_flux(-k * dn, dn - h, s), -k * h)
    @test symeq(match_flux(-k * dn, k * dn + 2U - h, s), 2U - h)
    @test symeq(match_flux(-(1 + U^2) * dn, dn - h, s), -(1 + U^2) * h)
    K = [2.0 0.5; 0.5 1.0]
    conorm = N[1] * (K[1, 1] * G[1] + K[1, 2] * G[2]) + N[2] * (K[2, 1] * G[1] + K[2, 2] * G[2])
    @test symeq(match_flux(-conorm, conorm - h, s), -h)
    @test match_flux(-conorm, dn - h, s) === nothing
    # not affine in the gradient
    @test match_flux(-dn, dn^2 - h, s) === nothing
    # only a symbolic proof is accepted (O3); the cross-multiplied, expanded check proves these
    @test symeq(match_flux(-(1 + U)^2 * dn, (1 + 2U + U^2) * dn - h, s), -h)
    @test symeq(match_flux(-sqrt(U) * (1 + U)^2 * dn, sqrt(U) * (1 + 2U + U^2) * dn - h, s), -h)
    # Codex counterexamples to sampling: non-smooth, registered, composed and underflowing
    @test match_flux(G[1] + U * G[2], G[1] + abs(U) * G[2] - 1, s) === nothing
    @test match_flux(G[1] + (2 - U) * G[2], G[1] + abs(U - 2) * G[2] - 1, s) === nothing
    @test match_flux(G[1] + (2 - U) * G[2], G[1] + ifelse(U > 20, U, 2 - U) * G[2] - 1, s) ===
        nothing
    @test match_flux(G[1] + (20 - U) * G[2], G[1] + customcoef(U) * G[2] - 1, s) === nothing
    @test match_flux(G[1] + (20 - U) * G[2], G[1] + sqrt((U - 20)^2) * G[2] - 1, s) === nothing
    @test match_flux(G[1] + exp(-1.0e6 * U^2) * G[2], G[1] - 1, s) === nothing
    # tiny coefficients must not underflow into a false proof
    @test match_flux(1.0e-200 * G[1], 1.0e-200 * (G[1] + G[2]) - 1, s) === nothing
    # extreme coefficient ratios must not underflow or overflow the proportionality factor
    @test symeq(match_flux(1.0e160 * G[1], 1.0e-160 * (G[1] - 1), s), 1.0e160)
    @test symeq(match_flux(1.0e200 * G[1], 1.0e-200 * (G[1] - 1), s), 1.0e200)
    @test symeq(match_flux(1.0e-200 * G[1], 1.0e200 * (G[1] - 1), s), 1.0e-200)
    @test symeq(
        match_flux(1.0e200 * (G[1] + 2 * G[2]), 1.0e-200 * (G[1] + 2 * G[2] - 1), s),
        1.0e200
    )
    @test match_flux(1.0e200 * G[1], 1.0e-200 * (G[1] + G[2]) - 1.0e-200, s) === nothing
    @test match_flux(1.0e200 * (G[1] + G[2]), 1.0e-200 * (G[1] + 2 * G[2]) - 1.0e-200, s) === nothing
    # numeric agreement only sharpens the rejection message
    @test_throws "agree numerically with the conormal of equation 1" route_natural(
        G[1] + tan(U) * G[2] - h, [[G[1] + sin(U) / cos(U) * G[2], 0]], [1, 0], s
    )
end

@testset "routing over several equations' fluxes" begin
    s = StateSlots(2, 2, 0)
    G = s.G
    @variables h
    lap(f) = [-G[2f - 1], -G[2f]]
    n = [1, 0]
    # Neumann on u routes to the u equation only
    e, Φ = route_natural(G[1] - h, [lap(1), lap(2)], n, s)
    @test e == 1 && symeq(Φ, -h)
    # m3: two equations with proportional conormals is an error naming both
    err = try
        route_natural(G[1] - h, [lap(1), 2 .* lap(1)], n, s; label = "Dx(u) ~ h")
    catch ex
        sprint(showerror, ex)
    end
    @test occursin("equations 1 and 2", err)
    # Dn of u against the coupled flux ∇u + χ∇w: write the conormal condition
    χ = 3
    @test_throws "not a conormal condition for any equation's flux; write the conormal condition" route_natural(
        G[1] - h, [lap(1) .+ χ .* lap(2)], n, s
    )
    # raw Dy on an x-face: write the normal derivative
    @test_throws "not a conormal condition for any equation's flux; write the normal derivative" route_natural(
        G[2] - h, [lap(1), lap(2)], n, s
    )
end

@testset "essential extraction" begin
    s = StateSlots(2, 1, 0)
    U, X, T = s.U, s.X, s.T
    f, g = essential_condition(2U[1] + 1 - sin(T), s)
    @test f == 1 && symeq(g, (sin(T) - 1) / 2)
    f, g = essential_condition(U[2] - X[1] * T, s; field = 2)
    @test f == 2 && symeq(g, X[1] * T)
    # m1: two-field essential condition, and u + w ~ 1, rejected cleanly
    @test_throws "Dirichlet data depends on another field" essential_condition(U[1] - U[2], s)
    @test_throws "Dirichlet data depends on another field" essential_condition(U[1] - U[2], s; field = 1)
    @test_throws "Dirichlet data depends on another field" essential_condition(U[1] + U[2] - 1, s; field = 1)
    @test_throws "Dirichlet data depends on another field" essential_condition(U[1] * U[2] - 1, s; field = 1)
    @test_throws "Dirichlet data must be linear in one field" essential_condition(U[1]^2 - 1, s)
    @test_throws "Dirichlet data must be linear in one field" essential_condition(T - 1, s)
end

@testset "box faces from parse_bcs, 2D heat with k" begin
    @parameters t x y k h
    @variables u(..)
    Dt, Dx, Dy = Differential(t), Differential(x), Differential(y)
    bcs = [
        u(0, x, y) ~ 0,
        u(t, 0, y) ~ t * sin(y),
        Dx(u(t, 1, y)) ~ h,
        Dy(u(t, x, 0)) ~ 0,
        k * Dy(u(t, x, 1)) + 2u(t, x, 1) ~ 3,
    ]
    domains = [t ∈ Interval(0.0, 1.0), x ∈ Interval(0.0, 1.0), y ∈ Interval(0.0, 1.0)]
    sys, v, bmap = boxsetup(
        [Dt(u(t, x, y)) ~ Dx(k * Dx(u(t, x, y))) + Dy(k * Dy(u(t, x, y)))], bcs, domains,
        [t, x, y], [u(t, x, y)], [k => 1.0, h => 2.0], t
    )
    s = StateSlots(1, 2, 2)
    ctx = SlotContext(sys, v)
    @test isequal(ctx.sivs, Symbolics.unwrap.([x, y]))
    G, U, X, T, P = s.G, s.U[1], s.X, s.T, s.P
    flux = [[-P[1] * G[1], -P[1] * G[2]]]
    ess, nat, per = boundary_conditions(bmap, ctx, s, flux)
    @test isempty(per)
    @test length(ess) == 1
    @test ess[1].piece == BoxFace(Symbolics.unwrap(x), :lo) && ess[1].field == 1
    @test symeq(ess[1].g, T * sin(X[2]))
    byface = Dict(b.piece => b for b in nat)
    @test length(byface) == 3 && all(b -> b.eq == 1, nat)
    # Dx(u) ~ h on the x-high face: -k h
    @test symeq(byface[BoxFace(Symbolics.unwrap(x), :hi)].Φ, -P[1] * P[2])
    # Dy(u(t, x, 0)) ~ 0 is a natural (zero-flux) condition, not an essential one (S1)
    @test symeq(byface[BoxFace(Symbolics.unwrap(y), :lo)].Φ, 0)
    # Robin: facet bilinear plus facet source
    @test symeq(byface[BoxFace(Symbolics.unwrap(y), :hi)].Φ, 2U - 3)
    # derivatives of trace-free boundary data are expanded and their coordinates slotted
    Bdata = slot_condition(u(t, 0, y) ~ Dy(sin(y)), BoxFace(Symbolics.unwrap(x), :lo), ctx, s)
    @test symeq(Bdata, U - cos(X[2]))
    # a registered function without a derivative rule errors instead of recursing forever
    @test_throws "register the derivative" slot_condition(
        u(t, 0, y) ~ Dy(bcdata(y)), BoxFace(Symbolics.unwrap(x), :lo), ctx, s
    )
end

@testset "coefficients are restricted to the face" begin
    @parameters t x y
    @variables u(..)
    Dt, Dx, Dy = Differential(t), Differential(x), Differential(y)
    bcs = [u(0, x, y) ~ 0, Dx(u(t, 0, y)) ~ 1, u(t, 1, y) ~ x + y]
    domains = [t ∈ Interval(0.0, 1.0), x ∈ Interval(0.0, 1.0), y ∈ Interval(0.0, 1.0)]
    sys, v, bmap = boxsetup(
        [Dt(u(t, x, y)) ~ Dx(Dx(u(t, x, y)) + x * Dy(u(t, x, y))) + Dy(Dy(u(t, x, y)))],
        bcs, domains, [t, x, y], [u(t, x, y)], [], t
    )
    s = StateSlots(1, 2, 0)
    G, X = s.G, s.X
    # conormal on the low x-face is G[1] + X[1] G[2], which is G[1] at X[1] = 0
    ess, nat, per = boundary_conditions(bmap, SlotContext(sys, v), s, [[-G[1] - X[1] * G[2], -G[2]]])
    @test length(nat) == 1 && symeq(only(nat).Φ, 1)
    @test length(ess) == 1 && symeq(only(ess).g, 1 + X[2])
end

@testset "1D: trace never derivative-expanded, raw Dx equals the Dn form" begin
    @parameters t x h
    @variables u(..)
    Dt, Dx = Differential(t), Differential(x)
    domains = [t ∈ Interval(0.0, 1.0), x ∈ Interval(0.0, 1.0)]
    bcs = [u(0, x) ~ 0, Dx(u(t, 0)) ~ 0, Dx(u(t, 1)) ~ h]
    sys, v, bmap = boxsetup(
        [Dt(u(t, x)) ~ Dx(Dx(u(t, x)))], bcs, domains, [t, x], [u(t, x)], [h => 2.0], t
    )
    s = StateSlots(1, 1, 1)
    ctx = SlotContext(sys, v)
    G, N, P = s.G, s.N, s.P
    flux = [[-G[1]]]
    lo, hi = BoxFace(Symbolics.unwrap(x), :lo), BoxFace(Symbolics.unwrap(x), :hi)
    # S1: the trace becomes a gradient slot instead of expanding to zero
    @test symeq(slot_condition(bcs[2], lo, ctx, s), G[1])
    ess, nat, per = boundary_conditions(bmap, ctx, s, flux)
    @test isempty(ess) && isempty(per)
    byface = Dict(b.piece => b for b in nat)
    @test symeq(byface[lo].Φ, 0)
    Φraw = byface[hi].Φ
    # a matched flux holding an unevaluated derivative is refused before code generation
    @variables q(..)
    dq = Differential(s.X[1])(q(s.X[1]))
    @test_throws "unevaluated derivative" boundary_conditions(bmap, ctx, s, [[-G[1] + dq]])
    @test !symeq(Φraw, 0)
    # the Dn form N·G - h with N = +1 gives the same matched flux
    Bdn = substitute(N[1] * G[1] - P[1], Dict(N[1] => 1))
    @test symeq(Φraw, match_flux(-G[1], Bdn, s))
    @test symeq(Φraw, -P[1])
    # inhomogeneous Neumann on the low face: sign flips with the normal (rerun_misc: 2V)
    e, Φ = route_natural(slot_condition(Dx(u(t, 0)) ~ 2, lo, ctx, s), flux, [-1], s)
    @test e == 1 && symeq(Φ, 2)
    # a trace on another face is reported by name, before anything is expanded
    @test_throws "still contains the trace u(t, 1)" slot_condition(Dx(u(t, 0)) ~ u(t, 1), lo, ctx, s)
    @test_throws "time derivative of a trace" slot_condition(Dt(u(t, 0)) ~ 0, lo, ctx, s)
    @test_throws "order 2" slot_condition(Dx(Dx(u(t, 0))) ~ 0, lo, ctx, s)
    @test_throws "nested derivative" slot_condition(Dx(Dt(u(t, 0))) ~ 0, lo, ctx, s)
    @variables z
    @test_throws "derivative in z, which is not an independent variable" slot_condition(
        Differential(z)(u(t, 0)) ~ 0, lo, ctx, s
    )
    @test_throws "derivative of an expression containing a trace" slot_condition(
        Dx(u(t, 0)^2) ~ 0, lo, ctx, s
    )
end

@testset "two fields: essential coupling rejected (m1)" begin
    @parameters t x
    @variables u(..) w(..)
    Dt, Dx = Differential(t), Differential(x)
    domains = [t ∈ Interval(0.0, 1.0), x ∈ Interval(0.0, 1.0)]
    eqs = [Dt(u(t, x)) ~ Dx(Dx(u(t, x))), Dt(w(t, x)) ~ Dx(Dx(w(t, x)))]
    s = StateSlots(2, 1, 0)
    flux = [[-s.G[1]], [-s.G[2]]]
    for bc in (u(t, 0) ~ w(t, 0), u(t, 0) + w(t, 0) ~ 1)
        bcs = [u(0, x) ~ 0, w(0, x) ~ 0, bc]
        sys, v, bmap = boxsetup(eqs, bcs, domains, [t, x], [u(t, x), w(t, x)], [], t)
        @test_throws "Dirichlet data depends on another field" boundary_conditions(
            bmap, SlotContext(sys, v), s, flux
        )
    end
end

@testset "periodic" begin
    @parameters t x y
    @variables u(..) w(..)
    Dt, Dx = Differential(t), Differential(x)
    domains = [t ∈ Interval(0.0, 1.0), x ∈ Interval(0.0, 2.0)]
    bcs = [u(0, x) ~ 0, u(t, 0) ~ u(t, 2)]
    sys, v, bmap = boxsetup(
        [Dt(u(t, x)) ~ Dx(Dx(u(t, x)))], bcs, domains, [t, x], [u(t, x)], [], t
    )
    s = StateSlots(1, 1, 0)
    ess, nat, per = boundary_conditions(bmap, SlotContext(sys, v), s, [[-s.G[1]]])
    @test isempty(ess) && isempty(nat)
    @test length(per) == 1
    # the same pair written twice, either way round, is one periodic condition
    sys2, v2, bmap2 = boxsetup(
        [Dt(u(t, x)) ~ Dx(Dx(u(t, x)))], [u(0, x) ~ 0, u(t, 0) ~ u(t, 2), u(t, 2) ~ u(t, 0)],
        domains, [t, x], [u(t, x)], [], t
    )
    @test length(boundary_conditions(bmap2, SlotContext(sys2, v2), s, [[-s.G[1]]])[3]) == 1
    p = only(per)
    @test p.master == BoxFace(Symbolics.unwrap(x), :lo) &&
        p.mirror == BoxFace(Symbolics.unwrap(x), :hi)
    @test p.field == 1 && p.shift == 2.0

    # boundary data converts between key types
    lo, hi = BoxFace(Symbolics.unwrap(x), :lo), BoxFace(Symbolics.unwrap(x), :hi)
    anykey = PeriodicBC{Any}[]
    push!(anykey, p)
    @test only(anykey) isa PeriodicBC{Any} && only(anykey).mirror == hi && only(anykey).shift == 2.0
    ess = EssentialBC{Any}[]
    push!(ess, EssentialBC(lo, 1, Num(0)))
    nat = NaturalBC{Any}[]
    push!(nat, NaturalBC(hi, 1, Num(1)))
    @test only(ess).piece == lo && only(nat).piece == hi

    bcs = [u(0, x) ~ 0, w(0, x) ~ 0, u(t, 0) ~ w(t, 2)]
    sys, v, bmap = boxsetup(
        [Dt(u(t, x)) ~ Dx(Dx(u(t, x))), Dt(w(t, x)) ~ Dx(Dx(w(t, x)))], bcs, domains,
        [t, x], [u(t, x), w(t, x)], [], t
    )
    s = StateSlots(2, 1, 0)
    # a cross-face condition between two axes is not a periodic pair
    s2d = StateSlots(1, 2, 0)
    function crossface(bc)
        sys2d, v2d, bmap2d = boxsetup(
            [Dt(u(t, x, y)) ~ Dx(Dx(u(t, x, y))) + Differential(y)(Differential(y)(u(t, x, y)))],
            [u(0, x, y) ~ 0, bc],
            [t ∈ Interval(0.0, 1.0), x ∈ Interval(-1.0, 1.0), y ∈ Interval(-1.0, 1.0)], [t, x, y],
            [u(t, x, y)], [], t
        )
        try
            boundary_conditions(bmap2d, SlotContext(sys2d, v2d), s2d, [[-s2d.G[1], -s2d.G[2]]])
            return ""
        catch err
            return sprint(showerror, err)
        end
    end
    for bc in (u(t, -1, y) ~ u(t, x, 1), Differential(y)(u(t, -1, y)) ~ u(t, x, 1))
        msg = crossface(bc)
        @test occursin("on two faces", msg) && !occursin("translation", msg)
    end
    @test_throws "must equate the same field" boundary_conditions(
        bmap, SlotContext(sys, v), s, [[-s.G[1]], [-s.G[2]]]
    )
end

@testset "array parameters and undeclared symbols in boundary conditions" begin
    @parameters t x
    @parameters a[1:2]
    @variables u(..) c
    Dt, Dx = Differential(t), Differential(x)
    domains = [t ∈ Interval(0.0, 1.0), x ∈ Interval(0.0, 1.0)]
    bcs = [u(0, x) ~ 0, u(t, 0) ~ a[1], Dx(u(t, 1)) ~ a[2]]
    sys, v, bmap = boxsetup([Dt(u(t, x)) ~ Dx(Dx(u(t, x)))], bcs, domains, [t, x], [u(t, x)], [a], t)
    ctx = SlotContext(sys, v)
    s = StateSlots(1, 1, length(ctx.params))
    ess, nat, _ = boundary_conditions(bmap, ctx, s, [[-s.G[1]]])
    @test symeq(only(ess).g, s.P[1])
    @test symeq(only(nat).Φ, -s.P[2])
    @test_throws "unresolved symbols" slot_condition(
        u(t, 0) ~ c, BoxFace(Symbolics.unwrap(x), :lo), ctx, s
    )
end

@testset "conormal vanishing identically on a face (weighted r²)" begin
    @parameters t r
    @variables u(..)
    Dt, Dr = Differential(t), Differential(r)
    domains = [t ∈ Interval(0.0, 1.0), r ∈ Interval(0.0, 1.0)]
    eq = Dt(u(t, r)) ~ 1 / r^2 * Dr(r^2 * Dr(u(t, r)))
    function weighted(bcs)
        @named sys = PDESystem([eq], bcs, domains, [t, r], [u(t, r)])
        v = VariableMap(sys, TimeDisc(t))
        bmap = PDEBase.parse_bcs(bcs, v, Dict(x => d_orders(x, bcs) for x in all_ivs(v)))
        return analyse(sys, v, bmap; ibp = Dict(1 => Weighted(r^2)))
    end
    an = weighted([u(0, r) ~ 1, Dr(u(t, 0)) ~ 0, u(t, 1) ~ 0])
    nat = only(an.natural)
    @test nat.piece == BoxFace(Symbolics.unwrap(r), :lo) && nat.eq == 1 && symeq(nat.Φ, 0)
    @test only(an.essential).piece == BoxFace(Symbolics.unwrap(r), :hi)
    an = weighted([u(0, r) ~ 1, r^2 * Dr(u(t, 0)) ~ 0, u(t, 1) ~ 0])
    @test only(an.natural).piece == BoxFace(Symbolics.unwrap(r), :lo) && symeq(only(an.natural).Φ, 0)
    @test_throws "the conormal flux of equation 1 vanishes identically" weighted(
        [u(0, r) ~ 1, Dr(u(t, 0)) ~ 1, u(t, 1) ~ 0]
    )
end

@testset "essential conditions keep the order of bcs" begin
    @parameters x y
    @variables u(..)
    Dx, Dy = Differential(x), Differential(y)
    s = StateSlots(1, 2, 0)
    function essentials(bcs)
        sys, v, bmap = boxsetup(
            [Dx(Dx(u(x, y))) + Dy(Dy(u(x, y))) ~ 0], bcs, [x ∈ Interval(0.0, 1.0), y ∈ Interval(0.0, 1.0)],
            [x, y], [u(x, y)], [], nothing
        )
        ess, _, _ = boundary_conditions(bmap, SlotContext(sys, v), s, [[-s.G[1], -s.G[2]]]; bcs)
        return [(b.piece, b.g) for b in ess]
    end
    left, bottom, right, top = (u(0, y) ~ 1), (u(x, 0) ~ 2), (u(1, y) ~ 3), (u(x, 1) ~ 4)
    faces = [BoxFace(x, :lo), BoxFace(y, :lo), BoxFace(x, :hi), BoxFace(y, :hi)]
    # every condition is kept, in the listed order, whichever way round they are listed
    @test essentials([left, bottom, right, top]) == collect(zip(faces, 1:4))
    @test essentials([top, right, bottom, left]) == collect(zip(reverse(faces), 4:-1:1))
    # the conditions meeting at a corner both come back, in the listed order
    @test essentials([bottom, left]) == [(faces[2], 2), (faces[1], 1)]
    @test essentials([left, bottom]) == [(faces[1], 1), (faces[2], 2)]
end

@testset "over-specified faces" begin
    @parameters t x
    @variables u(..)
    Dt, Dx = Differential(t), Differential(x)
    domains = [t ∈ Interval(0.0, 1.0), x ∈ Interval(0.0, 1.0)]
    s = StateSlots(1, 1, 0)
    function classify(bcs)
        sys, v, bmap = boxsetup([Dt(u(t, x)) ~ Dx(Dx(u(t, x)))], bcs, domains, [t, x], [u(t, x)], [], t)
        return boundary_conditions(bmap, SlotContext(sys, v), s, [[-s.G[1]]]; mass = [s.Ud[1]])
    end
    @test_throws "both give the natural condition of equation 1" classify(
        [u(0, x) ~ 0, Dx(u(t, 0)) ~ 1, Dx(u(t, 0)) ~ 2]
    )
    @test_throws "impose both an essential and a natural condition on field 1" classify(
        [u(0, x) ~ 0, u(t, 0) ~ 1, Dx(u(t, 0)) ~ 2]
    )
    @test_throws "both fix field 1" classify([u(0, x) ~ 0, u(t, 0) ~ 1, u(t, 0) ~ 2])
    initial, left, duplicate = (u(0, x) ~ 0), (u(t, 0) ~ 1), (u(t, 0) ~ 2)
    @test_throws ErrorException(
        "boundary conditions $left on BoxFace(x, :lo) and $duplicate on BoxFace(x, :lo) both fix field 1"
    ) classify([initial, left, duplicate])
    # periodic faces take no other condition on the field
    @test_throws "field 1 is periodic on BoxFace(x, :lo)" classify(
        [u(0, x) ~ 0, u(t, 0) ~ u(t, 1), Dx(u(t, 0)) ~ 1]
    )
    @test_throws "field 1 is periodic on BoxFace(x, :hi)" classify(
        [u(0, x) ~ 0, u(t, 0) ~ u(t, 1), u(t, 1) ~ 3]
    )
    periodic, right = (u(t, 0) ~ u(t, 1)), (u(t, 1) ~ 3)
    @test_throws ErrorException(
        "boundary conditions $periodic and $right on BoxFace(x, :hi) conflict: field 1 is periodic on BoxFace(x, :hi)"
    ) classify([initial, periodic, right])
    # one condition per face is fine
    ess, nat, _ = classify([u(0, x) ~ 0, u(t, 0) ~ 1, Dx(u(t, 1)) ~ 2])
    @test length(ess) == 1 && length(nat) == 1
end

@testset "steady systems: own fields by forced completion" begin
    @parameters x
    @variables u(..) w(..)
    Dx = Differential(x)
    domains = [x ∈ Interval(0.0, 1.0)]
    s = StateSlots(1, 1, 0)
    function steady(bcs)
        sys, v, bmap = boxsetup([Dx(Dx(u(x))) ~ 0], bcs, domains, [x], [u(x)], [], nothing)
        return boundary_conditions(bmap, SlotContext(sys, v), s, [[-s.G[1]]]; mass = [Num(0)])
    end
    @test_throws "impose both an essential and a natural condition on field 1" steady(
        [u(0) ~ 0, Dx(u(0)) ~ 1]
    )
    @test_throws "impose both an essential and a natural condition on field 1" steady(
        [u(0) ~ 0, Dx(u(0)) + u(0) ~ 1]
    )
    @test_throws "field 1 is periodic" steady([u(0) ~ u(1), Dx(u(0)) ~ 1])
    # two fields with no time derivatives: the pairing is ambiguous, so the check is skipped
    s2 = StateSlots(2, 1, 0)
    sys, v, bmap = boxsetup(
        [Dx(Dx(u(x))) ~ 0, Dx(Dx(w(x))) ~ 0], [u(0) ~ 0, Dx(u(0)) ~ 1, w(1) ~ 0], domains,
        [x], [u(x), w(x)], [], nothing
    )
    ess, nat, _ = boundary_conditions(
        bmap, SlotContext(sys, v), s2, [[-s2.G[1]], [-s2.G[2]]]; mass = [Num(0), Num(0)]
    )
    @test length(ess) == 2 && length(nat) == 1
end

@testset "coefficients vanishing on the face in the condition itself" begin
    @parameters t x
    @variables u(..)
    Dt, Dx = Differential(t), Differential(x)
    domains = [t ∈ Interval(0.0, 1.0), x ∈ Interval(0.0, 1.0)]
    s = StateSlots(1, 1, 0)
    # flux of Dt(u) ~ Dx(x * Dx(u))
    function classify(bcs)
        sys, v, bmap = boxsetup([Dt(u(t, x)) ~ Dx(x * Dx(u(t, x)))], bcs, domains, [t, x], [u(t, x)], [], t)
        return boundary_conditions(bmap, SlotContext(sys, v), s, [[-s.X[1] * s.G[1]]]; mass = [s.Ud[1]])
    end
    ess, nat, _ = classify([u(0, x) ~ 0, x * Dx(u(t, 0)) ~ 0, u(t, 1) ~ 0])
    @test only(nat).piece == BoxFace(Symbolics.unwrap(x), :lo) && symeq(only(nat).Φ, 0)
    @test only(ess).piece == BoxFace(Symbolics.unwrap(x), :hi)
    @test_throws "reduces to a nonzero constant on the face" classify(
        [u(0, x) ~ 0, x * Dx(u(t, 0)) ~ 1]
    )
    # codex: with constant diffusion the facet flux does not vanish, so x Dx(u) ~ 0 imposes nothing
    sys, v, bmap = boxsetup(
        [Dt(u(t, x)) ~ Dx(Dx(u(t, x)))], [u(0, x) ~ 0, x * Dx(u(t, 0)) ~ 0], domains, [t, x],
        [u(t, x)], [], t
    )
    @test_throws "reduces to 0 ~ 0 on the face and imposes nothing there" boundary_conditions(
        bmap, SlotContext(sys, v), s, [[-s.G[1]]]; mass = [s.Ud[1]]
    )
    # codex: Dt(u) ~ Dx(Dx(x u)) has facet flux U at x = 0, which no natural condition prescribes
    sys, v, bmap = boxsetup(
        [Dt(u(t, x)) ~ Dx(Dx(x * u(t, x)))], [u(0, x) ~ 0, Dx(u(t, 0)) ~ 0], domains, [t, x],
        [u(t, x)], [], t
    )
    @test_throws "conormal gradient coefficients of equation 1 vanish" boundary_conditions(
        bmap, SlotContext(sys, v), s, [[-s.X[1] * s.G[1] - s.U[1]]]; mass = [s.Ud[1]]
    )
end

@testset "pairing (spec §5.4)" begin
    s = StateSlots(3, 2, 0)
    Ud = s.Ud
    @test pair_equations([Ud[2], 2Ud[1], Ud[3]], s) == [2, 1, 3]
    # algebraic row: needs an explicit pairing; positional is not the fallback
    @test_throws "equation 2 has no time derivative" pair_equations([Ud[1], 0, Ud[2]], s)
    @test pair_equations([Ud[1], 0, Ud[2]], s; pairing = Dict(2 => 3)) == [1, 3, 2]
    @test_throws "time derivatives of fields [1, 2]" pair_equations([Ud[1] + Ud[2], Ud[3]], s)
    @test_throws "but there are 3 fields" pair_equations([Ud[1], 0, Ud[2]], s; pairing = Dict(2 => 4))
    @test_throws "names equation 5" pair_equations([Ud[1], Ud[2], Ud[3]], s; pairing = Dict(5 => 1))
    @test_throws "field 1 is paired with equations 1 and 2" pair_equations(
        [Ud[1], Ud[2]], s; pairing = Dict(2 => 1)
    )
end

@testset "facet normal on a box face is the numeric normal" begin
    @parameters t x y k
    @variables u(..)
    Dt, Dx, Dy = Differential(t), Differential(x), Differential(y)
    rect = Rectangle(0.0 .. 1.0, 0.0 .. 2.0)
    Γr, Γt = boundarypiece(rect, :right), boundarypiece(rect, :top)
    heat = Dt(u(t, x, y)) ~ Dx(k * Dx(u(t, x, y))) + Dy(k * Dy(u(t, x, y)))
    @named sys = PDESystem(
        [heat], [u(0, x, y) ~ 0], [(x, y) ∈ rect, t ∈ Interval(0.0, 1.0)], [t, x, y], [u(t, x, y)], [k]
    )
    v = VariableMap(sys, TimeDisc(t))
    ctx, s = SlotContext(sys, v), StateSlots(1, 2, 1)
    for (Γ, expected) in ((Γr, s.G[1]), (Γt, s.G[2]))
        n = PDEBase.normal(Γ)
        B = slot_condition(n[1] * Dx(u(t, Γ)) + n[2] * Dy(u(t, Γ)) + u(t, Γ) ~ 0, Γ, ctx, s)
        @test symeq(B, expected + s.U[1])
    end
    # a Cartesian derivative of a trace on a box face is accepted with or without the normal
    @test symeq(slot_condition(Dx(u(t, Γr)) ~ 0, Γr, ctx, s), s.G[1])
end

struct BoxDisc <: PDEBase.AbstractBoxDiscretization
    t::Any
end
PDEBase.get_time(d::BoxDisc) = d.t

@testset "valid conormal data is routed without judging its domain" begin
    @testset "clamp data with an infinite bound is finite" begin
        @parameters t x y
        @variables u(..)
        Dt, Dx, Dy = Differential(t), Differential(x), Differential(y)
        rect = Rectangle(0.0 .. 1.0, 0.0 .. 2.0)
        Γl = boundarypiece(rect, :left)
        bcs = [
            u(0, x, y) ~ 0, NormalDerivative(Γl)(u(t, Γl)) ~ clamp(y, 0, Inf), u(t, 1.0, y) ~ 0,
            u(t, x, 0.0) ~ 0, u(t, x, 2.0) ~ 0,
        ]
        @named sys = PDESystem(
            [Dt(u(t, x, y)) ~ Dx(Dx(u(t, x, y))) + Dy(Dy(u(t, x, y)))], bcs,
            [(x, y) ∈ rect, t ∈ Interval(0.0, 1.0)], [t, x, y], [u(t, x, y)], []
        )
        v = VariableMap(sys, BoxDisc(t))
        orders = Dict(z => d_orders(z, bcs, v) for z in all_ivs(v))
        an = analyse(sys, v, PDEBase.parse_bcs(bcs, v, orders, BoxDisc(t)))
        @test only(an.natural).eq == 1
        Φ = substitute(only(an.natural).Φ, Dict(an.slots.X[2] => 0.5); fold = Val(true))
        @test Symbolics.value(Φ) == -0.5
    end
    @testset "a radicand that is negative only by roundoff" begin
        # the length of (1, 1, 1) projected onto the facet plane, defined for every unit normal
        s = StateSlots(1, 3, 0)
        G, N = s.G, s.N
        eq, Φ = route_natural(sum(G .* N) - sqrt(3 - sum(N)^2), [collect(G)], N, s)
        @test eq == 1
        @test Symbolics.value(substitute(Φ, Dict(N[1] => 1, N[2] => 0, N[3] => 0); fold = Val(true))) ≈ sqrt(2)
    end
    @testset "a positive denominator with a linear term" begin
        # 1 + N₁ + N₁² = (N₁ + 1/2)² + 3/4
        s = StateSlots(1, 2, 0)
        G, N = s.G, s.N
        eq, Φ = route_natural((sum(G .* N) - 3) / (1 + N[1] + N[1]^2), [collect(G)], N, s)
        @test eq == 1 && symeq(Φ, 3)
    end

    let s2 = StateSlots(1, 2, 0), g1 = s2.G[1], g2 = s2.G[2], u = s2.U[1]
        # Rational float coefficient (covers `/` branch in `_float_exp`)
        f_rat = match_flux((1.0e160 / (1 + u)) * g1, (1.0e-160 / (1 + u)) * (g1 - 1), s2)
        @test f_rat !== nothing && isequal(Symbolics.simplify(Num(f_rat) - Num(1.0e160 / (1 + u))), 0)

        # Subnormal and near-floatmax scales (cover `|e| > 1022` steps in `_scale_pow2`)
        @test isequal(match_flux(1.0e10 * g1, 1.0e-320 * (g1 - 1), s2), 1.0e10)
        @test isequal(match_flux(1.0e308 * g1, 1.0e-10 * (g1 - 1), s2), 1.0e308)

        # Asymmetric multi-component mismatch (covers `δ > 0` and `e < -1022`)
        @test match_flux(
            1.0e-200 * g1 + 1.0e200 * g2,
            1.0e200 * g1 + 1.0e-200 * g2 - 1.0, s2
        ) === nothing
    end

end
