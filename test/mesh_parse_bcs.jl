using PDEBase
using PDEBase: PieceBoundary, Essential, Natural, Robin
using ModelingToolkit
import Symbolics
using Symbolics: Num, unwrap
using SciMLBase
using Test
import DomainSets
using DomainSets: Interval

# A backend mesh implementing the mesh-domain interface, as in test/mesh_domain.jl.
struct PipelineMesh end
PDEBase.meshdim(::PipelineMesh) = 2
PDEBase.facetset_names(::PipelineMesh) = (:inlet, :wall, :outlet)
PDEBase.cellset_names(::PipelineMesh) = (:all,)
PDEBase.contains_point(::PipelineMesh, p) = all(c -> 0 <= c <= 1, p)

struct DummyMeshDiscretization <: PDEBase.AbstractMeshDiscretization
    time::Any
    captured::Base.RefValue{Any}
end
PDEBase.get_time(disc::DummyMeshDiscretization) = disc.time

struct StopAtBoundaryMap <: Exception end

# Stores the parsed boundary map and stops the pipeline there.
function PDEBase.check_boundarymap(bmap, v::VariableMap, disc::DummyMeshDiscretization)
    disc.captured[] = (bmap, v)
    throw(StopAtBoundaryMap())
end

@parameters t x y k α
@variables u(..)
Dt, Dx, Dy = Differential(t), Differential(x), Differential(y)
Ω = MeshDomain(PipelineMesh())
Γ_in, Γ_wall, Γ_out = (boundarypiece(Ω, n) for n in (:inlet, :wall, :outlet))
Dn_wall, Dn_out = NormalDerivative(Γ_wall), NormalDerivative(Γ_out)
heat = Dt(u(t, x, y)) ~ k * (Dx(Dx(u(t, x, y))) + Dy(Dy(u(t, x, y))))
domains = [(x, y) ∈ Ω, t ∈ Interval(0.0, 1.0)]

function run_to_boundarymap(bcs)
    @named pdesys = PDESystem([heat], bcs, domains, [t, x, y], [u(t, x, y)], [k, α])
    disc = DummyMeshDiscretization(t, Ref{Any}(nothing))
    @test_throws StopAtBoundaryMap SciMLBase.symbolic_discretize(pdesys, disc)
    return disc.captured[]..., disc
end

@testset "symbolic_discretize reaches parse_bcs for a mesh system" begin
    bcs = [
        u(t, Γ_in) ~ sin(t),
        Dn_wall(u(t, Γ_wall)) ~ 0,
        k * Dn_out(u(t, Γ_out)) + α * u(t, Γ_out) ~ α * 0.3,
        u(0, x, y) ~ 0,
    ]
    bmap, v, disc = run_to_boundarymap(bcs)
    uop = operation(unwrap(u(t, x, y)))
    @test isequal(collect(keys(bmap)), [uop])
    @test issetequal(keys(bmap[uop]), Any[unwrap(t), Γ_in, Γ_wall, Γ_out])

    for (Γ, kind, order) in ((Γ_in, Essential(), 0), (Γ_wall, Natural(), 1), (Γ_out, Robin(), 1))
        b = only(bmap[uop][Γ])
        @test b isa PieceBoundary
        @test b.piece == Γ
        @test b.kind == kind
        @test b.order == order
        @test isequal(b.u, unwrap(u(t, Γ)))
        @test isequal(b.depvars, [unwrap(u(t, x, y))])
    end
    ic = only(bmap[uop][unwrap(t)])
    @test ic isa LowerBoundary
    @test isequal(ic.u, unwrap(u(0, x, y)))
    @test isequal(ic.x, unwrap(t))

    ics, bcmap = PDEBase.split_ics_bcs(bmap, v, disc)
    @test isequal(ics, [ic])
    @test issetequal(keys(bcmap[uop]), [Γ_in, Γ_wall, Γ_out])
    @test bcmap[uop][Γ_wall] == bmap[uop][Γ_wall]
end

@testset "mesh traces: time derivatives and ODE variables" begin
    @variables w(..)
    eqs = [heat, Dt(w(t)) ~ -w(t)]
    bcs = [u(0, x, y) ~ 0, w(0) ~ 1, Dt(u(t, Γ_in)) ~ 1, u(t, Γ_out) ~ w(t), Dn_wall(Dn_wall(u(t, Γ_wall))) ~ 0]
    @named pdesys = PDESystem(eqs, bcs, domains, [t, x, y], [u(t, x, y), w(t)], [k, α])
    disc = DummyMeshDiscretization(t, Ref{Any}(nothing))
    @test_throws StopAtBoundaryMap SciMLBase.symbolic_discretize(pdesys, disc)
    bmap, v = disc.captured[]
    uop = operation(unwrap(u(t, x, y)))
    inlet = only(bmap[uop][Γ_in])
    @test inlet.kind == Essential()
    @test inlet.order == 0
    outlet = only(bmap[uop][Γ_out])
    @test outlet.kind == Essential()
    @test issetequal(outlet.depvars, [unwrap(u(t, x, y)), unwrap(w(t))])
    @test only(bmap[uop][Γ_wall]).order == 2
end

@testset "mesh parse_bcs errors" begin
    @named pdesys = PDESystem(
        [heat], [u(0, x, y) ~ 0, Dn_wall(u(t, Γ_out)) ~ 0], domains, [t, x, y], [u(t, x, y)], [k, α]
    )
    disc = DummyMeshDiscretization(t, Ref{Any}(nothing))
    err = try
        SciMLBase.symbolic_discretize(pdesys, disc)
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("write the trace on the operator's piece", err.msg)
    @test disc.captured[] === nothing

    # A condition on a mesh must be a trace; `u(t, 0, y)` has no interval to be an endpoint of.
    @named endpoint = PDESystem(
        [heat], [u(0, x, y) ~ 0, u(t, 0, y) ~ 0], domains, [t, x, y], [u(t, x, y)], [k, α]
    )
    @test_throws ArgumentError SciMLBase.symbolic_discretize(endpoint, DummyMeshDiscretization(t, Ref{Any}(nothing)))
end

@testset "interval-endpoint parse_bcs names the coordinate without an interval" begin
    bcs = [u(0, x, y) ~ 0, u(t, Γ_in) ~ 0]
    @named pdesys = PDESystem([heat], bcs, domains, [t, x, y], [u(t, x, y)], [k, α])
    v = VariableMap(pdesys, DummyMeshDiscretization(t, Ref{Any}(nothing)))
    orders = Dict(z => PDEBase.d_orders(z, pdesys.bcs) for z in PDEBase.all_ivs(v))
    @test_throws r"ArgumentError: [xy] has no interval domain.*AbstractMeshDiscretization" PDEBase.parse_bcs(pdesys.bcs, v, orders)
end

@testset "a MeshDomain pairing numbers the coordinates by tuple position" begin
    swapped = [(y, x) ∈ Ω, t ∈ Interval(0.0, 1.0)]
    eq = Dt(u(t, x, y)) ~ k * (Dx(Dx(u(t, x, y))) + Dy(Dy(u(t, x, y))))
    @named pdesys = PDESystem([eq], Equation[], swapped, [t, x, y], [u(t, x, y)], [k])
    v = VariableMap(pdesys, DummyMeshDiscretization(t, Ref{Any}(nothing)))
    @test isequal(collect(indvars(v)), [y, x])
    @test isequal(v.spatial_axes, [y, x])
    ctx = PDEBase.StrongForm.SlotContext(pdesys, v)
    @test isequal(ctx.sivs, [y, x])
    @test findfirst(isequal(x), ctx.sivs) == 2

    straight = [(x, y) ∈ Ω, t ∈ Interval(0.0, 1.0)]
    @named pdesys2 = PDESystem([eq], Equation[], straight, [t, x, y], [u(t, x, y)], [k])
    v2 = VariableMap(pdesys2, DummyMeshDiscretization(t, Ref{Any}(nothing)))
    @test isequal(collect(indvars(v2)), [x, y])

    box = [(y, x) ∈ DomainSets.ProductDomain(Interval(0.0, 1.0), Interval(0.0, 2.0)), t ∈ Interval(0.0, 1.0)]
    @named pdesys3 = PDESystem([eq], Equation[], box, [t, x, y], [u(t, x, y)], [k])
    v3 = VariableMap(pdesys3, DummyMeshDiscretization(t, Ref{Any}(nothing)))
    @test isequal(collect(indvars(v3)), [x, y])
    @test isequal(v3.spatial_axes, [y, x])
end

@testset "mesh traces on a (y, x) pairing keep the axis order and the mesh domain" begin
    swapped = [(y, x) ∈ Ω]
    # Steady: the only call that survives filtering the trace is the equation's own.
    steady = 0 ~ k * (Dx(Dx(u(x, y))) + Dy(Dy(u(x, y))))
    @named steady_pdesys = PDESystem([steady], [u(Γ_in) ~ 1], swapped, [x, y], [u(x, y)], [k])
    v = VariableMap(steady_pdesys, DummyMeshDiscretization(nothing, Ref{Any}(nothing)))
    @test isequal(collect(indvars(v)), [y, x])
    @test isequal(v.spatial_axes, [y, x])
    @test isequal(depvars(v), [unwrap(u(x, y))])
    @test spatial_domain(v) isa MeshDomain

    # Transient: a trace and an initial condition leave one interior call and a time-only call.
    transient_domains = [(y, x) ∈ Ω, t ∈ Interval(0.0, 1.0)]
    @named transient_pdesys = PDESystem(
        [heat], [u(t, Γ_in) ~ sin(t), u(0, x, y) ~ 0], transient_domains, [t, x, y], [u(t, x, y)], [k]
    )
    v = VariableMap(transient_pdesys, DummyMeshDiscretization(t, Ref{Any}(nothing)))
    @test isequal(collect(indvars(v)), [y, x])
    @test isequal(v.spatial_axes, [y, x])
    @test isequal(depvars(v), [unwrap(u(t, x, y))])
    @test spatial_domain(v) isa MeshDomain
end

# A discretization that lets the boundary map through, unlike DummyMeshDiscretization.
struct FluxMeshDiscretization <: PDEBase.AbstractMeshDiscretization
    time::Any
end
PDEBase.get_time(disc::FluxMeshDiscretization) = disc.time

@testset "a nonzero normal derivative gives the outward boundary flux -5k" begin
    @named pdesys = PDESystem(
        [heat], [u(t, Γ_in) ~ 0, Dn_wall(u(t, Γ_wall)) ~ 5, u(0, x, y) ~ 0], domains,
        [t, x, y], [u(t, x, y)], [k, α]
    )
    parsed = PDEBase.parsed_boundary_map(pdesys, FluxMeshDiscretization(t))
    an = PDEBase.StrongForm.analyse(parsed.pdesys, parsed.v, parsed.boundarymap)
    slots = an.slots
    same(a, b) = isequal(Symbolics.expand(Num(a) - Num(b)), Num(0))
    @test same(an.mass[1], slots.Ud[1])
    @test all(same.(an.flux[1], [-slots.P[1] * slots.G[1], -slots.P[1] * slots.G[2]]))
    @test same(an.strong[1], slots.Ud[1] - slots.P[1] * (slots.H[1] + slots.H[4]))
    # The flux -k ∇u⋅n of the diffusion term, with ∇u⋅n = 5 prescribed on the wall.
    @test same(only(an.natural).Φ, -5 * slots.P[1])
end
