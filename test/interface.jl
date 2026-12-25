using PDEBase
using SciMLBase
using ModelingToolkit
using SymbolicUtils: SymbolicUtils, operation
using Test

struct PlainDiscretization <: SciMLBase.AbstractDiscretization end
struct DefaultPreflightDiscretization <: PDEBase.AbstractEquationSystemDiscretization end
struct TestSpace <: PDEBase.AbstractDiscreteSpace end
struct TestMapping <: PDEBase.AbstractVarEqMapping end
struct TestDerivativeData <: PDEBase.AbstractDifferentialDiscretizer end
struct TestState <: PDEBase.AbstractDiscretizationState
    equations::Vector{Any}
end
struct TestMetadata <: SciMLBase.AbstractDiscretizationMetadata{false}
    metadata::Base.RefValue{Any}
end

struct PreflightDiscretization <: PDEBase.AbstractEquationSystemDiscretization end
struct PreflightError <: Exception end

PDEBase.interface_errors(::PDESystem, ::PreflightDiscretization) = throw(PreflightError())
PDEBase.get_time(::PreflightDiscretization) = error("preflight did not run first")

@testset "Default discretization interface" begin
    @parameters t x
    @variables u(..)
    Dt = Differential(t)
    Dx = Differential(x)
    eq = Dt(u(t, x)) ~ Dx(Dx(u(t, x)))
    pdesys = PDESystem(
        [eq],
        [u(0, x) ~ 0, u(t, 0) ~ 0, u(t, 1) ~ 0],
        [t ∈ (0, 1), x ∈ (0, 1)],
        [t, x],
        [u(t, x)];
        name = :pdebase_interface_test
    )
    v = VariableMap(pdesys)
    plain = PlainDiscretization()
    space = TestSpace()
    mapping = TestMapping()
    derivative_data = TestDerivativeData()
    state = TestState(Any[])
    metadata = TestMetadata(Ref{Any}(nothing))

    @test PDEBase.interface_errors(pdesys, v, plain) === nothing
    @test PDEBase.interface_errors(pdesys, DefaultPreflightDiscretization()) === nothing
    @test PDEBase.check_boundarymap(Dict(), v, plain) === nothing
    @test PDEBase.should_transform(pdesys, plain, Dict()) === false
    @test PDEBase.transform_pde_system!(v, Dict(), pdesys, plain) === nothing
    @test isempty(PDEBase.construct_disc_state(plain))
    @test PDEBase.construct_discrete_space(v, plain) === nothing
    @test PDEBase.construct_var_equation_mapping([], Dict(), space, plain) === nothing
    @test PDEBase.construct_differential_discretizer(pdesys, space, plain, Dict()) === nothing
    @test PDEBase.discretize_equation!(
        state, eq, mapping, nothing, Dict(), Any[], space, derivative_data, Dict(), plain
    ) === nothing
    @test PDEBase.generate_ic_defaults([], space, plain) === nothing
    @test PDEBase.generate_metadata(space, plain, pdesys, Dict(), nothing, []) === nothing
    @test PDEBase.generate_system(state, space, [], nothing, metadata, plain; checks = false) === nothing
    @test PDEBase.get_time(plain) === nothing
    @test isempty(PDEBase.get_discvars(space))
    @test isempty(PDEBase.get_system_inputs(space))
    @test PDEBase.get_eqvar(mapping, eq) === nothing
    @test PDEBase.add_metadata!(metadata, :symbolic_system) === :symbolic_system
    @test metadata.metadata[] === :symbolic_system
end

@testset "Original-system preflight runs first" begin
    @parameters t x
    @variables u(..)
    pdesys = PDESystem(
        [Differential(t)(u(t, x)) ~ 0], Equation[],
        [t ∈ (0, 1), x ∈ (0, 1)], [t, x], [u(t, x)];
        name = :pdebase_preflight_test
    )

    @test_throws PreflightError SciMLBase.symbolic_discretize(
        pdesys, PreflightDiscretization()
    )
end

struct CallNote end

# A function barrier, so that only the lookup is measured
depvar_allocations(call, v) = @allocated PDEBase.depvar(call, v)

@testset "depvar returns the declared call" begin
    @parameters t x y
    @variables u(..) w(..)
    Dt = Differential(t)
    pdesys = PDESystem(
        [Dt(u(t, x, y)) ~ u(t, x, y)],
        [u(0, x, y) ~ 0],
        [t ∈ (0, 1), x ∈ (0, 1), y ∈ (0, 1)],
        [t, x, y],
        [u(t, x, y)];
        name = :pdebase_depvar_test
    )
    v = VariableMap(pdesys)
    fields = (
        v.ū, v.x̄, v.ps, v.time, v.intervals, v.args, v.depvar_ops, v.x2i, v.i2x,
        v.replaced_vars,
    )
    # The positional constructors, with and without the domain pairings
    maps = (v, VariableMap(fields...), VariableMap(fields..., v.domains, v.spatial_axes))
    depvar(call, m) = PDEBase.depvar(Symbolics.unwrap(call), m)
    for m in maps
        @test isequal(depvar(u(t, x, y), m), operation(v.ū[1])(m.args[operation(v.ū[1])]...))
        @test isequal(depvar(u(t, 0, y), m), u(t, x, y))
    end

    PDEBase.update_varmap!(v, Symbolics.unwrap(w(t, y, x)))
    @test isequal(depvar(w(t, 0, x), v), w(t, y, x))
    @test isequal(depvar(u(0, x, y), v), u(t, x, y))

    # Metadata on one call, not on its operation, is not part of the declared call
    own = SymbolicUtils.setmetadata(Symbolics.unwrap(w(t, y, x)), CallNote, "own")
    PDEBase.update_varmap!(v, own)
    @test !SymbolicUtils.hasmetadata(depvar(w(t, y, x), v), CallNote)

    # Metadata on the queried operation is kept
    op = SymbolicUtils.setmetadata(operation(v.ū[1]), CallNote, "own")
    annotated = depvar(op(Symbolics.unwrap(t), 0, Symbolics.unwrap(y)), v)
    @test SymbolicUtils.hasmetadata(operation(annotated), CallNote)
    @test SymbolicUtils.hasmetadata(annotated, CallNote)

    # Maps built from the same fields share `args`, so a change through one is seen by the other
    shared = VariableMap(
        v.ū, v.x̄, v.ps, v.time, v.intervals, v.args, v.depvar_ops, v.x2i, v.i2x,
        v.replaced_vars, v.domains, v.spatial_axes
    )
    @variables z(..)
    PDEBase.update_varmap!(v, Symbolics.unwrap(z(t, x)))
    @test isequal(depvar(z(t, 0), shared), z(t, x))
    PDEBase.update_varmap!(shared, Symbolics.unwrap(u(t, y, x)))
    @test isequal(depvar(u(t, x, y), v), u(t, y, x))
end

# A map with no variables yet, to register them with `update_varmap!`
empty_map(t, x) = VariableMap(
    Any[], Any[x], Any[], t, Dict(), Dict{Any, Any}(), Any[], Dict(), Dict(), Dict()
)

SymbolicUtils.@syms array_field(x::Real)[1:2]::Real

@testset "depvar of an ArrayOp declaration is the call" begin
    @parameters t x
    X = Symbolics.unwrap(x)
    SymbolicUtils.@syms i::Int
    arrayop = SymbolicUtils.ArrayOp{SymbolicUtils.SymReal}(
        [i], X, +, array_field(X), Dict(i => 1:2)
    )
    v = empty_map(t, x)
    PDEBase.update_varmap!(v, arrayop)
    call = PDEBase.depvar(arrayop, v)
    @test SymbolicUtils.isterm(call)
    @test isequal(call, operation(arrayop)(SymbolicUtils.arguments(arrayop)...))
end

# An operation whose signature the arguments do not match, and one whose union return type
# cannot be called at all
SymbolicUtils.@syms typed_field(::Int, ::Int)::Real
SymbolicUtils.@syms union_field(::Real, ::Real)::Union{Int, Float64}

@testset "VariableMap does not call the operation $op" for (op, error) in
    ((typed_field, ErrorException), (union_field, MethodError))
    @parameters t x
    dv = SymbolicUtils.Term{SymbolicUtils.SymReal}(
        op, [Symbolics.unwrap(t), Symbolics.unwrap(x)]; type = Real,
        shape = SymbolicUtils.ShapeVecT()
    )
    pdesys = PDESystem(
        [Differential(t)(Num(dv)) ~ 0],
        Equation[],
        [t ∈ (0, 1), x ∈ (0, 1)],
        [t, x],
        [Num(dv)];
        name = :pdebase_depvar_operation_test
    )
    v = VariableMap(pdesys)
    @test v.ū[1] === dv
    @test_throws error PDEBase.depvar(dv, v)

    # Only `update_varmap!` sees the call
    w = empty_map(t, x)
    PDEBase.update_varmap!(w, dv)
    @test only(w.ū) === dv
    @test only(w.depvar_ops) === op
    @test_throws error PDEBase.depvar(dv, w)
end

# An operation that is no symbol but user code, which does accept symbolic arguments
struct CountingField
    calls::Base.RefValue{Int}
end
(f::CountingField)(t, x) = (f.calls[] += 1; t + x)

@testset "VariableMap does not run a user operation" begin
    @parameters t x
    op = CountingField(Ref(0))
    dv = SymbolicUtils.Term{SymbolicUtils.SymReal}(
        op, [Symbolics.unwrap(t), Symbolics.unwrap(x)]; type = Real,
        shape = SymbolicUtils.ShapeVecT()
    )
    pdesys = PDESystem(
        [Differential(t)(Num(dv)) ~ 0],
        Equation[],
        [t ∈ (0, 1), x ∈ (0, 1)],
        [t, x],
        [Num(dv)];
        name = :pdebase_depvar_user_operation_test
    )
    v = VariableMap(pdesys)
    @test op.calls[] == 0
    @test isequal(PDEBase.depvar(dv, v), t + x)
    @test op.calls[] == 1

    # Only `update_varmap!` sees the call
    w = empty_map(t, x)
    PDEBase.update_varmap!(w, dv)
    @test op.calls[] == 1
    @test isequal(PDEBase.depvar(dv, w), t + x)
    @test op.calls[] == 2
end

@testset "depvar does not allocate on a declared call" begin
    @parameters t x
    @variables u(..)
    pdesys = PDESystem(
        [Differential(t)(u(t, x)) ~ u(t, x)],
        [u(0, x) ~ 0],
        [t ∈ (0, 1), x ∈ (0, 1)],
        [t, x],
        [u(t, x)];
        name = :pdebase_depvar_allocation_test
    )
    v = VariableMap(pdesys)
    boundary = Symbolics.unwrap(u(t, 0))
    depvar_allocations(boundary, v)
    @test depvar_allocations(boundary, v) == 0
end

struct MockDiscretization <: PDEBase.AbstractEquationSystemDiscretization
    time::Any
end
struct MockBoxDiscretization <: PDEBase.AbstractBoxDiscretization
    time::Any
end
struct LoweringDiscretization <: PDEBase.AbstractEquationSystemDiscretization
    time::Any
    lowered::Any
    received::Base.RefValue{Any}
end
const MockDisc = Union{MockDiscretization, MockBoxDiscretization, LoweringDiscretization}
struct MockSpace <: PDEBase.AbstractDiscreteSpace
    eqvar::Any
end
struct MockMapping <: PDEBase.AbstractVarEqMapping
    eqvar::Any
end
struct MockDerivativeData <: PDEBase.AbstractDifferentialDiscretizer end
struct MockState <: PDEBase.AbstractDiscretizationState
    equations::Vector{Any}
end
struct MockMetadata <: SciMLBase.AbstractDiscretizationMetadata{true}
    metadata::Base.RefValue{Any}
end

PDEBase.get_time(disc::MockDisc) = disc.time
PDEBase.construct_disc_state(::MockDisc) = MockState(Any[])
PDEBase.construct_discrete_space(v::VariableMap, ::MockDisc) = MockSpace(first(depvars(v)))
PDEBase.construct_var_equation_mapping(_, _, space::MockSpace, ::MockDisc) =
    MockMapping(space.eqvar)
PDEBase.construct_differential_discretizer(_, _, ::MockDisc, _) = MockDerivativeData()
PDEBase.get_eqvar(mapping::MockMapping, _) = mapping.eqvar
function PDEBase.discretize_equation!(
        state::MockState, pde::Equation, ::MockMapping, _, _, _, ::MockSpace,
        ::MockDerivativeData, _, ::MockDisc
    )
    push!(state.equations, pde)
    return nothing
end
PDEBase.generate_ic_defaults(_, ::MockSpace, ::MockDisc) = :u0
PDEBase.generate_metadata(_, ::MockDisc, _, _, _, _) = MockMetadata(Ref{Any}(nothing))
function PDEBase.generate_system(
        state::MockState, space::MockSpace, u0, tspan, metadata::MockMetadata,
        ::MockDisc; checks = true
    )
    return state, space, u0, tspan, metadata, checks
end
PDEBase.get_discvars(space::MockSpace) = (space.eqvar,)
function PDEBase.lower_boundaries(pdesys::PDESystem, disc::LoweringDiscretization)
    disc.received[] = pdesys
    return disc.lowered
end
function PDEBase.split_ics_bcs(boundarymap, v::VariableMap, disc::LoweringDiscretization)
    t = PDEBase.get_time(disc)
    ics = mapreduce(u -> boundarymap[u][t], vcat, keys(boundarymap))
    bcmap = Dict(
        u => filter(kv -> !isequal(first(kv), t), boundarymap[u])
            for u in keys(boundarymap)
    )
    return ics, bcmap
end

@testset "Generic discretization hook dispatch" begin
    @parameters t x
    @variables u(..)
    Dt = Differential(t)
    Dx = Differential(x)
    pdesys = PDESystem(
        [Dt(u(t, x)) ~ Dx(Dx(u(t, x)))],
        [u(0, x) ~ 0, u(t, 0) ~ 0, u(t, 1) ~ 0],
        [t ∈ (0, 1), x ∈ (0, 1)],
        [t, x],
        [u(t, x)];
        name = :pdebase_generic_interface_test
    )

    result = SciMLBase.symbolic_discretize(pdesys, MockDiscretization(t); checks = false)
    state, space, u0, tspan, metadata, checks = result

    @test length(state.equations) == 1
    @test space isa MockSpace
    @test PDEBase.get_discvars(space) == (space.eqvar,)
    @test u0 === :u0
    @test tspan == (0, 1)
    @test metadata isa MockMetadata
    @test checks === false
    @test PDEBase.get_time(MockDiscretization(t)) === t
end

function heat_pdesys(; coefficient = 1)
    @parameters t x
    @variables u(..)
    Dt = Differential(t)
    Dx = Differential(x)
    return PDESystem(
            [Dt(u(t, x)) ~ coefficient * Dx(Dx(u(t, x)))],
            [u(0, x) ~ 0, u(t, 0) ~ 0, u(t, 1) ~ 0],
            [t ∈ (0, 1), x ∈ (0, 1)],
            [t, x],
            [u(t, x)];
            name = :pdebase_hierarchy_test
        ), t
end

@testset "Box and mesh discretization hierarchy" begin
    @test PDEBase.AbstractBoxDiscretization <: PDEBase.AbstractEquationSystemDiscretization
    @test PDEBase.AbstractMeshDiscretization <: PDEBase.AbstractEquationSystemDiscretization
    @test PDEBase.AbstractEquationSystemDiscretization <: SciMLBase.AbstractDiscretization
    @test !(PDEBase.AbstractBoxDiscretization <: PDEBase.AbstractMeshDiscretization)
    @test !(PDEBase.AbstractMeshDiscretization <: PDEBase.AbstractBoxDiscretization)
    @test !(PDEBase.AbstractBoxDiscretization <: PDEBase.AbstractOptimizationSystemDiscretization)
    @test !(PDEBase.AbstractMeshDiscretization <: PDEBase.AbstractOptimizationSystemDiscretization)
    @test AbstractBoxDiscretization === PDEBase.AbstractBoxDiscretization
    @test AbstractMeshDiscretization === PDEBase.AbstractMeshDiscretization

    pdesys, t = heat_pdesys()
    generic = SciMLBase.symbolic_discretize(pdesys, MockDiscretization(t); checks = false)
    pdesys, t = heat_pdesys()
    box = SciMLBase.symbolic_discretize(pdesys, MockBoxDiscretization(t); checks = false)
    @test isequal(box[1].equations, generic[1].equations)
    @test isequal(box[2].eqvar, generic[2].eqvar)
    @test box[3] === generic[3]
    @test box[4] == generic[4]
    @test box[6] === generic[6]
end

@testset "lower_boundaries hook" begin
    pdesys, t = heat_pdesys()
    @test PDEBase.lower_boundaries(pdesys, PlainDiscretization()) === pdesys
    @test PDEBase.lower_boundaries(pdesys, MockDiscretization(t)) === pdesys
    @test PDEBase.lower_boundaries(pdesys, MockBoxDiscretization(t)) === pdesys

    original, t = heat_pdesys()
    lowered, _ = heat_pdesys(coefficient = 2)
    disc = LoweringDiscretization(t, lowered, Ref{Any}(nothing))
    state, = SciMLBase.symbolic_discretize(original, disc; checks = false)
    @test disc.received[] === original

    direct_system, t = heat_pdesys(coefficient = 2)
    direct, = SciMLBase.symbolic_discretize(direct_system, MockDiscretization(t); checks = false)
    unlowered_system, t = heat_pdesys()
    unlowered, = SciMLBase.symbolic_discretize(unlowered_system, MockDiscretization(t); checks = false)
    @test isequal(state.equations, direct.equations)
    @test !isequal(state.equations, unlowered.equations)
end

@testset "split_ics_bcs hook" begin
    pdesys, t = heat_pdesys()
    disc = MockDiscretization(t)
    v = VariableMap(pdesys, disc)
    bcorders = Dict(map(x -> x => d_orders(x, PDEBase.get_bcs(pdesys)), all_ivs(v)))
    boundarymap = PDEBase.parse_bcs(PDEBase.get_bcs(pdesys), v, bcorders)

    expected_ics = mapreduce(u -> boundarymap[u][t], vcat, operation.(depvars(v)))
    expected_bcmap = Dict(
        map(collect(keys(boundarymap))) do u
            u => Dict(map(x -> x => boundarymap[u][x], indvars(v)))
        end
    )

    ics, bcmap = PDEBase.split_ics_bcs(boundarymap, v, disc)
    @test length(ics) == 1
    @test isequal(ics, expected_ics)
    @test isequal(collect(keys(bcmap)), collect(keys(expected_bcmap)))
    for u in keys(expected_bcmap)
        @test isequal(collect(keys(bcmap[u])), collect(keys(expected_bcmap[u])))
        for x in keys(expected_bcmap[u])
            @test isequal(bcmap[u][x], expected_bcmap[u][x])
        end
    end

    override_ics, override_bcmap = PDEBase.split_ics_bcs(
        boundarymap, v, LoweringDiscretization(t, nothing, Ref{Any}(nothing))
    )
    @test isequal(override_ics, expected_ics)
    for u in keys(expected_bcmap), x in keys(expected_bcmap[u])
        @test isequal(override_bcmap[u][x], expected_bcmap[u][x])
    end

    steady_ics, steady_bcmap = PDEBase.split_ics_bcs(boundarymap, v, PlainDiscretization())
    @test isempty(steady_ics)
    @test isequal(collect(keys(steady_bcmap)), collect(keys(expected_bcmap)))
end
