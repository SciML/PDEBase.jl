using PDEBase
using ModelingToolkit
using ModelingToolkitBase: complete
using SciMLBase
using Test

struct ParametersDiscretization <: PDEBase.AbstractEquationSystemDiscretization
    time::Any
end
struct ParametersSpace <: PDEBase.AbstractDiscreteSpace
    discvars::Any
end
struct ParametersMetadata <: SciMLBase.AbstractDiscretizationMetadata{true}
    pdesys::Any
end

PDEBase.get_time(disc::ParametersDiscretization) = disc.time
PDEBase.get_discvars(s::ParametersSpace) = s.discvars

# `a` and `c` get their value in the list, `b` has it from its declaration.
@testset "Parameters with and without a value in one list" begin
    @parameters t x a b = 2.0 c[1:2]
    @variables u(..) w1(t) w2(t) z1 z2
    Dt = Differential(t)
    Dx = Differential(x)
    @testset "$ps" for ps in ([a => 3.0, b, c => [4.0, 5.0]], [b, c => [4.0, 5.0], a => 3.0])
        pdesys = PDESystem(
            [Dt(u(t, x)) ~ a * Dx(Dx(u(t, x))) + b * c[1] + c[2]],
            [u(0, x) ~ 0, u(t, 0) ~ 0, u(t, 1) ~ 0],
            [t ∈ (0, 1), x ∈ (0, 1)],
            [t, x],
            [u(t, x)],
            ps;
            name = :pdebase_parameters_test
        )
        metadata = ParametersMetadata(pdesys)

        state = PDEBase.EquationState(
            [Dt(w1) ~ -a * w1 + b * c[1] + c[2], Dt(w2) ~ -a * w2], Equation[]
        )
        sys, _ = PDEBase.generate_system(
            state, ParametersSpace(Dict(:u => [w1, w2])), [], (0.0, 1.0), metadata,
            ParametersDiscretization(t)
        )
        prob = ODEProblem(complete(sys), [w1 => 1.0, w2 => 1.0], (0.0, 1.0))
        @test prob.f(prob.u0, prob.p, 0.0) == [10.0, -3.0]

        nlstate = PDEBase.EquationState(
            [a * z1 ~ b * c[1] + c[2], a * z2 ~ 0], Equation[]
        )
        nlsys, _ = PDEBase.generate_system(
            nlstate, ParametersSpace(Dict(:u => [z1, z2])), [], nothing, metadata,
            ParametersDiscretization(nothing)
        )
        nlprob = NonlinearProblem(complete(nlsys), [z1 => 1.0, z2 => 1.0])
        @test abs.(nlprob.f(nlprob.u0, nlprob.p)) == [10.0, 3.0]
    end
end
