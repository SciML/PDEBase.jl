@setup_workload begin
    @variables x u(..)
    value = u(x)
    eqs = [Differential(x)(value) ~ value]
    bcs = [u(0) ~ 1]
    system = PDESystem(eqs, bcs, [x ∈ (0, 1)], [x], [value]; name = :precompile_model)
    call = unwrap(value)

    @compile_workload begin
        v = VariableMap(system)
        depvar(call, v)
        d_orders(x, eqs)
        eq = only(eqs)
        has_derivatives(eq.lhs)
        split_terms(eq)
        split_additive_terms(eq)
        recursive_unwrap(eq.lhs)
    end
end
