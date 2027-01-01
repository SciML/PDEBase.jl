# [Discretization Workflow](@id workflow)

This page describes the complete workflow of `symbolic_discretize`, the main entry point for converting a `PDESystem` into a discretized system.

## Overview

The `symbolic_discretize` function orchestrates the entire discretization process through several distinct phases:

1. **Preprocessing** - Handle complex numbers and array variables
2. **Parsing** - Extract and organize variable information
3. **Validation** - Check system compatibility with the discretization
4. **Transformation** (optional) - Modify the system for compatibility
5. **Discretization Setup** - Build discrete space and operators
6. **Equation Processing** - Convert PDEs to discrete equations
7. **Finalization** - Generate the output system

## Detailed Workflow

### Phase 1: Preprocessing

```julia
pdesys = expand_vector_operators(pdesys)
pdesys = lower_boundaries(pdesys, discretization)
pdesys, complexmap = handle_complex(pdesys)
cardinalize_eqs!(pdesys)
pdesys, replaced_vars = make_pdesys_compatible(pdesys)
```

**`expand_vector_operators`**: Rewrites the vector-calculus operators `Grad`, `Divergence`, `Curl` and `Laplacian` of Symbolics (7.49 and later) into `Differential` terms, so every later step sees only `Differential`. `Dt(u) ~ k * Laplacian([x, y])(u)` becomes `Dt(u) ~ k * (Dx(Dx(u)) + Dy(Dy(u)))`, and `Divergence([x, y])(k * Grad([x, y])(u))` becomes `Dx(k * Dx(u)) + Dy(k * Dy(u))`, which keeps the divergence form. The variables of an operator must be independent variables of the system. Boundary conditions are rewritten the same way, including those on a trace such as `u(t, Γ)`. A system that uses none of the operators is returned unchanged.

**`lower_boundaries`**: Rewrites boundary conditions into the form the discretization consumes. The default returns the system unchanged; for an `AbstractBoxDiscretization` it is `to_box_bcs`, which rewrites trace conditions on box faces into endpoint form.

**`handle_complex`**: Splits complex-valued equations into real and imaginary parts.

Declare complex dependent fields with `@variables ψ(..)::Complex` before building the
`PDESystem`. Symbolics then keeps `conj(ψ(t, x))`, `real(ψ(t, x))`, and
`imag(ψ(t, x))` symbolic, so `handle_complex` can split their equations into
real and imaginary fields. An untyped field is treated as real while Symbolics
constructs the equations, which can simplify those expressions too early.
In particular, a numeric complex literal on an untyped field loses its
imaginary part before PDEBase sees it: `ψ(t, 0) ~ 2im` becomes `ψ(t, 0) ~ 0`,
and `ψ(t, 0) ~ 1 + 2im` becomes `ψ(t, 0) ~ 1`.
`Symbolics.split_complex_equation` truncates the same way for purely numeric
data, since it keeps only what `~` would have produced.

A complex boundary condition written with a plain `~` on an untyped field is
already split into a real and an imaginary equation when PDEBase sees it. When
the resulting pair is unambiguous — `[L ~ a, 0 ~ b]` with `L` a dependent
variable instance or a `Differential` of one and neither `a` nor `b`
mentioning a dependent variable — `handle_complex` reads it as
`L(ψ) ~ a + i b` and splits it into `L(Reψ) ~ a` and `L(Imψ) ~ b`. The same
applies to a residual-form condition `0 ~ f(ψ)` such as
`0 ~ ψ(t, 0) - exp(im*t)`, which pre-splits to a `[0 ~ a, 0 ~ b]` pair: when
exactly one member is free of dependent variables the pair is read as
`0 ~ a + i b`, while a pair whose members both mention a dependent variable
stays a real grouping. A condition with the field on the right, such as
`exp(im*t) ~ ψ(t, 0)` or `ψ(t, 0) - exp(im*t) ~ 0`, pre-splits to the mirror
image of these pairs and is read the same way. A hand-written `real`/`imag` pair
on a system containing complex values can be ambiguous and raise an
`ArgumentError`. On a system with no complex values, nested pairs such as
`[u(t, 0) ~ 0, Dx(u(t, 0)) ~ 0]` or `[0 ~ u(t, 0), 1 ~ u(t, 1)]` stay real
groupings. The latter works in either order when the left sides are free of
dependent variables and each right side constrains a distinct call. A pair such
as `[u(t, 0) ~ 1, 0 ~ Dx(u(t, 0))]` still raises an `ArgumentError` because it
may be a complex split with dependent-variable data. An untyped
`im*Dx(ψ(t, 1)) ~ ψ(t, 1)` or `1 ~ ψ(t, 1) + im*ψ(t, 0)` can produce
the same equations as a real group. With no other complex evidence, PDEBase
keeps the original real fields and treats the pair as two independent boundaries.
Declare `ψ(..)::Complex` to preserve the coupled complex condition.

When the installed Symbolics provides `Symbolics.split_complex_equation`, an
untyped field can also opt a single boundary condition into coupled
splitting by building it with that function, which marks
the pair as a complex split (`Symbolics.SplitComplexEquation`) and keeps the
original equation. The marker is only valid for conditions that are
holomorphic — polynomial or analytic — in the field: `conj`, `real`, `imag`,
`abs` and `abs2` of an untyped field are simplified as real before the marker
is built, so such conditions must be declared on a `::Complex` field.
Currently, a `PDESystem` cannot mix complex-typed fields with real or untyped
dependent variables; `handle_complex` raises an error for that combination.

**`cardinalize_eqs!`**: Normalizes equations to the form `lhs - rhs ~ 0`.

**`make_pdesys_compatible`**: Handles array-valued variables, expanding them into scalar equations.

### Phase 2: System Parsing

```julia
v = VariableMap(pdesys, discretization, replaced_vars = replaced_vars)
```

Creates a `VariableMap` that stores:
- All dependent and independent variables
- Domain intervals
- Variable argument signatures
- Index mappings

See [VariableMap](@ref variablemap) for details.

### Phase 3: Validation

```julia
interface_errors(pdesys, discretization) # first, before Phase 1
interface_errors(pdesys, v, discretization)
```

Checks for fundamental incompatibilities between the PDESystem and the discretization method. Use the two-argument preflight for metadata that normalization may not preserve, and the three-argument hook for checks that need a `VariableMap`.

### Phase 4: Boundary Parsing

```julia
tspan = t !== nothing ? v.intervals[t] : nothing
bcorders = Dict(map(x -> x => d_orders(x, get_bcs(pdesys)), all_ivs(v)))
boundarymap = parse_bcs(get_bcs(pdesys), v, bcorders)
check_boundarymap(boundarymap, v, discretization)
```

1. **Extract time span** (if time-dependent)
2. **Find derivative orders** in boundary conditions
3. **Parse boundary conditions** into structured `boundarymap`
4. **Validate boundaries** for the specific discretization

The boundary parsing identifies:
- Which variable each BC applies to
- Which boundary (lower/upper) it is on
- Whether it is a periodic or interface condition
- The derivative order involved

### Phase 5: System Transformation (Optional)

```julia
if should_transform(pdesys, discretization, boundarymap)
    pdesys = transform_pde_system!(v, boundarymap, pdesys, discretization)
end
```

Some discretizations may need to modify the PDESystem. For example:
- Adding auxiliary equations
- Transforming coordinate systems
- Splitting higher-order equations

### Phase 6: Discretization Setup

```julia
disc_state = construct_disc_state(discretization)
s = construct_discrete_space(v, discretization)
vareqmap = construct_var_equation_mapping(pdeeqs, boundarymap, s, discretization)
orders = Dict(map(x -> x => collect(union(pdeorders[x], bcorders[x])), indvars(v)))
derivweights = construct_differential_discretizer(pdesys, s, discretization, orders)
```

1. **`construct_disc_state`**: Creates a mutable container to accumulate discretized equations
2. **`construct_discrete_space`**: Builds the discrete grid/mesh and discretized variables
3. **`construct_var_equation_mapping`**: Determines which equation solves for which variable
4. **`construct_differential_discretizer`**: Pre-computes derivative approximations (e.g., finite difference stencils)

### Phase 7: Initial Condition Processing

```julia
ics, bcmap = split_ics_bcs(boundarymap, v, discretization)
```

**`split_ics_bcs`**: Separates initial conditions (on time) from spatial boundary conditions. The default
collects `boundarymap[u][t]` as `ics` and keys `bcmap` by the spatial variables in `indvars(v)`.

### Phase 8: Equation Discretization Loop

```julia
for pde in pdeeqs
    # Extract dependent variables from equation
    depvars_lhs = get_depvars(pde.lhs, v.depvar_ops)
    depvars_rhs = get_depvars(pde.rhs, v.depvar_ops)
    depvars = collect(depvars_lhs ∪ depvars_rhs)
    depvars = filter(u -> !any(map(x -> x isa Number, arguments(u))), depvars)

    # Get the variable this equation solves for
    eqvar = get_eqvar(vareqmap, pde)

    # Build index map for this equation
    args = ivs(eqvar, v)
    indexmap = Dict([args[i] => i for i in 1:length(args)])

    # Discretize the equation
    discretize_equation!(disc_state, pde, vareqmap, eqvar, bcmap,
        depvars, s, derivweights, indexmap, discretization)
end
```

For each PDE:
1. Find all dependent variables in the equation
2. Determine which variable the equation solves for
3. Build an index map for spatial dimensions
4. Call `discretize_equation!` to add discrete equations to `disc_state`

The `discretize_equation!` function is responsible for:
- Converting the PDE to discrete equations (e.g., at interior grid points)
- Handling boundary conditions for this variable
- Adding all generated equations to `disc_state`

### Phase 9: Finalization

```julia
u0 = generate_ic_defaults(ics, s, discretization)
metadata = generate_metadata(s, discretization, pdesys, boundarymap, complexmap)
return generate_system(disc_state, s, u0, tspan, metadata, discretization)
```

1. **`generate_ic_defaults`**: Creates initial condition values for the discrete variables
2. **`generate_metadata`**: Builds metadata for solution reconstruction (e.g., grid information)
3. **`generate_system`**: Combines everything into the final `ODESystem`, `DAESystem`, or other system type

## Data Flow Diagram

```
PDESystem
    │
    ▼
┌─────────────────────────────────────┐
│  Preprocessing                      │
│  - lower_boundaries                 │
│  - handle_complex                   │
│  - cardinalize_eqs!                 │
│  - make_pdesys_compatible           │
└─────────────────────────────────────┘
    │
    ▼
┌─────────────────────────────────────┐
│  Parsing                            │
│  - VariableMap creation             │
│  - Boundary condition parsing       │
└─────────────────────────────────────┘
    │
    ▼
┌─────────────────────────────────────┐
│  Setup                              │
│  - Discrete space construction      │
│  - Differential discretizer         │
│  - Variable-equation mapping        │
└─────────────────────────────────────┘
    │
    ▼
┌─────────────────────────────────────┐
│  Equation Loop                      │
│  For each PDE:                      │
│    - discretize_equation!           │
│    - Handle BCs                     │
└─────────────────────────────────────┘
    │
    ▼
┌─────────────────────────────────────┐
│  Finalization                       │
│  - generate_ic_defaults             │
│  - generate_metadata                │
│  - generate_system                  │
└─────────────────────────────────────┘
    │
    ▼
ODESystem / DAESystem / OptimizationSystem
```

## Key Extension Points

When implementing a new discretization, the main functions to implement are:

| Function | Purpose | Typical Implementation |
|----------|---------|------------------------|
| `construct_discrete_space` | Build grid and discrete variables | Create mesh, discretize variables |
| `construct_differential_discretizer` | Prepare derivative approximations | Compute finite difference weights |
| `discretize_equation!` | Convert PDE to discrete equations | Apply stencils, generate equations |
| `generate_system` | Create final symbolic system | Combine equations into `ODESystem` |

## Symbolic Utilities

PDEBase provides several utility functions for working with symbolic expressions during discretization:

### Differential Analysis

- `count_differentials(term, x)` - Count derivatives w.r.t. variable `x`
- `differential_order(eq, x)` - Get all derivative orders for `x` in an equation
- `has_derivatives(term)` - Check if term contains any derivatives
- `find_derivative(term, depvar_op)` - Find derivative or dependent variable in expression
- `d_orders(x, eqs)` - Get all derivative orders for `x` across equations

### Expression Manipulation

- `split_terms(eq)` - Split equation into individual terms
- `split_additive_terms(eq)` - Split only by addition
- `get_depvars(eq, depvar_ops)` - Find all dependent variables in expression
- `ex2term(term, v)` - Convert expression to a new term variable
- `subs_alleqs!(eqs, rules)` - Substitute rules in all equations

### Utility Functions

- `safe_unwrap(x)` - Safely unwrap `Num` types
- `recursive_unwrap(ex)` - Recursively unwrap nested expressions
- `subsmatch(expr, rule)` - Check if a substitution rule matches

## Error Handling

The workflow includes several validation points:

1. **`interface_errors`** - Check the original system, then its normalized variable map
2. **`check_boundarymap`** - Validate boundary conditions
3. **Assertions during parsing** - Ensure boundary conditions are on domain boundaries

Implement these in your discretization to provide helpful error messages.

## See Also

- [Developer Extension API](interface.md) for interface function details
- [VariableMap](@ref variablemap) for variable handling
- [Boundary Conditions](@ref boundaries) for boundary types
