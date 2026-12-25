# API Reference

This page provides a comprehensive reference for all exported types and functions in PDEBase.jl.

```@docs
PDEBase.AbstractEquationSystemDiscretization
PDEBase.AbstractOptimizationSystemDiscretization
PDEBase.AbstractBoxDiscretization
PDEBase.AbstractMeshDiscretization
PDEBase.AbstractDiscreteSpace
PDEBase.AbstractCartesianDiscreteSpace
PDEBase.AbstractVarEqMapping
PDEBase.AbstractDifferentialDiscretizer
PDEBase.AbstractDiscretizationState
PDEBase.AbstractBoundary
PDEBase.AbstractTruncatingBoundary
PDEBase.AbstractInterfaceBoundary
PDEBase.LowerBoundary
PDEBase.UpperBoundary
PDEBase.InterfaceBoundary
PDEBase.HigherOrderInterfaceBoundary
PDEBase.PieceBoundary
PDEBase.VariableMap
PDEBase.PeriodicMap
PDEBase.count_differentials
PDEBase.differential_order
PDEBase.has_derivatives
PDEBase.find_derivative
PDEBase.d_orders
PDEBase.subs_alleqs!
PDEBase.get_depvars
PDEBase.getvars
PDEBase.pde_substitute
PDEBase.get_all_depvars
PDEBase.split_terms
PDEBase.split_additive_terms
PDEBase.subsmatch
PDEBase.ex2term
PDEBase.safe_unwrap
PDEBase.recursive_unwrap
PDEBase.flatten_vardict
PDEBase.filter_interfaces
PDEBase.isperiodic
PDEBase.isinterface
PDEBase.haslowerupper
PDEBase.has_interfaces
PDEBase.isupper
PDEBase.ivs
PDEBase.all_ivs
PDEBase.depvar
PDEBase.depvars
PDEBase.indvars
PDEBase.replaced_vars
PDEBase.x2i
PDEBase.BoundaryPiece
PDEBase.boundarypiece
PDEBase.boundarypieces
PDEBase.FacetNormal
```

`NormalDerivative` is documented here only while PDEBase defines its own fallback; once
Symbolics provides it, the Symbolics documentation covers it.

```@autodocs
Modules = [PDEBase]
Filter = t -> nameof(t) === :NormalDerivative
```

## Abstract Types

### Discretization Types

**`AbstractEquationSystemDiscretization <: AbstractDiscretization`**

Base type for discretizations that produce systems of ODEs or DAEs.

**`AbstractOptimizationSystemDiscretization <: AbstractDiscretization`**

Base type for discretizations targeting optimization problems.

**`AbstractBoxDiscretization <: AbstractEquationSystemDiscretization`**

Base type for equation-system discretizations on interval or box domains.

**`AbstractMeshDiscretization <: AbstractEquationSystemDiscretization`**

Base type for equation-system discretizations on general meshes.

### Space Types

**`AbstractDiscreteSpace`**

Base type for discrete spatial representations.

**`AbstractCartesianDiscreteSpace <: AbstractDiscreteSpace`**

Specialized type for Cartesian grid discretizations.

### Auxiliary Types

**`AbstractVarEqMapping`**

Abstract type for mappings from variables to the equations they are solved from.

**`AbstractDifferentialDiscretizer`**

Abstract type for objects that discretize differential operators.

**`AbstractDiscretizationState`**

Abstract type for mutable state containers used during discretization.

## Boundary Condition Types

**`AbstractBoundary`**

Root abstract type for all boundary conditions.

**`AbstractTruncatingBoundary <: AbstractBoundary`**

Abstract type for boundaries at domain edges.

**`AbstractInterfaceBoundary <: AbstractTruncatingBoundary`**

Abstract type for interface boundaries between regions.

**`LowerBoundary <: AbstractTruncatingBoundary`**

Boundary condition at the lower edge of a spatial domain. Fields:
- `u` - Dependent variable
- `x` - Independent variable (spatial dimension)
- `depvars` - All dependent variables in the BC
- `indvars` - Independent variables in the BC
- `eq` - The boundary condition equation
- `order` - Derivative order

**`UpperBoundary <: AbstractTruncatingBoundary`**

Boundary condition at the upper edge of a spatial domain. Same fields as `LowerBoundary`.

**`InterfaceBoundary{IsUpper_u, IsUpper_u2} <: AbstractInterfaceBoundary`**

Interface condition connecting two regions at zero-th order. Fields:
- `u`, `u2` - The two variables
- `x`, `x2` - Interface coordinates
- `eq` - Interface equation

**`HigherOrderInterfaceBoundary <: AbstractInterfaceBoundary`**

Interface condition with derivatives (e.g., flux continuity). Additional fields include `depvars`, `indvars`, and `order`.

**`PieceBoundary <: AbstractBoundary`**

Condition written with traces on a named `BoundaryPiece`, produced by `parse_bcs` for an `AbstractMeshDiscretization`. Fields: `u`, `piece`, `depvars`, `eq`, `kind` (`Essential`, `Natural` or `Robin`) and `order`.

## Concrete Types

**`VariableMap`**

Central data structure storing information about PDESystem variables. See [VariableMap](@ref variablemap) for details.

Fields:
- `ū` - Dependent variables
- `x̄` - Independent spatial variables
- `ps` - Parameters
- `time` - Time variable
- `intervals` - Domain intervals
- `args` - Argument signatures
- `depvar_ops` - Dependent variable operations
- `x2i`, `i2x` - Index mappings
- `replaced_vars` - Variables replaced during preprocessing

**`PeriodicMap`**

Tracks which variables have periodic boundary conditions.

## Interface Functions

For detailed documentation of interface functions, see [Developer Extension API](interface.md).

### Summary

| Function | Purpose |
|----------|---------|
| `parsed_boundary_map` | Parse and check the boundary map without discretizing |
| `expand_vector_operators` | Rewrite `Grad`, `Divergence`, `Curl` and `Laplacian` into `Differential` terms |
| `lower_boundaries` | Rewrite boundary conditions for the discretizer |
| `interface_errors` | Check PDESystem compatibility |
| `check_boundarymap` | Validate boundary conditions |
| `should_transform` | Determine if system needs transformation |
| `transform_pde_system!` | Transform PDESystem |
| `construct_disc_state` | Create discretization state container |
| `construct_discrete_space` | Build discrete grid and variables |
| `construct_var_equation_mapping` | Map variables to equations |
| `construct_differential_discretizer` | Prepare derivative approximations |
| `split_ics_bcs` | Separate initial and boundary conditions |
| `discretize_equation!` | Convert PDE to discrete equations |
| `generate_ic_defaults` | Create initial conditions |
| `generate_metadata` | Build discretization metadata |
| `generate_system` | Create final symbolic system |
| `get_time` | Get time variable |
| `get_discvars` | Get discrete variables |
| `get_system_unknowns` | Get the unknowns of the generated system |
| `get_system_inputs` | Get external inputs of the generated system |
| `get_eqvar` | Get equation variable |
| `add_metadata!` | Add to metadata |

## VariableMap Accessor Functions

| Function | Purpose |
|----------|---------|
| `depvars(v)` | Get all dependent variables |
| `indvars(v)` | Get spatial independent variables |
| `all_ivs(v)` | Get all independent variables |
| `ivs(u, v)` | Get independent variables for a dependent variable |
| `depvar(u, v)` | Get full dependent variable expression |
| `x2i(v, u, x)` | Get index of spatial variable |

## Boundary Utility Functions

| Function | Purpose |
|----------|---------|
| `isupper(b)` | Check if upper boundary |
| `isinterface(b)` | Check if interface boundary |
| `isperiodic(b1, b2)` | Check if periodic pair |
| `filter_interfaces(bs)` | Get interface boundaries |
| `haslowerupper(bs, x)` | Check for lower/upper boundaries |
| `has_interfaces(bmps)` | Check for interfaces in boundary map |
| `getvars(b)` | Get boundary variables |
| `flatten_vardict(bmps)` | Flatten boundary map |

## Symbolic Utility Functions

### Differential Analysis

| Function | Purpose |
|----------|---------|
| `count_differentials(term, x)` | Count derivatives w.r.t. variable |
| `differential_order(eq, x)` | Get derivative orders in equation |
| `has_derivatives(term)` | Check for derivatives |
| `find_derivative(term, op)` | Find derivative in expression |
| `d_orders(x, eqs)` | Get derivative orders across equations |

### Expression Manipulation

| Function | Purpose |
|----------|---------|
| `get_depvars(eq, ops)` | Find dependent variables |
| `get_all_depvars(eqs, ops)` | Find all dependent variables |
| `split_terms(eq)` | Split equation into terms |
| `split_additive_terms(eq)` | Split by addition |
| `subs_alleqs!(eqs, rules)` | Substitute in all equations |
| `subsmatch(expr, rule)` | Check if rule matches |
| `ex2term(term, v)` | Convert to term variable |
| `safe_unwrap(x)` | Unwrap Num types |
| `recursive_unwrap(ex)` | Recursively unwrap |

## DAE Support

Helpers for building a `DAEProblem` from a discretized system without `mtkcompile`.

```@docs
PDEBase.BrownFullBasicInitUnsafeError
PDEBase.brown_init_offenders
PDEBase.differential_unknowns
PDEBase.dae_operating_point
PDEBase.time_derivative_order
```
