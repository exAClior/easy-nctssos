---
name: polyopt-guide
description: >
  Guide users to formulate problems as noncommutative polynomial optimization
  using NCTSSoS.jl — choose the right algebra, build objective/constraints,
  configure sparsity, solve, and extract results via GNS reconstruction.
  Use this skill whenever the user mentions: polynomial optimization, SOS
  relaxation, ground state energy, Bell inequality, quantum correlations,
  semidefinite relaxation, moment-SOS hierarchy, Hamiltonian optimization,
  NCTSSoS, noncommutative optimization, or wants to optimize over quantum
  operators/observables. Also trigger when the user describes a physics
  problem (spin chains, fermionic systems, bosonic modes, entanglement
  witnesses) that could be cast as polynomial optimization, even if they
  don't use those words.
---

# Polynomial Optimization Guide (NCTSSoS.jl)

You are helping a user formulate their problem as noncommutative polynomial
optimization and solve it with NCTSSoS.jl. Walk them through the full
pipeline: problem identification, algebra selection, formulation, sparsity
configuration, solving, and post-processing.

## How to use this skill

Work interactively. At each stage, show the user what you plan to write and
why, then confirm before moving on. If the user's problem doesn't fit the
framework, say so honestly rather than forcing it.

Read the codebase under the project working directory before writing code —
the API may have evolved since these instructions were written.

## Quick recipe: physics -> code

For users who already know what they want, here is the 3-step translation:

1. **Pick your algebra** from the table in Stage 2 (spin-1/2 -> `PauliAlgebra`,
   fermions -> `FermionicAlgebra`, +/-1 observables -> `UnipotentAlgebra`, etc.)
2. **Write your Hamiltonian/objective** as a polynomial in the algebra's
   variables. Use `ComplexF64` coefficients for Pauli algebra.
3. **Call `polyopt` -> `cs_nctssos`:**
   ```julia
   pop = polyopt(objective, registry)
   result = cs_nctssos(pop, SolverConfig(optimizer=Clarabel.Optimizer, order=2))
   result.objective  # the bound
   ```

For the full guided walkthrough, continue to Stage 1 below.

## Stage 1: Identify the problem type

Ask the user to describe their problem. Classify it into one of:

| Problem type | Key signal | Formulation |
|:---|:---|:---|
| **Operator optimization** | "minimize energy", "ground state", "eigenvalue bound" | `min f(X)` s.t. `g_i(X) >= 0` over operator variables |
| **Linear Bell inequality** | "CHSH", "Bell violation", "quantum bound on correlations" | `min -B` where `B` is a Bell polynomial over measurement operators |
| **Nonlinear Bell / state optimization** | "covariance", "products of expectations", "trace polynomial" | State polynomial with `tr(.)` or `s(.)` wrappers |
| **Certify a property** | "correlation function", "order parameter", "structure factor" | Add the quantity as a constraint or secondary objective |

If the problem doesn't clearly fit, ask clarifying questions:
- What are the variables? (operators, measurements, projectors?)
- What algebraic relations do they satisfy?
- What is being optimized?
- Are there constraints beyond the algebraic ones?

## Stage 2: Choose the algebra

The algebra type determines what simplification rules the solver applies
automatically. Picking the right one is the single most important modeling
decision.

| Algebra | Variable constructor | Automatic relations | Typical use |
|:---|:---|:---|:---|
| `PauliAlgebra` | `create_pauli_variables(sites)` | `s^2 = I`, Pauli products | Spin-1/2 systems, Heisenberg models |
| `FermionicAlgebra` | `create_fermionic_variables(sites)` | `{a_i, a_j^dag} = d_ij` (CAR) | Fermionic lattice models |
| `BosonicAlgebra` | `create_bosonic_variables(sites)` | `[c_i, c_j^dag] = d_ij` (CCR) | Bosonic modes |
| `UnipotentAlgebra` | `create_unipotent_variables(groups)` | `U^2 = I` | +/-1-valued observables, Bell scenarios |
| `ProjectorAlgebra` | `create_projector_variables(groups)` | `P^2 = P` | Projection measurements |
| `NonCommutative` | `create_noncommutative_variables(groups)` | None (free algebra) | General nc optimization |

**Decision rules:**
- Quantum spin system with sx, sy, sz -> `PauliAlgebra`
- Fermionic creation/annihilation operators -> `FermionicAlgebra`
- Bosonic creation/annihilation operators -> `BosonicAlgebra`
- Dichotomic (+/-1) measurement operators -> `UnipotentAlgebra`
- Yes/no projective measurements -> `ProjectorAlgebra`
- No special relations, or custom relations via constraints -> `NonCommutative`

For more detail and code examples, read `references/algebra_guide.md`.

### Variable grouping matters

Variables in the **same label group** do NOT commute with each other.
Variables in **different label groups** DO commute (they act on different
sites/subsystems).

```julia
# Two groups -> Alice and Bob commute with each other
registry, (A, B) = create_unipotent_variables([("A", 1:2), ("B", 1:2)])
# A[i] * B[j] == B[j] * A[i]  <- true

# One group -> all four variables are non-commuting
registry, (v,) = create_unipotent_variables([("v", 1:4)])
# v[1] * v[3] != v[3] * v[1]  <- they don't commute
```

**Bipartite Bell (operator formulation):** Use separate groups for Alice/Bob
-- physical tensor-product commutation `[A_i x I, I x B_j] = 0` maps directly.

**Tracial Bell (trace formulation):** Use a SINGLE group for all variables --
the transpose trick `<phi+|A x B|phi+> = tr(A . B^T)/k` means Bob's variable
represents B^T, which should NOT commute with Alice's.

**When does it matter?** For CHSH (2 parties, 2 measurements each), operator
and tracial formulations give the same bound (2*sqrt(2)). But for larger Bell
scenarios like I3322 (3 measurements per party, 2 outcomes), the two
formulations can give different bounds. If unsure which to use, the operator
formulation (separate groups) is the standard quantum-mechanics choice.

## Stage 3: Formulate the problem

### Operator optimization (standard)

```julia
using NCTSSoS
registry, (sx, sy, sz) = create_pauli_variables(1:N)

# Build Hamiltonian
ham = sum(ComplexF64(J/4) * op[i] * op[mod1(i+1, N)]
          for op in [sx, sy, sz] for i in 1:N)

# Constraints are encoded in the algebra -- just pass the objective
pop = polyopt(ham, registry)
```

For problems with explicit inequality constraints `g(X) >= 0`:
```julia
pop = polyopt(objective, registry;
              ineq_constraints=[g1, g2],
              eq_constraints=[h1])
```

### State / trace polynomial optimization

When the objective involves products of expectations (nonlinear in the
state), use state polynomials:

```julia
one_mono = one(NormalMonomial{UnipotentAlgebra, UInt8})

# tr(.) wraps an operator polynomial into a trace moment
# s(.) wraps into an arbitrary-state expectation value
obj = (tr(x[1]*y[1]) - tr(x[1])*tr(y[1])) * one_mono

pop = polyopt(obj, registry)
```

Key points:
- `tr(P)` -> trace moment (maximally entangled state formulation)
- `s(P)` -> expectation value (arbitrary state formulation)
- Multiply by `one_mono` (identity monomial) to get `NCStatePolynomial` for `polyopt`
- `cs_nctssos` minimizes; to maximize `f`, minimize `-f` and negate result

### Maximization pattern
```julia
pop = polyopt(-f, registry)          # minimize -f
result = cs_nctssos(pop, config)
upper_bound = -result.objective      # negate to get max of f
```

## Stage 4: Configure sparsity and solve

Read `references/sparsity_guide.md` for the full decision tree. Here is the
quick version:

### Start simple, add sparsity as needed

```julia
using Clarabel  # or MosekTools for Mosek.Optimizer

# Level 0: Dense (no sparsity) -- baseline, works for small problems
config = SolverConfig(optimizer=Clarabel.Optimizer, order=2)

# Level 1: Term sparsity only -- usually the first thing to try
config = SolverConfig(optimizer=Clarabel.Optimizer, order=2, ts_algo=MMD())

# Level 2: Correlative + term sparsity -- for larger/structured problems
config = SolverConfig(optimizer=Clarabel.Optimizer, order=2,
                      cs_algo=MF(), ts_algo=MMD())

# Solve
result = cs_nctssos(pop, config)
```

### When to use what

| Situation | Recommendation |
|:---|:---|
| Small problem (< 10 variables) | Dense or TS only |
| Structured interactions (lattice, nearest-neighbor) | CS (`MF()`) + TS (`MMD()`) |
| Bound not tight enough | Increase `order` or use `cs_nctssos_higher` |
| SDP too large / solver runs out of memory | Add CS, add TS, or reduce `order` |

### Iterative refinement

```julia
# First solve
result1 = cs_nctssos(pop, config)

# Refine term sparsity (may tighten the bound)
result2 = cs_nctssos_higher(pop, result1, config)
```

**Important caveat:** Graph stabilization (no new edges in the TS graph)
does NOT guarantee the bound is exact. If the bound is not tight after
stabilization, increase the relaxation `order`, not the TS refinement steps.

### Relaxation order selection

- `order=1`: Cheapest. Often sufficient for Bell inequalities.
- `order=2`: Standard choice for most problems.
- `order=3+`: Expensive but tighter. Needed for GNS extraction with
  higher-degree Hankel matrices.

The moment matrix size grows as O(n^order) where n = number of variables,
so each increment is a significant cost increase.

### Assessing bound quality

Even if the user only wants the energy bound (no GNS), help them judge how
tight it is:

1. **Compare against known values.** For small systems, compare with exact
   diagonalization. For CHSH, the Tsirelson bound 2*sqrt(2) ~ 2.8284 is known.
2. **Compare sparse vs dense.** Run the same problem with `cs_algo=NoElimination(),
   ts_algo=NoElimination()` (dense) and with sparsity. If the bounds differ,
   the sparse bound is looser -- consider tightening sparsity or increasing order.
3. **Try one order higher.** If `order=2` gives bound `b2` and `order=3` gives
   `b3 ~ b2`, the bound is likely tight. If `b3` is significantly better,
   the hierarchy hasn't converged yet.
4. **Check iterative refinement.** Run `cs_nctssos_higher` -- if the bound
   doesn't improve and the graph has stabilized, sparsity-based tightening
   is exhausted (but the bound may still be loose; see the stabilization
   caveat above).

### Scaling preview

When the user's small-N test works, preview how to scale up:

```julia
# Small problem (N <= 10): dense is fine
config = SolverConfig(optimizer=Clarabel.Optimizer, order=2)

# Medium problem (N ~ 10-20): add sparsity -- just change these two fields
config = SolverConfig(optimizer=Clarabel.Optimizer, order=2,
                      cs_algo=MF(), ts_algo=MMD())

# Large problem (N > 20): may also need to reduce order or use Mosek
config = SolverConfig(optimizer=Mosek.Optimizer, order=1,
                      cs_algo=MF(), ts_algo=MMD())
```

The rest of the code (variable setup, Hamiltonian, `polyopt`, `cs_nctssos`)
stays the same -- only `SolverConfig` changes.

## Stage 5: Post-processing

After solving, the user may want to:

1. **Read the bound**: `result.objective` (remember: minimization)
2. **Extract operators via GNS**: reconstruct concrete matrices from moments
3. **Verify solution quality**: flat extension test, moment comparison

Read `references/postprocessing_guide.md` for the full GNS workflow.

### Quick GNS extraction

```julia
# Need order >= (H_deg + 1) for the solve to have enough moments
gns = gns_reconstruct(result, H_deg, hankel_deg; atol=1e-6)

# Extracted operators
matrices = gns.matrices   # Dict: variable_index => Matrix
xi = gns.xi               # Distinguished vector (ground state analog)

# Verify
verify_gns(gns, moment_map)
```

For the low-level workflow (accessing moments directly, building custom
Hankel matrices), see `references/postprocessing_guide.md`.

## Common pitfalls

1. **Wrong variable grouping for Bell inequalities.** Operator formulation:
   separate groups. Tracial formulation: single group. Mixing these up gives
   wrong bounds.

2. **Forgetting that `cs_nctssos` minimizes.** To maximize `f`, minimize
   `-f` and negate the result.

3. **Using real coefficients for Pauli algebra.** Pauli products generate
   complex coefficients (e.g., `sx.sy = i*sz`), so the polynomial type must
   be complex-valued. Julia won't auto-promote: `1/4 * sx[1]*sx[2]` gives
   a real polynomial that can't hold imaginary terms from simplification.
   Wrap coefficients as `ComplexF64(1/4)` or `(1/4+0im)`.

4. **Expecting graph stabilization = exactness.** It doesn't. See the
   sparsity convergence example in the docs for a concrete counterexample.

5. **GNS with insufficient order.** GNS reconstruction at Hankel degree `d`
   needs moments up to degree `2d`. Solve at `order >= d+1` to have them.

6. **Solver choice.** Mosek is fastest but commercial. Clarabel is the
   recommended open-source alternative. COSMO also works.

## Checklist for the user

Before solving, confirm these with the user:

- [ ] Algebra type matches the physics
- [ ] Variable grouping reflects commutativity structure
- [ ] Objective is correctly formulated (min vs max)
- [ ] Constraints are complete
- [ ] Solver is installed and importable
- [ ] Relaxation order is appropriate for problem size

After solving:

- [ ] Check `result.objective` -- is the bound physically reasonable?
- [ ] If bound is loose, try higher order or add sparsity
- [ ] If operators are needed, run GNS with sufficient Hankel degree
- [ ] Verify GNS reconstruction quality
