# Algebra Selection Guide

## Table of Contents
1. [PauliAlgebra](#pauli) -- spin-1/2 systems
2. [FermionicAlgebra](#fermionic) -- fermions (CAR)
3. [BosonicAlgebra](#bosonic) -- bosons (CCR)
4. [UnipotentAlgebra](#unipotent) -- +/-1 observables
5. [ProjectorAlgebra](#projector) -- projection measurements
6. [NonCommutative](#noncommutative) -- free algebra

---

## PauliAlgebra {#pauli}

**When:** Spin-1/2 quantum systems -- Heisenberg chains, Ising models, XXZ,
any Hamiltonian written in terms of sx, sy, sz.

**Automatic relations:**
- `s_i^2 = I` for each Pauli on the same site
- Pauli product rules: `sx.sy = i*sz` (cyclic)
- Different-site operators commute

**Coefficients:** Complex. Always use `ComplexF64(...)` for Hamiltonian
coefficients -- Pauli products generate imaginary terms.

```julia
N = 6
registry, (sx, sy, sz) = create_pauli_variables(1:N)

# Heisenberg Hamiltonian (PBC)
ham = sum(ComplexF64(1/4) * op[i] * op[mod1(i+1, N)]
          for op in [sx, sy, sz] for i in 1:N)

pop = polyopt(ham, registry)
```

**Variable structure:** `create_pauli_variables(sites)` returns three
vectors `(sx, sy, sz)` indexed by site. Each site is its own label group,
so different-site operators commute automatically.

---

## FermionicAlgebra {#fermionic}

**When:** Fermionic lattice models -- Hubbard, t-J, free fermions, anything
with creation/annihilation operators satisfying canonical anticommutation
relations (CAR).

**Automatic relations:**
- `{a_i, a_j^dag} = d_ij` (anticommutation)
- `{a_i, a_j} = 0`

```julia
registry, (c, cdag) = create_fermionic_variables(1:N)
# c[i]: annihilation operator at site i
# cdag[i]: creation operator at site i (dagger)

# Tight-binding Hamiltonian
ham = -t * sum(cdag[i]*c[mod1(i+1,N)] + cdag[mod1(i+1,N)]*c[i] for i in 1:N)
pop = polyopt(ham, registry)
```

---

## BosonicAlgebra {#bosonic}

**When:** Bosonic modes -- harmonic oscillators, photonic systems, Bose-
Hubbard, anything with canonical commutation relations (CCR).

**Automatic relations:**
- `[c_i, c_j^dag] = d_ij` (commutation)
- `[c_i, c_j] = 0`

**Note:** Bosonic Hilbert spaces are infinite-dimensional. The SDP
relaxation gives bounds, but GNS reconstruction produces finite-dimensional
approximations.

```julia
registry, (a, adag) = create_bosonic_variables(1:N)

# Number operator at site i: adag[i]*a[i]
# Bose-Hubbard interaction: n_i(n_i - 1)
```

---

## UnipotentAlgebra {#unipotent}

**When:** Dichotomic (+/-1-valued) measurement operators -- Bell inequalities,
quantum games, any scenario where observables square to identity but aren't
specifically Pauli.

**Automatic relations:**
- `U^2 = I` for each variable

**Key difference from Pauli:** No product rules between different variables
(no `sx.sy = i*sz`). This is the right choice when you have abstract
observables, not physical spin operators.

```julia
# Bell scenario: Alice has 2 measurements, Bob has 2
registry, (A, B) = create_unipotent_variables([("A", 1:2), ("B", 1:2)])

# CHSH Bell operator
f = A[1]*B[1] + A[1]*B[2] + A[2]*B[1] - A[2]*B[2]

# Minimize -f to find maximum quantum violation
pop = polyopt(-f, registry)
```

**Grouping for Bell:** Separate groups `("A", ...)` and `("B", ...)` make
Alice and Bob commute -- correct for the operator (non-tracial) formulation.

For the **tracial** formulation, put all variables in ONE group:
```julia
registry, (v,) = create_unipotent_variables([("v", 1:4)])
x = v[1:2]  # Alice
y = v[3:4]  # Bob
# Now x[i] and y[j] do NOT commute -- needed for tr(A . B^T)
```

---

## ProjectorAlgebra {#projector}

**When:** Projection-valued measurements (PVMs) -- I3322 inequality,
measurement compatibility, any scenario with idempotent operators.

**Automatic relations:**
- `P^2 = P` for each variable

```julia
# I3322: Alice and Bob each have 3 projective measurements
registry, (P, Q) = create_projector_variables([("P", 1:3), ("Q", 1:3)])

f = P[1]*(Q[1]+Q[2]+Q[3]) + P[2]*(Q[1]+Q[2]-Q[3]) +
    P[3]*(Q[1]-Q[2]) - P[1] - 2*Q[1] - Q[2]

pop = polyopt(-f, registry)
```

---

## NonCommutative (free algebra) {#noncommutative}

**When:** General noncommutative optimization with no built-in algebraic
relations. Use this when your variables don't fit any of the structured
algebras, or when you want to add custom constraints manually.

**Automatic relations:** None. Variables are elements of a free algebra.

```julia
registry, (x,) = create_noncommutative_variables([("X", 1:2)])
X, Y = x

f = X * Y * X
g1 = 1.0 - X^2  # ball constraint
g2 = 1.0 - Y^2

pop = polyopt(f, registry; ineq_constraints=[g1, g2])
```

**Tip:** If your problem has algebraic relations like `X^2 = X` or
`X^2 = I`, prefer `ProjectorAlgebra` or `UnipotentAlgebra` -- they encode
these automatically and produce tighter relaxations.
