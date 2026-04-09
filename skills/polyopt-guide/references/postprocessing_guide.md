# Post-Processing Guide

## Table of Contents
1. [Reading the Result](#reading-result)
2. [GNS Reconstruction (High-Level)](#gns-high-level)
3. [GNS Reconstruction (Low-Level)](#gns-low-level)
4. [Flat Extension Test](#flat-extension)
5. [Verification](#verification)
6. [Extracting Physical Quantities](#physical-quantities)

---

## Reading the Result {#reading-result}

After `cs_nctssos` returns a `PolyOptResult`:

```julia
result = cs_nctssos(pop, config)

# The optimal bound
result.objective  # Float64 -- this is the SDP relaxation bound

# Sparsity info
result.moment_matrix_sizes      # block sizes per clique
result.n_unique_moment_matrix_elements  # total unique moment vars
```

Remember: `cs_nctssos` **minimizes**. If you minimized `-f`, negate to get
the upper bound on `f`: `bound = -result.objective`.

---

## GNS Reconstruction (High-Level) {#gns-high-level}

GNS (Gelfand-Naimark-Segal) reconstruction extracts concrete matrix
representations of the operator variables from the solved moment data.
This lets you go from "the optimal bound is -2.83" to "here are the
actual 2x2 matrices that achieve it."

### Prerequisites

GNS reconstruction at Hankel degree `d` needs moments up to degree `2d`.
The relaxation `order` controls the maximum degree of moments available.
Rule of thumb: solve at `order >= hankel_deg + 1`.

### Quick usage

```julia
# Solve at sufficient order
config = SolverConfig(optimizer=..., order=3,
                      cs_algo=NoElimination(), ts_algo=NoElimination())
result = cs_nctssos(pop, config)

# Reconstruct: H_deg=3 (full Hankel degree), hankel_deg=2 (quotient)
gns = gns_reconstruct(result, 3, 2; atol=1e-6)

# Access results
gns.matrices      # Dict{VarIndex, Matrix} -- operator representations
gns.xi            # Vector -- distinguished vector (|Omega> in GNS language)
gns.rank          # Int -- dimension of the quotient Hilbert space
gns.full_rank     # Int -- rank of the full Hankel matrix
gns.singular_values  # useful for checking numerical quality
```

### Parameters explained

- `H_deg` (first positional): Degree of the full Hankel matrix.
  Higher = more moments used = potentially better reconstruction.
  Must satisfy `H_deg <= order`.
- `hankel_deg` (keyword): Degree for the principal (quotient) subspace.
  The reconstructed Hilbert space dimension depends on this.
  Must satisfy `hankel_deg < H_deg`.
- `atol`: Singular value cutoff. Values below this are treated as zero
  when computing the rank.

### Choosing H_deg and hankel_deg

| Scenario | Suggestion |
|:---|:---|
| First attempt | `H_deg = order`, `hankel_deg = order - 1` |
| Small quotient wanted | Decrease `hankel_deg` |
| Reconstruction quality poor | Increase `order` and `H_deg` |

---

## GNS Reconstruction (Low-Level) {#gns-low-level}

For finer control -- e.g., accessing the moment map directly, building
custom Hankel matrices, or using the reconstruction with external moment
data:

```julia
# Step 1: Compute sparsity and moment relaxation
sparsity = compute_sparsity(pop, config)
moment_problem = NCTSSoS.moment_relax(
    pop,
    sparsity.corr_sparsity,
    sparsity.cliques_term_sparsities
)

# Step 2: Solve the moment problem
moment_result = NCTSSoS.solve_moment_problem(moment_problem, optimizer)

# moment_result.objective     -- same as result.objective
# moment_result.monomap       -- Dict mapping canonical monomials to values
# moment_result.n_unique_elements

# Step 3: GNS from the moment map
gns = gns_reconstruct(
    moment_result.monomap,   # pass the moment map directly
    registry,
    H_deg;
    hankel_deg = hankel_deg,
    atol = 1e-6
)
```

This is useful when:
- You want to inspect/modify moments before reconstruction
- You're reconstructing from externally-provided moment data
- You need the full `moment_result` object for other analyses

---

## Flat Extension Test {#flat-extension}

The flat extension condition checks whether the moment matrix admits a
finite-dimensional model -- a necessary condition for the SDP relaxation to
be exact and for GNS to produce a faithful representation.

```julia
# Get the Hankel matrix and basis from GNS
hankel = gns.hankel_matrix  # or construct manually
full_basis = gns.full_basis
basis = gns.basis

# Test flatness
flatness = test_flatness(hankel, full_basis, basis; atol=1e-8)

flatness.is_flat         # Bool -- does the rank stabilize?
flatness.rank_principal  # rank of the principal (smaller) submatrix
flatness.rank_full       # rank of the full Hankel matrix
flatness.err_flat        # numerical error measure
```

**Interpretation:**
- `is_flat = true`: The relaxation is likely exact at this order. GNS
  reconstruction should be reliable.
- `is_flat = false`: The relaxation may not be tight. Consider increasing
  the relaxation order.

---

## Verification {#verification}

### Verify GNS reconstruction quality

After GNS extraction, check that the reconstructed matrices reproduce the
SDP moments:

```julia
# Helper to evaluate a monomial on reconstructed matrices
function eval_mono(matrices, xi, mono)
    mat = Matrix(I, size(first(values(matrices)))...)
    for idx in mono.word
        mat *= matrices[idx]
    end
    return real(dot(xi, mat * xi))
end

# Compare with SDP moments
basis = get_ncbasis(registry, H_deg)
errors = [abs(eval_mono(gns.matrices, gns.xi, m) -
              get(moment_map, symmetric_canon(NCTSSoS.expval(m)), 0.0))
          for m in basis]

maximum(errors)  # should be < 1e-4 or so
```

### Verify the objective on extracted operators

```julia
using LinearAlgebra

# Evaluate f(A1, A2, ...) on the GNS matrices
# For f = X*Y*X:
F = gns.matrices[idx_X] * gns.matrices[idx_Y] * gns.matrices[idx_X]
F = Symmetric((F + F') / 2)  # ensure symmetry

eigvals(F)  # smallest eigenvalue should match result.objective
dot(gns.xi, F * gns.xi)  # expectation in distinguished state
```

### Verify constraints

```julia
# For inequality constraint g(X) >= 0:
G = evaluate_polynomial(gns.matrices, g)
G = Symmetric((G + G') / 2)
minimum(eigvals(G))  # should be >= 0 (up to numerical tolerance)
```

---

## Extracting Physical Quantities {#physical-quantities}

### Correlation functions

Once you have the moment map (from `moment_result.monomap` or the GNS
reconstruction), you can read off correlation functions directly:

```julia
# <sx_1 sx_2> -- just look up the monomial in the moment map
corr_xx_12 = moment_map[symmetric_canon(NCTSSoS.expval(sx[1] * sx[2]))]
```

### Order parameters / structure factors

These are typically polynomials in the moments. Evaluate them on the
moment map:

```julia
# Magnetization squared: M^2 = (1/N^2) sum_ij <sz_i sz_j>
M_sq = sum(moment_map[symmetric_canon(NCTSSoS.expval(sz[i]*sz[j]))]
           for i in 1:N, j in 1:N) / N^2
```

### Energy per site

```julia
# For a Hamiltonian H = sum_i h_i, the energy per site is:
energy_per_site = result.objective / N
```
