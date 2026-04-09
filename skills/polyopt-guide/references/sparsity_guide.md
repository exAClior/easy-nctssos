# Sparsity Configuration Guide

## Table of Contents
1. [Overview](#overview)
2. [Correlative Sparsity (CS)](#correlative-sparsity)
3. [Term Sparsity (TS)](#term-sparsity)
4. [Algorithm Selection](#algorithm-selection)
5. [Iterative Refinement](#iterative-refinement)
6. [Stabilization vs Exactness](#stabilization-vs-exactness)
7. [Debugging Sparsity](#debugging-sparsity)

---

## Overview {#overview}

Sparsity exploitation reduces SDP size by decomposing one large moment
matrix into multiple smaller ones. There are two independent axes:

- **Correlative sparsity (CS):** Groups variables into cliques based on
  which variables interact in the objective/constraints. Each clique gets
  its own (smaller) moment matrix.
- **Term sparsity (TS):** Within each clique's moment matrix, identifies
  block-diagonal structure by analyzing which monomial pairs actually
  appear. Splits moment matrices into even smaller blocks.

Both are configured via `SolverConfig`:

```julia
SolverConfig(
    optimizer = Clarabel.Optimizer,
    order = 2,
    cs_algo = MF(),              # correlative sparsity algorithm
    ts_algo = MMD(),             # term sparsity algorithm
)
```

Setting an algorithm to `NoElimination()` disables that axis.

---

## Correlative Sparsity (CS) {#correlative-sparsity}

CS builds a variable interaction graph: two variables are connected if they
appear together in any term of the objective or constraints. This graph is
then completed to be chordal, and its maximal cliques become the sub-
problems.

**When it helps:**
- Structured interactions (lattice models, nearest-neighbor chains)
- Many variables but each term touches only a few
- The variable interaction graph is sparse

**When it doesn't help:**
- All variables appear in the same term (dense interaction)
- Very few variables (< 5)

### CS Algorithms

| Algorithm | When to use |
|:---|:---|
| `NoElimination()` | Disable CS (dense moment matrix) |
| `MF()` | Default choice -- minimum fill-in heuristic for chordal completion |
| `MMD()` | Minimum degree ordering -- alternative heuristic |
| `AsIsElimination()` | Use the variable ordering as-is (no reordering) |
| `MaximalElimination()` | Maximal cliques -- aggressive decomposition |

**Recommendation:** Start with `MF()`. If the resulting cliques are too
large (solver still slow), try `MMD()` or `MaximalElimination()`.

---

## Term Sparsity (TS) {#term-sparsity}

TS looks at the monomial support of the objective and constraints to find
block structure within each moment matrix. It builds a term-sparsity graph
where nodes are basis monomials and edges connect monomials whose product
appears in the support.

**When it helps:**
- The objective polynomial is sparse (few nonzero terms relative to all
  possible monomials at that degree)
- Higher relaxation orders where the moment matrix is large

**When it doesn't help:**
- Dense polynomials where most terms are nonzero
- Very low relaxation order (order=1, small matrices already)

### TS Algorithms

| Algorithm | When to use |
|:---|:---|
| `NoElimination()` | Disable TS (full moment matrix blocks) |
| `MMD()` | Default -- minimum degree on the term graph |
| `MF()` | Minimum fill-in on the term graph |
| `MaximalElimination()` | Aggressive block decomposition |

**Recommendation:** Start with `MMD()` for TS.

---

## Algorithm Selection Flowchart {#algorithm-selection}

```
Is the problem small (< 10 variables, order <= 2)?
|-- Yes -> Dense: cs_algo=NoElimination(), ts_algo=NoElimination()
+-- No -> Does the problem have structured interactions?
    |-- Yes -> CS + TS: cs_algo=MF(), ts_algo=MMD()
    +-- No -> TS only: cs_algo=NoElimination(), ts_algo=MMD()

Is the solver running out of memory?
|-- Yes -> Add CS if not already using it
|         Try higher cs_algo aggressiveness
|         Reduce relaxation order
+-- No -> Is the bound tight enough?
    |-- Yes -> Done
    +-- No -> Increase order, or try cs_nctssos_higher
```

### Typical configurations by problem type

| Problem | Typical config |
|:---|:---|
| CHSH Bell (4 vars) | `order=1`, no sparsity |
| I3322 (6 vars, higher order) | `order=6, cs_algo=MF()` |
| Heisenberg chain (N=6) | `order=2, ts_algo=MMD()` |
| 2D lattice (N=9+) | `order=2-3, cs_algo=MF(), ts_algo=MMD()` |
| Trace polynomial | `order=2-3, ts_algo=MaximalElimination()` |

---

## Iterative Refinement {#iterative-refinement}

`cs_nctssos_higher` refines the term sparsity graph using information from
a previous solve. It can tighten bounds by discovering new edges in the
term-sparsity graph that the initial construction missed.

```julia
# First solve
result1 = cs_nctssos(pop, config)

# Refine -- uses result1's sparsity structure as starting point
result2 = cs_nctssos_higher(pop, result1, config)

# Can keep refining (usually converges in 1-2 steps)
result3 = cs_nctssos_higher(pop, result2, config)
```

**When to use:**
- The initial bound is not tight enough
- You're using term sparsity and want to explore tighter block structures
- Cheap to try -- if the graph doesn't change, it finishes quickly

**When to stop:**
- The objective value stops improving
- The graph has stabilized (same block structure)

---

## Stabilization vs Exactness {#stabilization-vs-exactness}

This is a critical subtlety. When the term-sparsity graph stops gaining new
edges (graph stabilization), it does NOT mean the bound is tight (exactness).

| Property | Meaning |
|:---|:---|
| **Graph stabilization** | The TS graph structure has converged -- no more edges to add |
| **Bound exactness** | The SDP bound equals the true optimum |

**Stabilization does not imply exactness.** The sparsity convergence example
in the docs (Wang & Magron, 2020) shows a concrete case where the graph
stabilizes immediately but the sparse bound remains strictly loose.

**What to do when the graph stabilizes but the bound is loose:**
1. Increase the relaxation `order` -- this adds more moment constraints
2. Try the dense solve (disable TS) to see the gap
3. Consider whether the problem fundamentally needs a higher hierarchy level

---

## Debugging Sparsity {#debugging-sparsity}

Use `compute_sparsity` to inspect the sparsity structure without solving:

```julia
sparsity = compute_sparsity(pop, config)

# Inspect correlative sparsity cliques
for (i, clique) in enumerate(sparsity.corr_sparsity.cliques)
    println("Clique $i: $(length(clique)) variables")
end

# Inspect moment matrix basis sizes per clique
for (i, basis) in enumerate(sparsity.corr_sparsity.clq_mom_mtx_bases)
    println("Clique $i: moment matrix basis size = $(length(basis))")
end

# Inspect term sparsity blocks per clique
for (i, ts_vec) in enumerate(sparsity.cliques_term_sparsities)
    blocks = [length(ts.block) for ts in ts_vec]
    println("Clique $i: $(length(ts_vec)) blocks, sizes = $blocks")
end
```

This helps diagnose:
- Whether CS is producing useful cliques
- Whether TS is finding meaningful block structure
- How large the resulting SDPs will be
