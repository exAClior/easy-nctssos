# easy-nctssos

**Physics problem in, Julia script out** -- let an AI agent guide you from a physics problem description to a working NCTSSoS.jl optimization script.

A Claude Code skill that walks users through the full pipeline of noncommutative polynomial optimization: problem identification, algebra selection, formulation, sparsity configuration, solving, and GNS reconstruction.

## What it does

You describe a physics or optimization problem in plain language. The skill guides you (or your AI agent) through:

1. **Problem classification** -- operator optimization, Bell inequality, state polynomial, or property certification
2. **Algebra selection** -- Pauli, Fermionic, Bosonic, Unipotent, Projector, or free NonCommutative
3. **Formulation** -- translating your Hamiltonian/objective into NCTSSoS.jl code
4. **Sparsity & solving** -- configuring correlative/term sparsity, choosing relaxation order
5. **Post-processing** -- reading bounds, GNS reconstruction, verification

## Quick example

> "I want the ground state energy of a 6-site Heisenberg chain with periodic boundary conditions."

The skill produces:

```julia
using NCTSSoS, Clarabel

N = 6
registry, (sx, sy, sz) = create_pauli_variables(1:N)

ham = sum(ComplexF64(1/4) * op[i] * op[mod1(i+1, N)]
          for op in [sx, sy, sz] for i in 1:N)

pop = polyopt(ham, registry)
config = SolverConfig(optimizer=Clarabel.Optimizer, order=2, ts_algo=MMD())
result = cs_nctssos(pop, config)

energy_per_site = result.objective / N
```

## Supported problem types

| Type | Examples |
|---|---|
| Spin systems | Heisenberg, Ising, XXZ, XY models |
| Fermionic models | Hubbard, t-J, free fermions |
| Bosonic systems | Bose-Hubbard, harmonic oscillators |
| Bell inequalities | CHSH, I3322, custom Bell polynomials |
| State polynomials | Covariance, nonlinear Bell, trace polynomials |
| General nc optimization | Custom constraints, free algebra |

## Install

```bash
npx skills add exAClior/easy-nctssos --skill polyopt-guide
```

To scope it to a single project:

```bash
npx skills add exAClior/easy-nctssos --skill polyopt-guide -y
```

Once installed, the skill triggers automatically when you mention polynomial optimization, ground state energy, Bell inequalities, SOS relaxation, or describe a physics problem that fits the framework.

## Prerequisites

Your Julia project needs:
- [NCTSSoS.jl](https://github.com/QuantumSOS/NCTSSoS.jl) -- the solver
- An SDP backend: [Clarabel.jl](https://github.com/oxfordcontrol/Clarabel.jl) (recommended, open-source) or [MosekTools.jl](https://github.com/jump-dev/MosekTools.jl) (commercial, faster)

## Skill contents

```
skills/polyopt-guide/
  SKILL.md                              # main skill definition
  references/
    algebra_guide.md                    # detailed guide for all 6 algebra types
    sparsity_guide.md                   # CS/TS configuration, debugging
    postprocessing_guide.md             # GNS reconstruction, verification
  evals/
    evals.json                          # 3 evaluation cases
```

## License

MIT
