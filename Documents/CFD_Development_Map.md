# CFD Development Map

## START HERE — Current Development Focus

- **Project Mission:** Develop a conservative, face-based, cell-centred finite-volume library for scalar transport, beginning with verified 1D problems.
- **Current Milestone:** Steady 1D Diffusion Verification.
- **Current Phase:** Phase 1 — Steady 1D Diffusion Verification, planning only.
- **Current Task:** Owner review and manual commit of the cleanup and mesh-correction checkpoint.
- **Why This Task Matters:** Establish a stable checkpoint before the first new physical verification implementation.
- **Last Completed Activity:** The owner accepted the mesh correction within its recorded limits; a fresh checkpoint build and seven runs passed.
- **Immediate Next Action:** Owner reviews the scoped pending changes and commits the checkpoint manually before approving the first verification implementation.
- **Current Blockers or Unknowns:** Checkpoint commit and approval of verification implementation are pending; installation and external compatibility remain untested.
- **Completion Criteria for the Current Task:** Owner reviews and manually commits the intended checkpoint, then decides whether to approve the first verification implementation.
- **Do Not Work On Yet:** Unapproved cleanup, advection, transient or multidimensional implementation, unrelated numerical changes and speculative frameworks; see Currently Out of Scope.

This map records operational progress and decisions. [Project instructions](../AGENTS.md)
govern work and approvals; [architecture](CFD_Project_Architecture.md) explains
responsibilities and rationale; the [symbol registry](CFD_Symbol_Registry.md),
component guides, theory, source and tests remain the evidence for their own scope.

## Development Direction

The owner-confirmed immediate objective is a working, understandable, verified
and reusable 1D conservative, face-based, cell-centred scalar transport library.
The broader CFD mission remains valid. Physical equations and implementation
needs drive development, rather than directories, classes, abstractions or
documentation. The general conservative equation for a scalar property per unit
mass provides the target:

$$
\frac{\partial(\rho\phi)}{\partial t}
+ \nabla\cdot(\rho\vec{u}\phi)
+ \nabla\cdot(-\gamma\nabla\phi) = S_\phi.
$$

The terms represent storage, advection, diffusion and volumetric production,
respectively. The diffusive flux density is $-\gamma\nabla\phi$. This target does
not promise every possible scalar transport model. Cell balances use incident
faces; an internal transfer has opposite signs in the two outward balances, and
a physical boundary has an owner and boundary treatment, not an assumed neighbour.

## Development Principles

- Begin with physical problems and implement and verify practical 1D capability before multidimensional generalization; preserve conservative face-based balances.
- Introduce components and abstractions only for an actual physical, implementation or demonstrated engineering need. Do not create empty files, directories, placeholders or generic frameworks for anticipated features.
- Prefer the simplest solution preserving physical, numerical, engineering and public-interface contracts; explain the purpose and protected contract of added complexity. Existing contracts and approval requirements remain binding.
- Verify numerical behavior independently of compilation, distinguishing algebraic accuracy, discretization accuracy and conservation. Files or functions alone do not complete a phase.
- Learn theory needed for the current problem; comprehensive theory authoring is not a prerequisite. Write focused documentation that supports understanding, implementation, verification or an established contract.
- Keep the active task bounded; defer unrelated ideas and avoid unrelated refactoring. Preserve useful functionality unless a separate evidence-based, owner-approved decision changes it. Cleanup does not substitute for numerical development.

## Development Roadmap

| Phase | Purpose and intended scope |
| --- | --- |
| **0 — Repository Cleanup and Baseline Establishment (accepted)** | Established and compared the recorded baselines and completed approved cleanup; acceptance is limited to the documented evidence. |
| **1 — Steady 1D Diffusion Verification (active: planning only)** | Agree supported steady diffusion problems, reference solutions, error measures and tolerances; observe source-free and constant-source cases, face-aligned discontinuous diffusivity, uniform and nonuniform meshes, Dirichlet, coordinate/outward-normal Neumann and first-order Robin boundaries. Examine pure Neumann compatibility, singularity and uniqueness, internal cancellation, local/global conservation, refinement, assembly and direct tridiagonal solve behavior. These are objectives, not claims of coverage. |
| 2 — Steady 1D Advection-Diffusion | Add prescribed density and velocity or signed face mass transport, conservative transfers, first-order upwind selected by signed flux, inflow/outflow and reversal; verify references, conservation and the zero-advection diffusion limit. |
| 3 — Transient 1D Diffusion | Introduce implicit Euler storage, initial and previous-time values and time-step management; verify temporal refinement, storage conservation and transient references. No time class or history ownership is predetermined. |
| 4 — Transient 1D Advection-Diffusion | Combine storage, advection, diffusion, sources, initial and boundary conditions and matrix contributions; verify space-time behavior, conservation and limiting cases. Keep the equation recognizable without prescribing an equation-building API. |
| 5 — Extended 1D Scalar Transport | Consider variable properties, additional source or boundary models, higher-order or temporal schemes and nonlinear problems only when concrete problems require them. |
| 6 — Evidence-Based Architecture Evaluation | Review mesh and field responsibilities, face transfers, operator composition, boundaries, schemes, matrix, solvers, time ownership and reusable concepts against verified 1D experience. A rewrite is not presumed; focused authorized corrections can occur earlier. |
| Future — Multidimensional Development | Retain as a long-term direction; a separate owner decision based on established 1D capability is required before transition. No detailed multidimensional design is selected. |

### Preferred first new physical verification problem

After the existing baseline, the preferred Phase 1 case is $0\le x\le1$, unit
cross-sectional area, $\gamma=1$, $S_\phi=2$, $\phi(0)=0$ and $\phi(1)=2$.
The analytical reference is $\phi(x)=3x-x^2$. With outward normal and
integrated diffusive transfer, the boundary values are $+3$ at $x=0$ and $-1$
at $x=1$: their sum is $2$, equal to the integrated source. These are analytical
values, not discrete results; cell-centred values need not be exact on a finite
mesh. This planned case establishes neither a completed test nor tolerance policy.

## Current Task — Phase 1 Checkpoint and Plan

Phase 0 is owner-accepted, and the owner accepted the focused mesh correction
within the evidence and limitations below. Phase 1 is active for inspection and
planning only. The owner will review and manually commit the checkpoint before
deciding whether to authorize the first verification implementation. No new
physical verification case has been implemented or verified.

### Phase 1 plan — inspection only

`tests/test_diffusion1d.cpp` checks harmonic internal-face coefficients, row
cancellation, a source-free linear Dirichlet solution, selected Neumann and Robin
contributions and failure paths. The uniform-mesh check adds boundary contract
checks. `Source1D` adds a constant source times cell volume, but the diffusion
check does not solve the proposed constant-source problem. The rod example is
source-free and demonstrates output, rather than asserting an independent
physical reference.

For the preferred case above, differentiation gives
$-\mathrm{d}(\gamma\,\mathrm{d}\phi/\mathrm{d}x)/\mathrm{d}x=2$.
After checkpoint review and separate implementation approval, assess cell-centre
maximum and volume-weighted errors against the analytical field and the algebraic
residual independently. Calculate discrete boundary transfers using the actual
boundary discretization, cell balances and global transfer minus source, and
check equal-and-opposite internal transfers. Compare uniform mesh refinements,
separating boundary-flux and field error from conservation; do not assume exact
cell values or a convergence order. Select tolerances from floating-point scale,
accumulation and observed refinement, with explicit rationale and owner review.
Nonuniform meshes, face-aligned material interfaces, Neumann and Robin boundaries
and pure-Neumann compatibility remain later coverage goals.

### Accepted baseline and recorded verification

The following results were recorded on 2027-01-02; they are not new executions
for this documentation review. On Linux 6.14.0-37-generic x86_64, GNU C++
13.3.0 and CMake 3.28.3, a fresh Unix Makefiles Debug configure and full build
with tests and examples enabled passed. The inspected flags included
`-g -std=gnu++20`, without `NDEBUG` or extra diagnostic flags. All six
standalone checks and the rod demonstration exited 0, each run externally with
one newline and a 30-second timeout. CMake does not register CTest tests.

Reproduce from the repository root, after ensuring the operation respects all
private and out-of-scope boundaries:

```sh
source_dir="$PWD"
baseline_dir=$(mktemp -d /tmp/cfd-toolkit-baseline-XXXXXX)
cmake -S "$source_dir" -B "$baseline_dir/build" \
  -G 'Unix Makefiles' -DCMAKE_BUILD_TYPE=Debug -DBUILD_TESTS=ON -DBUILD_EXAMPLES=ON || exit 1
cmake --build "$baseline_dir/build" --parallel 4 || exit 1
cd "$baseline_dir" || exit 1
for target in test_diffusion1d test_domain1d test_uniform_mesh1d \
  test_non_uniform_mesh1d test_grading1d test_field1d steady_heat_conduction_rod1d
do
  if ! printf '\n' | timeout 30s "$baseline_dir/build/bin/$target"; then
    exit 1
  fi
done
```

| Target | Recorded outcome |
| --- | --- |
| `test_diffusion1d` | Regression checks passed, including internal coefficients, selected boundary checks and a source-free linear profile. |
| `test_domain1d` | Domain contract checks passed; demonstration completed. |
| `test_uniform_mesh1d` | Mesh, boundary and assembly checks passed, including the destination face-area regression. |
| `test_non_uniform_mesh1d` | Nonuniform mesh contract checks passed. |
| `test_grading1d` | Maximum symmetric-face distance error 8.882e-16 (tolerance 8.000e-12); total-ratio error 2.132e-14 (tolerance 1.600e-10). |
| `test_field1d` | Scalar and vector examples each reported 4 cells and 5 faces. |
| `steady_heat_conduction_rod1d` | Demonstration reported cell temperatures 380, 340, 300, 260 and 220 K. |

The recorded values match the earlier baseline summaries; full output equality
was not claimed. The rod is a demonstration, not an independent verification
assertion. Guide examples were not independently rerun. Installation and external
compatibility remain unverified; the checks do not establish complete numerical
correctness or coverage.

### Focused move-construction correction — recorded evidence

The owner accepted the correction and its contract: the destination preserves
the face count and all face-area values; no source face-area storage state or
capacity is promised. Other moved-from guarantees and signatures remain
unchanged. A mesh with live dependent fields or matrices must stay alive and
stationary.

The regression in
`tests/test_mesh/test_mesh1d/test_uniform_mesh1d/test_uniform_mesh1d.cpp`
copies every face area from a standalone three-cell unit-area mesh and checks
the destination after move construction. With production code unchanged, the
focused check recorded exit 1 at destination face 0 with a vector range error;
after the correction it exited 0. Constructors cover unit areas, not non-unit
areas. The focused Debug builds used the same toolchain and generator above plus
`-DCMAKE_CXX_FLAGS=-D_GLIBCXX_ASSERTIONS`, confirmed on library and test.
The check target was run externally with a newline, a 30-second timeout and core
dumps disabled. A subsequent normal full build and all seven runs also passed,
with the values and limitations recorded above. This evidence does not establish
external compatibility.

## Currently Out of Scope

Do not interrupt the active phase for advection, transient or multidimensional
implementation; Navier–Stokes, pressure–velocity coupling, turbulence or
compressible flow; speculative solver hierarchies or unjustified sparse matrices;
architecture redesign, large-scale Theory authoring or unrelated component-guide
expansion; premature optimization, unrelated numerical changes or future
placeholders. These are deferred, not rejected. The owner may change priority.
Learning, questions and focused investigations supporting the active task remain
appropriate.

## Parking Lot — Deferred Topics

These are review topics, not accepted tasks or implementation commitments.

| Topic | Why deferred; when to reconsider |
| --- | --- |
| Diffusion floating-point scaling | Requires an explicit numerical-range and contract review; reconsider when that requirement is examined. |
| Laplacian and Diffusion naming | Review naming consistency when relevant documentation or operator contracts are reviewed. |
| Field history and signed face mass transport | Ownership and representation need actual requirements; reconsider respectively in transient and advection work. |
| Sparse matrices and multidimensional abstractions | No demonstrated current need; reconsider when a concrete problem exceeds existing representation, or after verified 1D experience. |
| Broader Theory authoring | Not needed to establish the current baseline; reconsider in light of relevant implementation experience. |

The focused mesh correction was accepted as recorded above.

## Development Workflow

Adapt this equation-driven cycle to the task, not as a mandatory execution
pipeline: identify the physical problem and governing equation; state assumptions
and a reference solution or verification method; derive the finite-volume
balance, face and boundary transfers and algebraic contributions; inspect
existing capabilities and contracts; identify the smallest justified change and
obtain required approval; implement and verify numerical and engineering behavior;
update relevant documentation and progress, then record the concrete next action.
No extra abstraction layer is required to mirror these steps.

## Verification and Completion

Planned, implemented, documented, built, executed, numerically verified,
reviewed and explicitly owner-accepted are distinct claims; none follows
automatically from another. For numerical claims, select relevant evidence for
linear-system accuracy, discretization accuracy, local and global conservation,
boundary contributions, mesh or time refinement, limiting cases and failure
paths. Not every category applies to every task.

A build is not numerical verification; an existing passing test is not complete
correctness; a historical result is not a current result; implementation is not
owner acceptance; and one successful case does not establish all models or input
ranges. Record conditions, actual results and limitations for each claim.

## Development Decisions and History

- The owner confirmed the equation-driven 1D sequence, accepted Phase 0 within
  its recorded verification limits, and accepted the focused mesh correction.
- Design, implementation review and production implementation of `Domain1D`
  were previously owner-accepted. Its focused contract test was reported passed,
  including valid and invalid construction, mutations, state preservation,
  finite and representability cases, containment and equality; coverage was not
  exhaustive. The component guide's technical review and the registry's
  interpretation of the coordinate $x$ remain topics for review.
- Separating boundary data from operator-specific treatment and generalizing the
  cell-to-row mapping remain design questions for demonstrated needs, not
  approved changes. Installation and external consumers remain unverified.

## Maintaining This Map

Maintain one active phase and one primary task with a concrete next action.
Update meaningful changes in state, evidence, blockers and limitations, keeping
START HERE synchronized with the active phase. Do not mark completion without
evidence or automatically advance phases: major transitions require explicit
owner confirmation. Record meaningful unrelated ideas in the Parking Lot when
authorized, not every conversation or file opening. Keep future phases high-level,
avoid duplicate roadmaps, and consolidate obsolete operational details without
losing material decisions or verification evidence.
