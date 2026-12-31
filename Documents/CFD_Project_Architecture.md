# CFD Project Architecture

**Audit status: COMPLETE** — inspected 2026-12-31. This is a static working-tree snapshot of `include/cfd/` and `src/`, with selected build rules, examples, tests and guides as evidence. Revision `2d2f66563091edd3ee7b29f41c204e295f445b8f` identifies HEAD, not necessarily the contents inspected. A path-scoped status check reported no changes in the inspected paths before this update; it does not establish that the whole repository is clean. COMPLETE denotes the scope of static inspection, not owner approval or proof of correctness. No build or test was run; static inspection does not establish compilation, numerical correctness, observed runtime behavior, installation or downstream compatibility. This report is not an approved architecture policy.

**Updates after the audit:** The three spatial vector headers moved from `include/cfd/vector/` to `include/cfd/math/vector/`. The C++ name `cfd::vector::Vector1D` is unchanged. Spatial vectors represent values at individual locations, whereas algebraic vectors represent collections of unknowns; algebraic storage remains in `linear_algebra/`. The [concept map](CONCEPT_MAP.md) moved into `Documents/`. The former standalone theory guide has been retired; the active guide consists of [theory chapters](Theory/). Paths in this document reflect these moves; other findings and review coverage describe the earlier audit and have not been re-audited.

## Start here

The implemented path assembles steady, cell-centred 1D negative diffusion divergence with prescribed boundary contributions and solves a tridiagonal system. A constant volume source is separately available. The longer-term design target is general transport, finishing 1D before extending the face-based approach across dimensions without duplicating an entire solver stack.

| Module | Present role |
|---|---|
| `geometry`, `mesh` | Validated domains, 1D face geometry, connectivity and grading. |
| `field`, `math/vector` | Mesh-bound cell and face values and a 1D geometric vector. |
| `schemes`, `finite_volume/fvm`, `boundary` | Scalar interpolation helpers, internal diffusion and source assembly, separate boundary contributions. `fvc`, transient and advection files are placeholders. |
| `fv_matrix`, `linear_algebra` | Mesh-associated 1D equation and tridiagonal storage, direct TDMA solve. |
| `solvers`, `transport_model`, `time`, `io` | Reserved names only; the example supplies its own orchestration, property and console output. |

The rod path is `Domain1D → FvMesh1D → VolScalarField1D + FvMatrix1D → fvm::Laplacian → DirichletBoundary1D::Apply → TDMASolver::solve → field and console` (`examples/steady_heat_conduction_rod1d/steady_heat_conduction_rod1d.cpp:16`). Read first, in order:

1. `examples/steady_heat_conduction_rod1d/steady_heat_conduction_rod1d.cpp:16`.
2. `include/cfd/mesh/mesh1d/fv_mesh1d.hpp:25` and `src/mesh/mesh1d/fv_mesh1d.cpp:53`.
3. `include/cfd/field/field1d/field1d.hpp:38`.
4. `src/finite_volume/fvm/fvm1d/laplacian1d.cpp:47` and `src/boundary/boundary1d/dirichlet_boundary1d.cpp:23`.
5. `include/cfd/fv_matrix/fv_matrix1d.hpp:10` and `src/linear_algebra/solvers/tdma_solver.cpp:49`.

The [symbol registry](CFD_Symbol_Registry.md) governs notation, especially [face geometry and transfer](CFD_Symbol_Registry.md#face-geometry-gradients-and-physical-transfer). The [repository instructions](../AGENTS.md) govern project work; the [documentation rules](CFD_Documentation_Rules.md) apply to component guides in the specified FVM directories, not to this architecture document. This document is an architecture audit, not a replacement for the component guides.

## Development strategy and current milestone

**Owner-provided direction:** Develop a conservative, face-based, cell-centred C++ finite-volume library for scalar transport. Build practical 1D capabilities first, keeping eventual 2D/3D use in mind without building a general multidimensional framework now. This direction is separate from the dated audit and its unapproved design proposals.

**Current baseline (working-tree inspection):** `fvm::Laplacian` assembles paired owner and neighbour contributions for internal faces; boundary objects add diffusion contributions separately, and `TDMASolver` solves the resulting tridiagonal system. The rod example uses a uniform diffusivity, two Dirichlet boundaries and no volumetric source. The library separately provides Neumann and first-order Robin boundary assembly and `Source1D` for a constant volumetric source. Advection operator and solver files remain placeholders. The repository contains checks for diffusion, boundaries and an analytical linear profile; their presence does not establish that they passed. This inspection did not run numerical checks.

**Current milestone — steady 1D scalar diffusion:** Stabilize a reusable diffusion capability beyond the rod example, rather than every possible diffusion model. Define the supported cases and establish a numerical baseline before adding advection. Candidates for owner review include a source-free analytical profile, a constant-source case with a known solution, and conservation of integrated face transfers against the volumetric source. The exact cases and tolerances remain open; these candidates are not a final acceptance policy.

**Example for owner review — what to verify:** Keep the rod’s constant diffusivity and prescribed end values, then add a nonzero constant volumetric source. The analytical profile changes from linear to quadratic. Comparing the computed cell values with that profile checks solution accuracy. Separately, the signed sum of the two outward boundary transfers should equal the source integrated over the rod, since internal-face transfers cancel in pairs. A solution can satisfy this global balance and still have an inaccurate profile. For each agreed reference case, record the mesh, inputs, reference solution, error measure, tolerances and observed results so the same checks can be repeated after architectural changes.

**Next milestone — steady 1D advection–diffusion:** Add advection to the established diffusion problem. Signed face mass flux, face-value reconstruction and inflow/outflow treatment provide concrete reasons to revisit operator, scheme and boundary responsibilities. Preserve the diffusion-only baseline, including when advective flux vanishes; no scheme, API, class hierarchy or directory layout is selected here.

**Source terms:** A physical volumetric source can occur in diffusion alone or in advection–diffusion; it is not a mandatory third phase. It is distinct from boundary or discretization contributions that also enter the algebraic right-hand side. Extend source treatment beyond the existing constant source when a concrete equation requires it.

**When to change the architecture:** Start each increment with a specific equation and reference case, identify what the existing design expresses, demonstrate any limitation, and review the smallest adequate change with the owner. Larger redesigns remain possible when concrete evidence justifies them. Verify earlier cases alongside the new one, then record the decision, rationale and remaining questions. Preserve equal-and-opposite internal-face transfers; 1D endpoint numbering and tridiagonal adjacency are not universal mesh rules. Defer non-ideal extensions and other future capabilities without prescribing their order.

## Summary of findings

The face loop uses owner and neighbour connectivity and creates paired internal coefficients, but assumes 1D endpoint face numbering. The tridiagonal adapter also requires adjacent row numbers. `harmonic_mean` is selected directly by `Laplacian`; the standalone gradient helper is not used there. Boundary objects combine boundary data and diffusion-specific assembly. The private conductance helper is directly included by a test. Public install rules copy placeholders as well as implemented headers. The mesh move constructor omits face-area storage; the resulting source-level consequences and an actual test consumer are detailed below. At the time of the audit, the project instructions mentioned absent 2D/3D mesh sources that `CMakeLists.txt:17` did not list; the current instructions no longer make that claim. Inspected test call sites use the current domain names. These observations do not establish that configuration or compilation succeeds.

## Contents

- [Development strategy and current milestone](#development-strategy-and-current-milestone)
- [Current architecture](#current-architecture)
- [Proposals and decisions pending approval](#proposals-and-decisions-pending-approval)
- [File inventory](#file-inventory)

## Current architecture

### Execution path

The rod constructs `Domain1D(0, 1)` and a five-cell `FvMesh1D`; the mesh creates uniform face coordinates, midpoint centres, cell widths as volumes, and unit face areas (`examples/steady_heat_conduction_rod1d/steady_heat_conduction_rod1d.cpp:18`, `src/mesh/mesh1d/fv_mesh1d.cpp:53`). The domain validates finite, increasing bounds (`src/geometry/domain/domain1d.cpp:24`). The graded constructor instead calls `grading::Make_Faces_With_Local_Ratio` (`src/mesh/mesh1d/fv_mesh1d.cpp:110`).

`Field1D` owns values but references the same stationary mesh; the rod creates temperature and a uniform diffusivity field directly (`include/cfd/field/field1d/field1d.hpp:38`, `src/field/field1d/field1d.cpp:13`, example:22, example:41). There is no material-model call. `FvMatrix1D(mesh)` constructs one tridiagonal row per cell (`src/fv_matrix/fv_matrix1d.cpp:7`). The example constructs two prescribed-value boundary objects, calls `Laplacian`, then applies both (`examples/steady_heat_conduction_rod1d/steady_heat_conduction_rod1d.cpp:47`). It does not call `Source1D`; that class separately adds constant density times cell volume to the RHS after validating all rows (`src/finite_volume/fvm/fvm1d/source1d.cpp:15`, `:69`).

The example passes `matrix.Matrix()` to the by-value `TDMASolver::solve` overload, copies its returned `std::vector<double>` into the temperature field, and prints results and matrix with iostreams (`examples/steady_heat_conduction_rod1d/steady_heat_conduction_rod1d.cpp:65`). The other overload mutates the matrix via forward elimination and back substitution; the pivot check rejects magnitudes below `1e-14` (`src/linear_algebra/solvers/tdma_solver.cpp:10`, `:49`, `:68`). There is no iterative convergence check in this direct solve. The I/O and equation-solver placeholders are bypassed. `tests/test_laplacian1d.cpp:56` contains an analytical linear-profile comparison and boundary checks, but these were not executed.

#### Current module path map

```text
examples/steady_heat_conduction_rod1d/steady_heat_conduction_rod1d.cpp
  → include/cfd/geometry/domain/domain1d.hpp + src/geometry/domain/domain1d.cpp
  → include/cfd/mesh/mesh1d/fv_mesh1d.hpp + src/mesh/mesh1d/{fv_mesh1d,grading1d}.cpp
  → include/cfd/field/field1d/field1d.hpp + src/field/field1d/field1d.cpp
  → include/cfd/finite_volume/fvm/fvm1d/laplacian1d.hpp
      + src/finite_volume/fvm/fvm1d/laplacian1d.cpp
      → src/finite_volume/fvm/fvm1d/internal_conductance1d.hpp (private)
      → include/cfd/schemes/interpolation/harmonic_mean.hpp
  → include/cfd/boundary/boundary1d/dirichlet_boundary1d.hpp + matching source
  → include/cfd/fv_matrix/fv_matrix1d.hpp + src/fv_matrix/fv_matrix1d.cpp
  → include/cfd/linear_algebra/solvers/tdma_solver.hpp + matching source
Reserved only: fvc, fvm ddt/div, 2D/3D mesh and operators, time, transport_model,
               equation solvers and io; inventory below distinguishes their files.
```

The map names current paths; it is not the proposed tree below.

### One face at a time

For an internal face $f$, `Laplacian` loops from face 1 to the face before the final boundary, gets $O(f)$ and $N(f)$ from the mesh, and requests `d_OF`, `d_NF`, `d_ON`, `Sf_Owner` and `e_ON` (`src/finite_volume/fvm/fvm1d/laplacian1d.cpp:55`). `harmonic_mean` supplies distance-weighted $\gamma_f$ unless either cell coefficient is zero, when the operator selects zero (`:67`; `src/schemes/interpolation/harmonic_mean.cpp:10`). `internal_conductance` computes $D_f=\gamma_f(S_f e_{ON})/d_{ON}$ (`src/finite_volume/fvm/fvm1d/internal_conductance1d.hpp:6`). The positive and negative coefficients enter explicitly in `Laplacian`: owner row gets $+D_f$ on its diagonal and $-D_f$ at the neighbour column, neighbour row gets the corresponding reversed pair (`src/finite_volume/fvm/fvm1d/laplacian1d.cpp:83`). Thus the owner-outward transfer is $D_f(\phi_O-\phi_N)$ and its neighbour-outward counterpart is its negative. The code does not store a separate flux field. `FvMatrix1D::Add_OffDiagonal` routes row/column pairs to tridiagonal storage (`src/fv_matrix/fv_matrix1d.cpp:96`).

At a physical boundary there is only an owner. `Prepare_Assembly` selects the start or final face, checks the mesh identity and obtains owner, area, distance and owner diffusivity (`src/boundary/boundary1d/boundary_condition1d.cpp:28`). For a prescribed value, `DirichletBoundary1D::Apply` adds $D_b=\gamma_O A_f/d_{OF}$ to the owner diagonal and $D_b\phi_b$ to the RHS (`src/boundary/boundary1d/dirichlet_boundary1d.cpp:23`). `NeumannBoundary1D` converts a coordinate derivative to the outward normal convention and adds $\gamma_O A_f g_n$ to the RHS; `RobinBoundary1D` adds $hA_f$ to the diagonal and $hA_f\phi_\infty$ to the RHS using its first-order owner-value closure (`src/boundary/boundary1d/neumann_boundary1d.cpp:12`, `:82`; `src/boundary/boundary1d/robin_boundary1d.cpp:34`). Boundary application is separate from the internal loop. The matrix stores integrated balances, not residuals divided by cell volume; only the explicit source multiplies by volume.

The base object stores a name and endpoint side; its assembly context looks up and validates geometry and the coefficient field. The derived objects store the prescribed value, normal gradient, or transfer coefficient and ambient value respectively; their `Apply` methods interpret those data for diffusion and update rows. The Robin path validates the diffusivity and distance through preparation but uses $hA_f$ for its existing closure. Boundary input data and endpoint identification could remain useful to an advection implementation, while its inflow/outflow interpretation and row contributions would need their own definition; none exists today (`include/cfd/boundary/boundary1d/boundary_condition1d.hpp:23`, `src/boundary/boundary1d/robin_boundary1d.cpp:34`).

The minus sign in the physical flux density $\vec{J}=-\Gamma\nabla\phi$ produces $D_f(\phi_O-\phi_N)$ in the owner-outward balance. The stored negative off-diagonal follows from placing that transfer on the equation's left. Moving an equivalent term across the equality changes its algebraic sign and does not alone establish a numerical error. $\vec{J}$ is a vector flux density; $Q_f\simeq\vec{J}_f\cdot\vec{S}_f$ is a signed area-integrated transfer ([registry](CFD_Symbol_Registry.md#face-geometry-gradients-and-physical-transfer)).

### Dependencies and coupling

Arrows mean “depends on”. Public includes and forward-declared public types are distinguished from implementation includes; dependencies on the C++ standard library are omitted.

```text
Public:  boundary → field, boundary types; boundary ⇢ mesh, fv_matrix (types)
         fvm/Laplacian → field; fvm ⇢ fv_matrix (type)
         field → vector; field ⇢ mesh (type)
         fv_matrix → mesh, tridiagonal_matrix
         TDMA → tridiagonal_matrix
         mesh → grading_type; grading → domain, grading_type
         domain2d/domain3d → domain1d
Private: Laplacian → mesh, fv_matrix, harmonic_mean, internal_conductance
         boundary implementations → fv_matrix, mesh through assembly context
         field implementation → mesh; mesh implementation → domain, grading
Targets: example and each enabled check → cfd_toolkit (PRIVATE)
         cfd::toolkit → cfd_toolkit (alias); package exports cfd::toolkit
```

Public relationships are evidenced by `include/cfd/boundary/boundary1d/boundary_condition1d.hpp:3`, `include/cfd/field/field1d/field1d.hpp:23`, `include/cfd/fv_matrix/fv_matrix1d.hpp:3`, and `include/cfd/linear_algebra/solvers/tdma_solver.hpp:3`. Implementations are evidenced by `src/finite_volume/fvm/fvm1d/laplacian1d.cpp:3`, `src/boundary/boundary1d/boundary_condition1d.cpp:3`, and `src/mesh/mesh1d/fv_mesh1d.cpp:3`. `CMakeLists.txt:17`, `:80`, `:110`, `:145`, `:194` defines one static library, alias/export, and conditional executables; there are no separate module targets or inter-module target links. Full `include/` is installed (`:116`), including blank and skeleton headers. That is install-rule evidence, not evidence that an installation was performed.

No first-party public header includes the private conductance helper; `tests/test_laplacian1d.cpp:1` reaches into `src/`, creating a test-to-private reverse dependency. There is no observed module include cycle in the inspected first-party graph. Boundary-to-matrix is an intentional type and assembly dependency in addition to textual includes. Field and matrix references require a mesh lifetime and stable address; mesh does not own either. The example and `BoundaryCondition1D` both orchestrate parts of equation assembly; the 1D boundary objects also combine data with diffusion behavior. The scalar conductance helper and the separate scalar derivative helper represent related pieces, but no second conductance implementation was identified. `central_difference` and `arithmetic_mean` are compiled standalone helpers, not selected by the current `Laplacian`.

### Mesh move and reference lifetime

`FvMesh1D` declares four geometry vectors and a move constructor; both assignment operators are deleted (`include/cfd/mesh/mesh1d/fv_mesh1d.hpp:52`, `:277`). Ordinary construction fills unit `face_areas_` (`src/mesh/mesh1d/fv_mesh1d.cpp:53`). The move constructor swaps the face coordinates, cell centres and volumes, but does not swap `face_areas_` (`src/mesh/mesh1d/fv_mesh1d.cpp:120`). Consequently the destination's area vector remains default-empty. For a valid face of a moved-to, formerly valid mesh, `Face_Area` passes the face-count check and then `face_areas_.at(f)` throws `std::out_of_range`; `Sf` and assembly paths requesting area are affected (`src/mesh/mesh1d/fv_mesh1d.cpp:148`, `:214`, `src/boundary/boundary1d/boundary_condition1d.cpp:28`). This is a deduction from the code, not an observed runtime result. The moved-from object retains its old area vector but has empty transferred coordinate and cell vectors; its counts are zero and its coordinate accessors reject emptiness. No general post-move guarantee beyond the inspected methods is inferred.

The uniform-mesh check does invoke `FvMesh1D moved(std::move(source))` and checks destination cell count and several moved-from operations, but does not inspect the destination's area (`tests/test_mesh/test_mesh1d/test_uniform_mesh1d/test_uniform_mesh1d.cpp:472`). This check was not run. Separately, fields and matrices hold non-owning references to a particular mesh object (`include/cfd/field/field1d/field1d.hpp:135`, `include/cfd/fv_matrix/fv_matrix1d.hpp:17`). Moving that object does not rebind those references: they continue to refer to the moved-from object while it lives and dangle when it dies. The stated contract therefore requires the original mesh to outlive its dependents and remain stationary. A repair to move construction is a separate future decision; it would not by itself rebind existing references.

### Owner design note — for later review

The desired conservative scalar balance retains the minus sign inside the diffusive flux density and places advection and diffusion under one divergence:

$$
\frac{\partial (\rho\phi)}{\partial t}
+ \nabla\cdot\bigl(\rho\vec{u}\phi + (-\Gamma\nabla\phi)\bigr)
= S_\phi.
$$

The registry names $\vec{J}_f=-\gamma_f\vec{g}_f$ the physical diffusive flux density; its oriented integrated transfer is $Q_f$, distinct from $\vec{J}_f$. This note selects no combined operator, common scheme or implementation change. Advection and diffusion remain distinct responsibilities below.

### General transport coverage

Proposed owners are conceptual and require approval. Inputs and results describe intended responsibilities where no implementation exists.

| Responsibility | Current owner and evidence | Status | Proposed owner | Inputs → result |
|---|---|---|---|---|
| Time state and old fields | `include/cfd/time/time.hpp:1`; field has no old-time API | Placeholder / absent | time and field history | clock, fields → time and prior values |
| Transient discretization | `fvm/fvm1d/ddt1d.hpp:1` and matching source only | Placeholder | fvm transient operator and temporal scheme | current/old values, density, time step, volumes → coefficients/RHS |
| Face mass flux | No provider in inspected tree | Absent | model/flow context | density, velocity, oriented areas → signed integrated mass transfer |
| Transported-value reconstruction | `arithmetic_mean` exists; `upwind` files blank (`include/cfd/schemes/interpolation/arithmetic_mean.hpp:32`) | Partial | interpolation scheme | cell values, face geometry and signed mass flux → face value |
| Conservative advection | `fvm/fvm1d/div1d.hpp:1` is only a guard | Placeholder | advection operator with selected reconstruction | face mass transfer, reconstructed value → paired contributions |
| Generic divergence | `fvc/fvc1d/div1d.hpp:1` is only a guard | Placeholder | explicit face-balance operator | oriented integrated face transfers, connectivity → cell result |
| Diffusivity interpolation | `harmonic_mean` called by `Laplacian` (`src/finite_volume/fvm/fvm1d/laplacian1d.cpp:67`) | Supported in 1D | shared interpolation scheme | cell diffusivities and distances → face diffusivity |
| Face-normal gradient | `central_difference` computes centre-line directional derivative, not a general normal gradient (`include/cfd/schemes/gradient/central_difference.hpp:5`); not called by Laplacian | Partial | gradient scheme | cell values and geometry → appropriate face derivative |
| Diffusive flux and conductance | `internal_conductance` computes scalar conductance; `Laplacian` and `tests/test_laplacian1d.cpp:1` consume it | Partial | diffusion scheme, private helper as appropriate | diffusivity, geometry, gradient/unknowns → flux density or integrated transfer/conductance |
| Laplacian assembly | `fvm::Laplacian` returns `void` and accumulates internal matrix entries (`src/finite_volume/fvm/fvm1d/laplacian1d.cpp:47`) | Supported in 1D | fvm diffusion operator | diffusivity, mesh, equation → internal coefficients |
| Explicit source | `Source1D::Apply` validates then multiplies by cell volume and adds RHS (`src/finite_volume/fvm/fvm1d/source1d.cpp:69`) | Supported for a constant density | source assembly | source density, volumes → RHS |
| Linearized source | No diagonal-producing source API found | Absent | source assembly | linearization coefficients, volumes → diagonal and RHS |
| Explicit spatial evaluation | `fvc` grad/div are guard-only headers and include-only sources | Placeholder | fvc operator selecting schemes | fields and geometry → computed field |
| Implicit equation contribution | `Laplacian` and `Source1D::Apply` mutate an existing matrix, return `void` | Partial | fvm operators selecting schemes | fields, model coefficients, mesh, equation → accumulated rows |
| Boundary data and operator treatment | `BoundaryCondition1D::Apply` combines data and diffusion matrix mutation (`include/cfd/boundary/boundary1d/boundary_condition1d.hpp:23`) | Partial | boundary data plus operator-specific closure | boundary values, operator, mesh → face/row contributions |
| Field storage and arithmetic | Cell/face tags and arithmetic are in `field1d.hpp:33` and `field1d_operators.hpp:11`; they do not discretize space | Supported in 1D | field | mesh entities and values → stored values / elementwise result |
| Equation and algebra | `FvMatrix1D` owns `TridiagonalMatrix` and exposes it (`include/cfd/fv_matrix/fv_matrix1d.hpp:17`); TDMA solves it | Supported in 1D | fv equation; generic algebra backend | term contributions → rows → solution array |
| Geometric versus algebraic vectors | `Vector1D` is a geometric value (`include/cfd/math/vector/vector1d.hpp:6`); TDMA uses `std::vector<double>` (`src/linear_algebra/solvers/tdma_solver.cpp:49`) | Partial | vector geometry and linear algebra separately | coordinates/components versus unknown arrays |
| Equation solver, coupling, I/O | solver, PIMPLE and writer files are skeletons; rod controls solve and output itself | Placeholder | equation workflow, coupling and I/O separately | equation and controls → solution; results → output |

The abbreviated paths in the table start at `include/cfd/finite_volume/` where prefixed `fvc/` or `fvm/`, and at `include/cfd/field/field1d/` for the two field basenames.

The source is explicit because its prescribed density is independent of the unknown; `Apply` still mutates the equation RHS. It is not an `fvc` field evaluation. `FvMatrix1D` allocates one row per cell and `Laplacian` passes the cell IDs directly as row and column indices (`src/fv_matrix/fv_matrix1d.cpp:7`, `src/finite_volume/fvm/fvm1d/laplacian1d.cpp:83`). `Add_OffDiagonal` accepts only indices differing by one (`src/fv_matrix/fv_matrix1d.cpp:96`), relying on the 1D mesh's sequential adjacency (`include/cfd/mesh/mesh1d/fv_mesh1d.hpp:85`). Thus the implicit cell-ID-to-row identity and adjacency are properties of this 1D adapter, not general face connectivity. Mesh IDs, structured coordinates, storage offsets, unknown DOFs and matrix rows remain distinct concepts even when represented by the same integer here.

### Dimension and topology

| Classification | Evidence and consequence |
|---|---|
| Dimension-independent today | Scalar `harmonic_mean` and `arithmetic_mean` operate on supplied values and distances; `TridiagonalMatrix` and TDMA are algebraic, though their tridiagonal structure is not a general multidimensional discretization (`src/schemes/interpolation/harmonic_mean.cpp:10`, `src/linear_algebra/solvers/tdma_solver.cpp:18`). |
| Potentially reusable after isolating assumptions | Face assembly's owner/neighbour pairing is reusable, but `Laplacian` enumerates internal faces by endpoint numbering and assumes scalar, orthogonal geometry (`src/finite_volume/fvm/fvm1d/laplacian1d.cpp:58`). Field storage and source concepts are reusable once the hard-coded `FvMesh1D` reference and row mapping are isolated (`include/cfd/field/field1d/field1d.hpp:135`). Boundary data can be separated from the present diffusion closure. |
| Inherently 1D implementations | `Cell_Face_Indices` returns two faces and uses 1D offsets; endpoint boundaries, scalar surface vectors and `e_ON` use the x direction (`src/mesh/mesh1d/fv_mesh1d.cpp:157`, `:192`, `include/cfd/mesh/mesh1d/fv_mesh1d.hpp:133`). `FvMatrix1D::Add_OffDiagonal` routes only adjacent rows (`src/fv_matrix/fv_matrix1d.cpp:96`). These are legitimate 1D implementation constraints, not generic connectivity rules. |

Generic balances must traverse incident faces $f\in\mathcal F(c)$ or assemble a face into its incident cells using owner, optional neighbour and a consistent orientation. A boundary has no internal neighbour. A centre-line direction is not automatically a geometric normal. Mesh IDs, logical coordinates, storage offsets, degrees of freedom and matrix rows are distinct until a mapping establishes equality. The 2D/3D domain value classes do not imply a multidimensional mesh or operator implementation.

## Proposals and decisions pending approval

Everything in this section is a proposal, not a change or approved policy. OpenFOAM is a conceptual reference for separating operations, schemes and equation assembly, not a dependency or required directory pattern.

### Placement and target boundaries

| Area | Recommendation and rationale |
|---|---|
| `finite_volume/{fvc,fvm}` | Keep explicit evaluation and implicit contributions recognizable; separate a term's operator from the numerical scheme and coefficient model. |
| `schemes` | Keep reusable interpolation and gradient algorithms shared; select them from operators rather than duplicating them per term. |
| `fv_matrix`, `linear_algebra` | Retain equation semantics separate from algebra storage and linear solves; reconsider exposing a particular storage type as the only equation interface when another dimension is designed. |
| `boundary` | Retain boundary data in a boundary module; reconsider diffusion-specific `Apply` coupling when additional operators need different boundary treatment. |
| `transport_model` | Reserve the conceptual role of providing physical properties, with no implied existing implementation. |
| `math/vector` | Retain geometric value types separately from algebraic unknown arrays. |
| `time` | Reserve time state and field history independently from temporal discretization. |
| `solvers`, `io` | Equation workflows and coupling algorithms are distinct from algebraic solvers; writers are separate from both. The rod is currently the workflow. |

Conceptual module boundaries do not require build targets. Keep one library until independently optional dependencies, distribution, or a real build isolation need justifies another target. A directory alone is insufficient reason.

### Operator organization alternatives

| Option | Future upwind advection and second diffusion scheme | Tradeoff |
|---|---|---|
| Explicit/implicit first | A future operator could use existing placeholder paths `include/cfd/finite_volume/fvm/fvm1d/div1d.hpp` and `src/finite_volume/fvm/fvm1d/div1d.cpp`, selecting the currently blank `include/cfd/schemes/interpolation/upwind.hpp` and `src/schemes/interpolation/upwind.cpp`. A second diffusion scheme could use [proposed only] `include/cfd/schemes/diffusion/alternative_diffusion.hpp` and `src/schemes/diffusion/alternative_diffusion.cpp`. | Preserves current caller vocabulary and lowest public-path change; term discovery crosses `fvc` and `fvm`. |
| Transport term first | [Proposed only] `include/cfd/finite_volume/advection/fvm_div1d.hpp` and `src/finite_volume/advection/fvm_div1d.cpp` could select the same upwind files; [proposed only] `include/cfd/finite_volume/diffusion/fvm_laplacian1d.hpp` and `src/finite_volume/diffusion/fvm_laplacian1d.cpp` could select the same second diffusion scheme paths above. | Groups term behavior, but moves today's public paths and still needs an explicit/implicit distinction. |

Recommend explicit/implicit first for the next review because existing callers already include `fvm` and only diffusion and source have implementations. Share scheme implementations rather than copying them between operators. Dimension directories are useful at mesh-specific implementations, but need not appear at every abstraction level; introduce shared interfaces only when actual 1D and future consumers establish their requirements.

### Provisional layout

All paths in this sketch are **proposed**, even where their spelling matches an existing location. It illustrates responsibilities, not a migration or a claim that an implementation exists.

```text
include/cfd/                         src/
  geometry/                            geometry/
  mesh/mesh1d/                         mesh/mesh1d/
  field/field1d/                       field/field1d/
  math/vector/                         [header-only values where suitable]
  finite_volume/fvc/                   finite_volume/fvc/
    [proposed] grad, div, ddt            [proposed] explicit evaluations
  finite_volume/fvm/                   finite_volume/fvm/
    [proposed] ddt, div, laplacian, source
                                         fvm1d/internal_conductance1d.hpp (private)
  schemes/{interpolation,gradient}/    schemes/{interpolation,gradient}/
    [proposed] upwind, second diffusion scheme (shared, once each)
  boundary/                            boundary/
  fv_matrix/                           fv_matrix/
  linear_algebra/                      linear_algebra/
  [proposed] time/, transport_model/, solvers/, io/ when implemented
```

### Candidate dispositions

These are recommendations for review, not approved changes. No move or split is justified by current consumers alone, so no destination is selected. A future public-header move requires a compatibility decision and review of installed paths, consumers and documentation. A private move would still affect direct test includes.

| Priority and disposition | Current files and reason | Affected consumers, build and documentation | Risk / condition |
|---|---|---|---|
| 1. **Keep** | `include/cfd/finite_volume/fvm/fvm1d/laplacian1d.hpp` and `src/finite_volume/fvm/fvm1d/laplacian1d.cpp`: the current operator already matches existing `fvm` callers. | Example includes it at `examples/steady_heat_conduction_rod1d/steady_heat_conduction_rod1d.cpp:6`; `tests/test_laplacian1d.cpp:5` also includes it. Source is listed and header installed by `CMakeLists.txt:32` and `:116`. | A later term-first move breaks public includes; reconsider only if owner selects that organization and compatibility is specified. |
| 2. **Defer** | `include/cfd/boundary/boundary1d/boundary_condition1d.hpp` and `src/boundary/boundary1d/boundary_condition1d.cpp`, and the three derived header/source pairs in the inventory: data and diffusion updates are currently combined. | The example, `tests/test_laplacian1d.cpp` and `tests/test_mesh/test_mesh1d/test_uniform_mesh1d/test_uniform_mesh1d.cpp` use the API; `CMakeLists.txt:19` lists sources and `:116` installs headers. Update affected component guides if an approved change occurs. | Separating data and closures would require a decision on retaining `Apply` and numerical compatibility; defer until an additional operator provides concrete needs. |
| 3. **Keep** | `src/finite_volume/fvm/fvm1d/internal_conductance1d.hpp` remains a private 1D helper beside its library consumer. | Included by `src/finite_volume/fvm/fvm1d/laplacian1d.cpp` and directly by `tests/test_laplacian1d.cpp:1`; not installed by `CMakeLists.txt:116` and no separate source-list entry. | A private relocation breaks the test's relative include; reconsider if another real library consumer requires sharing. |
| 4. **Install-policy change** | Consider excluding unimplemented public placeholders such as `include/cfd/finite_volume/fvm/fvm1d/div1d.hpp`, `include/cfd/schemes/interpolation/upwind.hpp`, and `include/cfd/io/vtk_writer.hpp` from installation without moving or deleting them. | `CMakeLists.txt:116` currently copies the include tree; unknown downstream includes and documentation may rely on the paths. Their sources are listed separately at `CMakeLists.txt:31`, `:66`, and `:48`; an install-only policy need not alter this list. | Installed API and build configuration change; owner approval and compatibility review required. These headers do not implement the operations suggested by their names. |
| 5. **Defer** | `include/cfd/fv_matrix/fv_matrix1d.hpp` and `src/fv_matrix/fv_matrix1d.cpp`: retain the current identity row mapping and tridiagonal storage for the 1D adapter. | `Laplacian`, boundaries, example and checks use this interface; header is installed and source listed at `CMakeLists.txt:36`, `:116`. | A general equation/storage separation needs concrete multidimensional requirements and a compatibility decision for `Matrix()` and existing row APIs. |

The smallest reservation mechanism is a short architecture description of intended roles, with actual headers and sources added when an interface or implementation exists. Existing `.gitkeep` markers need no purpose boilerplate. This is a proposal, not an instruction to remove them now.

### Owner decisions before Phase 2

This audit's proposed follow-up is not the advection milestone in the owner-provided strategy above; it does not schedule a migration.

1. Keep the explicit/implicit-first organization or group by transport term?
2. Should boundary data and diffusion-specific equation contributions become separate responsibilities, and what compatibility must existing `Apply` callers retain?
3. What equation-to-algebra interface and cell-to-row mapping should later dimensions use while preserving 1D callers?
4. Should unimplemented public placeholders remain installable, and what public-path compatibility policy applies?
5. Which, if any, candidate changes are authorized for Phase 2, including build configuration or numerical behavior?

**Confirmed issues:** the omitted moved-to face-area storage, direct test dependency on a private helper, and install rule covering placeholders follow from the cited source and rules. **Future design choices:** operator grouping, boundary separation and equation/storage mapping require owner input above. **Deferred investigations:** exact external consumers, actual install/export behavior and numerical/runtime behavior remain unknown without external and dynamic verification. No in-scope file or range remains uninspected. Symlinks were not followed and none were found in inspected trees. Directory intent is inferred from names and markers where no implementation says more. Recheck inventory, paths, symbol relationships, installed files, target links, direct private-helper consumers, move semantics and the numerical trace after structural or behavioral changes. The supplied project pitfalls are advisory; current sources and build rules are the evidence for this snapshot.

## File inventory

Each row accounts for one logical pair or one standalone file. In pair paths, `H:` means `include/cfd/` plus the path and `S:` means `src/` plus the path; both physical paths are recoverable. `H` and `S` statuses and purpose assessments are separate. **I** means in the public include tree and covered by the directory install rule; it does not assert a successful install or usable API. **C** means the source is listed in `cfd_toolkit`; it does not assert a successful compilation. All library sources listed are unconditional; the example and checks are conditional. `private` means outside the public include/install tree. No source is inferred for a standalone header. `adequate` means an existing class/function description establishes the file role; `missing` concerns a file-purpose description, not a demand to edit it now. All purpose sentences are proposals in this report only. For skeleton pairs, inferred future roles are uncertain; a proposed header sentence describes the potential contract and its paired source sentence describes a possible implementation, not existing functionality.

| Path(s) | Content status | Current responsibility / main symbols | Visibility and build or install evidence | Purpose comment | Proposed action |
|---|---|---|---|---|---|
| H `boundary/boundary1d/boundary_condition1d.hpp`; S `boundary/boundary1d/boundary_condition1d.cpp` | H genuine abstract interface; S substantive | `BoundaryCondition1D`, shared preparation | H I; S C | H adequate; S missing | Proposed S: “Validate and prepare boundary geometry and diffusion inputs.” |
| H `boundary/boundary1d/dirichlet_boundary1d.hpp`; S `boundary/boundary1d/dirichlet_boundary1d.cpp` | H interface; S substantive | Fixed-value diffusion boundary | H I; S C | H adequate; S missing | Proposed S: “Add prescribed-value diffusion contributions to the owner row.” |
| H `boundary/boundary1d/neumann_boundary1d.hpp`; S `boundary/boundary1d/neumann_boundary1d.cpp` | H interface; S substantive | Normal/coordinate gradient boundary | H I; S C | H adequate; S missing | Proposed S: “Convert gradient conventions and add prescribed-gradient diffusion to the RHS.” |
| H `boundary/boundary1d/robin_boundary1d.hpp`; S `boundary/boundary1d/robin_boundary1d.cpp` | H interface; S substantive | First-order transfer boundary | H I; S C | H adequate; S missing | Proposed S: “Add first-order transfer boundary coefficients and ambient-value source.” |
| H `boundary/types.hpp` | Header-only implementation | Boundary enums and `to_string` | H I | missing | Proposed: “Define boundary kinds, endpoint sides and gradient conventions.” |
| H `field/field1d/README.md` | Blank | No current content | H I under directory install | missing | Proposed: “Describe the 1D field module and its supported value locations.” Intent inferred. |
| H `field/field1d/field1d.hpp`; S `field/field1d/field1d.cpp` | H genuine template interface; S substantive explicit instantiations | `Field1D`, four cell/face scalar/vector aliases | H I; S C | H adequate; S missing | Proposed S: “Implement and instantiate mesh-bound 1D field storage and access.” |
| H `field/field1d/field1d_operators.hpp` | Header-only implementation | Field arithmetic | H I | adequate | Retain. |
| H `finite_volume/fvc/fvc1d/div1d.hpp`; S `finite_volume/fvc/fvc1d/div1d.cpp` | H guard skeleton; S include-only skeleton | No operator defined | H I; S C | H missing; S missing | Proposed H: “Declare explicit 1D face divergence evaluation.” S: “Evaluate explicit 1D face divergence.” Intent uncertain. |
| H `finite_volume/fvc/fvc1d/grad1d.hpp`; S `finite_volume/fvc/fvc1d/grad1d.cpp` | H guard skeleton; S include-only skeleton | No operator defined | H I; S C | H missing; S missing | Proposed H: “Declare explicit 1D gradient evaluation.” S: “Evaluate an explicit 1D gradient.” Intent uncertain. |
| H `finite_volume/fvm/fvm1d/ddt1d.hpp`; S `finite_volume/fvm/fvm1d/ddt1d.cpp` | H guard skeleton; S include-only skeleton | No transient operator | H I; S C | H missing; S missing | Proposed H: “Declare a 1D transient equation contribution.” S: “Assemble a 1D transient contribution.” Intent uncertain. |
| H `finite_volume/fvm/fvm1d/div1d.hpp`; S `finite_volume/fvm/fvm1d/div1d.cpp` | H guard skeleton; S include-only skeleton | No divergence or advection operator | H I; S C | H missing; S missing | Proposed H: “Declare an implicit 1D divergence contribution.” S: “Assemble an implicit 1D divergence contribution.” Intent uncertain. |
| H `finite_volume/fvm/fvm1d/laplacian1d.hpp`; S `finite_volume/fvm/fvm1d/laplacian1d.cpp` | H interface; S substantive | Internal diffusion `Laplacian` | H I; S C | H adequate; S missing | Proposed S: “Assemble paired internal-face diffusion coefficients into the 1D equation.” |
| H `finite_volume/fvm/fvm1d/source1d.hpp`; S `finite_volume/fvm/fvm1d/source1d.cpp` | H interface; S substantive | Constant volume source | H I; S C | H adequate; S missing | Proposed S: “Validate and add constant volume-weighted source contributions to the RHS.” |
| S `finite_volume/fvm/fvm1d/internal_conductance1d.hpp` | Header-only implementation | `detail::internal_conductance` | Private; included by compiled Laplacian and directly by test | missing | Proposed: “Compute the scalar internal-face diffusion conductance.” Reconsider private location. |
| H `fv_matrix/fv_matrix1d.hpp`; S `fv_matrix/fv_matrix1d.cpp` | H interface; S substantive | Mesh-bound finite-volume equation | H I; S C | H adequate; S missing | Proposed S: “Accumulate 1D equation contributions into tridiagonal rows.” |
| H `fv_matrix/fv_matrix2d.hpp`; S `fv_matrix/fv_matrix2d.cpp` | H guard skeleton; S include-only skeleton | No 2D equation | H I; S C | H missing; S missing | Proposed H: “Declare a 2D finite-volume equation.” S: “Implement 2D equation storage and assembly.” Intent uncertain. |
| H `fv_matrix/fv_matrix3d.hpp`; S `fv_matrix/fv_matrix3d.cpp` | H guard skeleton; S include-only skeleton | No 3D equation | H I; S C | H missing; S missing | Proposed H: “Declare a 3D finite-volume equation.” S: “Implement 3D equation storage and assembly.” Intent uncertain. |
| H `geometry/domain/domain1d.hpp`; S `geometry/domain/domain1d.cpp` | H interface with inline methods; S substantive | Validated interval `Domain1D` | H I; S C | H adequate; S missing | Proposed S: “Validate and manipulate one-dimensional domain bounds.” |
| H `geometry/domain/domain2d.hpp`; S `geometry/domain/domain2d.cpp` | H interface with inline methods; S substantive | Rectangular `Domain2D` | H I; S C | H adequate; S missing | Proposed S: “Construct and update rectangular domains from interval components.” |
| H `geometry/domain/domain3d.hpp`; S `geometry/domain/domain3d.cpp` | H interface with inline methods; S substantive | Cuboid `Domain3D` | H I; S C | H adequate; S missing | Proposed S: “Construct and update cuboid domains from interval components.” |
| H `io/gnuplot_writer.hpp`; S `io/gnuplot_writer.cpp` | H guard skeleton; S include-only skeleton | No writer | H I; S C | H missing; S missing | Proposed H: “Declare Gnuplot result output.” S: “Write results for Gnuplot.” Intent uncertain. |
| H `io/time_directory_writer.hpp`; S `io/time_directory_writer.cpp` | H guard skeleton; S include-only skeleton | No writer | H I; S C | H missing; S missing | Proposed H: “Declare time-directory result output.” S: “Write results into time directories.” Intent uncertain. |
| H `io/vtk_writer.hpp`; S `io/vtk_writer.cpp` | H guard skeleton; S include-only skeleton | No writer | H I; S C | H missing; S missing | Proposed H: “Declare VTK result output.” S: “Write results in a VTK format.” Intent uncertain. |
| H `linear_algebra/matrix/sparse_matrix.hpp`; S `linear_algebra/matrix/sparse_matrix.cpp` | H guard skeleton; S include-only skeleton | No sparse matrix | H I; S C | H missing; S missing | Proposed H: “Declare a sparse algebraic matrix.” S: “Implement sparse matrix storage.” Intent uncertain. |
| H `linear_algebra/matrix/tridiagonal_matrix.hpp`; S `linear_algebra/matrix/tridiagonal_matrix.cpp` | H interface; S substantive | Coefficients and RHS | H I; S C | H adequate; S missing | Proposed S: “Store and manipulate tridiagonal coefficients and source entries.” |
| H `linear_algebra/solvers/conjugate_gradient.hpp`; S `linear_algebra/solvers/conjugate_gradient.cpp` | H guard skeleton; S include-only skeleton | No solver | H I; S C | H missing; S missing | Proposed H: “Declare a conjugate-gradient linear solver.” S: “Solve suitable algebraic systems by conjugate gradients.” Intent uncertain. |
| H `linear_algebra/solvers/gauss_seidel_solver.hpp`; S `linear_algebra/solvers/gauss_seidel_solver.cpp` | H guard skeleton; S include-only skeleton | No solver | H I; S C | H missing; S missing | Proposed H: “Declare a Gauss–Seidel linear solver.” S: “Solve algebraic systems by Gauss–Seidel iteration.” Intent uncertain. |
| H `linear_algebra/solvers/linear_solver.hpp` | Guard skeleton | No abstract interface or implementation | H I; no source referenced | missing | Proposed: “Define a linear-solver interface.” Intent uncertain. |
| H `linear_algebra/solvers/tdma_solver.hpp`; S `linear_algebra/solvers/tdma_solver.cpp` | H interface; S substantive | Direct `TDMASolver` | H I; S C | H missing; S missing | Proposed H: “Declare direct tridiagonal solution operations.” S: “Solve tridiagonal systems by elimination and back substitution.” |
| H `linear_algebra/vector.hpp`; S `linear_algebra/vector.cpp` | H guard skeleton; S include-only skeleton | No algebraic vector type | H I; S C | H missing; S missing | Proposed H: “Declare an algebraic vector.” S: “Implement algebraic vector storage and operations.” Intent uncertain. |
| H `mesh/grading_type.hpp` | Header-only implementation | `GradingType` | H I | adequate | Retain. |
| H `mesh/mesh1d/fv_mesh1d.hpp`; S `mesh/mesh1d/fv_mesh1d.cpp` | H interface with inline topology; S substantive | 1D mesh, geometry, connectivity | H I; S C | H adequate; S missing | Proposed S: “Construct and access 1D mesh geometry and orientations.” |
| H `mesh/mesh1d/grading1d.hpp`; S `mesh/mesh1d/grading1d.cpp` | H interface; S substantive | Face generation by ratio or width | H I; S C | H adequate; S missing | Proposed S: “Generate validated 1D face coordinates from grading specifications.” |
| H `schemes/gradient/central_difference.hpp`; S `schemes/gradient/central_difference.cpp` | H interface; S substantive | Two-point centre-line derivative | H I; S C | H adequate; S missing | Proposed S: “Compute a checked two-point centre-line derivative.” |
| H `schemes/interpolation/arithmetic_mean.hpp`; S `schemes/interpolation/arithmetic_mean.cpp` | H interface; S substantive | Distance-weighted interpolation | H I; S C | H adequate; S missing | Proposed S: “Compute a checked distance-weighted arithmetic face value.” |
| H `schemes/interpolation/harmonic_mean.hpp`; S `schemes/interpolation/harmonic_mean.cpp` | H interface; S substantive | Distance-weighted harmonic diffusivity | H I; S C | H adequate; S missing | Proposed S: “Compute checked distance-weighted harmonic diffusivity.” |
| H `schemes/interpolation/upwind.hpp`; S `schemes/interpolation/upwind.cpp` | H blank; S blank | No interpolation scheme | H I; S C | H missing; S missing | Proposed H: “Declare upwind face-value selection.” S: “Select a face value using the oriented transport flux.” Intent inferred. |
| H `solvers/solvers1d/advection_diffusion_solver1d.hpp`; S `solvers/solvers1d/advection_diffusion_solver1d.cpp` | H guard skeleton; S include-only skeleton | No equation solver | H I; S C | H missing; S missing | Proposed H: “Declare a 1D advection–diffusion workflow.” S: “Coordinate a 1D advection–diffusion solve.” Intent uncertain. |
| H `solvers/solvers1d/laplace_solver1d.hpp`; S `solvers/solvers1d/laplace_solver1d.cpp` | H guard skeleton; S include-only skeleton | No equation solver | H I; S C | H missing; S missing | Proposed H: “Declare a 1D Laplace workflow.” S: “Coordinate a 1D Laplace equation solve.” Intent uncertain. |
| H `solvers/solvers1d/pimple_solver1d.hpp`; S `solvers/solvers1d/pimple_solver1d.cpp` | H guard skeleton; S include-only skeleton | No coupling algorithm | H I; S C | H missing; S missing | Proposed H: “Declare a 1D PIMPLE workflow.” S: “Coordinate a 1D PIMPLE coupling workflow.” Intent uncertain. |
| H `time/time.hpp`; S `time/time.cpp` | H guard skeleton; S include-only skeleton | No time management | H I; S C | H missing; S missing | Proposed H: “Declare simulation time state.” S: “Manage simulation time state.” Intent uncertain. |
| H `transport_model/transport_properties.hpp`; S `transport_model/transport_properties.cpp` | H guard skeleton; S include-only skeleton | No property model | H I; S C | H missing; S missing | Proposed H: “Declare transport material properties.” S: “Provide transport material properties.” Intent uncertain. |
| H `math/vector/vector1d.hpp` | Header-only implementation | Geometric `Vector1D` | H I; no source referenced | adequate | Retain. |
| H `math/vector/vector2d.hpp` | Guard skeleton | No 2D vector | H I; no source referenced | missing | Proposed: “Define a two-dimensional geometric vector.” Intent uncertain. |
| H `math/vector/vector3d.hpp` | Guard skeleton | No 3D vector | H I; no source referenced | missing | Proposed: “Define a three-dimensional geometric vector.” Intent uncertain. |

### Directory markers and reconciliation

All markers below are zero-byte, have no purpose comment requirement, and reserve their containing directories; they do not constitute implemented APIs. Each listed marker is accounted for once. Header-tree markers are covered by the install-directory rule; source-tree markers are not compiled or installed by the inspected rules.

| Tree | Exact marker paths relative to its root | Count |
|---|---|---:|
| `include/cfd/` | `field/field2d/.gitkeep`, `field/field3d/.gitkeep`, `finite_volume/fvc/fvc2d/.gitkeep`, `finite_volume/fvc/fvc3d/.gitkeep`, `finite_volume/fvm/fvm2d/.gitkeep`, `finite_volume/fvm/fvm3d/.gitkeep`, `io/.gitkeep`, `linear_algebra/.gitkeep`, `solvers/solvers2d/.gitkeep`, `solvers/solvers3d/.gitkeep` | 10 |
| `src/` | `field/field2d/.gitkeep`, `field/field3d/.gitkeep`, `finite_volume/fvc/fvc2d/.gitkeep`, `finite_volume/fvc/fvc3d/.gitkeep`, `finite_volume/fvm/fvm2d/.gitkeep`, `finite_volume/fvm/fvm3d/.gitkeep`, `io/.gitkeep`, `linear_algebra/.gitkeep`, `solvers/solvers2d/.gitkeep`, `solvers/solvers3d/.gitkeep` | 10 |

The inspected filesystem also contains empty `include/cfd/mesh/mesh2d/`, `include/cfd/mesh/mesh3d/`, `src/mesh/mesh2d/` and `src/mesh/mesh3d/` directories. Their names suggest reservation; without markers, their persistence in version control is not established. Totals: `include/cfd/` 55 files = 45 non-markers + 10 markers; `src/` 48 files = 38 non-markers + 10 markers; combined 103. Counts include the blank README and both blank upwind files. No symlinks were counted.

### Review coverage reconciliation

All byte-nonempty files were read in full, in numbered bounded ranges, through their actual last line; zero-byte files and markers were verified separately. The two upwind files contain only a newline and are counted as fully reviewed byte-nonempty files although their content status is blank.

| Tree | Fully reviewed byte-nonempty files | Verified zero-byte non-markers | Verified zero-byte markers | Incomplete | Total |
|---|---:|---:|---:|---:|---:|
| `include/cfd/` | 44 | 1 | 10 | 0 | 55 |
| `src/` | 38 | 0 | 10 | 0 | 48 |
| Combined | 82 | 1 | 20 | 0 | 103 |

At the time of the original audit, the prior inventory also recorded 103 files and 20 markers; comparison with the physical paths then found no added, missing or renamed paths. That comparison included untracked files found on disk and did not establish a clean repository. The three vector headers have since moved as noted above. No in-scope range remained incomplete in the original audit. No builds, generators or tests were run for this review.
