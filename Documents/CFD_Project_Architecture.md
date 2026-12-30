# CFD Project Architecture

**Audit status: PARTIAL** — inspected 2026-12-31. This is a static working-tree snapshot of `include/cfd/` and `src/`, with selected build rules, examples and tests as evidence. Revision `2c531facc98162a5f355b5536cbe12cf00147481` identifies HEAD, not necessarily the contents inspected. The scoped status check reported no changes in the inspected paths before this document was created; it does not establish that the whole repository is clean. This report is not an approved architecture policy. No build or test was run, and static inspection does not establish compilation, numerical correctness, runtime behavior or downstream compatibility. Some long source-file output was truncated during inspection, so complete content review is not established; candidate move destinations are conceptual rather than concrete paths.

## Start here

The implemented path assembles steady, cell-centred 1D negative diffusion divergence with prescribed boundary contributions and solves a tridiagonal system. A constant volume source is separately available. The longer-term design target is general transport, finishing 1D before extending the face-based approach across dimensions without duplicating an entire solver stack.

| Module | Present role |
|---|---|
| `geometry`, `mesh` | Validated domains, 1D face geometry, connectivity and grading. |
| `field`, `vector` | Mesh-bound cell and face values and a 1D geometric vector. |
| `schemes`, `finite_volume/fvm`, `boundary` | Scalar interpolation helpers, internal diffusion and source assembly, separate boundary contributions. `fvc`, transient and advection files are placeholders. |
| `fv_matrix`, `linear_algebra` | Mesh-associated 1D equation and tridiagonal storage, direct TDMA solve. |
| `solvers`, `transport_model`, `time`, `io` | Reserved names only; the example supplies its own orchestration, property and console output. |

The rod path is `Domain1D → FvMesh1D → VolScalarField1D + FvMatrix1D → fvm::Laplacian → DirichletBoundary1D::Apply → TDMASolver::solve → field and console` (`examples/steady_heat_conduction_rod1d/steady_heat_conduction_rod1d.cpp:16`). Read first, in order:

1. `examples/steady_heat_conduction_rod1d/steady_heat_conduction_rod1d.cpp:16`.
2. `include/cfd/mesh/mesh1d/fv_mesh1d.hpp:25` and `src/mesh/mesh1d/fv_mesh1d.cpp:53`.
3. `include/cfd/field/field1d/field1d.hpp:38`.
4. `src/finite_volume/fvm/fvm1d/laplacian1d.cpp:47` and `src/boundary/boundary1d/dirichlet_boundary1d.cpp:23`.
5. `include/cfd/fv_matrix/fv_matrix1d.hpp:10` and `src/linear_algebra/solvers/tdma_solver.cpp:49`.

The [symbol registry](CFD_Symbol_Registry.md) governs notation, especially [face geometry and transfer](CFD_Symbol_Registry.md#face-geometry-gradients-and-physical-transfer). The [documentation rules](CFD_Documentation_Rules.md) and [repository instructions](../AGENTS.md) govern project work. This document is an architecture audit, not a replacement for the component guides.

## Summary of findings

The face loop uses owner and neighbour connectivity and creates paired internal coefficients, but assumes 1D endpoint face numbering. The tridiagonal adapter also requires adjacent row numbers. `harmonic_mean` is selected directly by `Laplacian`; the standalone gradient helper is not used there. Boundary objects currently mix boundary data and diffusion-specific assembly. The private conductance helper is directly included by a test. Public install rules copy placeholders as well as implemented headers. The move constructor omits face-area storage, and the comments explicitly describe that behavior (`src/mesh/mesh1d/fv_mesh1d.cpp:120`, `include/cfd/mesh/mesh1d/fv_mesh1d.hpp:52`); review it separately before relying on a moved mesh. Current `CMakeLists.txt:17` does not list the absent 2D/3D mesh sources mentioned in the project instructions; inspected test call sites use the current domain names. These observations do not establish that configuration or compilation succeeds.

## Contents

- [Current architecture](#current-architecture)
- [Proposals and decisions pending approval](#proposals-and-decisions-pending-approval)
- [File inventory](#file-inventory)

## Current architecture

### Execution path

The rod constructs `Domain1D(0, 1)` and a five-cell `FvMesh1D`; the mesh creates uniform face coordinates, midpoint centres, cell widths as volumes, and unit face areas (`examples/steady_heat_conduction_rod1d/steady_heat_conduction_rod1d.cpp:18`, `src/mesh/mesh1d/fv_mesh1d.cpp:53`). The domain validates finite, increasing bounds (`src/geometry/domain/domain1d.cpp:24`). The graded constructor instead calls `grading::Make_Faces_With_Local_Ratio` (`src/mesh/mesh1d/fv_mesh1d.cpp:110`).

`Field1D` owns values but references the same stationary mesh; the rod creates temperature and a uniform diffusivity field directly (`include/cfd/field/field1d/field1d.hpp:38`, `src/field/field1d/field1d.cpp:13`, example:22, example:41). There is no material-model call. `FvMatrix1D(mesh)` constructs one tridiagonal row per cell (`src/fv_matrix/fv_matrix1d.cpp:7`). The example constructs two prescribed-value boundary objects, calls `Laplacian`, then applies both (`examples/steady_heat_conduction_rod1d/steady_heat_conduction_rod1d.cpp:47`). It does not call `Source1D`; that class separately adds constant density times cell volume to the RHS after validating all rows (`src/finite_volume/fvm/fvm1d/source1d.cpp:15`, `:69`).

The example passes `matrix.Matrix()` to the by-value `TDMASolver::solve` overload, copies its returned `std::vector<double>` into the temperature field, and prints results and matrix with iostreams (`examples/steady_heat_conduction_rod1d/steady_heat_conduction_rod1d.cpp:65`). The other overload mutates the matrix via forward elimination and back substitution; the pivot check rejects magnitudes below `1e-14` (`src/linear_algebra/solvers/tdma_solver.cpp:10`, `:49`, `:68`). There is no iterative convergence check in this direct solve. The I/O and equation-solver placeholders are bypassed. `tests/test_laplacian1d.cpp:56` contains an analytical linear-profile comparison and boundary checks, but these were not executed.

### One face at a time

For an internal face $f$, `Laplacian` loops from face 1 to the face before the final boundary, gets $O(f)$ and $N(f)$ from the mesh, and requests `d_OF`, `d_NF`, `d_ON`, `Sf_Owner` and `e_ON` (`src/finite_volume/fvm/fvm1d/laplacian1d.cpp:55`). `harmonic_mean` supplies distance-weighted $\gamma_f$ unless either cell coefficient is zero, when the operator selects zero (`:67`; `src/schemes/interpolation/harmonic_mean.cpp:10`). `internal_conductance` computes $D_f=\gamma_f(S_f e_{ON})/d_{ON}$ (`src/finite_volume/fvm/fvm1d/internal_conductance1d.hpp:6`). The positive and negative coefficients enter explicitly in `Laplacian`: owner row gets $+D_f$ on its diagonal and $-D_f$ at the neighbour column, neighbour row gets the corresponding reversed pair (`src/finite_volume/fvm/fvm1d/laplacian1d.cpp:83`). Thus the owner-outward transfer is $D_f(\phi_O-\phi_N)$ and its neighbour-outward counterpart is its negative. The code does not store a separate flux field. `FvMatrix1D::Add_OffDiagonal` routes row/column pairs to tridiagonal storage (`src/fv_matrix/fv_matrix1d.cpp:96`).

At a physical boundary there is only an owner. `Prepare_Assembly` selects the start or final face, checks the mesh identity and obtains owner, area, distance and owner diffusivity (`src/boundary/boundary1d/boundary_condition1d.cpp:28`). For a prescribed value, `DirichletBoundary1D::Apply` adds $D_b=\gamma_O A_f/d_{OF}$ to the owner diagonal and $D_b\phi_b$ to the RHS (`src/boundary/boundary1d/dirichlet_boundary1d.cpp:23`). `NeumannBoundary1D` converts a coordinate derivative to the outward normal convention and adds $\gamma_O A_f g_n$ to the RHS; `RobinBoundary1D` adds $hA_f$ to the diagonal and $hA_f\phi_\infty$ to the RHS using its first-order owner-value closure (`src/boundary/boundary1d/neumann_boundary1d.cpp:12`, `:82`; `src/boundary/boundary1d/robin_boundary1d.cpp:34`). Boundary application is separate from the internal loop. The matrix stores integrated balances, not residuals divided by cell volume; only the explicit source multiplies by volume.

The minus sign in the physical flux density $\mathbf J=-\Gamma\nabla\phi$ produces $D_f(\phi_O-\phi_N)$ in the owner-outward balance. The stored negative off-diagonal follows from placing that transfer on the equation's left. Moving an equivalent term across the equality changes its algebraic sign and does not alone establish a numerical error. $\mathbf J$ is a vector flux density; $Q_f\simeq\mathbf J_f\cdot\mathbf S_f$ is a signed area-integrated transfer ([registry](CFD_Symbol_Registry.md#face-geometry-gradients-and-physical-transfer)).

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

### Owner design note — for later review

The desired conservative scalar balance retains the minus sign inside the diffusive flux density and places advection and diffusion under one divergence:

$$
\frac{\partial (\rho\phi)}{\partial t}
+ \nabla\cdot\bigl(\rho\mathbf{u}\phi + (-\Gamma\nabla\phi)\bigr)
= S_\phi.
$$

The registry names $\mathbf J_f=-\gamma_f\mathbf g_f$ the physical diffusive flux density; its oriented integrated transfer is $Q_f$, distinct from $\mathbf J_f$. This note selects no combined operator, common scheme or implementation change. Advection and diffusion remain distinct responsibilities below.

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
| Geometric versus algebraic vectors | `Vector1D` is a geometric value (`include/cfd/vector/vector1d.hpp:6`); TDMA uses `std::vector<double>` (`src/linear_algebra/solvers/tdma_solver.cpp:49`) | Partial | vector geometry and linear algebra separately | coordinates/components versus unknown arrays |
| Equation solver, coupling, I/O | solver, PIMPLE and writer files are skeletons; rod controls solve and output itself | Placeholder | equation workflow, coupling and I/O separately | equation and controls → solution; results → output |

The abbreviated paths in the table start at `include/cfd/finite_volume/` where prefixed `fvc/` or `fvm/`, and at `include/cfd/field/field1d/` for the two field basenames.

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
| `vector` | Retain geometric value types separately from algebraic unknown arrays. |
| `time` | Reserve time state and field history independently from temporal discretization. |
| `solvers`, `io` | Equation workflows and coupling algorithms are distinct from algebraic solvers; writers are separate from both. The rod is currently the workflow. |

Conceptual module boundaries do not require build targets. Keep one library until independently optional dependencies, distribution, or a real build isolation need justifies another target. A directory alone is insufficient reason.

### Operator organization alternatives

| Option | Future upwind advection and second diffusion scheme | Tradeoff |
|---|---|---|
| Explicit/implicit first | `finite_volume/fvm/.../div` selects `schemes/interpolation/upwind`; a diffusion operator selects a second shared scheme under `schemes`. Explicit counterparts live under `fvc`. | Preserves current caller vocabulary and lowest public-path change; term discovery crosses `fvc` and `fvm`. |
| Transport term first | `finite_volume/advection/` contains explicit and implicit operations selecting the same shared upwind scheme; `finite_volume/diffusion/` contains both forms selecting its schemes. | Groups term behavior, but moves today's public paths and still needs an explicit/implicit distinction. |

Recommend explicit/implicit first for the next review because existing callers already include `fvm` and only diffusion and source have implementations. Share scheme implementations rather than copying them between operators. Dimension directories are useful at mesh-specific implementations, but need not appear at every abstraction level; introduce shared interfaces only when actual 1D and future consumers establish their requirements.

### Provisional layout

All paths in this sketch are **proposed**, even where their spelling matches an existing location. It illustrates responsibilities, not a migration or a claim that an implementation exists.

```text
include/cfd/                         src/
  geometry/                            geometry/
  mesh/mesh1d/                         mesh/mesh1d/
  field/field1d/                       field/field1d/
  vector/                              [header-only values where suitable]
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

### Candidate moves

These are review candidates only. No files have been moved. Every public-header move breaks existing include paths unless a compatibility policy is approved; CMake installs the entire include tree, so installation/export and external consumers must be considered even when repository searches find none.

| Priority and current → candidate | Reason | Affected includes, build/install, consumers and documentation | Risk |
|---|---|---|---|
| 1. `include/cfd/boundary/boundary1d/{dirichlet,neumann,robin}_boundary1d.hpp` and matching sources → [proposed] boundary-data and diffusion-closure locations | Separate values from operator treatment when another operator exists. | Public include breaks; update example, `tests/test_laplacian1d.cpp`, uniform-mesh check, CMake source list, installed headers and guides. | High: API and numerical behavior require owner approval. |
| 2. `src/finite_volume/fvm/fvm1d/internal_conductance1d.hpp` → [proposed] private diffusion-scheme detail location | Place shared conductance only where real consumers justify it. | Private include in Laplacian and direct relative include in `tests/test_laplacian1d.cpp:1`; no public installation today; source packaging/docs may need updates. | Medium: test couples to private layout; numerical behavior must remain reviewed. |
| 3. `include/cfd/finite_volume/fvm/fvm1d/laplacian1d.hpp` and matching source → [proposed] term-grouped diffusion only if that alternative wins | Improve term grouping if chosen. | Public include breaks in example and tests; update CMake, installed tree and guides. | High, with no demonstrated current benefit. |
| 4. Guard-only/blank installed placeholder headers → [proposed] remove from installed API until implemented, reserving future locations with documented concepts rather than dummy files | Avoid implying working API. | Include/install behavior and explicit `.cpp` source list change; unknown external includes and docs need review. | Public compatibility/build configuration change; approval required. |

The smallest reservation mechanism is a short architecture description of intended roles, with actual headers and sources added when an interface or implementation exists. Existing `.gitkeep` markers need no purpose boilerplate. This is a proposal, not an instruction to remove them now.

### Owner decisions before Phase 2

1. Keep the explicit/implicit-first organization or group by transport term?
2. Should boundary data and diffusion-specific equation contributions become separate responsibilities, and what compatibility must existing `Apply` callers retain?
3. What equation-to-algebra interface and cell-to-row mapping should later dimensions use while preserving 1D callers?
4. Should unimplemented public placeholders remain installable, and what public-path compatibility policy applies?
5. Which, if any, candidate changes are authorized for Phase 2, including build configuration or numerical behavior?

All in-scope regular files were enumerated, but output truncation prevented complete review of some long file contents. Symlinks were not followed and none were found in inspected trees. Exact downstream consumers and successful install/export behavior are unknown. Directory intent is inferred from names and markers where no implementation says more. Recheck inventory, paths, symbol relationships, installed files, target links, direct private-helper consumers, move semantics and the numerical trace after structural or behavioral changes. The supplied project pitfalls are advisory; current sources and build rules are the evidence for this snapshot.

## File inventory

Each row accounts for one logical pair or one standalone file. In pair paths, `H:` means `include/cfd/` plus the path and `S:` means `src/` plus the path; both physical paths are recoverable. `H` and `S` statuses and purpose assessments are separate. **I** means in the public include tree and covered by the directory install rule; it does not assert a successful install or usable API. **C** means the source is listed in `cfd_toolkit`; it does not assert a successful compilation. All library sources listed are unconditional; the example and checks are conditional. `private` means outside the public include/install tree. No source is inferred for a standalone header. `adequate` means an existing class/function description establishes the file role; `missing` concerns a file-purpose description, not a demand to edit it now. For substantive `.cpp` files with missing purpose, the proposed sentence is: “Implement the corresponding declared component.” This common sentence is a proposal for each such source, not an existing comment. For skeleton pairs, proposed purposes below describe uncertain future roles inferred from their names.

| Path(s) | Content status | Current responsibility / main symbols | Visibility and build or install evidence | Purpose comment | Proposed action |
|---|---|---|---|---|---|
| H `boundary/boundary1d/boundary_condition1d.hpp`; S `boundary/boundary1d/boundary_condition1d.cpp` | H genuine abstract interface; S substantive | `BoundaryCondition1D`, shared preparation | H I; S C | H adequate; S missing | Retain; S sentence above. |
| H `boundary/boundary1d/dirichlet_boundary1d.hpp`; S `boundary/boundary1d/dirichlet_boundary1d.cpp` | H interface; S substantive | Fixed-value diffusion boundary | H I; S C | H adequate; S missing | Reconsider data/assembly split; S sentence above. |
| H `boundary/boundary1d/neumann_boundary1d.hpp`; S `boundary/boundary1d/neumann_boundary1d.cpp` | H interface; S substantive | Normal/coordinate gradient boundary | H I; S C | H adequate; S missing | Reconsider data/assembly split; S sentence above. |
| H `boundary/boundary1d/robin_boundary1d.hpp`; S `boundary/boundary1d/robin_boundary1d.cpp` | H interface; S substantive | First-order transfer boundary | H I; S C | H adequate; S missing | Reconsider data/assembly split; S sentence above. |
| H `boundary/types.hpp` | Header-only implementation | Boundary enums and `to_string` | H I | missing | Proposed: “Define boundary kinds, endpoint sides and gradient conventions.” |
| H `field/field1d/README.md` | Blank | No current content | H I under directory install | missing | Proposed: “Describe the 1D field module and its supported value locations.” Intent inferred. |
| H `field/field1d/field1d.hpp`; S `field/field1d/field1d.cpp` | H genuine template interface; S substantive explicit instantiations | `Field1D`, four cell/face scalar/vector aliases | H I; S C | H adequate; S missing | Retain; S sentence above. |
| H `field/field1d/field1d_operators.hpp` | Header-only implementation | Field arithmetic | H I | adequate | Retain. |
| H `finite_volume/fvc/fvc1d/div1d.hpp`; S `finite_volume/fvc/fvc1d/div1d.cpp` | H guard skeleton; S include-only skeleton | No operator defined | H I; S C | H missing; S missing | Proposed: “Evaluate a face divergence explicitly.” Intent uncertain. |
| H `finite_volume/fvc/fvc1d/grad1d.hpp`; S `finite_volume/fvc/fvc1d/grad1d.cpp` | H guard skeleton; S include-only skeleton | No operator defined | H I; S C | H missing; S missing | Proposed: “Evaluate a field gradient explicitly.” Intent uncertain. |
| H `finite_volume/fvm/fvm1d/ddt1d.hpp`; S `finite_volume/fvm/fvm1d/ddt1d.cpp` | H guard skeleton; S include-only skeleton | No transient operator | H I; S C | H missing; S missing | Proposed: “Assemble a transient equation contribution.” Intent uncertain. |
| H `finite_volume/fvm/fvm1d/div1d.hpp`; S `finite_volume/fvm/fvm1d/div1d.cpp` | H guard skeleton; S include-only skeleton | No divergence or advection operator | H I; S C | H missing; S missing | Proposed: “Assemble an implicit divergence contribution.” Intent uncertain. |
| H `finite_volume/fvm/fvm1d/laplacian1d.hpp`; S `finite_volume/fvm/fvm1d/laplacian1d.cpp` | H interface; S substantive | Internal diffusion `Laplacian` | H I; S C | H adequate; S missing | Retain pending operator choice; S sentence above. |
| H `finite_volume/fvm/fvm1d/source1d.hpp`; S `finite_volume/fvm/fvm1d/source1d.cpp` | H interface; S substantive | Constant volume source | H I; S C | H adequate; S missing | Retain; S sentence above. |
| S `finite_volume/fvm/fvm1d/internal_conductance1d.hpp` | Header-only implementation | `detail::internal_conductance` | Private; included by compiled Laplacian and directly by test | missing | Proposed: “Compute the scalar internal-face diffusion conductance.” Reconsider private location. |
| H `fv_matrix/fv_matrix1d.hpp`; S `fv_matrix/fv_matrix1d.cpp` | H interface; S substantive | Mesh-bound finite-volume equation | H I; S C | H adequate; S missing | Retain; review algebra boundary; S sentence above. |
| H `fv_matrix/fv_matrix2d.hpp`; S `fv_matrix/fv_matrix2d.cpp` | H guard skeleton; S include-only skeleton | No 2D equation | H I; S C | H missing; S missing | Proposed: “Represent a 2D finite-volume equation.” Intent uncertain. |
| H `fv_matrix/fv_matrix3d.hpp`; S `fv_matrix/fv_matrix3d.cpp` | H guard skeleton; S include-only skeleton | No 3D equation | H I; S C | H missing; S missing | Proposed: “Represent a 3D finite-volume equation.” Intent uncertain. |
| H `geometry/domain/domain1d.hpp`; S `geometry/domain/domain1d.cpp` | H interface with inline methods; S substantive | Validated interval `Domain1D` | H I; S C | H adequate; S missing | Retain; S sentence above. |
| H `geometry/domain/domain2d.hpp`; S `geometry/domain/domain2d.cpp` | H interface with inline methods; S substantive | Rectangular `Domain2D` | H I; S C | H adequate; S missing | Retain; S sentence above. |
| H `geometry/domain/domain3d.hpp`; S `geometry/domain/domain3d.cpp` | H interface with inline methods; S substantive | Cuboid `Domain3D` | H I; S C | H adequate; S missing | Retain; S sentence above. |
| H `io/gnuplot_writer.hpp`; S `io/gnuplot_writer.cpp` | H guard skeleton; S include-only skeleton | No writer | H I; S C | H missing; S missing | Proposed: “Write results for Gnuplot.” Intent uncertain. |
| H `io/time_directory_writer.hpp`; S `io/time_directory_writer.cpp` | H guard skeleton; S include-only skeleton | No writer | H I; S C | H missing; S missing | Proposed: “Write results into time directories.” Intent uncertain. |
| H `io/vtk_writer.hpp`; S `io/vtk_writer.cpp` | H guard skeleton; S include-only skeleton | No writer | H I; S C | H missing; S missing | Proposed: “Write results in a VTK format.” Intent uncertain. |
| H `linear_algebra/matrix/sparse_matrix.hpp`; S `linear_algebra/matrix/sparse_matrix.cpp` | H guard skeleton; S include-only skeleton | No sparse matrix | H I; S C | H missing; S missing | Proposed: “Store a sparse algebraic matrix.” Intent uncertain. |
| H `linear_algebra/matrix/tridiagonal_matrix.hpp`; S `linear_algebra/matrix/tridiagonal_matrix.cpp` | H interface; S substantive | Coefficients and RHS | H I; S C | H adequate; S missing | Retain; S sentence above. |
| H `linear_algebra/solvers/conjugate_gradient.hpp`; S `linear_algebra/solvers/conjugate_gradient.cpp` | H guard skeleton; S include-only skeleton | No solver | H I; S C | H missing; S missing | Proposed: “Solve a suitable algebraic system by conjugate gradients.” Intent uncertain. |
| H `linear_algebra/solvers/gauss_seidel_solver.hpp`; S `linear_algebra/solvers/gauss_seidel_solver.cpp` | H guard skeleton; S include-only skeleton | No solver | H I; S C | H missing; S missing | Proposed: “Solve an algebraic system by Gauss–Seidel iteration.” Intent uncertain. |
| H `linear_algebra/solvers/linear_solver.hpp` | Guard skeleton | No abstract interface or implementation | H I; no source referenced | missing | Proposed: “Define a linear-solver interface.” Intent uncertain. |
| H `linear_algebra/solvers/tdma_solver.hpp`; S `linear_algebra/solvers/tdma_solver.cpp` | H interface; S substantive | Direct `TDMASolver` | H I; S C | H missing; S missing | Proposed H: “Solve tridiagonal systems by direct elimination.” S sentence above. |
| H `linear_algebra/vector.hpp`; S `linear_algebra/vector.cpp` | H guard skeleton; S include-only skeleton | No algebraic vector type | H I; S C | H missing; S missing | Proposed: “Provide algebraic vector storage and operations.” Intent uncertain. |
| H `mesh/grading_type.hpp` | Header-only implementation | `GradingType` | H I | adequate | Retain. |
| H `mesh/mesh1d/fv_mesh1d.hpp`; S `mesh/mesh1d/fv_mesh1d.cpp` | H interface with inline topology; S substantive | 1D mesh, geometry, connectivity | H I; S C | H adequate; S missing | Retain; separately review move defect; S sentence above. |
| H `mesh/mesh1d/grading1d.hpp`; S `mesh/mesh1d/grading1d.cpp` | H interface; S substantive | Face generation by ratio or width | H I; S C | H adequate; S missing | Retain; S sentence above. |
| H `schemes/gradient/central_difference.hpp`; S `schemes/gradient/central_difference.cpp` | H interface; S substantive | Two-point centre-line derivative | H I; S C | H adequate; S missing | Retain; S sentence above. |
| H `schemes/interpolation/arithmetic_mean.hpp`; S `schemes/interpolation/arithmetic_mean.cpp` | H interface; S substantive | Distance-weighted interpolation | H I; S C | H adequate; S missing | Retain; S sentence above. |
| H `schemes/interpolation/harmonic_mean.hpp`; S `schemes/interpolation/harmonic_mean.cpp` | H interface; S substantive | Distance-weighted harmonic diffusivity | H I; S C | H adequate; S missing | Retain; S sentence above. |
| H `schemes/interpolation/upwind.hpp`; S `schemes/interpolation/upwind.cpp` | H blank; S blank | No interpolation scheme | H I; S C | H missing; S missing | Proposed: “Select a face value using the oriented transport flux.” Intent inferred. |
| H `solvers/solvers1d/advection_diffusion_solver1d.hpp`; S `solvers/solvers1d/advection_diffusion_solver1d.cpp` | H guard skeleton; S include-only skeleton | No equation solver | H I; S C | H missing; S missing | Proposed: “Coordinate a 1D advection–diffusion solve.” Intent uncertain. |
| H `solvers/solvers1d/laplace_solver1d.hpp`; S `solvers/solvers1d/laplace_solver1d.cpp` | H guard skeleton; S include-only skeleton | No equation solver | H I; S C | H missing; S missing | Proposed: “Coordinate a 1D Laplace equation solve.” Intent uncertain. |
| H `solvers/solvers1d/pimple_solver1d.hpp`; S `solvers/solvers1d/pimple_solver1d.cpp` | H guard skeleton; S include-only skeleton | No coupling algorithm | H I; S C | H missing; S missing | Proposed: “Coordinate a 1D PIMPLE coupling workflow.” Intent uncertain. |
| H `time/time.hpp`; S `time/time.cpp` | H guard skeleton; S include-only skeleton | No time management | H I; S C | H missing; S missing | Proposed: “Manage simulation time state.” Intent uncertain. |
| H `transport_model/transport_properties.hpp`; S `transport_model/transport_properties.cpp` | H guard skeleton; S include-only skeleton | No property model | H I; S C | H missing; S missing | Proposed: “Provide transport material properties.” Intent uncertain. |
| H `vector/vector1d.hpp` | Header-only implementation | Geometric `Vector1D` | H I; no source referenced | adequate | Retain. |
| H `vector/vector2d.hpp` | Guard skeleton | No 2D vector | H I; no source referenced | missing | Proposed: “Define a two-dimensional geometric vector.” Intent uncertain. |
| H `vector/vector3d.hpp` | Guard skeleton | No 3D vector | H I; no source referenced | missing | Proposed: “Define a three-dimensional geometric vector.” Intent uncertain. |

### Directory markers and reconciliation

All markers below are zero-byte, have no purpose comment requirement, and reserve their containing directories; they do not constitute implemented APIs. Each listed marker is accounted for once. Header-tree markers are covered by the install-directory rule; source-tree markers are not compiled or installed by the inspected rules.

| Tree | Exact marker paths relative to its root | Count |
|---|---|---:|
| `include/cfd/` | `field/field2d/.gitkeep`, `field/field3d/.gitkeep`, `finite_volume/fvc/fvc2d/.gitkeep`, `finite_volume/fvc/fvc3d/.gitkeep`, `finite_volume/fvm/fvm2d/.gitkeep`, `finite_volume/fvm/fvm3d/.gitkeep`, `io/.gitkeep`, `linear_algebra/.gitkeep`, `solvers/solvers2d/.gitkeep`, `solvers/solvers3d/.gitkeep` | 10 |
| `src/` | `field/field2d/.gitkeep`, `field/field3d/.gitkeep`, `finite_volume/fvc/fvc2d/.gitkeep`, `finite_volume/fvc/fvc3d/.gitkeep`, `finite_volume/fvm/fvm2d/.gitkeep`, `finite_volume/fvm/fvm3d/.gitkeep`, `io/.gitkeep`, `linear_algebra/.gitkeep`, `solvers/solvers2d/.gitkeep`, `solvers/solvers3d/.gitkeep` | 10 |

The inspected filesystem also contains empty `include/cfd/mesh/mesh2d/`, `include/cfd/mesh/mesh3d/`, `src/mesh/mesh2d/` and `src/mesh/mesh3d/` directories. Their names suggest reservation; without markers, their persistence in version control is not established. Totals: `include/cfd/` 55 files = 45 non-markers + 10 markers; `src/` 48 files = 38 non-markers + 10 markers; combined 103. Counts include the blank README and both blank upwind files. No symlinks were counted.
