# CFD toolkit concept map

This map separates the dimension-independent finite-volume ideas evidenced by the project from their present concrete implementations. Read each arrow as a sentence; the second diagram follows the intended steady diffusion path, which is currently blocked at compilation. General nodes describe roles and contracts, not necessarily existing C++ base classes. Assumption: a general design principle shown here is an extension target, not a promise that every future discretization must use the current 1D implementation.

## Legend

- **Concept**: a general mathematical or architectural role; **`code`**: an existing symbol or file family; **example**: a concrete use.
- Solid arrows express decomposition, specialization, or the main workflow; dashed arrows are cross-links between branches. Every arrow is directed and labeled.
- **[I]** implemented in source; **[P]** partial or limited; **[S]** placeholder; **[B]** inconsistent or build-blocked. Implementation status is based on reading, not a build or test run.
- **General** means a conceptual role or dimension-independent implementation; **1D** identifies a current dimensional instance. General roles are not assumed to have generic interfaces.

## General architecture

```mermaid
flowchart TD
    purpose["Modular CFD research and simulation"] -->|uses| workflow["Finite-volume workflow"]
    workflow -->|begins with| domain["Domain geometry"]
    workflow -->|discretizes geometry with| mesh["Finite-volume mesh"]
    workflow -->|represents sampled quantities with| field["Mesh-associated fields"]
    workflow -->|assembles contributions into| system["Discrete linear system"]
    workflow -->|solves with| solver["Linear solver"]
    workflow -->|adds| boundary["Boundary contributions"]
    workflow -->|can add| source["Volumetric source"]
    mesh -.->|takes geometry from| domain
    field -.->|associates values with| mesh
    system -.->|uses topology and geometry from| mesh
    boundary -.->|modifies| system
    source -.->|modifies| system
    solver -.->|solves| system
    contract["Geometry, ownership, location and error contracts"] -.->|constrains| workflow
    example["Rod example [B]"] -.->|illustrates| workflow
    checks["Standalone checks [B]"] -.->|exercise parts of| workflow
    guides["Documents guides [P]"] -.->|explain| workflow
```

## Current concrete path

```mermaid
flowchart TD
    geom["Domain geometry"] -->|has 1D instance| domain["Domain1D [I]"]
    geom -->|has axis-aligned instances| domains["Domain2D / Domain3D [I]"]
    meshrole["Finite-volume mesh"] -->|has 1D instance| mesh["FvMesh1D [P]"]
    fieldrole["Mesh-associated field"] -->|has 1D instance| field["Field1D and VolScalarField1D [I]"]
    bcrole["Boundary contribution"] -->|has 1D abstraction| bc["BoundaryCondition1D [I]"]
    bc -->|has concrete implementations| bcs["DirichletBoundary1D / NeumannBoundary1D / RobinBoundary1D [I]"]
    sysrole["Discrete linear system"] -->|has 1D instance| matrix["FvMatrix1D [I]"]
    solverrole["Linear solver"] -->|has tridiagonal instance| tdma["TDMASolver::solve [I]"]
    operatorrole["Implicit diffusion assembly"] -->|has 1D instance| lap["cfd::fvm::Laplacian [B]"]
    sourcerole["Volumetric source"] -->|has 1D instance| source["Source1D::Apply [I]"]
    domain -->|supplies bounds to| mesh
    mesh -->|is referenced by| field
    field -->|supplies gamma to| lap
    lap -->|accumulates internal faces into| matrix
    bcs -->|accumulate boundary rows into| matrix
    source -->|adds cell sources to| matrix
    matrix -->|owns| tri["TridiagonalMatrix [I]"]
    tri -->|is solved by| tdma
    tdma -->|returns values copied into| temperature["Rod temperature field [B]"]
    grading["grading::Make_Faces_With_Local_Ratio [I]"] -.->|generates graded faces for| mesh
    harmonic["harmonic_mean [I]"] -.->|interpolates diffusivity for| lap
    bcs -.->|validate gamma and mesh through| bc
    example["steady_heat_conduction_rod1d [B]"] -.->|invokes| lap
```

## Concept clusters and evidence

### Purpose, layers and scope

`README.md` and `CMakeLists.txt` define foundational C++20 CFD infrastructure, a static `cfd_toolkit` library and the exported `cfd::toolkit` target; the root configuration declares no third-party dependencies. The general workflow is a conceptual reading of the implementation and `Documents/CFD/FVM_DIFFUSION_ASSEMBLY.md`, not a dimension-generic framework already provided by the code. Domain, mesh, field, finite-volume assembly, boundary, algebra and solver files are separated under `include/cfd/` and `src/`. The current intended assembled numerical path is 1D steady scalar diffusion, subject to the build blocker below; this is not evidence of a complete CFD solver or working transient, advection, multidimensional or output workflows.

### Geometry and mesh

`include/cfd/geometry/domain/domain1d.hpp` and `src/geometry/domain/domain1d.cpp` implement a finite, strictly increasing interval. `Domain2D` and `Domain3D` compose two or three copied `Domain1D` axis intervals into an axis-aligned rectangle or cuboid (`include/cfd/geometry/domain/domain2d.hpp`, `domain3d.hpp`; corresponding `src/geometry/domain/` files). These are implemented geometry instances, not multidimensional meshes.

`FvMesh1D` is the current mesh instance: it snapshots domain bounds as faces, stores ordered centers and volumes, and rejects invalid or unrepresentable geometry. A cell volume is its length with unit cross-sectional area; each face area is 1. Face 0 and face `N_Cells()` are boundaries; internal owners have lower indices, neighbours higher indices. Internal orientation is owner to neighbour; boundary orientation in `Sf` is outward. `Owner`, `Neighbour`, distances and area supply assembly geometry. `Sf`, `Sf_Owner` and `Sf_Neighbour` are documented for internal faces only but their definitions accept boundary faces too, including a neighbour-oriented result where no neighbour exists. Moreover, the move constructor omits `face_areas_`, so face-area and surface-vector queries on the destination throw for valid faces. See `include/cfd/mesh/mesh1d/fv_mesh1d.hpp` and `src/mesh/mesh1d/fv_mesh1d.cpp`.

Uniform and graded constructors are implemented. The graded constructor forwards its ratio directly to `grading::Make_Faces_With_Local_Ratio` as a per-exponent-step growth factor; `grading::Convert_R_To_r` separately converts a largest-to-smallest width ratio. The constructor's end-cell/start-cell ratio comment and the automatic conversion described in `Documents/Mesh_CPP/Mesh1D/Mesh1D_CPP.md` do not describe the actual call. See `include/cfd/mesh/mesh1d/grading1d.hpp`, `src/mesh/mesh1d/grading1d.cpp` and `Documents/Mesh_CPP/Mesh1D/GRADING1D_MATHEMATICS.md`.

### Fields and lifetime

`Field1D<ValueType, LocationTag>` is a 1D field instance, templated over value and location, not dimension: only `double` and `cfd::vector::Vector1D`, and `CellLocation` and `FaceLocation`, are supported and explicitly instantiated. `VolScalarField1D` is its cell scalar alias. Values are owned in a `std::vector`, with `std::span` views; `operator[]` is unchecked and `at()` checks bounds. Fields hold a mesh reference, reject temporary meshes, and require the identical mesh object for field assignment and arithmetic. `FvMatrix1D` also holds a mesh reference: keep the mesh alive and do not move it while referenced. Mesh assignment is deleted. See `include/cfd/field/field1d/field1d.hpp`, `field1d_operators.hpp`, `src/field/field1d/field1d.cpp` and `include/cfd/fv_matrix/fv_matrix1d.hpp`. The separate `FieldLocation` enum in `include/cfd/field/types.hpp` is not the location-tag parameter of `Field1D`.

### Assembly, boundaries and solve

The rod example constructs `Domain1D`, `FvMesh1D`, temperature and diffusivity `VolScalarField1D` objects and `FvMatrix1D`; it calls `cfd::fvm::Laplacian`, applies two `DirichletBoundary1D` objects, calls `TDMASolver::solve(matrix.Matrix())`, and copies the solution to temperature. The example does not apply a volumetric source. Its intended path is blocked because `src/finite_volume/fvm/fvm1d/laplacian1d.cpp` calls the absent `FvMesh1D::s_f`; the library source itself is therefore build-blocked. See `examples/steady_heat_conduction_rod1d/steady_heat_conduction_rod1d.cpp` and the mesh header.

The Laplacian source validates same-mesh identity and finite nonnegative cell diffusivity; it computes distance-weighted `schemes::interpolation::harmonic_mean` for positive adjacent values, treats a zero coefficient as zero face diffusivity, and accumulates paired internal-face rows. Boundaries are separate. `BoundaryCondition1D` is a 1D abstract interface with virtual `Apply` and shared `Prepare_Assembly` validation. Its three implementations add fixed-value, outward-normal-gradient, and first-order Robin contributions respectively; Robin uses the owner value as the boundary-value closure. `Source1D::Apply` independently adds source density times cell volume to the right-hand side, validating every contribution before mutation. Evidence: `include/cfd/finite_volume/fvm/fvm1d/`, `src/finite_volume/fvm/fvm1d/`, `include/cfd/boundary/boundary1d/`, `src/boundary/boundary1d/` and `Documents/CFD/ROBIN_BOUNDARY_DERIVATION.md`.

`FvMatrix1D` couples a mesh reference to `TridiagonalMatrix`, whose lower, diagonal, upper and source vectors are indexed by cell row. `TDMASolver::solve` performs forward elimination and back substitution, rejecting empty systems and near-zero pivots; its two-argument overload mutates the matrix, while its by-value overload solves a copy. See `include/cfd/fv_matrix/fv_matrix1d.hpp`, `src/fv_matrix/fv_matrix1d.cpp`, `include/cfd/linear_algebra/matrix/tridiagonal_matrix.hpp` and `src/linear_algebra/solvers/tdma_solver.cpp`. Arithmetic and harmonic interpolation and central difference are implemented scalar helpers (`src/schemes/`), but their existence does not implement a general gradient or convection operator.

### Error policy, evidence and change boundaries

The concrete code commonly uses `std::invalid_argument` for invalid inputs, `std::out_of_range` for invalid indices, `std::overflow_error` for unrepresentable contributions, and `std::runtime_error` for near-zero TDMA pivots; other cases also exist, such as `std::length_error` and `std::logic_error` in mesh construction and moved-from queries. These are observed contracts, not a universal exception guarantee. `Source1D::Apply` gives the stronger all-contributions-first guarantee; do not assume it for every assembler.

`CMakeLists.txt` defines five standalone checks and one example, enabled by default, with no CTest registration. The checks under `tests/` cover domains, uniform and nonuniform meshes, grading and fields; the uniform mesh check also contains assembly, boundary, TDMA and analytical linear-row checks. This is evidence of intended checks, not evidence that they pass: the uniform test calls removed `s_f` and `Domain1D::from_start_and_length`, and the domain test also calls `from_start_and_length` and `set_End_Coord`, whereas the current API spells these `From_Start_And_Length` and `Set_End_Coord`. Guides under `Documents/Domain_CPP/`, `Documents/Mesh_CPP/Mesh1D/` and `Documents/CFD/` explain APIs and derivations; source wins on disagreement. Project change boundaries and the need for confirmation before public interfaces, core numerical algorithms, build or stability changes are in `AGENTS.md`; documentation can be updated without making such changes.

## Status at this checkout

| Concept | Scope | Status | Evidence |
|---|---|---|---|
| `Domain1D`, `Domain2D`, `Domain3D` | Dimensional instances | [I] | `include/cfd/geometry/domain/`, `src/geometry/domain/` |
| `FvMesh1D`, grading | 1D | [P] geometry implemented; move and surface-vector contracts inconsistent | `src/mesh/mesh1d/fv_mesh1d.cpp`, `grading1d.cpp`; mesh headers |
| `Field1D`, `Vector1D` | 1D | [I] restricted value and location types | `include/cfd/field/field1d/field1d.hpp`, `src/field/field1d/field1d.cpp`, `include/cfd/vector/vector1d.hpp` |
| `FvMatrix1D`, `TridiagonalMatrix`, `TDMASolver` | 1D system; tridiagonal algebra | [I] | `src/fv_matrix/fv_matrix1d.cpp`, `src/linear_algebra/matrix/tridiagonal_matrix.cpp`, `src/linear_algebra/solvers/tdma_solver.cpp` |
| Boundary conditions and `Source1D` | 1D | [I] implementations; whole-library build blocked elsewhere | `src/boundary/boundary1d/`, `src/finite_volume/fvm/fvm1d/source1d.cpp` |
| `cfd::fvm::Laplacian` and rod example | 1D | [B] removed `s_f` call blocks library build | `src/finite_volume/fvm/fvm1d/laplacian1d.cpp`, `include/cfd/mesh/mesh1d/fv_mesh1d.hpp`, `examples/steady_heat_conduction_rod1d/steady_heat_conduction_rod1d.cpp` |
| `arithmetic_mean`, `harmonic_mean`, `central_difference` | General scalar helpers | [I] | `src/schemes/interpolation/`, `src/schemes/gradient/` |
| `fvm` `ddt` and `div`, `fvc` `grad` and `div`, 1D solver workflows | 1D | [S] headers and sources contain no operator/workflow implementations | `include/cfd/finite_volume/`, `src/finite_volume/`, `include/cfd/solvers/solvers1d/`, `src/solvers/solvers1d/` |
| 2D/3D meshes, matrices and vectors | Multidimensional | [S] placeholder files; no corresponding usable types | `include/cfd/mesh/mesh2d/`, `mesh3d/`, `include/cfd/fv_matrix/fv_matrix2d.hpp`, `fv_matrix3d.hpp`, `include/cfd/vector/vector2d.hpp`, `vector3d.hpp` |
| Sparse algebra, other solvers, writers, time, transport and upwind | General roles | [S] placeholder files | `include/cfd/linear_algebra/`, `include/cfd/io/`, `include/cfd/time/`, `include/cfd/transport_model/`, `include/cfd/schemes/interpolation/upwind.hpp`; corresponding `src/` files |
| Checks and guides | General support; current checks 1D | [P] checks exist but some have stale calls; guides may disagree with code | `CMakeLists.txt`, `tests/`, `Documents/` |

## Open questions and extension points

- How should multidimensional meshes expose cell/face connectivity, true area vectors and volumes, particularly for non-orthogonal geometry? `Domain2D` and `Domain3D` provide bounds only; mesh files are placeholders. Preserve the general conservation and orientation concepts without assuming the 1D scalar `Sf` or a center-to-center direction is a general face normal.
- Should fields, boundary conditions and matrices gain dimension-generic interfaces, or retain dimension-specific classes? Existing field templates parameterize value and location, while `BoundaryCondition1D` and `FvMatrix1D` explicitly name 1D. Preserve explicit location and lifetime/identity contracts when choosing an interface.
- Which multidimensional matrix storage and solver will replace the 1D tridiagonal assumption? Sparse matrix and iterative solver files currently provide no implementation.
- Resolve `s_f` callers and define boundary semantics for `Sf`, `Sf_Owner`, and `Sf_Neighbour`; check whether any new assembly formula already incorporates face area before multiplying by `Face_Area`. Transfer face areas on mesh move, and update stale domain test calls. These are unresolved source findings, not changes made by this map.
- Decide how units and physical boundary conventions should be represented beyond the current unit-cross-section 1D model; the rod example labels length in metres and temperature in kelvin, but the field API does not encode units. Preserve dimensional consistency, source integration and paired internal-face conservation when extending the numerical path.
