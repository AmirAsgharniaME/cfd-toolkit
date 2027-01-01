# CFD Project Architecture

## Start here

CFD Toolkit provides a C++20 static library with a working 1D, cell-centred
diffusion assembly and direct tridiagonal solve. Its broader direction is a
conservative face-based scalar transport library. The
[development map](CFD_Development_Map.md) records the active milestone,
decisions and verification evidence. The [project instructions](../AGENTS.md),
[symbol registry](CFD_Symbol_Registry.md), [component guides](FVM1D/) and
[theory chapters](Theory/) give the applicable contracts and context.

This overview describes the live component relationships. Verify declarations,
definitions, consumers and tests for the specific change; an interface, build
rule or documented concept alone does not establish numerical correctness.

## Current architecture

| Component | Current responsibility |
| --- | --- |
| Geometry | `Domain1D` represents a validated interval; `Domain2D` and `Domain3D` compose interval values into rectangular and cuboid domains. |
| Mesh and grading | `FvMesh1D` supplies cell and face geometry, owner/neighbour connectivity and unit cross-sectional areas; grading constructs nonuniform faces. |
| Fields and geometric values | `Field1D` holds cell or face values and references a mesh. Scalar and `Vector1D` field aliases and field arithmetic are provided. `Vector1D` is a spatial value, not a collection of algebraic unknowns. |
| Schemes | Arithmetic and harmonic interpolation and a two-point centre-line derivative are available. `Diffusion` directly uses harmonic interpolation; it does not call the gradient helper. |
| Finite-volume assembly | `fvm::Diffusion` adds internal-face diffusion contributions; `Source1D` adds a constant volumetric source. Boundary objects separately assemble Dirichlet, normal/coordinate Neumann or first-order Robin contributions. |
| Equation and algebra | `FvMatrix1D` associates an equation with a mesh and owns tridiagonal storage; `TDMASolver` solves that algebraic system directly. |
| Consumers | The rod example orchestrates a source-free diffusion solve and console output. Standalone checks exercise selected component contracts and numerical cases. |

The multidimensional domain classes are implemented, but do not imply
multidimensional meshes, fields, operators or solvers. Advection, transient
discretization, time management, property models and general equation workflows
are future concepts, not present implementations.

### Execution path

In [the rod example](../examples/steady_heat_conduction_rod1d/steady_heat_conduction_rod1d.cpp),
a `Domain1D` and a five-cell uniform `FvMesh1D` establish geometry. The example
constructs mesh-bound temperature and uniform diffusivity fields and an
`FvMatrix1D`, assembles internal diffusion, applies two Dirichlet conditions,
solves with TDMA and copies the solution into the field for output. It has no
volumetric source. `Source1D` can independently add such a source to an equation.

The arrows below mean “depends on” or “uses”; the relationships do not prescribe
a mandatory pipeline for every consumer:

```text
FvMesh1D → Domain1D, grading
Field1D → FvMesh1D, Vector1D
FvMatrix1D → FvMesh1D, TridiagonalMatrix
Diffusion → Field1D, FvMesh1D, FvMatrix1D, harmonic_mean
boundary assembly → Field1D, FvMesh1D, FvMatrix1D
TDMASolver → TridiagonalMatrix
```

The diagram summarizes component relationships rather than target linkage.
Diffusion and boundaries read the coefficient field and mesh and mutate
the equation; TDMA reads the algebraic matrix. The example controls the sequence.

### One face at a time

[Diffusion](../src/finite_volume/fvm/fvm1d/diffusion1d.cpp) visits faces with a
neighbour, obtains owner and neighbour from the mesh, and uses distance-weighted
harmonic diffusivity, selecting zero if either cell coefficient is zero.
For an internal face its owner-outward integrated transfer is
$D_f(\phi_O-\phi_N)$, where $D_f=\gamma_f S_f e_{ON}/d_{ON}$ for the
current 1D orientation. The neighbour receives the opposite transfer. This is
the discretization of the physical diffusive flux density
$-\gamma\nabla\phi$; callers do not apply another minus sign.

A physical boundary has an owner and no assumed neighbour.
[Boundary preparation](../src/boundary/boundary1d/boundary_condition1d.cpp)
checks mesh identity and obtains the owner, area, distance and diffusivity.
Dirichlet assembly adds $\gamma_O A_f/d_{OF}$ to the diagonal and that
coefficient times the prescribed value to the right-hand side. Neumann accepts
an outward-normal gradient or converts a coordinate gradient and adds
$\gamma_O A_f g_n$ to the right-hand side. First-order Robin assembly adds
$hA_f$ to the diagonal and $hA_f\phi_\infty$ to the right-hand side.
These are integrated balances; source assembly separately validates all
contributions before adding source density times cell volume.

The centre-line direction, face normal, oriented area, physical flux density
and integrated transfer have distinct meanings. See the
[registry](CFD_Symbol_Registry.md#face-geometry-gradients-and-physical-transfer)
and the current mesh and boundary contracts before generalizing them.

### Dependencies and coupling

[CMake](../CMakeLists.txt) builds one static `cfd_toolkit` library and provides
the `cfd::toolkit` alias. Its explicitly listed sources include all three domain
implementations, the 1D mesh, fields, assembly, boundary, algebra and scheme
implementations. Enabled checks and the example link that library. Installation
rules copy the public include tree and export the namespaced target; neither
installation nor external compatibility is verified by those rules.

The matrix and fields hold references to a particular mesh. Diffusion checks that
the diffusivity field and matrix refer to the same mesh object; boundary
preparation enforces the corresponding identity. `FvMatrix1D` currently maps
cell IDs directly to rows, with off-diagonal entries limited to adjacent rows in
its tridiagonal storage. This is a property of the present 1D adapter, not a
general rule for mesh IDs, degrees of freedom or matrix rows.

### Mesh move and reference lifetime

The [mesh declaration](../include/cfd/mesh/mesh1d/fv_mesh1d.hpp) specifies that
move construction preserves the destination face count and all face areas.
[The implementation](../src/mesh/mesh1d/fv_mesh1d.cpp) transfers all four
geometry vectors. It promises no source face-area storage state or capacity;
the moved-from counts are zero and extent queries throw. Assignment is deleted.
The [uniform-mesh check](../tests/test_mesh/test_mesh1d/test_uniform_mesh1d/test_uniform_mesh1d.cpp)
records each area of a standalone three-cell unit-area mesh and checks the
destination count and every area after move construction. The recorded focused
regression and its limits are in the [development map](CFD_Development_Map.md).

Moving a mesh does not rebind references held by existing fields or matrices.
A mesh with live dependent fields or matrices must remain alive and stationary.

### Dimension and topology

The present mesh uses two faces per cell, ordered 1D endpoints, scalar oriented
areas and unit cross-section. Its internal owner-to-neighbour direction follows
increasing coordinate; that direction is not a general geometric normal.
Arithmetic and harmonic interpolation operate on supplied scalar values and
distances; tridiagonal storage and TDMA are algebraic, but tridiagonal adjacency
does not define general multidimensional connectivity.

Generic finite-volume work starts with incident faces and mesh connectivity.
A shared internal transfer contributes opposite signs to the two outward
balances; a boundary receives its own treatment. Do not infer adjacency,
orientation or boundary status from numbering, storage offsets or row order.

## Proposals and decisions pending approval

The [roadmap](CFD_Development_Map.md#development-roadmap) describes future
physical capabilities and their verification goals. A steady 1D source case is
the preferred next verification problem, subject to owner review, checkpoint
commit and separate implementation approval.

For later design, the current boundary objects combine data with
diffusion-specific assembly; another operator may justify separating data from
its treatment. A different mesh or algebra backend may require an explicit
cell-to-row mapping and a different equation interface. Temporal state and
field history, signed face transport, interpolation and equation workflows also
need concrete requirements. These are questions for future work, not selected
APIs, layouts or authorized changes. Introduce abstractions when actual
consumers justify them, preserve established contracts and review compatibility
before changing public interfaces or build configuration.

## Component evidence

- [Domain declarations](../include/cfd/geometry/domain/) and
  [implementations](../src/geometry/domain/) define the 1D, 2D and 3D domains.
- [Mesh declarations](../include/cfd/mesh/mesh1d/) and
  [implementations](../src/mesh/mesh1d/) define 1D connectivity and grading.
- [Fields](../include/cfd/field/field1d/field1d.hpp),
  [matrix](../include/cfd/fv_matrix/fv_matrix1d.hpp),
  [diffusion](../include/cfd/finite_volume/fvm/fvm1d/diffusion1d.hpp),
  [source](../include/cfd/finite_volume/fvm/fvm1d/source1d.hpp) and
  [boundary declarations](../include/cfd/boundary/boundary1d/) expose the
  current assembly contracts.
- [Diffusion checks](../tests/test_diffusion1d.cpp), the
  [mesh checks](../tests/test_mesh/test_mesh1d/) and
  [build definitions](../CMakeLists.txt) identify current consumers and targets.
  Their existence does not by itself establish a passing run.
