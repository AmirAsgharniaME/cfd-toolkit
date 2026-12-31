# Purpose

Build a C++20 static library for computational fluid dynamics research.
Use the implemented 1D finite-volume operators to assemble steady diffusion and heat-conduction systems.

# Standing directives

- Follow the instructions in this file.
- Ask the maintainer before deviating from these instructions.
- Never edit this file during ordinary repository work.
- Seek human confirmation before changing public interfaces, central abstractions, build configuration, or numerical behavior.

# Private archive — no agent access

The repository's `Temp/` directory and its entire subtree are private and outside the scope of every agent task. Never enter, list, inspect, read, search, index, compare, quote or use anything there, including instructions, rules, drafts or templates. Never create, edit, rename, move, copy, delete, format, stage or otherwise change the directory or its contents.

Exclude the subtree before traversal, including for file discovery, Git operations, audits, link checks, builds, tests, cleanup and delegated tasks. Do not follow links or aliases into it. Filtering output after access is not an exclusion. Use only tools and paths that respect this boundary. If exclusion cannot be ensured, skip the operation and explain the limitation. Never inspect the archive to verify compliance.

The active Theory Guide consists of chapter files under `Documents/Theory/`. The former standalone `Theory_Guide.md` is retired. Do not look for it, request it, recreate it, restore it or use it as a source. Its absence is not an error.

# Face-based finite volumes — mandatory for all future CFD work

Start from control-volume faces and mesh connectivity. This rule MUST guide designs, plans, derivations, proposed APIs, C++ identifiers and implementations, comments, Doxygen, diagrams, examples, tests, reviews, and answers to the maintainer, even when notation is not requested. Future instruction-file updates MUST retain it unless the maintainer explicitly changes it. Existing directional code is not a template for new generic operators.

- **Consult the registry first.** The [symbol registry](Documents/CFD_Symbol_Registry.md) is the single source of truth for symbols; follow the [documentation rules](Documents/CFD_Documentation_Rules.md) for presentation. Use `c` for a mesh cell, `f` for a face, `N_c` and `N_f` for counts, and `p` for pressure, not a cell index. Do not revert to a generic central `P` surrounded by directional neighbours. Verify C++ names in source; mathematical notation does not imply an API.
- **Use connectivity.** Express a balance for cell `c` over incident faces `f ∈ ℱ(c)`. For an internal face, identify owner `O(f)` and neighbour `N(f)` from the mesh; the opposite cell is the other incident cell, whether the current cell is owner or neighbour. For an ordinary physical boundary face, use the owner and boundary treatment; never assume a second cell. Either a cell loop over incident faces or a face loop assembling into cells is valid; neither loop order nor storage layout is mandated.
- **Use orientation, not position.** With an owner-outward reference, the same conservative integrated internal-face transfer contributes with opposite signs to the two outward balances; reverse the transfer for the neighbour's balance, not the physical field. Use verified mesh orientation and boundary conventions and distinguish flux density from integrated face transfer. Owner and neighbour do not imply a fixed coordinate side, smaller index, upstream, or downstream; select upwind from the signed transport flux relative to the chosen orientation.
- Distinguish centre-line direction, geometric normal, oriented area, full gradient, directional derivative, physical flux density and signed integrated transfer; verify orientation and area factors before accepting a formula.
- **Do not introduce compass-based topology.** Generic work MUST NOT use East/West/North/South/Top/Bottom stencils, `E/W/N/S` neighbour labels, `aE/aW`, `eastCell`, `westFace`, or disguised `leftCell/rightCell` assumptions. Prefer roles such as `cell`, `face`, `owner`, `neighbour`, `face_flux`, and `boundary_face` as appropriate to the C++ naming convention. Translate directional shorthand into physical face roles without mechanically mapping east to neighbour or west to owner; ask when the physical side or sign is ambiguous.
- **Keep geometry and indexing separate.** Preserve genuine coordinate directions, named patches, exact API names, quotations, and verified 1D lower/upper endpoint conventions. Confine structured offsets to explicitly structured mesh or layout work. Logical `(i,j)`, illustrative `A[j][i]`, and compact `i`-fastest offset `j * Nx + i` do not establish connectivity. MUST NOT infer adjacency, orientation, or boundary status from `cell ± 1`, `cell ± Nx`, or numbering order. Mesh cell numbers, storage offsets, degrees of freedom, and matrix rows are distinct unless a mapping is established. Do not imply a 2D implementation exists.
- **Review before finishing.** Check new work for hidden directional assumptions: would generic reasoning survive cell renumbering with connectivity updated, handle a boundary without reading a missing neighbour, and, where applicable, cancel shared internal-face contributions? Correct new violations within scope; flag legacy conflicts with paths instead of silently changing existing APIs, numerical behavior, or unrelated files.

# Layout

- Use `include/` for public headers.
- Use `include/cfd/math/vector/` for spatial vector value headers; keep algebraic vector storage under `linear_algebra/`.
- Use `src/` for library implementations.
- Use `tests/` for standalone check programs.
- Use `examples/` for the steady rod demonstration.
- Use `cmake/` for package configuration input.
- Use `Documents/` for component guides, the [concept map](Documents/CONCEPT_MAP.md), the [theory chapters](Documents/Theory/), the [project architecture](Documents/CFD_Project_Architecture.md), and the [development map](Documents/CFD_Development_Map.md).

# Build

- Configure from the repository root with CMake 3.20 or newer and a C++20 compiler.
- Use a build directory outside the source tree for disposable checks.

```sh
cmake -S . -B /tmp/cfd-toolkit-build
cmake --build /tmp/cfd-toolkit-build
```

- Set `BUILD_TESTS` to `OFF` at configure time to omit the standalone check executables.
- Set `BUILD_EXAMPLES` to `OFF` at configure time to omit the example executable.
- Both options default to `ON`.
- Run the standalone checks directly after a successful build.

```sh
printf '\n' | /tmp/cfd-toolkit-build/bin/test_domain1d
printf '\n' | /tmp/cfd-toolkit-build/bin/test_uniform_mesh1d
/tmp/cfd-toolkit-build/bin/test_non_uniform_mesh1d
/tmp/cfd-toolkit-build/bin/test_grading1d
printf '\n' | /tmp/cfd-toolkit-build/bin/test_field1d
/tmp/cfd-toolkit-build/bin/test_laplacian1d
```

- Run the rod example after a successful build.

```sh
printf '\n' | /tmp/cfd-toolkit-build/bin/steady_heat_conduction_rod1d
```

- Add new library implementation files explicitly in `CMakeLists.txt`.
- Keep generated build outputs out of source directories.

# Public API

- Link the exported target `cfd::toolkit`.
- Use the `cfd` namespace and its component namespaces.
- Construct `cfd::geometry::Domain1D` for a 1D interval.
- Construct `cfd::mesh::FvMesh1D` from a domain and cell count.
- Use `cfd::mesh::GradingType` to select a graded mesh profile.
- Use `cfd::field::VolScalarField1D` for cell-centered scalar values.
- Use `cfd::field::SurfaceScalarField1D` for face-centered scalar values.
- Include `<cfd/math/vector/vector1d.hpp>` for the spatial value type `cfd::vector::Vector1D`; the 2D and 3D vector headers are placeholders.
- Use `cfd::field::VolVectorField1D` for cell-centered 1D vectors.
- Use `cfd::field::SurfaceVectorField1D` for face-centered 1D vectors.
- Construct `cfd::fv_matrix::FvMatrix1D` from the mesh.
- Assemble diffusion with `cfd::fvm::Laplacian`.
- Add a constant volumetric source with `cfd::fvm::Source1D`.
- Apply boundary objects separately to the assembled matrix.
- Solve the tridiagonal system with `cfd::linear_algebra::TDMASolver`.
- Keep the mesh alive and stationary while fields or matrices reference it.
- Use the same mesh object for field arithmetic and equation assembly.
- Use `at()` when checked field indexing is required.
- Use `operator[]` only with a valid field index.

# Numerical contract

- Assemble the cell-centered finite-volume form of negative diffusion divergence.
- Use owner and neighbour connectivity for internal faces of the 1D mesh.
- Use face zero for the start boundary and the final face for the end boundary.
- Orient internal surface vectors from owner to neighbour along positive x.
- Orient boundary surface vectors outward from the domain.
- Use cell widths as volumes and unit cross-sectional face areas.
- Use mesh accessors for distances, face areas, and orientations.
- Require finite positive geometry and finite nonnegative diffusivity.
- Use distance-weighted harmonic diffusivity at internal faces.
- Add paired internal-face contributions to owner and neighbour rows.
- Apply boundary contributions after assembling internal diffusion.
- Use `DirichletBoundary1D` for a prescribed boundary value.
- Add the Dirichlet conductance to the diagonal and its value product to the source.
- Use `NeumannBoundary1D` for a prescribed normal or coordinate gradient.
- Convert coordinate gradients using the outward normal before assembly.
- Add the Neumann diffusivity times normal gradient times face area to the source.
- Use `RobinBoundary1D` for a transfer coefficient and ambient value.
- Use the first-order Robin closure that equates the boundary and owner values.
- Add the Robin transfer coefficient times face area to the diagonal.
- Add that diagonal contribution times the ambient value to the source.
- Add source density times cell volume to each source row.
- Validate all source contributions before modifying the matrix.
- Preserve the existing `FvMatrix1D` lower, main, and upper diagonals and source by cell row; its legacy directional API names describe this 1D storage, not generic face topology.
- Use `TDMASolver` for direct forward elimination and back substitution.
- Reject a TDMA pivot with absolute magnitude below `1.0e-14`.
- Do not apply an iterative convergence test to the direct TDMA solve.
- Check a numerical solution against an appropriate analytical solution.
- Check conservation and boundary contributions for numerical changes.
- Use the local ratio as a per-exponent-step growth factor for graded meshes.
- Use `Make_Faces_With_Total_Ratio` for the largest-to-smallest width ratio.
- Use the width-based grading functions for a requested minimum or maximum width.
- Treat relative width differences within `1e-12` of uniform as uniform in width-based grading.
- Reject `BothEnds` for an anchored minimum-width request.

# Tests

- Inspect the standalone programs under `tests/`.
- Build one executable by selecting its CMake target after configuration succeeds.

```sh
cmake --build /tmp/cfd-toolkit-build --target test_grading1d
/tmp/cfd-toolkit-build/bin/test_grading1d
```

- Use `test_domain1d` for interval validation and domain operations.
- Use `test_uniform_mesh1d` for mesh geometry, boundary assembly, diffusion, and TDMA checks.
- Use `test_non_uniform_mesh1d` for nonuniform mesh geometry.
- Use `test_grading1d` for grading profiles and width-based grading.
- Use `test_field1d` for field storage and arithmetic.
- Use `test_laplacian1d` for diffusion assembly checks.
- Supply Enter to the domain, uniform mesh, and field checks when running interactively.
- Run each executable directly; the root build file does not register CTest tests.

# Conventions

- Follow the C++ code naming and organization convention below for new C++ code.
- Preserve existing public names and exception guarantees when changing implementations.
- Preserve finite-value and representability checks in numerical assembly.

## C++ code naming and organization convention

This convention is mandatory for all new C++ code. Preserve existing names and naming conventions when modifying existing code; do not rename existing interfaces solely to conform. Do not mix conventions in the same file or across files for new code.

- **Private member variables:** Use lowercase snake_case with a trailing underscore, such as `cell_center_coords_`, `cell_volumes_`, `face_coords_`, and `face_areas_`. The trailing underscore identifies private state.
- **Public member functions:** Use PascalCase with underscores separating logical word groups, such as `Start_Coord()`, `End_Coord()`, `Cell_Center_Coord(CellId c)`, `Cell_Face_Indices(CellId c)`, `Sf_Owner(FaceId f)`, and `N_Cells()`. Mathematical and count abbreviations may retain their established spelling; use `d_CF(c, f)`, `d_OF(f)`, `d_NF(f)`, and `d_ON(f)` for the corresponding geometric distances in the symbol registry.
- **Internal helper functions:** Use lowercase snake_case and place new internal helpers in anonymous namespaces, for example `make_uniform_faces()`, `build_cell_geometry()`, and `make_faces()`.
- **Public free functions:** In named namespaces, use PascalCase, with underscores where useful for clarity in multi-word operations, such as `Make_Faces_With_Local_Ratio` and `Make_Faces_With_Total_Ratio`.
- **Type aliases and enums:** Use PascalCase, such as `CellId`, `FaceId`, and `GradingType`.
- **Function parameters and local variables:** Use lowercase snake_case, such as `n_cells`, `exponents`, `cell_width`, and `cell_count`. Do not use a trailing underscore for parameters.
- Use `c` for a generic mesh cell index (`CellId c`), `f` for a face index (`FaceId f`), and reserve `p` for pressure in CFD notation. Never use `p` or `P` as a cell index.
- **Constructors:** Match the class name exactly, such as `FvMesh1D(...)`.
- **Header organization:** Declare public methods and class-private members and methods in `.hpp` files. A header may have a corresponding `.cpp` implementation; header-only inline methods may be defined in the header, while non-inline public methods are declared in the header and defined in the `.cpp` file.
- **Comments and documentation:** Preserve existing comment styles and structures. Give new public methods brief descriptive comments or `///` documentation, and comment non-obvious logic in internal helpers.
- Follow `Documents/CFD_Documentation_Rules.md` when writing C++ documentation, and consult `Documents/CFD_Symbol_Registry.md` for shared notation.

# Pitfalls

- A moved mesh omits its face-area storage; transfer that storage in the move constructor before relying on face geometry after a move.

```sh
rg -n -A 8 'FvMesh1D::FvMesh1D\(FvMesh1D&&' src/mesh/mesh1d/fv_mesh1d.cpp
```

- Inspect placeholder operators before relying on them; implement the required operator before using it.

```sh
cat src/finite_volume/fvm/fvm1d/ddt1d.cpp src/finite_volume/fvm/fvm1d/div1d.cpp
```
