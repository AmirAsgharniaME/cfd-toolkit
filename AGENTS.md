# Project scope

This repository builds `cfd_toolkit`, a foundational C++20 static library for modular CFD research and numerical simulation. The implemented finite-volume path centers on 1D diffusion and steady heat conduction; do not assume that every named module is implemented. CMake 3.20 or newer configures the project, and the library exports the `cfd::toolkit` target. The root CMake configuration declares no third-party dependencies.

# Layout and architecture

- Public headers live under `include/cfd/`; corresponding implementations are organized by concern under `src/`. Add new library source files explicitly to `cfd_toolkit` in `CMakeLists.txt`.
- `geometry/domain` holds `Domain1D`, `Domain2D`, and `Domain3D`; `mesh/mesh1d` holds `FvMesh1D` and grading; `field/field1d` holds cell- and face-located fields.
- `finite_volume/fvm/fvm1d` assembles implicit operators; `FvMatrix1D` in `fv_matrix` couples a mesh to a tridiagonal system; `linear_algebra` contains matrix storage and `TDMASolver`. Boundary conditions, interpolation and gradient schemes, and output interfaces have their own directories. `examples/` contains the 1D rod example; `tests/` contains standalone check programs.
- `BoundaryCondition1D` has a virtual destructor and pure virtual `Apply`; `DirichletBoundary1D`, `NeumannBoundary1D`, and `RobinBoundary1D` override it. Follow this interface and its `Prepare_Assembly` validation when extending boundary assembly.
- Several named components are placeholders, including the 1D `ddt` and `div` operators, explicit `fvc` operators, and 1D solver workflows. Inspect their actual implementations before relying on them.
- `Documents/FVM1D/Domain1D/` contains the 1D domain guide and `Documents/FVM1D/Mesh1D/` contains mesh and grading guides. In the current working tree, the numerical derivations formerly under `Documents/CFD/` are present under untracked `Temp/CFD/`; `CONCEPT_MAP.md` still refers to their former paths. The older `Documents/Domain_CPP/` and `Documents/Mesh_CPP/Mesh1D/` guides have been removed. Use the headers and implementations as the API reference.

# Build and verification

From the repository root, with a C++20 compiler and CMake installed:

```sh
cmake -S . -B build
cmake --build build
./build/bin/test_domain1d
./build/bin/test_uniform_mesh1d
./build/bin/test_non_uniform_mesh1d
./build/bin/test_grading1d
./build/bin/test_field1d
./build/bin/steady_heat_conduction_rod1d
```

`BUILD_TESTS` and `BUILD_EXAMPLES` default to `ON` and can be set with CMake's `-D` options. The example, `test_domain1d`, `test_uniform_mesh1d`, and `test_field1d` wait for Enter before exiting. The five checks are standalone executables, not registered CTest tests, and use local check helpers rather than a declared test framework. No project-specific environment variable is declared in the root build configuration. After changes, build the affected targets and run relevant checks; for numerical changes also compare against an appropriate analytical solution and inspect conservation and boundary contributions. The example is a useful 1D diffusion reference. Despite its name, `test_uniform_mesh1d` also checks Laplacian and boundary assembly, a TDMA solution, and a non-uniform boundary row.

The current `Domain1D` interface uses `From_Start_And_Length` and `Set_End_Coord`, but `test_domain1d` and `test_uniform_mesh1d` still call their former names; those test targets need their call sites updated before they can compile.

The current working tree deletes `include/cfd/mesh/mesh3d/uniform_fv_mesh3d.hpp`, but `src/mesh/mesh3d/uniform_fv_mesh3d.cpp` still includes it and is part of `cfd_toolkit`; the library build requires that mismatch to be resolved. The 2D mesh header is also deleted, although its corresponding source is empty.

The `Sf`, `Sf_Owner`, and `Sf_Neighbour` declarations describe internal faces only, while their implementations also accept boundary faces; resolve that contract mismatch before relying on boundary behavior.

The current `FvMesh1D` move constructor does not transfer the new `face_areas_` storage. Consequently, `Face_Area` and the new surface-vector accessors throw for otherwise valid faces on a move-constructed mesh; resolve this before relying on those operations after a move.

# Implementation conventions

- Namespaces generally use `cfd` and lower-case components, class names such as `FvMesh1D` use mixed case, and file names use lower-case underscores. Headers generally use `#pragma once`, `cfd/...` includes, and forward declarations where appropriate.
- Preserve value ownership through standard containers and RAII. `Field1D` stores values in `std::vector` and exposes `std::span` views; `operator[]` is unchecked and `at()` checks bounds. Its supported value types and location tags are restricted and explicitly instantiated in `src/field/field1d/field1d.cpp`.
- Fields and `FvMatrix1D` hold mesh references: keep the mesh alive and do not move it while referenced. Fields reject temporary meshes and require the same mesh object for assignment and arithmetic. `FvMesh1D` is constructible by copy or move but is not assignable. Preserve const accessors, reference semantics, and existing `[[nodiscard]]` and `noexcept` contracts.
- Follow existing validation: invalid inputs generally throw `std::invalid_argument`, invalid indices throw `std::out_of_range`, and unrepresentable numerical contributions can throw `std::overflow_error`. Maintain documented exception guarantees; for example, `Source1D::Apply` validates all contributions before modifying the matrix.

## C++ code naming and organization convention

This convention is mandatory for all new C++ code. Preserve existing names and naming conventions when modifying existing code; do not rename existing interfaces solely to conform. Do not mix conventions in the same file or across files for new code.

- **Private member variables:** Use lowercase snake_case with a trailing underscore, such as `cell_center_coords_`, `cell_volumes_`, `face_coords_`, and `face_areas_`. The trailing underscore identifies private state.
- **Public member functions:** Use PascalCase with underscores separating logical word groups, such as `Start_Coord()`, `End_Coord()`, `Cell_Center_Coord(CellId p)`, `Cell_Face_Distance(CellId p, FaceId f)`, `Distance_Owner_face(FaceId f)`, `Sf_Owner(FaceId f)`, and `N_Cells()`. Mathematical and count abbreviations may retain their established spelling.
- **Internal helper functions:** Use lowercase snake_case and place new internal helpers in anonymous namespaces, for example `make_uniform_faces()`, `build_cell_geometry()`, and `make_faces()`.
- **Public free functions:** In named namespaces, use PascalCase, with underscores where useful for clarity in multi-word operations, such as `Make_Faces_With_Local_Ratio` and `Make_Faces_With_Total_Ratio`.
- **Type aliases and enums:** Use PascalCase, such as `CellId`, `FaceId`, and `GradingType`.
- **Function parameters and local variables:** Use lowercase snake_case, such as `n_cells`, `exponents`, `cell_width`, and `cell_count`. Do not use a trailing underscore for parameters.
- **Constructors:** Match the class name exactly, such as `FvMesh1D(...)`.
- **Header organization:** Declare public methods and class-private members and methods in `.hpp` files. A header may have a corresponding `.cpp` implementation; header-only inline methods may be defined in the header, while non-inline public methods are declared in the header and defined in the `.cpp` file.
- **Comments and documentation:** Preserve existing comment styles and structures. Give new public methods brief descriptive comments or `///` documentation, and comment non-obvious logic in internal helpers.

# Finite-volume contracts

- `FvMesh1D` snapshots a `Domain1D`, supports uniform and graded cells, and models cell volumes as lengths with unit cross-sectional area. Face 0 is the start boundary, face `N_Cells()` is the end boundary; internal faces point from owner to neighbour along +x, while boundary faces point outward. Use mesh geometry and orientation accessors rather than reconstructing these rules.
- The graded `FvMesh1D` constructor passes its ratio to `grading::Make_Faces_With_Local_Ratio` as a per-exponent-step width-growth factor; the constructor's end-cell/start-cell ratio comment does not describe all grading profiles. `grading::Make_Faces_With_Total_Ratio` accepts the largest-to-smallest width ratio, converts it internally, and delegates face generation to `Make_Faces_With_Local_Ratio`; the former public `Make_Faces` and `Convert_R_To_r` names are retired.
- The grading API also provides `Make_Faces_With_Min_Width`, `Make_Faces_With_Max_Width`, and `Make_Faces_With_Min_Width_At`. Width-based calls share an internal log-space root-finder and use a relative `1e-12` uniform-width band after validating their inputs. The anchored form uses a fraction of the cell-index range and normalizes its exponents so the requested minimum is a cell width; it rejects `BothEnds`, which remains supported by the unanchored width calls. Preserve the existing representability and geometry checks when extending these paths.
- `Field1D` distinguishes cell and face locations at compile time. `FvMatrix1D` stores west, central, east and source coefficients by cell row in a `TridiagonalMatrix`.
- `cfd::fvm::Laplacian` assembles internal faces using distance-weighted harmonic diffusivity, adding paired owner and neighbour contributions. Apply boundary conditions separately to add boundary row contributions. `Source1D` adds the volumetric source times cell volume to the right-hand side. The rod example assembles diffusion and Dirichlet boundaries, then solves using `TDMASolver`.
- Preserve finite, positive geometry and the existing checks for nonnegative diffusion coefficients, representability, and near-zero TDMA pivots. Use existing grading and mesh checks as references for rounding and representability issues; do not infer general stability limits from them.

# Boundaries for changes

- Do not edit generated build outputs, `build/`, `build_*/`, CMake-generated files, `.cache/`, or editor caches by hand. Consult `.gitignore` for other generated artifacts.
- Pause and seek human confirmation before changing a public API or class interface, central abstractions, build system or dependencies, core numerical algorithms, or anything that may affect numerical results or stability. Explain the proposed change and its validation before proceeding.
