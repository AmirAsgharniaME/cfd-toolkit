# FVM1D Documentation

This directory describes the one-dimensional finite-volume modelling path from a continuous domain, through the selection and construction of a face grading, to a finished mesh of control volumes. Each document follows the same three layers: **Physics** explains the object or choice and its purpose; **Mathematics** describes its properties and constraints; and **C++ implementation** connects those ideas to the code.

## Reading order

[Symbol registry](../CFD_Symbol_Registry.md) — shared notation and verified C++ mappings. Its [face geometry, gradients and physical transfer](../CFD_Symbol_Registry.md#face-geometry-gradients-and-physical-transfer) section includes mathematical multidimensional background, not current solver capability.

`Domain1D` → `Grading_Type` → `Grading1D` → `Mesh1D`

1. **[Domain1D.md](Domain1D/Domain1D.md)** — Where does the physics take place? `Domain1D` describes the continuous, closed one-dimensional interval and its valid bounds. It supplies the interval on which the next documents describe the distribution of resolution and the construction of a mesh.

2. **[Grading_Type.md](Mesh1D/Grading_Type.md)** — Where should the cells be small? `GradingType` names the cell-width distribution pattern, from `Uniform` to patterns concentrated at a boundary, both boundaries, or the center. It supplies a pattern to `Grading1D`; it does not itself specify a ratio or generate face coordinates.

3. **[Grading1D.md](Mesh1D/Grading1D.md)** — How do the interval and grading pattern become face coordinates? The document explains ratio and width-based face generation, including constraints on the resulting geometry. It distinguishes the total width ratio `R` from the per-step growth factor `r`: the graded mesh constructor delegates to the local-ratio function and accepts `r` directly.

4. **[Mesh1D.md](Mesh1D/Mesh1D.md)** — How do those faces become a finite-volume mesh? `FvMesh1D` constructs uniform or graded faces from a domain and builds cell centres, volumes, unit face areas, owner-neighbour topology and directed face geometry. It supplies the geometry and connectivity used by finite-volume operations.

## Current implementation notes

- The graded constructor takes a local ratio, not an end-to-start width ratio. See [graded construction](Mesh1D/Mesh1D.md#232-graded-construction).
- `Sf()` and its owner and neighbour helpers accept boundary faces. A boundary face has no neighbour, even though the neighbour helper returns the negated area there. See [signed surface vectors](Mesh1D/Mesh1D.md#312-signed-surface-vectors).
- Move construction preserves the destination's original face count and face-area values; source face-area storage is not guaranteed. Keep meshes alive and stationary while fields or matrices reference them. See [copy and move states](Mesh1D/Mesh1D.md#29-copy-and-move-states).

Together, these documents move from the region being modelled to the placement of resolution and then to the geometric and topological data of the mesh. Their Physics, Mathematics and C++ implementation layers connect each stage's purpose and constraints to its implementation.
