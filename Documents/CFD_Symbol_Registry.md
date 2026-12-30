# CFD Symbol Registry

Search by concept, exact LaTeX or literal C++ identifier. Entries describe the documented 1D scope; a dash means no direct code counterpart. Identifiers are qualified where the receiver matters. Local notation and assumptions remain in the guides.

- [Domain and boundary](#domain-and-boundary)
- [Mesh counts and indices](#mesh-counts-and-indices)
- [Mesh geometry](#mesh-geometry)
- [Grading ratios](#grading-ratios)
- [Grading indices and exponents](#grading-indices-and-exponents)
- [Face orientation](#face-orientation)
- [Field storage](#field-storage)
- [Conservation](#conservation)

## Domain and boundary

| Symbol | LaTeX | Meaning and scope | C++ correspondence | Evidence |
|---|---|---|---|---|
| $\Omega$ | `\Omega` | Closed 1D interval $[x_0,x_1]$. | `cfd::geometry::Domain1D` | [Domain §2.1](FVM1D/Domain1D/Domain1D.md#21-the-set), [header](../include/cfd/geometry/domain/domain1d.hpp) |
| $x_0$, $x_1$ | `x_0`, `x_1` | Start and end coordinates, not face indices. The mesh's face-coordinate notation distinguishes its face 1 from the end coordinate. | `Domain1D::Start_Coord()`, `Domain1D::End_Coord()`; members `start_coord_`, `end_coord_` | [Domain §2.1](FVM1D/Domain1D/Domain1D.md#21-the-set), [header](../include/cfd/geometry/domain/domain1d.hpp) |
| $L$ | `L` | Represented interval length $x_1-x_0$; a requested length can round differently. | `Domain1D::Length()`; input `domain_length` | [Domain §2.3](FVM1D/Domain1D/Domain1D.md#23-length-is-derived-not-stored), [implementation](../src/geometry/domain/domain1d.cpp) |
| $\partial\Omega$ | `\partial\Omega` | Boundary, the two endpoint coordinates. | — | [Domain §2.1](FVM1D/Domain1D/Domain1D.md#21-the-set) |
| $\operatorname{int}\Omega$ | `\operatorname{int}\Omega` | Continuous interior $(x_0,x_1)$, distinct from internal face indices. | — | [Domain §2.1](FVM1D/Domain1D/Domain1D.md#21-the-set) |

## Mesh counts and indices

| Symbol | LaTeX | Meaning and scope | C++ correspondence | Evidence |
|---|---|---|---|---|
| $N$ | `N` | Approved cell count, including the general count convention. | Input `n_cells`; constructed mesh query `mesh.N_Cells()` | [Mesh §2.1](FVM1D/Mesh1D/Mesh1D.md#21-symbols-and-the-valid-mesh), [header](../include/cfd/mesh/mesh1d/fv_mesh1d.hpp) |
| $N_f$ | `N_f` | Geometric face count; for an ordinary 1D subdivision only, $N_f=N+1$. | `mesh.N_Faces()`; `n_faces` is a local geometry-construction variable, not a public accessor. | [Mesh §2.1](FVM1D/Mesh1D/Mesh1D.md#21-symbols-and-the-valid-mesh), [implementation](../src/mesh/mesh1d/fv_mesh1d.cpp) |
| $p$, $f$ | `p`, `f` | Cell and face indices: $0\le p<N$, $0\le f<N_f$; internal faces are $1,\ldots,N-1$. | `cfd::mesh::CellId`, `cfd::mesh::FaceId`; mesh query parameters `p`, `f` | [Mesh §2.5](FVM1D/Mesh1D/Mesh1D.md#25-face-to-cell-topology), [header](../include/cfd/mesh/mesh1d/fv_mesh1d.hpp) |
| $I_{\mathrm{cell}}$, $I_{\mathrm{face}}$ | `I_{\mathrm{cell}}`, `I_{\mathrm{face}}` | Cell and face index sets, respectively. | Derived from `mesh.N_Cells()`, `mesh.N_Faces()` | [Field §2.1](FVM1D/Field1D/Field1D.md#21-domain-and-state-set), [header](../include/cfd/mesh/mesh1d/fv_mesh1d.hpp) |

The earlier draft proposed $N_c$ (`N_c`) for the cell count to resolve the collision with neighbour $N$. This is a proposal, not an approved replacement; the current rule retains $N$ for cell count. Interpret each use in its local scope.

## Mesh geometry

| Symbol | LaTeX | Meaning and scope | C++ correspondence | Evidence |
|---|---|---|---|---|
| $x^{\mathrm{face}}_f$, $x^{\mathrm{cell}}_p$ | `x^{\mathrm{face}}_f`, `x^{\mathrm{cell}}_p` | Face coordinate and represented cell centre. | `mesh.Face_Coord(f)`, `mesh.Cell_Center_Coord(p)` | [Mesh §2.1](FVM1D/Mesh1D/Mesh1D.md#21-symbols-and-the-valid-mesh), [header](../include/cfd/mesh/mesh1d/fv_mesh1d.hpp) |
| $\Delta x_p$, $V_P$ | `\Delta x_p` (also `Δx_p`), `V_P` | Cell width and cell volume; equal for unit cross-section. | `mesh.Cell_Volume(p)` | [Mesh §2.1](FVM1D/Mesh1D/Mesh1D.md#21-symbols-and-the-valid-mesh), [header](../include/cfd/mesh/mesh1d/fv_mesh1d.hpp) |
| $A_f$ | `A_f` | Undirected face area, one in this mesh. | `mesh.Face_Area(f)` | [Mesh §2.1](FVM1D/Mesh1D/Mesh1D.md#21-symbols-and-the-valid-mesh), [header](../include/cfd/mesh/mesh1d/fv_mesh1d.hpp) |

## Grading ratios

| Symbol | LaTeX | Meaning and scope | C++ correspondence | Evidence |
|---|---|---|---|---|
| $r$ | `r` | Cell-width growth factor per exponent step, not necessarily the ratio of adjacent widths. | Grading parameter `local_ratio`, local reference alias `r`; mesh constructor parameter `grading_ratio` passes this value unchanged. | [Grading §2.2](FVM1D/Mesh1D/Grading1D.md#22-geometric-progression), [implementation](../src/mesh/mesh1d/grading1d.cpp), [mesh implementation](../src/mesh/mesh1d/fv_mesh1d.cpp) |
| $R$ | `R` | Largest width divided by smallest width; $R=r^S$ in exact arithmetic. | Grading parameter `total_ratio`, local reference alias `R` | [Grading §2.2](FVM1D/Mesh1D/Grading1D.md#22-geometric-progression), [implementation](../src/mesh/mesh1d/grading1d.cpp) |
| $g$ | `g` | Grading pattern. | Parameter `grading_type`, type `cfd::mesh::GradingType` | [Grading type §2.2](FVM1D/Mesh1D/Grading_Type.md#22-formalisation-of-a-cell-width-distribution), [header](../include/cfd/mesh/grading_type.hpp) |

Naming policy for grading: public ratio parameters use `local_ratio` and `total_ratio`; the shared mesh constructor retains `grading_ratio`. Bind grading ratio parameters by reference to `r` or `R` in function bodies and use those symbols for ratios and derived quantities; internal helper parameters use short symbols. This is a prescription, not a claim that every existing helper follows it.

## Grading indices and exponents

| Symbol | LaTeX | Meaning and scope | C++ correspondence | Evidence |
|---|---|---|---|---|
| $e_p$ | `e_p` | Exponent assigned to cell $p$. | Local vector `exponents` | [Grading §2.3](FVM1D/Mesh1D/Grading1D.md#23-exponent-patterns-and-spans), [implementation](../src/mesh/mesh1d/grading1d.cpp) |
| $S$ | `S` | Exponent span, $\max_p e_p$ for the normalized profiles; distinct from directed area $S_f$. | Local `max_exponent` where computed | [Grading §2.3](FVM1D/Mesh1D/Grading1D.md#23-exponent-patterns-and-spans), [implementation](../src/mesh/mesh1d/grading1d.cpp) |
| $a$, $p_0$ | `a`, `p_0` | Anchor fraction of the index range and its corresponding anchor index, in anchored grading. | Parameter `anchor_fraction`, local `anchor` | [Grading §3.8](FVM1D/Mesh1D/Grading1D.md#38-make_faces_with_min_width_at-declaration-and-contract), [implementation](../src/mesh/mesh1d/grading1d.cpp) |

The approved grading notation retains $p$, $e_p$, $p_0$, $S$, $\Delta x_p$, and $L$ for cell index, exponent, anchor index, exponent span, width and length, respectively.

## Face orientation

| Symbol | LaTeX | Meaning and scope | C++ correspondence | Evidence |
|---|---|---|---|---|
| $O$, $N$ | `O`, `N` | Owner and neighbour cells at an internal face; this $N$ is a label. | `mesh.Owner(f)`, `mesh.Neighbour(f)` | [Mesh §2.5](FVM1D/Mesh1D/Mesh1D.md#25-face-to-cell-topology), [header](../include/cfd/mesh/mesh1d/fv_mesh1d.hpp) |
| $S_f$ | `S_f` | Directed face area: owner to neighbour internally, outward at boundaries. | `mesh.Sf(f)` | [Mesh §2.8](FVM1D/Mesh1D/Mesh1D.md#28-unit-direction-and-signed-surface-vectors), [implementation](../src/mesh/mesh1d/fv_mesh1d.cpp) |
| $S_f^{\mathrm{owner}}$, $S_f^{\mathrm{neighbour}}$ | `S_f^{\mathrm{owner}}`, `S_f^{\mathrm{neighbour}}` | Owner and neighbour perspectives; opposite internally. The neighbour helper also negates the boundary value although there is no boundary neighbour. | `mesh.Sf_Owner(f)`, `mesh.Sf_Neighbour(f)` | [Mesh §3.12](FVM1D/Mesh1D/Mesh1D.md#312-signed-surface-vectors), [implementation](../src/mesh/mesh1d/fv_mesh1d.cpp) |
| $S_{P,f}$ | `S_{P,f}` | Face area directed outward from cell $P$; $S_{O,f}=-S_{N,f}$ at an internal face. | Owner/neighbour perspective via `mesh.Sf_Owner(f)`, `mesh.Sf_Neighbour(f)` | [Field §2.5](FVM1D/Field1D/Field1D.md#25-conservation-and-discrete-values), [implementation](../src/mesh/mesh1d/fv_mesh1d.cpp) |

## Field storage

| Symbol | LaTeX | Meaning and scope | C++ correspondence | Evidence |
|---|---|---|---|---|
| $M$ | `M` | Identity of the borrowed mesh object, not geometric equality. | Constructor parameter `mesh`; member `Field1D::mesh_` | [Field §2.1](FVM1D/Field1D/Field1D.md#21-domain-and-state-set), [implementation](../src/field/field1d/field1d.cpp) |
| $\ell$, $T$ | `\ell`, `T` | Sample location and representation, not temperature. | Template types `StorageTag` (`CellCenter` or `FaceCenter`) and `FieldValueType` | [Field §2.1](FVM1D/Field1D/Field1D.md#21-domain-and-state-set), [header](../include/cfd/field/field1d/field1d.hpp) |
| $I_\ell$ | `I_\ell` | Site index set selected by location. | Selected by `StorageTag` | [Field §2.1](FVM1D/Field1D/Field1D.md#21-domain-and-state-set), [implementation](../src/field/field1d/field1d.cpp) |
| $n$, $u$ | `n`, `u` | Field name and stored sample sequence. | Members `Field1D::name_`, `Field1D::values_` | [Field §2.1](FVM1D/Field1D/Field1D.md#21-domain-and-state-set), [header](../include/cfd/field/field1d/field1d.hpp) |
| $m$ | `m` | Current storage length; may differ from mesh count after a move or assignment. | `field.size()`; `field.N_Faces()` for face storage returns the same vector size, unlike `mesh.N_Faces()`. | [Field §2.2](FVM1D/Field1D/Field1D.md#22-construction-and-assignment), [implementation](../src/field/field1d/field1d.cpp) |
| $i$, $u_i$ | `i`, `u_i` | Sample index and sample, with $0\le i<m$. | Parameter `index`, `values_[index]`; checked access `field.at(index)` | [Field §2.3](FVM1D/Field1D/Field1D.md#23-observation-and-fill), [implementation](../src/field/field1d/field1d.cpp) |
| $v$, $w$, $a$ | `v`, `w`, `a` | Initial or fill value, right sample sequence, uniform factor or divisor in field maps. The $a$ here is not the grading anchor fraction. | Parameters `initial_val` or `value`, `rhs.values_`, `scalar` | [Field §2.4](FVM1D/Field1D/Field1D.md#24-arithmetic-and-precision), [implementation](../src/field/field1d/field1d.cpp) |
| $\operatorname{fl}$ | `\operatorname{fl}` | Floating-point result of an operation, not an API function. | — | [Field §2.4](FVM1D/Field1D/Field1D.md#24-arithmetic-and-precision) |

## Conservation

These are physical model quantities, not dedicated field members.

| Symbol | LaTeX | Meaning and scope | C++ correspondence | Evidence |
|---|---|---|---|---|
| $P$, $\partial P$ | `P`, `\partial P` | Control volume and its boundary faces. | — | [Field §2.5](FVM1D/Field1D/Field1D.md#25-conservation-and-discrete-values) |
| $q$, $\bar q_P$, $s$ | `q`, `\bar q_P`, `s` | Conserved density, exact cell average, and volumetric source. | — | [Field §2.5](FVM1D/Field1D/Field1D.md#25-conservation-and-discrete-values) |
| $J_f$ | `J_f` | Flux density along the positive coordinate direction at a face. | — | [Field §2.5](FVM1D/Field1D/Field1D.md#25-conservation-and-discrete-values) |
| $\gamma$, $\phi$ | `\gamma`, `\phi` | Diffusivity and unknown in the illustrative diffusion law. | — | [Field §2.5](FVM1D/Field1D/Field1D.md#25-conservation-and-discrete-values) |
