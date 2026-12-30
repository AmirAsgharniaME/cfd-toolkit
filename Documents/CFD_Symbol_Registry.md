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
| $N_c$ | `N_c` | Cell count. | Input `n_cells`; `mesh.N_Cells()` | [Mesh §2.1](FVM1D/Mesh1D/Mesh1D.md#21-symbols-and-the-valid-mesh), [header](../include/cfd/mesh/mesh1d/fv_mesh1d.hpp) |
| $N_f$ | `N_f` | Face count; $N_f=N_c+1$ for the ordinary nonperiodic 1D subdivision. | `mesh.N_Faces()`; local `n_faces` | [Mesh §2.1](FVM1D/Mesh1D/Mesh1D.md#21-symbols-and-the-valid-mesh), [implementation](../src/mesh/mesh1d/fv_mesh1d.cpp) |
| $c$, $f$ | `c`, `f` | Zero-based cell and face indices: $0\le c<N_c$, $0\le f<N_f$. | `cfd::mesh::CellId`, `cfd::mesh::FaceId`; legacy public cell parameter `p`, face parameter `f` | [Mesh §2.5](FVM1D/Mesh1D/Mesh1D.md#25-face-to-cell-topology), [header](../include/cfd/mesh/mesh1d/fv_mesh1d.hpp) |
| $i,j,k$ | `i,j,k` | Logical structured directions; no structured addressing is required for general connectivity. | — | [Mesh §2.1](FVM1D/Mesh1D/Mesh1D.md#21-symbols-and-the-valid-mesh) |
| $\mathcal F(c)$, $\mathcal N(c)$ | `\mathcal F(c)`, `\mathcal N(c)` | Incident faces and adjacent cells; mathematical sets, not stored containers. | `mesh.Cell_Faces(p)` supplies the 1D incident pair; no neighbour-set accessor. | [Mesh §2.5](FVM1D/Mesh1D/Mesh1D.md#25-face-to-cell-topology), [header](../include/cfd/mesh/mesh1d/fv_mesh1d.hpp) |
| $I_{\mathrm{cell}}$, $I_{\mathrm{face}}$ | `I_{\mathrm{cell}}`, `I_{\mathrm{face}}` | Cell and face index sets, respectively. | Derived from `mesh.N_Cells()`, `mesh.N_Faces()` | [Field §2.1](FVM1D/Field1D/Field1D.md#21-domain-and-state-set), [header](../include/cfd/mesh/mesh1d/fv_mesh1d.hpp) |

For zero-based contiguous structured numbering with the first direction fastest, examples are $c=i$, $c=i+N_xj$, and $c=i+N_x(j+N_yk)$. These are conditional mappings. A mesh index need not be a persistent or global ID, degree of freedom, or matrix row.

## Mesh geometry

| Symbol | LaTeX | Meaning and scope | C++ correspondence | Evidence |
|---|---|---|---|---|
| $\mathbf x_f$, $\mathbf x_c$ | `\mathbf x_f`, `\mathbf x_c` | Face and cell centres; scalar 1D components may be written $x^{\mathrm{face}}_f$, $x^{\mathrm{cell}}_c$. | `mesh.Face_Coord(f)`, `mesh.Cell_Center_Coord(p)` | [Mesh §2.1](FVM1D/Mesh1D/Mesh1D.md#21-symbols-and-the-valid-mesh), [header](../include/cfd/mesh/mesh1d/fv_mesh1d.hpp) |
| $\Omega_c$, $V_c$, $\Delta x_c$ | `\Omega_c`, `V_c`, `\Delta x_c` | Cell region, measure $V_c=\int_{\Omega_c}dV$, and width; volume equals width for unit cross-section. | Region —; `mesh.Cell_Volume(p)` | [Mesh §2.1](FVM1D/Mesh1D/Mesh1D.md#21-symbols-and-the-valid-mesh), [header](../include/cfd/mesh/mesh1d/fv_mesh1d.hpp) |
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
| $e_c$ | `e_c` | Exponent assigned to cell $c$. | Local vector `exponents` | [Grading §2.3](FVM1D/Mesh1D/Grading1D.md#23-exponent-patterns-and-spans), [implementation](../src/mesh/mesh1d/grading1d.cpp) |
| $S$ | `S` | Exponent span, $\max_c e_c$ for normalized profiles; distinct from directed area. | Local `max_exponent` where computed | [Grading §2.3](FVM1D/Mesh1D/Grading1D.md#23-exponent-patterns-and-spans), [implementation](../src/mesh/mesh1d/grading1d.cpp) |
| $a$, $c_0$ | `a`, `c_0` | Anchor fraction and position in the cell-index range; the position need not be an integer cell index. | Parameter `anchor_fraction`, local `anchor` | [Grading §3.8](FVM1D/Mesh1D/Grading1D.md#38-make_faces_with_min_width_at-declaration-and-contract), [implementation](../src/mesh/mesh1d/grading1d.cpp) |

## Face orientation

| Symbol | LaTeX | Meaning and scope | C++ correspondence | Evidence |
|---|---|---|---|---|
| $O(f)$, $N(f)$ | `O(f)`, `N(f)` | Owner and neighbour cell indices. Neighbour exists only on an internal face. | `mesh.Owner(f)`, `mesh.Neighbour(f)` (`std::nullopt` on boundaries) | [Mesh §2.5](FVM1D/Mesh1D/Mesh1D.md#25-face-to-cell-topology), [header](../include/cfd/mesh/mesh1d/fv_mesh1d.hpp) |
| $\mathbf n_f$, $\mathbf S_f$ | `\mathbf n_f`, `\mathbf S_f` | Geometric unit normal and directed area, $\mathbf S_f=A_f\mathbf n_f$. Internally the normal is oriented outward from the owner; on a boundary it points outward. | Normal —; scalar 1D area component `mesh.Sf(f)` | [Mesh §2.8](FVM1D/Mesh1D/Mesh1D.md#28-unit-direction-and-signed-surface-vectors), [implementation](../src/mesh/mesh1d/fv_mesh1d.cpp) |
| $S_f$ | `S_f` | Directed face area: owner to neighbour internally, outward at boundaries. | `mesh.Sf(f)` | [Mesh §2.8](FVM1D/Mesh1D/Mesh1D.md#28-unit-direction-and-signed-surface-vectors), [implementation](../src/mesh/mesh1d/fv_mesh1d.cpp) |
| $S_f^{\mathrm{owner}}$, $S_f^{\mathrm{neighbour}}$ | `S_f^{\mathrm{owner}}`, `S_f^{\mathrm{neighbour}}` | Owner and neighbour perspectives; opposite internally. The neighbour helper also negates the boundary value although there is no boundary neighbour. | `mesh.Sf_Owner(f)`, `mesh.Sf_Neighbour(f)` | [Mesh §3.12](FVM1D/Mesh1D/Mesh1D.md#312-signed-surface-vectors), [implementation](../src/mesh/mesh1d/fv_mesh1d.cpp) |
| $\mathbf S_{c,f}$ | `\mathbf S_{c,f}` | Cell-outward directed area; $\mathbf S_{O(f),f}=\mathbf S_f$ and $\mathbf S_{N(f),f}=-\mathbf S_f$ internally. | 1D components via `mesh.Sf_Owner(f)`, `mesh.Sf_Neighbour(f)` | [Field §2.5](FVM1D/Field1D/Field1D.md#25-conservation-and-discrete-values), [implementation](../src/mesh/mesh1d/fv_mesh1d.cpp) |

## Field storage

| Symbol | LaTeX | Meaning and scope | C++ correspondence | Evidence |
|---|---|---|---|---|
| $M$ | `M` | Identity of the borrowed mesh object, not geometric equality. | Constructor parameter `mesh`; member `Field1D::mesh_` | [Field §2.1](FVM1D/Field1D/Field1D.md#21-domain-and-state-set), [implementation](../src/field/field1d/field1d.cpp) |
| $\ell$, $T$ | `\ell`, `T` | Sample location and representation, not temperature. | Template types `StorageTag` (`CellCenter` or `FaceCenter`) and `FieldValueType` | [Field §2.1](FVM1D/Field1D/Field1D.md#21-domain-and-state-set), [header](../include/cfd/field/field1d/field1d.hpp) |
| $I_\ell$ | `I_\ell` | Site index set selected by location. | Selected by `StorageTag` | [Field §2.1](FVM1D/Field1D/Field1D.md#21-domain-and-state-set), [implementation](../src/field/field1d/field1d.cpp) |
| $n$, $u$ | `n`, `u` | Field name and stored sample sequence. | Members `Field1D::name_`, `Field1D::values_` | [Field §2.1](FVM1D/Field1D/Field1D.md#21-domain-and-state-set), [header](../include/cfd/field/field1d/field1d.hpp) |
| $m$ | `m` | Current storage length; may differ from mesh count after a move or assignment. | `field.size()`; `field.N_Faces()` for face storage returns the same vector size, unlike `mesh.N_Faces()`. | [Field §2.2](FVM1D/Field1D/Field1D.md#22-construction-and-assignment), [implementation](../src/field/field1d/field1d.cpp) |
| $\alpha$, $u_\alpha$ | `\alpha`, `u_\alpha` | Location-independent sample index and value, with $0\le\alpha<m$. | Parameter `index`, `values_[index]`; checked access `field.at(index)` | [Field §2.3](FVM1D/Field1D/Field1D.md#23-observation-and-fill), [implementation](../src/field/field1d/field1d.cpp) |
| $v$, $w$, $a$ | `v`, `w`, `a` | Initial or fill value, right sample sequence, uniform factor or divisor in field maps. The $a$ here is not the grading anchor fraction. | Parameters `initial_val` or `value`, `rhs.values_`, `scalar` | [Field §2.4](FVM1D/Field1D/Field1D.md#24-arithmetic-and-precision), [implementation](../src/field/field1d/field1d.cpp) |
| $\operatorname{fl}$ | `\operatorname{fl}` | Floating-point result of an operation, not an API function. | — | [Field §2.4](FVM1D/Field1D/Field1D.md#24-arithmetic-and-precision) |

## Conservation

These are physical model quantities, not dedicated field members.

| Symbol | LaTeX | Meaning and scope | C++ correspondence | Evidence |
|---|---|---|---|---|
| $\Omega_c$, $\mathcal F(c)$ | `\Omega_c`, `\mathcal F(c)` | Cell region and its incident faces. | — | [Field §2.5](FVM1D/Field1D/Field1D.md#25-conservation-and-discrete-values) |
| $q$, $\bar q_c$, $s$ | `q`, `\bar q_c`, `s` | Conserved density, exact cell average, and volumetric source. | — | [Field §2.5](FVM1D/Field1D/Field1D.md#25-conservation-and-discrete-values) |
| $J_f$ | `J_f` | Flux density along the positive coordinate direction at a face. | — | [Field §2.5](FVM1D/Field1D/Field1D.md#25-conservation-and-discrete-values) |
| $\gamma$, $\phi$ | `\gamma`, `\phi` | Diffusivity and unknown in the illustrative diffusion law. | — | [Field §2.5](FVM1D/Field1D/Field1D.md#25-conservation-and-discrete-values) |
| $p$ | `p` | Pressure when physically applicable, not a generic cell index. | — | [Field §2.5](FVM1D/Field1D/Field1D.md#25-conservation-and-discrete-values) |
