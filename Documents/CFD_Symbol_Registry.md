# CFD Symbol Registry

**One concept, one meaning, one spelling per context.** This registry governs notation throughout the CFD Toolkit, not just component guides. Look up the concept first, then use the column for the place where the symbol appears. Capitalisation, indices, qualifiers and vector marks are significant.

## How to use the registry

| Context | What to use |
|---|---|
| **C++ code** | The exact identifier for the role: parameter, local, member, type or accessor. These are not interchangeable names. Never change a public API to match a formula. |
| **C++ comments** | The plain-text **Comment** spelling when referring to a mathematical quantity. When referring to a particular C++ entity, quote its actual identifier instead. |
| **Markdown** | The exact **LaTeX** spelling inside `$…$` or `$$…$$` in every project Markdown file, including the Theory Guide, architecture, examples, captions and tables. The **Math** column shows the result. |

The context follows the content. C++ examples embedded in Markdown retain C++ identifiers and comment spellings. A quoted identifier in prose uses backticks, not math delimiters. A verbatim quotation of an older spelling is not a new convention.

**Example — cell count.** Write $N_c$ in a formula, `N_c` in a mathematical comment, `n_cells` when naming the input, and `mesh.N_Cells()` when naming the query. The short code spelling `Nc` is a candidate for a local variable, not evidence of an existing identifier or a substitute for either API name. Never change the mathematical spelling to match a local variable.

**Reading the tables.** The code column records mappings from the supplied project documentation, not a fresh source audit. `—` means no direct mapping is listed; it does not prove absence. A code expression may compute a quantity rather than store it. Comment spellings are proposed writing conventions, not transcriptions of existing comments. Source links are relative to `Documents/CFD_Symbol_Registry.md`.

**Maintenance.** Keep one row per concept in its owning section. Reference that row rather than defining an alias elsewhere. Verify code mappings against declarations and definitions, and check comments separately. If a spelling is missing or conflicts, record the question for owner review before adopting it. Do not infer a new project symbol from an isolated use. Preserve the section headings used by incoming links.

## Index

- [Numerical operations](#numerical-operations)
- [Domain and boundary](#domain-and-boundary)
- [Mesh counts and indices](#mesh-counts-and-indices)
- [Structured cell field indexing](#structured-cell-field-indexing)
- [Mesh geometry](#mesh-geometry)
- [Grading ratios](#grading-ratios)
- [Grading indices and exponents](#grading-indices-and-exponents)
- [Face orientation](#face-orientation)
- [Face geometry, gradients and physical transfer](#face-geometry-gradients-and-physical-transfer)
- [Field storage](#field-storage)
- [Conservation](#conservation)
- [Pending decisions](#pending-decisions)

## Numerical operations

| Concept and scope | Math | LaTeX | Comment | C++ code by role |
|---|---|---|---|---|
| Rounded result of an arithmetic operation | $\operatorname{fl}$ | `\operatorname{fl}` | `fl` | Mathematical operation, not a C++ function name |

## Domain and boundary

| Concept and scope | Math | LaTeX | Comment | C++ code by role |
|---|---|---|---|---|
| Physical domain; closed interval in 1D | $\Omega$ | `\Omega` | `Omega` | Type `cfd::geometry::Domain1D` |
| Start coordinate, not a face index | $x_0$ | `x_0` | `x_0` | Member `start_coord_`; query `Domain1D::Start_Coord()` |
| End coordinate, not face number one | $x_1$ | `x_1` | `x_1` | Member `end_coord_`; query `Domain1D::End_Coord()` |
| Represented length derived from the endpoints | $L$ | `L` | `L` | Query `Domain1D::Length()` |
| Boundary; both endpoints in 1D | $\partial\Omega$ | `\partial\Omega` | `boundary(Omega)` | — |
| Continuous interior; excludes both endpoints | $\operatorname{int}\Omega$ | `\operatorname{int}\Omega` | `interior(Omega)` | — |

$L=x_1-x_0$ describes the represented interval. A requested length is an input, not another name for $L$. Rounding can make the two differ. See [pending decisions](#pending-decisions) for the requested length and a general spatial coordinate.

References: [Domain guide](FVM1D/Domain1D/Domain1D.md) · [header](../include/cfd/geometry/domain/domain1d.hpp) · [implementation](../src/geometry/domain/domain1d.cpp).

## Mesh counts and indices

| Concept and scope | Math | LaTeX | Comment | C++ code by role |
|---|---|---|---|---|
| Number of cells | $N_c$ | `N_c` | `N_c` | Input `n_cells`; query `mesh.N_Cells()` |
| Number of faces | $N_f$ | `N_f` | `N_f` | Local `n_faces`; query `mesh.N_Faces()` |
| Zero-based cell index | $c$ | `c` | `c` | Type `cfd::mesh::CellId`; parameter `c` |
| Zero-based face index | $f$ | `f` | `f` | Type `cfd::mesh::FaceId`; parameter `f` |
| Cell index set | $I_{\mathrm{cell}}$ | `I_{\mathrm{cell}}` | `I_cell` | Derived from `mesh.N_Cells()` |
| Face index set | $I_{\mathrm{face}}$ | `I_{\mathrm{face}}` | `I_face` | Derived from `mesh.N_Faces()` |
| Faces incident on a cell | $\mathcal F(c)$ | `\mathcal F(c)` | `faces(c)` | 1D pair via `mesh.Cell_Face_Indices(c)` |
| Cells adjacent to a cell | $\mathcal N(c)$ | `\mathcal N(c)` | `neighbours(c)` | — |

$0\le c<N_c$ and $0\le f<N_f$. The relation $N_f=N_c+1$ applies to the ordinary nonperiodic 1D subdivision. Mesh indices are not inherently storage offsets, equation rows or persistent IDs. Adjacency comes from connectivity.

References: [Mesh guide](FVM1D/Mesh1D/Mesh1D.md) · [header](../include/cfd/mesh/mesh1d/fv_mesh1d.hpp) · [implementation](../src/mesh/mesh1d/fv_mesh1d.cpp).

## Structured cell field indexing

This is a layout convention for compact rectangular **cell** fields, not a claim of an implemented multidimensional API. The first logical direction varies fastest. Logical axes need not coincide with physical Cartesian axes.

| Concept and scope | Math | LaTeX | Comment | C++ code by role |
|---|---|---|---|---|
| First logical index | $i$ | `i` | `i` | — |
| Second logical index | $j$ | `j` | `j` | — |
| Third logical index | $k$ | `k` | `k` | — |
| Cell count along the first direction | $N_x$ | `N_x` | `N_x` | — |
| Cell count along the second direction | $N_y$ | `N_y` | `N_y` | — |
| Logical 2D cell | $(i,j)$ | `(i,j)` | `(i, j)` | — |
| Structured field entry, row then column; not a system matrix | $A_{j,i}$ | `A_{j,i}` | `A[j][i]` | — |
| Structured cell average, not necessarily a point sample | $\bar q_{j,i}$ | `\bar q_{j,i}` | `q_bar[j][i]` | — |

With matching zero-based mesh numbering, $c=i$ in 1D, $c=jN_x+i$ in 2D and $c=i+N_x(j+N_y k)$ in 3D. In 2D, $0\le i<N_x$, $0\le j<N_y$ and $N_c=N_x N_y$. Array views place the fastest index last: `[j][i]` or `[k][j][i]`. These formulas do not define face numbering or apply unchanged to reordered, padded or halo storage.

## Mesh geometry

| Concept and scope | Math | LaTeX | Comment | C++ code by role |
|---|---|---|---|---|
| Cell region | $\Omega_c$ | `\Omega_c` | `Omega_c` | — |
| Cell volume | $V_c$ | `V_c` | `V_c` | `mesh.Cell_Volume(c)` |
| Cell width along the 1D coordinate | $\Delta x_c$ | `\Delta x_c` | `dx_c` | Numerically equal to volume for unit cross-section only |
| Cell-centre position vector | $\mathbf x_c$ | `\mathbf x_c` | `vec(x_c)` | 1D component below |
| Face-centre position vector | $\mathbf x_f$ | `\mathbf x_f` | `vec(x_f)` | 1D component below |
| Cell-centre coordinate in 1D | $x^{\mathrm{cell}}_c$ | `x^{\mathrm{cell}}_c` | `x_cell[c]` | `mesh.Cell_Center_Coord(c)` |
| Face coordinate in 1D | $x^{\mathrm{face}}_f$ | `x^{\mathrm{face}}_f` | `x_face[f]` | `mesh.Face_Coord(f)` |
| Unsigned face measure, cross-sectional area in 1D | $A_f$ | `A_f` | `A_f` | `mesh.Face_Area(f)` |
| Centre-to-centre distance across an incident internal face, from either cell | $D(c,f)$ | `D(c,f)` | `D(c,f)` | `mesh.d_CF(c, f)` |

The 1D unit cross-section does not make width and volume the same physical quantity. Unsigned measure is distinct from [oriented area](#face-orientation).

References: [Mesh guide](FVM1D/Mesh1D/Mesh1D.md) · [mesh header](../include/cfd/mesh/mesh1d/fv_mesh1d.hpp).

## Grading ratios

| Concept and scope | Math | LaTeX | Comment | C++ code by role |
|---|---|---|---|---|
| Growth per exponent step, not necessarily per adjacent cell | $r$ | `r` | `r` | Input `local_ratio`; local alias `r`; mesh input `grading_ratio` |
| Largest width divided by smallest width | $R$ | `R` | `R` | Input `total_ratio`; local alias `R` |
| Grading pattern | $g$ | `g` | `g` | Input `grading_type`; type `cfd::mesh::GradingType` |

Case changes the meaning: $R=r^S$ in exact arithmetic for the registered exponent pattern. See [exponent span](#grading-indices-and-exponents).

References: [Grading guide](FVM1D/Mesh1D/Grading1D.md) · [grading type](FVM1D/Mesh1D/Grading_Type.md) · [type header](../include/cfd/mesh/grading_type.hpp) · [grading implementation](../src/mesh/mesh1d/grading1d.cpp) · [mesh implementation](../src/mesh/mesh1d/fv_mesh1d.cpp).

## Grading indices and exponents

| Concept and scope | Math | LaTeX | Comment | C++ code by role |
|---|---|---|---|---|
| Exponent assigned to a cell | $e_c$ | `e_c` | `e_c` | Sequence `exponents` |
| Exponent span; maximum for a profile normalised to minimum zero | $S$ | `S` | `S` | Local `max_exponent` |
| Anchor fraction in the cell-index range | $a$ | `a` | `a` | Input `anchor_fraction` |
| Anchor position, not necessarily an integer cell index | $c_0$ | `c_0` | `c_0` | Local `anchor` |

References: [Grading guide](FVM1D/Mesh1D/Grading1D.md) · [implementation](../src/mesh/mesh1d/grading1d.cpp).

## Face orientation

| Concept and scope | Math | LaTeX | Comment | C++ code by role |
|---|---|---|---|---|
| Owner cell index | $O(f)$ | `O(f)` | `O(f)` | `mesh.Owner_Index(f)` |
| Neighbour cell index, internal faces only | $N(f)$ | `N(f)` | `N(f)` | `mesh.Neighbour_Index(f)`; `std::nullopt` on boundaries |
| Owner-outward geometric unit normal | $\mathbf n_f$ | `\mathbf n_f` | `vec(n_f)` | — |
| Signed 1D normal component | $n_f$ | `n_f` | `n_f` | — |
| Oriented area vector | $\mathbf S_f$ | `\mathbf S_f` | `vec(S_f)` | 1D component below |
| Signed 1D area component | $S_f$ | `S_f` | `S_f` | `mesh.Sf(f)` |
| Incidence sign: owner positive, internal neighbour negative | $\sigma_{c,f}$ | `\sigma_{c,f}` | `sigma[c,f]` | — |
| Cell-outward area vector | $\mathbf S_{c,f}$ | `\mathbf S_{c,f}` | `vec(S[c,f])` | 1D perspectives below |
| Owner-side signed area | $S_f^{\mathrm{owner}}$ | `S_f^{\mathrm{owner}}` | `S_owner[f]` | `mesh.Sf_Owner(f)` |
| Neighbour-side signed area | $S_f^{\mathrm{neighbour}}$ | `S_f^{\mathrm{neighbour}}` | `S_neighbour[f]` | `mesh.Sf_Neighbour(f)` |

$\mathbf S_f=A_f\mathbf n_f$ and $\mathbf S_{c,f}=\sigma_{c,f}\mathbf S_f$. The reference direction is from owner towards neighbour internally and outward at a boundary. In 1D the start and end normals are $-1$ and $+1$. Negating a boundary area does not create a neighbour.

References: [Mesh guide](FVM1D/Mesh1D/Mesh1D.md) · [header](../include/cfd/mesh/mesh1d/fv_mesh1d.hpp) · [implementation](../src/mesh/mesh1d/fv_mesh1d.cpp).

## Face geometry, gradients and physical transfer

For an internal face, $O$ and $N$ abbreviate $O(f)$ and $N(f)$; the subscript $F$ denotes the face centre, not the index $f$. Vector notation does not imply a multidimensional implementation. See [mesh geometry](#mesh-geometry) and [face orientation](#face-orientation).

| Concept and scope | Math | LaTeX | Comment | C++ code by role |
|---|---|---|---|---|
| Owner centre position | $\mathbf x_O$ | `\mathbf x_O` | `vec(x_O)` | 1D via `mesh.Cell_Center_Coord(c)` for the owner |
| Neighbour centre position | $\mathbf x_N$ | `\mathbf x_N` | `vec(x_N)` | 1D via `mesh.Cell_Center_Coord(c)` for the neighbour |
| Owner-centre to face-centre distance | $d_{OF}$ | `d_{OF}` | `d_OF` | `mesh.d_OF(f)` |
| Neighbour-centre to face-centre distance, internal only | $d_{NF}$ | `d_{NF}` | `d_NF` | `mesh.d_NF(f)` |
| Owner-to-neighbour displacement | $\mathbf d_{ON}$ | `\mathbf d_{ON}` | `vec(d_ON)` | — |
| Magnitude of that displacement | $d_{ON}$ | `d_{ON}` | `d_ON` | `mesh.d_ON(f)` |
| Owner-to-neighbour unit direction | $\mathbf e_{ON}$ | `\mathbf e_{ON}` | `vec(e_ON)` | 1D component `mesh.e_ON(f)` |
| Angle between centre-line direction and face normal | $\theta_f$ | `\theta_f` | `theta_f` | — |
| Transported scalar | $\phi$ | `\phi` | `phi` | Field interpretation, not a fixed storage name |
| Gradient vector of the scalar at the face | $\mathbf g_f$ | `\mathbf g_f` | `vec(g_f)` | — |
| Isotropic diffusion coefficient | $\gamma$ | `\gamma` | `gamma` | — |
| Face diffusion coefficient | $\gamma_f$ | `\gamma_f` | `gamma_f` | Local `gamma_face` in `Laplacian` |
| Physical flux-density vector at the face | $\mathbf J_f$ | `\mathbf J_f` | `vec(J_f)` | — |
| Signed normal flux density | $J_{n,f}$ | `J_{n,f}` | `J_n[f]` | — |
| Positive-coordinate flux density in 1D | $J_{x,f}$ | `J_{x,f}` | `J_x[f]` | Possible scalar or `Vector1D::x` sample, by caller convention |
| Signed integrated transfer rate, positive leaving the owner | $Q_f$ | `Q_f` | `Q_f` | — |
| Internal-face conductance, not flux | $D_f$ | `D_f` | `D_f` | Coefficient `D_f` in the 1D diffusion assembly |

$\mathbf d_{ON}=\mathbf x_N-\mathbf x_O$ and $\mathbf e_{ON}=\mathbf d_{ON}/d_{ON}$ for positive separation. The centre-line direction is not generally the face normal. Neither a neighbour nor its direction exists at a boundary.

For isotropic diffusion, $\mathbf g_f=(\nabla\phi)_f$ and $\mathbf J_f=-\gamma_f\mathbf g_f$. The normal component is $J_{n,f}=\mathbf J_f\cdot\mathbf n_f$. Face quadrature gives $Q_f\approx\mathbf J_f\cdot\mathbf S_f=A_fJ_{n,f}$. For heat conduction, flux density, transfer rate and conductance have units of W/m², W and W/K respectively.

### Illustrative multidimensional split

This is notation, not a prescribed reconstruction or an implemented feature.

| Concept and scope | Math | LaTeX | Comment | C++ code by role |
|---|---|---|---|---|
| Area vector component parallel to the centre line | $\mathbf S_f^{\parallel}$ | `\mathbf S_f^{\parallel}` | `vec(S_f_parallel)` | — |
| Area vector component perpendicular to the centre line | $\mathbf S_f^{\perp}$ | `\mathbf S_f^{\perp}` | `vec(S_f_perp)` | — |

References: [Mesh guide](FVM1D/Mesh1D/Mesh1D.md) · [Field guide](FVM1D/Field1D/Field1D.md) · [mesh implementation](../src/mesh/mesh1d/fv_mesh1d.cpp) · [diffusion assembly](../src/finite_volume/fvm/fvm1d/laplacian1d.cpp).

## Field storage

These symbols describe the storage model. They do not assign a physical meaning to the stored samples.

| Concept and scope | Math | LaTeX | Comment | C++ code by role |
|---|---|---|---|---|
| Borrowed mesh identity, not geometric equality | $M$ | `M` | `M` | Input `mesh`; member `Field1D::mesh_` |
| Sample location | $\ell$ | `\ell` | `ell` | `StorageTag`: `CellCenter` or `FaceCenter` |
| Sample representation, not temperature | $T$ | `T` | `T` | Type `FieldValueType` |
| Index set for the selected location | $I_\ell$ | `I_\ell` | `I_ell` | Selected by `StorageTag` |
| Field name | $n$ | `n` | `n` | `Field1D::name_` |
| Stored sample sequence | $u$ | `u` | `u` | `Field1D::values_` |
| Current storage length, not necessarily the mesh count | $m$ | `m` | `m` | `field.size()`; `field.N_Faces()` for face storage |
| Sample index, independent of location | $\alpha$ | `\alpha` | `alpha` | Input `index` |
| Sample at this index | $u_\alpha$ | `u_\alpha` | `u_alpha` | `values_[index]`; checked access `field.at(index)` |
| Initial or fill value | $v$ | `v` | `v` | `initial_val` or `value` according to operation |
| Right operand's sample sequence | $w$ | `w` | `w` | `rhs.values_` |

$0\le\alpha<m$. The mesh count and the current field size are different concepts even when their values agree. For arithmetic rounding see [rounded result](#numerical-operations). The legacy field scale factor is listed in [pending decisions](#pending-decisions).

References: [Field guide](FVM1D/Field1D/Field1D.md) · [header](../include/cfd/field/field1d/field1d.hpp) · [implementation](../src/field/field1d/field1d.cpp).

## Conservation

| Concept and scope | Math | LaTeX | Comment | C++ code by role |
|---|---|---|---|---|
| Conserved density | $q$ | `q` | `q` | — |
| Exact cell average of the density | $\bar q_c$ | `\bar q_c` | `q_bar[c]` | — |
| Volumetric source density | $s$ | `s` | `s` | — |
| Pressure, not a flattened cell index | $p$ | `p` | `p` | — |

For a cell [region and volume](#mesh-geometry), $\bar q_c=V_c^{-1}\int_{\Omega_c}q\,dV$. The outward transfer sum is $\sum_{f\in\mathcal F(c)}\sigma_{c,f}Q_f$. Apply the [incidence sign](#face-orientation) once. Use [physical transfer notation](#face-geometry-gradients-and-physical-transfer) for scalar fields, diffusion coefficients and fluxes.

**Legacy spellings, not alternatives.** In the older Field guide, `J_f` denoted the coordinate component $J_{x,f}$, not the vector or normal component. Where `F_f` meant the same oriented integrated transfer, use $Q_f$. Check the meaning before replacing either spelling.

Reference: [Field guide](FVM1D/Field1D/Field1D.md).

## Pending decisions

The following are **not approved alternatives**. They identify gaps or conflicts to resolve separately. Until resolved, use words for the affected quantity when a formula would require an unapproved symbol. Preserve literal identifiers when discussing code.

| Concept | Proposed or conflicting spelling | Decision needed |
|---|---|---|
| General spatial coordinate | Candidate `x` in math and comments | Confirm the independent coordinate and its context, distinct from the endpoints and a literal C++ parameter. |
| Requested interval length | Candidate `L_{req}` in math and `L_req` in comments; input `domain_length` | Confirm the notation and input mapping. Keep the represented length $L$ separate. |
| Short local name for cell count | Candidate C++ local `Nc` | Confirm the local naming convention against the source. This does not change $N_c$, `n_cells` or `mesh.N_Cells()`. |
| Uniform field multiplier or divisor | Legacy `a` for the parameter `scalar` conflicts with the grading anchor | Decide whether to keep a scoped reuse or assign a distinct field symbol. Do not silently rename either quantity. |
