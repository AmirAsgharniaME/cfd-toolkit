# CFD Symbol Registry

**One concept, one meaning, one spelling per context.** This registry governs notation throughout the CFD Toolkit, not just component guides. Look up the concept first, then use the column for the place where the symbol appears. Capitalisation, indices, qualifiers and vector marks are significant.

## How to use the registry

| Context | What to use |
|---|---|
| **C++ code** | The exact identifier for the role: parameter, local, member, type or accessor. These are not interchangeable names. Never change a public API to match a formula. |
| **C++ comments** | The plain-text **Comment** spelling when referring to a mathematical quantity. When referring to a particular C++ entity, quote its actual identifier instead. |
| **Markdown** | The exact **LaTeX** spelling inside `$…$` or `$$…$$` in every project Markdown file, including the theory chapters, architecture, examples, captions and tables. The **Math** column shows the result. |

The context follows the content. C++ examples embedded in Markdown retain C++ identifiers and comment spellings. A quoted identifier in prose uses backticks, not math delimiters. A verbatim quotation of an older spelling is not a new convention.

**Example — cell count.** Write $N_c$ in a formula, `N_c` in a mathematical comment, `n_cells` when naming the input, and `mesh.N_Cells()` when naming the query. The short code spelling `Nc` is a candidate for a local variable, not evidence of an existing identifier or a substitute for either API name. Never change the mathematical spelling to match a local variable.

**Reading the tables.** The code column records mappings from the supplied project documentation, not a fresh source audit. `—` means no direct mapping is listed; it does not prove absence. A code expression may compute a quantity rather than store it. Comment spellings are proposed writing conventions, not transcriptions of existing comments. Source links are relative to `Documents/CFD_Symbol_Registry.md`.

**Maintenance.** Keep one row per concept in its owning section. Reference that row rather than defining an alias elsewhere. Verify code mappings against declarations and definitions, and check comments separately. If a spelling is missing or conflicts, record the question for owner review before adopting it. Do not infer a new project symbol from an isolated use. Preserve the section headings used by incoming links.

## Index

- [Numerical operations](#numerical-operations)
- [Domain and boundary](#domain-and-boundary)
- [Continuum motion and fields](#continuum-motion-and-fields)
- [Continuous regions and fluxes](#continuous-regions-and-fluxes)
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
| Start coordinate, independent of a mesh | $x_{\mathrm{s}}$ | `x_{\mathrm{s}}` | `x_s` | Member `start_coord_`; query `Domain1D::Start_Coord()` |
| End coordinate, independent of a mesh | $x_{\mathrm{e}}$ | `x_{\mathrm{e}}` | `x_e` | Member `end_coord_`; query `Domain1D::End_Coord()` |
| Represented length derived from the endpoints | $L$ | `L` | `L` | Query `Domain1D::Length()` |
| Requested length | $L_{req}$ | `L_{req}` | `L_req` | Input `domain_length` |
| Independent Cartesian coordinates | $x,y,z$ | `x,y,z` | `x, y, z` | — |
| Current physical position vector | $\vec{r}$ | `\vec{r}` | `vec(r)` | — |
| Cartesian unit basis vectors | $\vec{e}_x,\vec{e}_y,\vec{e}_z$ | `\vec{e}_x,\vec{e}_y,\vec{e}_z` | `vec(e_x), vec(e_y), vec(e_z)` | — |
| Boundary; both endpoints in 1D | $\partial\Omega$ | `\partial\Omega` | `boundary(Omega)` | — |
| Continuous interior; excludes both endpoints | $\operatorname{int}\Omega$ | `\operatorname{int}\Omega` | `interior(Omega)` | — |

$\Omega=[x_{\mathrm{s}},x_{\mathrm{e}}]$, $x_{\mathrm{s}}<x_{\mathrm{e}}$, $L=x_{\mathrm{e}}-x_{\mathrm{s}}$, $\partial\Omega=\{x_{\mathrm{s}},x_{\mathrm{e}}\}$ and $\operatorname{int}\Omega=(x_{\mathrm{s}},x_{\mathrm{e}})$. The requested length $L_{req}$ is an input, not another name for $L$; rounding can make them differ. In Cartesian coordinates $\vec{r}=x\vec{e}_x+y\vec{e}_y+z\vec{e}_z$.

References: [Domain guide](FVM1D/Domain1D/Domain1D.md) · [header](../include/cfd/geometry/domain/domain1d.hpp) · [implementation](../src/geometry/domain/domain1d.cpp).

## Continuum motion and fields

| Concept and scope | Math | LaTeX | Comment | C++ code by role |
|---|---|---|---|---|
| General physical time | $t$ | `t` | — | — |
| Reference time in continuum motion | $t_0$ | `t_0` | — | — |
| Particle reference-position label, not a cell index | $\vec{X}$ | `\vec{X}` | — | — |
| Motion mapping a particle label and time to its current position | $\vec{\chi}$ | `\vec{\chi}` | — | — |
| Eulerian physical velocity field | $\vec{u}$ | `\vec{u}` | — | — |
| Lagrangian particle velocity | $\vec{v}$ | `\vec{v}` | — | — |
| Lagrangian history of a scalar field | $\phi_L$ | `\phi_L` | — | — |
| Physical temperature field | $T$ | `T` | — | — |
| Mass per unit volume | $\rho$ | `\rho` | — | — |
| Material derivative following a particle | $D/Dt$ | `D/Dt` | — | — |

For the [current position](#domain-and-boundary), $\vec{r}=\vec{\chi}(\vec{X},t)$ and $\vec{\chi}(\vec{X},t_0)=\vec{X}$. The derivative $\vec{v}(\vec{X},t)=\partial\vec{\chi}/\partial t$ holds the particle label $\vec{X}$ fixed. The Eulerian field $\vec{u}(\vec{r},t)$ is evaluated at a current position and time. They describe the same physical velocity: $\vec{v}(\vec{X},t)=\vec{u}(\vec{\chi}(\vec{X},t),t)$. These physical velocities are distinct from the storage sequence $u$ and fill value $v$ in [field storage](#field-storage).

For the [scalar field](#face-geometry-gradients-and-physical-transfer), $\phi_L(\vec{X},t)=\phi(\vec{\chi}(\vec{X},t),t)$. Its material derivative is $D\phi/Dt=\partial\phi/\partial t+\vec{u}\cdot\nabla\phi$, where the Eulerian partial time derivative holds position fixed. The physical temperature $T$ is distinct from the sample representation $T$ in [field storage](#field-storage).

References: [Continuum hypothesis](Theory/01_Foundations/02_Continuum_Hypothesis_and_Material_Properties.md) · [Eulerian and Lagrangian descriptions](Theory/01_Foundations/06_Eulerian_and_Lagrangian_Descriptions.md) · [Material derivative](Theory/01_Foundations/07_Material_Derivative.md).

## Continuous regions and fluxes

| Concept and scope | Math | LaTeX | Comment | C++ code by role |
|---|---|---|---|---|
| Continuous integration region | $V$ | `V` | — | — |
| Boundary of the continuous region | $\partial V$ | `\partial V` | — | — |
| Volume measure | $\mathrm{d}V$ | `\mathrm{d}V` | — | — |
| Unsigned surface measure | $\mathrm{d}A$ | `\mathrm{d}A` | — | — |
| Unit normal outward from the continuous region | $\vec{n}$ | `\vec{n}` | — | — |
| Continuous vector field, including a flux-density vector | $\vec{F}$ | `\vec{F}` | — | — |
| Diffusive flux density of a specified scalar property relative to the bulk flow | $\vec{j}_\phi$ | `\vec{j}_\phi` | — | — |

The region $V$ is distinguished by context from its volume measure and from the physical domain $\Omega$ and cell volume $V_c$. The directed surface element is $\vec{n}\,\mathrm{d}A$. The scalar $\vec{F}\cdot\vec{n}$ is the signed outward normal flux density; its surface integral is a transfer rate. For heat transfer their units are W/m² and W, respectively.

These continuous quantities are distinct from the owner-oriented face normal $\vec{n}_f$, face flux-density sample $\vec{J}_f$, signed normal component $J_{n,f}$ and integrated face transfer $Q_f$. An internal face has opposite outward normals for its two incident cells; the owner-oriented reference and incidence sign provide a common orientation for their balances. See [face orientation](#face-orientation) and [physical transfer](#face-geometry-gradients-and-physical-transfer).

References: [Integral theorems](Theory/01_Foundations/08_Integral_Theorems.md) · [Reynolds transport theorem](Theory/01_Foundations/10_Reynolds_Transport_Theorem.md).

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
| Cell-centre position vector | $\vec{r}_c^{\mathrm{cell}}$ | `\vec{r}_c^{\mathrm{cell}}` | `vec(r_cell[c])` | 1D component below |
| Face-centre position vector | $\vec{r}_f$ | `\vec{r}_f` | `vec(r_f)` | 1D component below |
| Cell-centre coordinate in 1D | $x_c^{\mathrm{cell}}$ | `x_c^{\mathrm{cell}}` | `x_cell[c]` | `mesh.Cell_Center_Coord(c)` |
| Face coordinate in 1D | $x_f$ | `x_f` | `x_face[f]` | `mesh.Face_Coord(f)` |
| Unsigned face measure, cross-sectional area in 1D | $A_f$ | `A_f` | `A_f` | `mesh.Face_Area(f)` |
| Centre-to-centre distance across an incident internal face, from either cell | $D(c,f)$ | `D(c,f)` | `D(c,f)` | `mesh.d_CF(c, f)` |

In indexed mesh coordinates and position vectors only, omission of the location superscript denotes a face centre; $\mathrm{cell}$ is a descriptive label. This does not apply to field samples or other indexed quantities. For the ordered nonperiodic 1D subdivision, $N_f=N_c+1$, $x_0=x_{\mathrm{s}}$, $x_{N_c}=x_{\mathrm{e}}$, $\Delta x_c=x_{c+1}-x_c$, $x_c^{\mathrm{cell}}=(x_c+x_{c+1})/2$ in exact arithmetic, and $L=x_{N_c}-x_0$. The midpoint is the interval midpoint or constant-section centroid, not a required floating-point algorithm.

For four uniform cells on $[0,8]$ m the faces are $0,2,4,6,8$ m and centres are $1,3,5,7$ m: $x_2=4$ m, $x_2^{\mathrm{cell}}=5$ m and $x_{\mathrm{e}}=x_4=8$ m.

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
| Owner-outward geometric unit normal | $\vec{n}_f$ | `\vec{n}_f` | `vec(n_f)` | — |
| Signed 1D normal component | $n_f$ | `n_f` | `n_f` | — |
| Oriented area vector | $\vec{S}_f$ | `\vec{S}_f` | `vec(S_f)` | 1D component below |
| Signed 1D area component | $S_f$ | `S_f` | `S_f` | `mesh.Sf(f)` |
| Incidence sign: owner positive, internal neighbour negative | $\sigma_{c,f}$ | `\sigma_{c,f}` | `sigma[c,f]` | — |
| Cell-outward area vector | $\vec{S}_{c,f}$ | `\vec{S}_{c,f}` | `vec(S[c,f])` | 1D perspectives below |
| Owner-side signed area | $S_f^{\mathrm{owner}}$ | `S_f^{\mathrm{owner}}` | `S_owner[f]` | `mesh.Sf_Owner(f)` |
| Neighbour-side signed area | $S_f^{\mathrm{neighbour}}$ | `S_f^{\mathrm{neighbour}}` | `S_neighbour[f]` | `mesh.Sf_Neighbour(f)` |

$\vec{S}_f=A_f\vec{n}_f$ and $\vec{S}_{c,f}=\sigma_{c,f}\vec{S}_f$. The reference direction is from owner towards neighbour internally and outward at a boundary. In 1D the start and end normals are $-1$ and $+1$. Negating a boundary area does not create a neighbour.

References: [Mesh guide](FVM1D/Mesh1D/Mesh1D.md) · [header](../include/cfd/mesh/mesh1d/fv_mesh1d.hpp) · [implementation](../src/mesh/mesh1d/fv_mesh1d.cpp).

## Face geometry, gradients and physical transfer

For an internal face, $O$ and $N$ abbreviate $O(f)$ and $N(f)$; the subscript $F$ denotes the face centre, not the index $f$. Locally $\vec{r}_O=\vec{r}_{O(f)}^{\mathrm{cell}}$, $\vec{r}_N=\vec{r}_{N(f)}^{\mathrm{cell}}$ and $\vec{r}_F=\vec{r}_f$; a boundary has no neighbour. Vector notation does not imply a multidimensional implementation. See [mesh geometry](#mesh-geometry) and [face orientation](#face-orientation).

| Concept and scope | Math | LaTeX | Comment | C++ code by role |
|---|---|---|---|---|
| Owner centre position | $\vec{r}_O$ | `\vec{r}_O` | `vec(r_O)` | 1D via `mesh.Cell_Center_Coord(c)` for the owner |
| Neighbour centre position | $\vec{r}_N$ | `\vec{r}_N` | `vec(r_N)` | 1D via `mesh.Cell_Center_Coord(c)` for the neighbour |
| Local face centre position | $\vec{r}_F$ | `\vec{r}_F` | `vec(r_F)` | 1D via `mesh.Face_Coord(f)` |
| Owner-centre to face-centre distance | $d_{OF}$ | `d_{OF}` | `d_OF` | `mesh.d_OF(f)` |
| Neighbour-centre to face-centre distance, internal only | $d_{NF}$ | `d_{NF}` | `d_NF` | `mesh.d_NF(f)` |
| Owner-to-neighbour displacement | $\vec{d}_{ON}$ | `\vec{d}_{ON}` | `vec(d_ON)` | — |
| Magnitude of that displacement | $d_{ON}$ | `d_{ON}` | `d_ON` | `mesh.d_ON(f)` |
| Owner-to-neighbour unit direction | $\vec{e}_{ON}$ | `\vec{e}_{ON}` | `vec(e_ON)` | 1D component `mesh.e_ON(f)` |
| Angle between centre-line direction and face normal | $\theta_f$ | `\theta_f` | `theta_f` | — |
| Scalar field, including a transported scalar | $\phi$ | `\phi` | `phi` | Field interpretation, not a fixed storage name |
| Gradient vector of the scalar at the face | $\vec{g}_f$ | `\vec{g}_f` | `vec(g_f)` | — |
| Isotropic diffusion coefficient | $\gamma$ | `\gamma` | `gamma` | — |
| Face diffusion coefficient | $\gamma_f$ | `\gamma_f` | `gamma_f` | Local `gamma_face` in `Diffusion` |
| Physical flux-density vector at the face | $\vec{J}_f$ | `\vec{J}_f` | `vec(J_f)` | — |
| Signed normal flux density | $J_{n,f}$ | `J_{n,f}` | `J_n[f]` | — |
| Positive-coordinate flux density in 1D | $J_{x,f}$ | `J_{x,f}` | `J_x[f]` | Possible scalar or `Vector1D::x` sample, by caller convention |
| Signed integrated transfer rate, positive leaving the owner | $Q_f$ | `Q_f` | `Q_f` | — |
| Internal-face conductance, not flux | $D_f$ | `D_f` | `D_f` | No local `D_f`; `diffusive_flux_factor` equals $-D_f$ in 1D |

$\vec{d}_{ON}=\vec{r}_N-\vec{r}_O$, $\vec{d}_{OF}=\vec{r}_F-\vec{r}_O$, $\vec{d}_{NF}=\vec{r}_F-\vec{r}_N$, $d_{ON}=\lVert\vec{d}_{ON}\rVert$ and $\vec{e}_{ON}=\vec{d}_{ON}/d_{ON}$ for positive separation. The centre-line direction is not generally the face normal. Neither a neighbour nor its direction exists at a boundary.

For isotropic diffusion, Fick's law includes the physical negative sign: $\vec{g}_f=(\nabla\phi)_f$ and $\vec{J}_f=-\gamma_f\vec{g}_f$. The normal component is $J_{n,f}=\vec{J}_f\cdot\vec{n}_f$. Face quadrature gives $Q_f\approx\vec{J}_f\cdot\vec{S}_f=A_fJ_{n,f}$. For the implemented internal 1D face, the nonnegative conductance is $D_f=\gamma_f(\vec{S}_f\cdot\vec{e}_{ON})/d_{ON}$, and the signed multiplier of $(\phi_N-\phi_O)$ is `diffusive_flux_factor = -D_f`. For heat conduction, flux density, transfer rate and conductance have units of W/m², W and W/K respectively.

### Illustrative multidimensional split

This is notation, not a prescribed reconstruction or an implemented feature.

| Concept and scope | Math | LaTeX | Comment | C++ code by role |
|---|---|---|---|---|
| Area vector component parallel to the centre line | $\vec{S}_f^{\parallel}$ | `\vec{S}_f^{\parallel}` | `vec(S_f_parallel)` | — |
| Area vector component perpendicular to the centre line | $\vec{S}_f^{\perp}$ | `\vec{S}_f^{\perp}` | `vec(S_f_perp)` | — |

References: [Mesh guide](FVM1D/Mesh1D/Mesh1D.md) · [Field guide](FVM1D/Field1D/Field1D.md) · [mesh implementation](../src/mesh/mesh1d/fv_mesh1d.cpp) · [diffusion declaration](../include/cfd/finite_volume/fvm/fvm1d/diffusion1d.hpp) · [diffusion assembly](../src/finite_volume/fvm/fvm1d/diffusion1d.cpp).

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
| Volumetric source density for a specified scalar property | $S_\phi$ | `S_\phi` | — | — |
| Extensive total of a specified scalar property | $\Phi_{\text{total}}$ | `\Phi_{\text{total}}` | — | — |
| Pressure, not a flattened cell index | $p$ | `p` | `p` | — |

For a cell [region and volume](#mesh-geometry), $\bar q_c=V_c^{-1}\int_{\Omega_c}q\,dV$. The outward transfer sum is $\sum_{f\in\mathcal F(c)}\sigma_{c,f}Q_f$. Apply the [incidence sign](#face-orientation) once. Use [physical transfer notation](#face-geometry-gradients-and-physical-transfer) for scalar fields, diffusion coefficients and fluxes.

In a physical balance where $\phi$ represents a specified scalar property per unit mass, $\rho\phi$ is its amount per unit volume and $\Phi_{\text{total}}=\int_V\rho\phi\,\mathrm{d}V$ is its extensive total. The total may be abbreviated locally as $\Phi$ when defined. If this amount per unit volume is the conserved density, $q=\rho\phi$; this is not an identity for every scalar field $\phi$.

The generic volumetric source density $s$ and property-specific $S_\phi$ are scoped conventions. $S_\phi$ is positive for production, negative for consumption and zero when there is no net volumetric source. Its volume integral is a production or consumption rate, not a source density.

**Legacy spellings, not alternatives.** In the older Field guide, `J_f` denoted the coordinate component $J_{x,f}$, not the vector or normal component. Where `F_f` meant the same oriented integrated transfer, use $Q_f$. Check the meaning before replacing either spelling.

Reference: [Field guide](FVM1D/Field1D/Field1D.md).

## Pending decisions

The following are **not approved alternatives**. They identify gaps or conflicts to resolve separately. Until resolved, use words for the affected quantity when a formula would require an unapproved symbol. Preserve literal identifiers when discussing code.

| Concept | Proposed or conflicting spelling | Decision needed |
|---|---|---|
| Short local name for cell count | Candidate C++ local `Nc` | Confirm the local naming convention against the source. This does not change $N_c$, `n_cells` or `mesh.N_Cells()`. |
| Uniform field multiplier or divisor | Legacy `a` for the parameter `scalar` conflicts with the grading anchor | Decide whether to keep a scoped reuse or assign a distinct field symbol. Do not silently rename either quantity. |

### Foundations proposals awaiting owner review

These are proposals and historical uses, not additions to the approved tables. The chapter references identify representative uses. Vector typography is standardised independently of the pending physical meanings. No C++ or comment mapping is established by these uses.

| Concept and scope | Proposed or historical spelling | Representative location and decision needed |
|---|---|---|
| Material properties | Proposed `c_p`, `\gamma` for conductivity, `\mu` | Chapter 2, “Which material properties”; decide property spellings, including the scoped use of generic diffusion coefficient `\gamma` for conductivity. |
| Moving surface velocity | Proposed `\vec{v}_s` | Chapter 10, moving surface; decide the surface-velocity spelling. |
| Physical velocity gradient | `\nabla\vec{u}` | Chapter 5, velocity-gradient table; decide notation and tensor index convention. |
| Stress tensor, traction and curl or circulation measures | Proposed `\boldsymbol{\sigma}`, `\vec{t}`; historical `\nabla\times\vec{u}`, `\mathrm{d}\vec{\ell}` | Chapters 4, 5 and 8, “How a stress tensor” and “A different boundary measurement”; decide reusable spellings and scope without confusing stress with incidence sign `\sigma_{c,f}`. |
| Mean free path, characteristic physical length and Knudsen number | Proposed `\lambda`, `L_{\mathrm{char}}`, `\mathrm{Kn}=\lambda/L_{\mathrm{char}}` | Chapter 2, “When does the continuum description become doubtful?”; decide the length convention separately from mesh spacing and represented interval length `L`. |
| Spatial differential operators | `\nabla`, `\nabla\cdot`, `\nabla\times`, `\nabla^2` | Chapter 5, “Reading the operators in a flow equation”; decide the remaining scope of these operators; the operator remains plain and the operand determines the result type. |
