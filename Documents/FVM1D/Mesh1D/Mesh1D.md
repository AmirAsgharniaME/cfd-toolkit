# FvMesh1D: One-Dimensional Finite-Volume Mesh Structure and Geometry

> **C++ implementation References**
>   - `FvMesh1D Class` — [fv_mesh1d.hpp](../../../include/cfd/mesh/mesh1d/fv_mesh1d.hpp) · [fv_mesh1d.cpp](../../../src/mesh/mesh1d/fv_mesh1d.cpp)

`FvMesh1D` turns the interval from [Domain1D.md](../Domain1D/Domain1D.md) and the face coordinates produced through [Grading_Type.md](Grading_Type.md) and [Grading1D.md](Grading1D.md) into a finite-volume mesh with positive cells, centres, volumes, unit face areas, owner-neighbour topology and directed face geometry.

## How to Read This Document

The class is described in three layers. Each layer answers a different question, and every public operation appears in the map in [Section 3.2](#32-map-every-public-operation-and-key-implementation-element) and is justified in [Section 1](#1-physics-control-volumes-and-faces-on-a-one-dimensional-region) and [Section 2](#2-mathematics-faces-cells-topology-and-signed-geometry).

| Layer | Question it answers | Section |
|---|---|---|
| **1. Physics** | What finite-volume object does the class represent, and why do its cells, faces and orientations have this form? | [Section 1](#1-physics-control-volumes-and-faces-on-a-one-dimensional-region) |
| **2. Mathematics** | What face sequence, cell geometry, topology and signed quantities describe that object, and which conditions keep them valid? | [Section 2](#2-mathematics-faces-cells-topology-and-signed-geometry) |
| **3. C++** | How is that description realised in the implementation, including its exact diagnostics and current move defect? | [Section 3](#3-c-implementation-physics-and-mathematics-in-code) |

The [symbol registry](../../CFD_Symbol_Registry.md) records shared notation. This is the final stage of the documented one-dimensional pipeline:

1. `Domain1D` fixes the closed interval and its length.
2. `GradingType` names the distribution of cell widths.
3. `Grading1D` converts a requested width contrast into a face sequence.
4. `FvMesh1D` turns that sequence into control volumes and provides their geometric and topological data.

The constructor boundary matters. The graded constructor passes its `grading_ratio` argument directly to `grading::Make_Faces_With_Local_Ratio()` as $r$; it does not convert $R$ to $r$. A caller who starts from $R$ can generate faces with `grading::Make_Faces_With_Total_Ratio()`; constructing `FvMesh1D` instead requires a calculated $r$, as [Grading1D.md](Grading1D.md) explains.

---

# 1. Physics: Control Volumes and Faces on a One-Dimensional Region

## 1.1 From a domain to a finite-volume mesh

The domain is the continuous region where the equations are posed. A finite-volume mesh divides that region into finitely many non-overlapping control volumes, or cells. Each cell is the region over which a conservation law is integrated; each shared face is the boundary across which the resulting flux is exchanged.

The mesh therefore answers two questions that the domain does not:

- **Where are the control-volume boundaries?** The answer is the ordered face sequence, including the two faces on the domain boundary.
- **Which cells meet at each face, and in which direction is a face oriented?** The answer is the owner-neighbour relationship and the signed face geometry.

The mesh is a subdivision of the domain. It does not enlarge, shrink or move the region: the first and last faces coincide with the domain endpoints, and the union of the cells is the whole interval.

## 1.2 Faces, cells and control-volume data

In one dimension, a cell is a positive-length interval between two consecutive faces. Its centre is the location at which a cell-centred unknown is stored. Its volume is its length because the implementation assumes a unit cross-sectional area. A face is the point separating two cells, or separating an end cell from the exterior; its area is the cross-sectional area through which a flux passes.

The mesh supplies four kinds of geometric data:

| Physical quantity | Role in a finite-volume method | Why it must be well formed |
|---|---|---|
| Face coordinate | Location where a face flux is evaluated | A non-finite or unordered face is not a boundary of a positive control volume |
| Cell centre | Storage location for a cell-centred unknown | A centre on or outside a face gives an unusable or signed centre-to-face distance |
| Cell volume | Integration measure for cell values and source terms | A zero or negative volume destroys the conservation balance |
| Face area | Multiplier converting flux density into flux | It represents the cross-section through which the flux crosses the face |

For this one-dimensional class the area is always one, but the mesh still exposes an area query so that flux expressions use a face-area quantity rather than an implicit assumption. A unit cross-section does not make face orientation irrelevant: the sign of the surface vector still determines which side a flux leaves.

## 1.3 Numbering, ownership and neighbour relationships

Faces are indexed $f=0,\dots,N_c$ in increasing coordinate order; cells are indexed $c=0,\dots,N_c-1$ in the same order, where $N_c$ is the cell count (see [mesh counts and indices](../../CFD_Symbol_Registry.md#mesh-counts-and-indices)). Cell $c$ is bounded by faces $c$ and $c+1$. Consequently:

- face zero belongs to the boundary at the domain start and is owned by the first cell;
- an internal face has a lower-indexed owner and a higher-indexed neighbour;
- face $N_c$ belongs to the boundary at the domain end and is owned by the last cell;
- a boundary face has no neighbour across the exterior.

Every face has exactly one owner, including each boundary face. The neighbour exists only on an internal face. This convention makes a flux sign independent of how a solver happens to loop over cells.

Cell-face incidence is likewise ordered. The bounding pair supports queries for the distance from the cell centre to either face.

The description is indexed rather than oriented: cells and faces are identified by index, and each face is attached to its cells by owner and neighbour index, so the same description carries over to unstructured 2D and 3D meshes where compass directions do not exist; it also matches the implementation, which uses no directional names.

### 1.3.1 Face-based addressing

The mesh provides face-to-cell addressing through `Owner_Index(f)` and `Neighbour_Index(f)`: for an internal face `f`, the owner is cell `f - 1` and the neighbour is cell `f`. Boundary faces have an owner and `Neighbour_Index(f)` returns `std::nullopt`. The reverse relation `Cell_Face_Indices(c)` returns `{c, c + 1}`; these indices are computed from the face and cell indices rather than stored in a connectivity table.

In a cell loop, each internal face is encountered from both incident cells. Conservation requires the same integrated transfer to enter their outward balances with opposite signs; independently evaluating it twice does not by itself guarantee agreement. A face loop can compute the transfer once and add it to one cell balance and subtract it from the other; a boundary face contributes to its owner according to the boundary condition. The owner and neighbour relation distinguishes the two cells in this one-dimensional mesh, and the same face loop structure applies to unstructured 2D and 3D meshes with connectivity supplied by the mesh. `FvMesh1D` provides the topology and geometry; the `Laplacian` assembly loops over internal faces using `Owner_Index(f)` and `Neighbour_Index(f)`, while boundary conditions are applied separately.

## 1.4 Orientation and flux conservation

In this 1D mesh an internal face has a directed area whose normal points from owner to neighbour. The face surface vector is the product of that unit normal and the face area. Reversing the perspective from owner to neighbour negates the surface vector.

This convention has a direct physical purpose. If the same diffusive flux is expressed once from the owner perspective and once from the neighbour perspective, the two contributions are exact negatives. What leaves one cell enters the other. The paired signs make that conservation identity explicit during matrix assembly and avoid evaluating a face flux twice with independently chosen orientations.

At face 0 the orientation points outward in the $-x$ direction; at face $N_c$ it points outward in the $+x$ direction. Boundary data are not part of the mesh, but an outward orientation gives boundary contributions a consistent sign when another component applies them.

In one dimension the internal owner-to-neighbour direction is positive and the boundary directions are negative at face 0 and positive at face $N_c$. The implementation checks the cell-centre ordering before selecting the internal directed-area sign.

## 1.5 A snapshot with stable query relationships

The mesh is constructed once and then queried. It takes a snapshot of the domain bounds and the face sequence. Later changes to the domain do not alter an existing mesh; a different spatial extent requires a new mesh.

The mesh also does not support assignment after construction. Fields and matrices hold references to a mesh, and non-owning views into its stored coordinates can outlive a local expression. Forbidding assignment prevents replacing the storage underneath an existing mesh reference. Copy construction produces an independent mesh; move construction transfers storage, subject to the implementation defect recorded in [Section 2.9](#29-copy-and-move-states) and [Section 3.13](#313-copy-and-move-construction).

## 1.6 What the mesh deliberately does not describe

`FvMesh1D` supplies geometry and connectivity only. It deliberately does not describe:

- boundary conditions or boundary values;
- finite-volume discretisation, interpolation or gradient schemes;
- diffusivity, material data or source terms;
- linear systems, solvers or time;
- units or the physical meaning of the coordinate.

Those belong to the components that consume the mesh. Keeping them outside the mesh lets one valid subdivision support different equations and numerical schemes.

The class is coordinate-agnostic: the same interval, faces, cells and distances apply whether the caller interprets the coordinate as $x$, $r$ or $\theta$. In higher dimensions, a Cartesian mesh can be formed from one-dimensional factors, but this class describes only one factor and creates no two- or three-dimensional product mesh.

## 1.7 Physical operations exposed by the mesh

The public interface follows the physical questions in this section:

| Physical question | Operation family |
|---|---|
| How was the mesh subdivided, and what is its extent? | uniform or graded construction; $N_c$ and $N_f$; start, end and length |
| Where are the stored geometry values? | face, centre, volume and area queries, including span views |
| Which cells belong to a face or a cell? | owner, neighbour and cell-face incidence |
| How far is a centre from a face or another centre? | cell-face, owner-face, neighbour-face and owner-neighbour distances |
| In which direction does an internal face point, and what is its signed area? | internal unit direction and surface vectors |
| How can the stored geometry be inspected as text? | mesh detail printing |

Copy and move construction preserve the mesh as a value while respecting the lifetime needs of components that bind to it; the exact present move behaviour is an implementation limitation rather than a physical property.

---

# 2. Mathematics: Faces, Cells, Topology and Signed Geometry

## 2.1 Symbols and the valid mesh

The approved [mesh indices](../../CFD_Symbol_Registry.md#mesh-counts-and-indices) are cell $c$, face $f$, and counts $N_c$ and $N_f$. Historical quotations and literal C++ retain their original names. These are mesh indices, not necessarily global identifiers, degrees of freedom or matrix rows. In 1D the logical index $i$ equals $c$ under matching zero-based contiguous numbering. The [structured cell field indexing convention](../../CFD_Symbol_Registry.md#structured-cell-field-indexing) describes conditional higher-dimensional mappings. General face connectivity needs no structured coordinates.

For this increasing-coordinate mesh, $O(f)=f-1$ and $N(f)=f$ on $1\le f<N_c$. Face $0$ belongs to cell $0$, face $N_c$ belongs to cell $N_c-1$, and neither has a neighbour. A single-cell mesh has two boundaries and no internal face. On an internal face the code checks $x_{N(f)}-x_{O(f)}>0$ and selects $+A_f$; it does not normalize that difference in `Sf()`. The boundary branches select $-A_f$ and $+A_f$. `e_ON()` separately divides the positive difference by itself. The [reference area](../../CFD_Symbol_Registry.md#face-orientation) satisfies $\mathbf S_f=A_f\mathbf n_f$, with opposite cell-outward signs on the two sides. In a non-orthogonal multidimensional mesh a centre displacement is not generally a face normal.

Let the [domain](../../CFD_Symbol_Registry.md#domain-and-boundary) be

$$
\Omega = [x_0, x_1], \qquad L = x_1 - x_0 > 0,
$$

with $N_c \ge 1$ cells. The 1D mesh has $N_f=N_c+1$ faces; see [mesh counts and indices](../../CFD_Symbol_Registry.md#mesh-counts-and-indices):

$$
x^{\mathrm{face}}_{0} = x_0 < x^{\mathrm{face}}_{1} < \dots < x^{\mathrm{face}}_{N_c} = x_1
$$

and $N_c$ cells indexed by $c=0,\dots,N_c-1$. Cell $c$ is the closed interval between consecutive faces,

$$
\Omega_c = [x^{\mathrm{face}}_{c}, x^{\mathrm{face}}_{c+1}],
$$

with width or one-dimensional volume

$$
Δx_c = x^{\mathrm{face}}_{c+1} - x^{\mathrm{face}}_{c} > 0,
$$

and represented centre

$$
x^{\mathrm{cell}}_{c} = \operatorname{fl}\!\left(\operatorname{midpoint}(x^{\mathrm{face}}_{c},x^{\mathrm{face}}_{c+1})\right),
$$

where `midpoint` is the operation implemented by `std::midpoint`. Each face has cross-sectional area

$$
A_f = 1, \qquad f=0,\dots,N_c.
$$

The notation agrees with the preceding documents: $R$ is the largest-to-smallest width ratio, $r$ is the exponent-step growth factor, $e_c$ is the cell exponent and $S$ is the exponent span, distinct from the face surface vector $S_f$. See [grading ratios](../../CFD_Symbol_Registry.md#grading-ratios), [grading exponents](../../CFD_Symbol_Registry.md#grading-indices-and-exponents), and [face orientation](../../CFD_Symbol_Registry.md#face-orientation). Those grading quantities determine the faces during graded construction; they are not stored in the mesh.

The cell interiors are pairwise disjoint. Together with the internal faces,
they cover the open domain:

$$
(x_0,x_1) = \left(\bigcup_{c=0}^{N_c-1} (x^{\mathrm{face}}_{c},x^{\mathrm{face}}_{c+1})\right) \cup \{x^{\mathrm{face}}_1,\dots,x^{\mathrm{face}}_{N_c-1}\}, \qquad (x^{\mathrm{face}}_{c},x^{\mathrm{face}}_{c+1})\cap(x^{\mathrm{face}}_{q},x^{\mathrm{face}}_{q+1})=\varnothing \quad (c\ne q).
$$

The previous revision equated the open domain with the union of cell interiors alone; that omitted the internal faces.

The boundary of the mesh consists of the two end faces:

$$
x^{\mathrm{face}}_{0}=x_0, \qquad x^{\mathrm{face}}_{N_c}=x_1.
$$

Interior faces $x^{\mathrm{face}}_{1},\dots,x^{\mathrm{face}}_{N_c-1}$ are shared by adjacent cells; this set is empty when $N_c=1$.

## 2.2 Stored state and derived quantities

The implementation stores four finite sequences:

| State | Mathematical content | Size after successful construction |
|---|---|---|
| face coordinates | $(x^{\mathrm{face}}_{0},\dots,x^{\mathrm{face}}_{N_c})$ | $N_c+1$ |
| cell centres | $(x^{\mathrm{cell}}_{0},\dots,x^{\mathrm{cell}}_{N_c-1})$ | $N_c$ |
| cell volumes | $(Δx_0,\dots,Δx_{N_c-1})$ | $N_c$ |
| face areas | $(A_0,\dots,A_{N_c})=(1,\dots,1)$ | $N_c+1$ |

Counts, extent and length are derived from these sequences:

$$
N_f=N_c+1,
$$

$$
x_0=x^{\mathrm{face}}_{0},\qquad x_1=x^{\mathrm{face}}_{N_c},\qquad L=x^{\mathrm{face}}_{N_c}-x^{\mathrm{face}}_{0}.
$$

The representation is not minimal. A width can be recovered from two faces, a centre can be recomputed by midpoint, and an area is known to be one in the current unit-area model. The implementation nevertheless stores all four arrays so each query reads the same constructed value and so the face area can be returned as mesh data. The geometry builder creates centres, widths and areas together from the authoritative face sequence.

For a fully valid state the relations

$$
Δx_c=x^{\mathrm{face}}_{c+1}-x^{\mathrm{face}}_{c},\qquad x^{\mathrm{face}}_{c}<x^{\mathrm{cell}}_{c}<x^{\mathrm{face}}_{c+1},\qquad A_f=1
$$

hold for every applicable index. After construction there is no public operation that changes a coordinate, volume or area. The move-constructor defect in [Section 2.9](#29-copy-and-move-states) can nevertheless leave the destination's area sequence empty, which is why the post-move invariants must be considered separately.

## 2.3 Construction maps

### 2.3.1 Uniform construction

For a uniform request $(x_0,x_1,N_c)$, the map is

$$
x^{\mathrm{face}}_{f}=
\begin{cases}
x_0, & f=0,\\
\operatorname{fl}_{64}\!\left(
  \operatorname{ld}(x_0)
  + \operatorname{ld}(L)\,\frac{\operatorname{ld}(f)}{\operatorname{ld}(N_c)}
\right), & 1\le f<N_c,\\
x_1, & f=N_c,
\end{cases}
$$

where $\operatorname{ld}(\cdot)$ promotes a value to `long double`, the intermediate expression is evaluated in that type, and $\operatorname{fl}_{64}(\cdot)$ rounds the result to `double`. The end faces are assigned directly from the domain, so they are exact. The interior faces are not accumulated from cell widths; each is evaluated from the start, the extent and its index. The requested nominal width is $L/N_c$, but a represented cell has width

$$
Δx_c=x^{\mathrm{face}}_{c+1}-x^{\mathrm{face}}_{c},
$$

which can differ from $L/N_c$ through rounding and through the separate endpoint anchoring.

The construction is a partial map defined only where the count checks and geometry invariants of [Section 2.4](#24-geometry-invariants-in-source-order) hold. It fails without producing a mesh if a count is invalid or if the represented faces cannot enclose valid centres.

### 2.3.2 Graded construction

For a grading pattern $g$, $N_c$ and constructor argument $r$, the map is

$$
(\Omega,N_c,g,r)\longmapsto
\operatorname{Make\_Faces}(\Omega,N_c,g,r)
\longmapsto
(x^{\mathrm{face}}_{0},\dots,x^{\mathrm{face}}_{N_c}),
$$

followed by the same geometry construction as the uniform path. [Grading1D.md](Grading1D.md) gives the complete exponent, weight and coordinate maps. The important interface fact is that `FvMesh1D` passes the argument named `grading_ratio` directly as $r$; it does not convert $R$ to $r$.

An earlier header comment described `grading_ratio` as the “Ratio between end-cell and start-cell widths”; the current comment identifies the local ratio. To request $R$, a caller computes $r$ as in [Section 2.4](Grading1D.md#24-ratio-conversion-as-a-partial-map) and supplies it to the mesh constructor. Supplying $R$ directly would make the generated width ratio $R^S$ in exact arithmetic, with $S$ determined by the pattern and $N_c$.

### 2.3.3 Uniform example

For $\Omega=[0,10]$ and $N_c=4$, both construction paths produce the same representable subdivision when the graded pattern has no contrast:

```
Face 0: 0.0
Face 1: 2.5
Face 2: 5.0
Face 3: 7.5
Face 4: 10.0

Cell widths:  [2.5, 2.5, 2.5, 2.5]
Cell centers: [1.25, 3.75, 6.25, 8.75]
```

This is the baseline used by the explicit uniform constructor, which avoids the grading machinery.

## 2.4 Geometry invariants in source order

The constructor path checks these conditions before a mesh state can be observed:

| ID | Condition | Mathematical content | Failure consequence |
|---|---|---|---|
| **V1** | `n_cells >= 1` | $N_c\ge 1$ | no control volume |
| **V2** | `n_cells < faces.max_size()` | $N_c+1$ faces fit the vector size domain | requested $N_f$ cannot be represented by the container |
| **V3** | at least two faces are supplied to geometry construction | $N_c+1\ge 2$ | no cell can be formed |
| **V4** | both bounding face coordinates are finite | $x^{\mathrm{face}}_{c},x^{\mathrm{face}}_{c+1}\in\mathbb{R}$ | a non-finite location cannot bound a cell |
| **V5** | width is finite and strictly positive | $0<Δx_c<\infty$ | a collapsed or reversed cell, or an unrepresentable difference |
| **V6** | midpoint is finite and strictly between its faces | $x^{\mathrm{face}}_{c}<x^{\mathrm{cell}}_{c}<x^{\mathrm{face}}_{c+1}$ and $x^{\mathrm{cell}}_{c}\in\mathbb{R}$ | no representable interior centre |
| **V7** | centres are strictly increasing | $x^{\mathrm{cell}}_{c-1}<x^{\mathrm{cell}}_{c}$ for $c>0$ | cell ordering is not represented |

V1 and V2 are checked in the uniform face generator. The graded path performs its own upstream checks before returning faces; see [Grading1D.md](Grading1D.md), V8–V17. V3–V7 are repeated in the shared geometry builder and therefore also validate faces arriving from grading.

V3 is defensive because both public constructors intend to create at least one cell. V4 and V5 check adjacent faces, so an unordered or non-finite pair is rejected even if later coordinates would otherwise look usable. V5 must check finiteness separately because a subtraction of two finite values can overflow to $+\infty$. V6 is a finite-precision condition: the exact midpoint of two distinct doubles can round to an endpoint, leaving no distinct representable interior centre. V7 is an explicit ordering check in the implementation even though V5 and V6 already place centres in disjoint, increasingly ordered cell intervals.

No tolerance is used in any condition. Widening the inequalities would change which represented sequences form a mesh and could admit cells whose computed centre or distance is not valid. Membership of the represented mesh is therefore exact for its stored face and centre values.

## 2.5 Face-to-cell topology

The owner map is defined for every face index:

$$
O(f)=
\begin{cases}
0, & f=0,\\
f-1, & 1\le f\le N_c.
\end{cases}
$$

Thus the start boundary is owned by cell zero, internal face $f$ is owned by cell $f-1$, and the end boundary is owned by cell $N_c-1$.

The neighbour map is defined only on internal faces:

$$
N(f)=f,\qquad 1\le f<N_c.
$$

Neither boundary has a neighbour; the implementation returns `std::nullopt` there. The cell-face incidence set is

$$
\mathcal F(c)=\{c,c+1\},\qquad c=0,\dots,N_c-1.
$$

These maps encode the incidence diagram

```
Faces:       0            1            2            3
             |   cell 0   |   cell 1   |   cell 2   |
Role:      boundary    internal     internal     boundary
```

No geometric comparison is needed to determine ownership: index order defines it. The geometry is checked during construction so that this index order agrees with increasing coordinates.

## 2.6 Indexed geometry and non-owning views

For valid indices, the indexed queries return

$$
\operatorname{Face\_Coord}(f)=x^{\mathrm{face}}_{f},
\qquad
\operatorname{Cell\_Center\_Coord}(c)=x^{\mathrm{cell}}_{c},
$$

$$
\operatorname{Cell\_Volume}(c)=Δx_c,
\qquad
\operatorname{Face\_Area}(f)=A_f.
$$

The span views return the stored sequences in order:

$$
(x^{\mathrm{face}}_{0},\dots,x^{\mathrm{face}}_{N_c}),\qquad(x^{\mathrm{cell}}_{0},\dots,x^{\mathrm{cell}}_{N_c-1}),\qquad(Δx_0,\dots,Δx_{N_c-1}).
$$

They do not copy the arrays. Indexed access and span access are different contracts: the indexed queries are bounds-checked, while a span's `operator[]` is not. The C++ standard span interface has no `.at()` member, so code using a span must check `size()` before unchecked indexing when the index is not known to be valid.

## 2.7 Distances

For cell $c$ and one of its bounding faces $f\in\{c,c+1\}$, the cell-face distance is

$$
D(c,f)=
\begin{cases}
x^{\mathrm{cell}}_{c}-x^{\mathrm{face}}_{c}, & f=c,\\
x^{\mathrm{face}}_{c+1}-x^{\mathrm{cell}}_{c}, & f=c+1.
\end{cases}
$$

Both quantities are positive for a valid cell. The implementation validates incidence before selecting the formula.

Let $O$, $N$ and $F$ denote the owner centre, neighbour centre and face centre, respectively; lowercase $f$ is the face index. The owner-face distance is defined for every valid face:

$$
d_{OF}(f)=D(O(f),f).
$$

For the two boundary faces and the internal faces, respectively, this gives:

$$
d_{OF}(f)=
\begin{cases}
x^{\mathrm{cell}}_{0}-x^{\mathrm{face}}_{0}, & f=0, \\
x^{\mathrm{face}}_{f}-x^{\mathrm{cell}}_{f-1}, & 1\le f<N_c, \\
x^{\mathrm{face}}_{N_c}-x^{\mathrm{cell}}_{N_c-1}, & f=N_c.
\end{cases}
$$

The neighbour-face distance is defined only for an internal face:

$$
d_{NF}(f)=D(N(f),f)=x^{\mathrm{cell}}_{f}-x^{\mathrm{face}}_{f},\qquad 1\le f<N_c.
$$

In exact arithmetic, the total owner-neighbour distance is

$$
d_{\mathrm{ON}}(f)=d_{OF}(f)+d_{NF}(f)
=x^{\mathrm{face}}_{f}-x^{\mathrm{cell}}_{f-1}+x^{\mathrm{cell}}_{f}-x^{\mathrm{face}}_{f}=x^{\mathrm{cell}}_{f}-x^{\mathrm{cell}}_{f-1},
\qquad 1\le f<N_c.
$$

In exact arithmetic this is the distance between the two adjacent cell centres, independent of the face position. The implementation subtracts each centre from the face and adds the results in `double`; rounding can make that result differ from a direct centre-to-centre subtraction. The previous revision described the two represented results as equal without this qualification. A boundary face has no neighbour and is outside the domain of $d_{NF}$ and $d_{\mathrm{ON}}$.

## 2.8 Unit direction and signed surface vectors

For an internal face $1\le f<N_c$, define

$$
\Delta x_f=x^{\mathrm{cell}}_{f}-x^{\mathrm{cell}}_{f-1}.
$$

The stored mesh ordering gives $\Delta x_f>0$, and the unit owner-to-neighbour direction is

$$
e_{\mathrm{ON}}(f)=\frac{\Delta x_f}{|\Delta x_f|}=1.
$$

The implementation computes the ratio from the centre coordinates and rejects $\Delta x_f\le 0$ rather than hard-coding the result. This is the centre-line direction; it coincides with the internal geometric normal on this mesh. The [general distinction](../../CFD_Symbol_Registry.md#face-geometry-gradients-and-physical-transfer) does not require that coincidence.

The signed face surface vector is

$$
S_f=
\begin{cases}
-A_0, & f=0,\\
+A_f, & 1\le f<N_c,\\
+A_{N_c}, & f=N_c.
\end{cases}
$$

The face-0 normal points outward in the $-x$ direction; the face-$N_c$ normal points outward in the $+x$ direction; an internal normal coincides with the owner-to-neighbour direction on this mesh (see [Section 1.3](#13-numbering-ownership-and-neighbour-relationships)). With unit area, the area components have numerical values $-1$, $+1$ and $+1$, respectively. They remain area components, not definitions of unit normals.

The two perspective helpers are

$$
S_f^{\mathrm{owner}}=S_f,
\qquad
S_f^{\mathrm{neighbour}}=-S_f.
$$

Thus owner and neighbour integrated transfers formed with the same coordinate flux-density component satisfy

$$
\text{flux}^{\mathrm{neighbour}}=-\text{flux}^{\mathrm{owner}}.
$$

This identity follows from the opposite area components when the same flux density is used. It applies to internal faces in the physical balance; do not multiply an already signed transfer by either area again. The helpers also accept boundary faces, although no boundary neighbour exists.

## 2.9 Copy and move states

Copy construction creates a componentwise copy of all four stored sequences. The copy has independent storage and the same valid geometry.

Move construction is intended to transfer the three primary sequences: faces, centres and volumes. The current constructor swaps only those three vectors. It does not swap the face-area vector. For an ordinary valid mesh moved into a new object:

- the destination has the old faces, centres and volumes;
- the destination has an empty face-area sequence;
- the source has empty faces, centres and volumes;
- the source retains the old face-area sequence.

Therefore the moved-from mesh has

$$
N_c=0,\qquad N_f=0,
$$

and extent queries fail because the face sequence is empty. The moved-to mesh still has the expected nonzero counts and working coordinate queries, but a valid area index passes its explicit count check and then fails in the area vector's bounds check. This is an implementation defect, not a consequence of the mathematical mesh definition.

The moved-from state is not wholly empty in the physical sense of storage: it retains face areas while reporting zero faces. Consequently, a statement that every vector is empty after a move is false in the current code.

## 2.10 Detail printing

Detail printing emits the start and end coordinates, counts, and a table containing each cell's face $c$ coordinate, centre, face $c+1$ coordinate and volume. It does not change the mesh. Coordinates and centres are formatted in fixed notation with six digits after the decimal point; volumes are formatted in scientific notation with six digits after the decimal point. Stream formatting flags and precision are restored after the table on normal completion. If stream output throws, restoration is not guaranteed. The previous revision stated restoration without that qualification. The mesh rejects printing when its face sequence is empty, which identifies the ordinary moved-from state.

---

# 3. C++ Implementation: Physics and Mathematics in Code

## 3.1 Files, namespace and division of code

| Header | Implementation | Namespace |
|---|---|---|
| `include/cfd/mesh/mesh1d/fv_mesh1d.hpp` | `src/mesh/mesh1d/fv_mesh1d.cpp` | `cfd::mesh` |

The header declares the class, the public geometry and topology API, the four stored vectors, and several inline queries. The implementation file defines the constructors, move constructor, validation and construction helpers, extent queries, indexed geometry, incidence, distances, signed geometry and printing. Face generation is delegated to `grading::Make_Faces_With_Local_Ratio()` from [Grading1D.md](Grading1D.md).

The two internal helpers live in an anonymous namespace in the implementation file. They are construction details, not public API, and have internal linkage.

## 3.2 Map: every public operation and key implementation element

| C++ element | Physics ([Section 1](#1-physics-control-volumes-and-faces-on-a-one-dimensional-region)) | Mathematics ([Section 2](#2-mathematics-faces-cells-topology-and-signed-geometry)) | Implementation role |
|---|---|---|---|
| `face_coords_` | face locations ([Section 1.2](#12-faces-cells-and-control-volume-data)) | $(x^{\mathrm{face}}_{0},\dots,x^{\mathrm{face}}_{N_c})$ ([Section 2.1](#21-symbols-and-the-valid-mesh)–2.2) | authoritative coordinate sequence |
| `cell_center_coords_` | cell storage locations ([Section 1.2](#12-faces-cells-and-control-volume-data)) | $(x^{\mathrm{cell}}_{0},\dots,x^{\mathrm{cell}}_{N_c-1})$ ([Section 2.2](#22-stored-state-and-derived-quantities)) | validated midpoint sequence |
| `cell_volumes_` | control-volume integration measures ([Section 1.2](#12-faces-cells-and-control-volume-data)) | $(Δx_0,\dots,Δx_{N_c-1})$ ([Section 2.2](#22-stored-state-and-derived-quantities)) | represented face differences |
| `face_areas_` | cross-sectional flux areas ([Section 1.2](#12-faces-cells-and-control-volume-data)) | $(A_0,\dots,A_{N_c})=(1,\dots,1)$ ([Section 2.2](#22-stored-state-and-derived-quantities)) | initialized unit areas; omitted by the current move constructor |
| `FvMesh1D(domain, n_cells)` | uniform subdivision ([Section 1.1](#11-from-a-domain-to-a-finite-volume-mesh)–1.2) | uniform face map followed by V1–V7 ([Section 2.3.1](#231-uniform-construction), [Section 2.4](#24-geometry-invariants-in-source-order)) | delegates faces to `make_uniform_faces()`, then builds geometry |
| `FvMesh1D(domain, n_cells, grading_type, grading_ratio)` | graded subdivision ([Section 1.1](#11-from-a-domain-to-a-finite-volume-mesh)–1.2) | `Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, grading_ratio)` followed by V3–V7 ([Section 2.3.2](#232-graded-construction), [Section 2.4](#24-geometry-invariants-in-source-order)) | delegates to `grading::Make_Faces_With_Local_Ratio()` and passes `grading_ratio` unchanged as $r$ |
| copy constructor | independent mesh value ([Section 1.5](#15-a-snapshot-with-stable-query-relationships)) | componentwise copy of all four sequences ([Section 2.9](#29-copy-and-move-states)) | defaulted |
| move constructor | transfer of mesh storage ([Section 1.5](#15-a-snapshot-with-stable-query-relationships)) | intended transfer, with the documented missing-area defect ([Section 2.9](#29-copy-and-move-states)) | custom `noexcept`; swaps three vectors only |
| copy and move assignment | forbidden rebinding of mesh storage ([Section 1.5](#15-a-snapshot-with-stable-query-relationships)) | state cannot be replaced after binding ([Section 2.9](#29-copy-and-move-states)) | deleted |
| `N_Cells()` | number of control volumes ([Section 1.2](#12-faces-cells-and-control-volume-data)) | $N_c$ from centre count ([Section 2.2](#22-stored-state-and-derived-quantities)) | inline, `noexcept` |
| `N_Faces()` | number of bounding faces ([Section 1.2](#12-faces-cells-and-control-volume-data)) | $N_f=N_c+1$ after ordinary construction ([Section 2.2](#22-stored-state-and-derived-quantities)) | inline, `noexcept` |
| `Start_Coord()` | start of the meshed region ([Section 1.1](#11-from-a-domain-to-a-finite-volume-mesh)) | $x^{\mathrm{face}}_{0}$ ([Section 2.2](#22-stored-state-and-derived-quantities)) | checked front of face sequence |
| `End_Coord()` | end of the meshed region ([Section 1.1](#11-from-a-domain-to-a-finite-volume-mesh)) | $x^{\mathrm{face}}_{N_c}$ ([Section 2.2](#22-stored-state-and-derived-quantities)) | checked back of face sequence |
| `Length()` | represented extent ([Section 1.1](#11-from-a-domain-to-a-finite-volume-mesh)) | $x^{\mathrm{face}}_{N_c}-x^{\mathrm{face}}_{0}$ ([Section 2.2](#22-stored-state-and-derived-quantities)) | difference of the two extent queries |
| `Owner_Index(f)` | owner cell of every face ([Section 1.3](#13-numbering-ownership-and-neighbour-relationships)) | owner map ([Section 2.5](#25-face-to-cell-topology)) | checked inline index map |
| `Neighbour_Index(f)` | cell across an internal face ([Section 1.3](#13-numbering-ownership-and-neighbour-relationships)) | partial neighbour map ([Section 2.5](#25-face-to-cell-topology)) | checked inline map returning `std::optional` |
| `e_ON(f)` | internal owner-to-neighbour direction ([Section 1.4](#14-orientation-and-flux-conservation)) | $\Delta x_f/\lvert\Delta x_f\rvert=1$ ([Section 2.8](#28-unit-direction-and-signed-surface-vectors)) | checked coordinate-derived unit component |
| `Face_Coords()` | face-location access ([Section 1.7](#17-physical-operations-exposed-by-the-mesh)) | sequence $(x^{\mathrm{face}}_{0},\dots,x^{\mathrm{face}}_{N_c})$ ([Section 2.6](#26-indexed-geometry-and-non-owning-views)) | non-owning `std::span` view |
| `Cell_Center_Coords()` | centre access ([Section 1.7](#17-physical-operations-exposed-by-the-mesh)) | sequence $(x^{\mathrm{cell}}_{0},\dots,x^{\mathrm{cell}}_{N_c-1})$ ([Section 2.6](#26-indexed-geometry-and-non-owning-views)) | non-owning `std::span` view |
| `Cell_Volumes()` | volume access ([Section 1.7](#17-physical-operations-exposed-by-the-mesh)) | sequence $(Δx_0,\dots,Δx_{N_c-1})$ ([Section 2.6](#26-indexed-geometry-and-non-owning-views)) | non-owning `std::span` view |
| `Face_Area(f)` | flux cross-section ([Section 1.2](#12-faces-cells-and-control-volume-data)) | $A_f$ ([Section 2.6](#26-indexed-geometry-and-non-owning-views)) | checked face-index query into the area vector |
| `Face_Coord(f)` | one face location ([Section 1.2](#12-faces-cells-and-control-volume-data)) | $x^{\mathrm{face}}_{f}$ ([Section 2.6](#26-indexed-geometry-and-non-owning-views)) | checked indexed access |
| `Cell_Center_Coord(c)` | one cell centre ([Section 1.2](#12-faces-cells-and-control-volume-data)) | $x^{\mathrm{cell}}_{c}$ ([Section 2.6](#26-indexed-geometry-and-non-owning-views)) | checked indexed access |
| `Cell_Volume(c)` | one cell volume ([Section 1.2](#12-faces-cells-and-control-volume-data)) | $Δx_c$ ([Section 2.6](#26-indexed-geometry-and-non-owning-views)) | checked indexed access |
| `Cell_Face_Indices(c)` | the two bounding faces ([Section 1.3](#13-numbering-ownership-and-neighbour-relationships)) | $\{c,c+1\}$ ([Section 2.5](#25-face-to-cell-topology)) | checked incidence query |
| `d_CF(c,f)` | centre-to-bounding-face distance ([Section 1.2](#12-faces-cells-and-control-volume-data)) | $D(c,f)$ ([Section 2.7](#27-distances)) | checks incidence, then selects the difference for face $c$ or $c+1$ |
| `d_OF(f)` | owner-centre-to-face distance ([Section 1.7](#17-physical-operations-exposed-by-the-mesh)) | $d_{OF}(f)$ ([Section 2.7](#27-distances)) | delegates to incidence query for `Owner_Index(f)` |
| `d_NF(f)` | neighbour-centre-to-face distance ([Section 1.7](#17-physical-operations-exposed-by-the-mesh)) | $d_{NF}(f)$ ([Section 2.7](#27-distances)) | internal-face check, then incidence query |
| `d_ON(f)` | owner-to-neighbour centre distance ([Section 1.7](#17-physical-operations-exposed-by-the-mesh)) | $d_{OF}+d_{NF}$ ([Section 2.7](#27-distances)) | sum of the two centre-face distances |
| `Sf(f)` | signed directed face area ([Section 1.4](#14-orientation-and-flux-conservation)) | $S_f$ ([Section 2.8](#28-unit-direction-and-signed-surface-vectors)) | boundary signs and checked internal orientation |
| `Sf_Owner(f)` | surface vector from owner side ([Section 1.4](#14-orientation-and-flux-conservation)) | $S_f^{\mathrm{owner}}$ ([Section 2.8](#28-unit-direction-and-signed-surface-vectors)) | delegates to `Sf(f)` |
| `Sf_Neighbour(f)` | surface vector from neighbour side ([Section 1.4](#14-orientation-and-flux-conservation)) | $S_f^{\mathrm{neighbour}}=-S_f$ ([Section 2.8](#28-unit-direction-and-signed-surface-vectors)) | negates `Sf(f)` |
| `Print_Details(output)` | readable geometry inspection ([Section 1.7](#17-physical-operations-exposed-by-the-mesh)) | table of $x^{\mathrm{face}}_{c},x^{\mathrm{cell}}_{c},x^{\mathrm{face}}_{c+1},Δx_c$ ([Section 2.10](#210-detail-printing)) | checked, format-preserving output |
| `make_uniform_faces` (internal) | uniform subdivision ([Section 1.1](#11-from-a-domain-to-a-finite-volume-mesh)) | face map and V1–V2 ([Section 2.3.1](#231-uniform-construction), [Section 2.4](#24-geometry-invariants-in-source-order)) | anonymous-namespace helper |
| `build_cell_geometry` (internal) | cells, centres, volumes and areas ([Section 1.2](#12-faces-cells-and-control-volume-data)) | V3–V7 and construction of $(x^{\mathrm{cell}}_{c},Δx_c,A_f)$ ([Section 2.2](#22-stored-state-and-derived-quantities), [Section 2.4](#24-geometry-invariants-in-source-order)) | anonymous-namespace helper shared by both constructors |

## 3.3 Private state and invariants

```cpp
private:
    std::vector<double> face_coords_;
    std::vector<double> cell_center_coords_;
    std::vector<double> cell_volumes_;
    std::vector<double> face_areas_;
```

The four vectors are the stored sequences of [Section 2.2](#22-stored-state-and-derived-quantities). Keeping them private makes the construction path the only way to create ordinary mesh geometry and prevents callers from independently changing a face without rebuilding its cell centre and volume.

There is no public mutator. Once construction returns, an ordinary mesh keeps the same coordinates, centres, volumes and areas for its lifetime. Assignment is deleted because components hold mesh references and non-owning views ([Section 1.5](#15-a-snapshot-with-stable-query-relationships)).

The class does not enforce all relations in a dedicated `Validate()` query after construction. It relies on the validating construction helpers and on ordinary copy construction. The current move constructor breaks the relation for `face_areas_`, so the nominal class invariant is not preserved by every constructor currently present in the source ([Section 2.9](#29-copy-and-move-states)).

## 3.4 Uniform construction

The public declaration is

```cpp
/// \brief Constructs a uniform 1D finite-volume mesh.
/// \param domain Spatial domain interval [x_start, x_end].
/// \param n_cells Number of cells (control volumes).
FvMesh1D(const geometry::Domain1D& domain, std::size_t n_cells);
```

The constructor is

```cpp
FvMesh1D::FvMesh1D(const geometry::Domain1D& domain, std::size_t n_cells)
    : face_coords_(make_uniform_faces(domain, n_cells))
{
    build_cell_geometry(face_coords_, cell_center_coords_, cell_volumes_, face_areas_);
}
```

The member initializer constructs the face sequence. The constructor body then derives centres, volumes and areas from that sequence. If either helper throws, the `FvMesh1D` object never completes construction.

The face generator is

```cpp
std::vector<double> make_uniform_faces(
    const geometry::Domain1D& domain,
    std::size_t n_cells)
{
    if (n_cells == 0UL)
        throw std::invalid_argument(
            "FvMesh1D: cell count must be at least one.");

    std::vector<double> faces;
    if (n_cells >= faces.max_size())
        throw std::length_error(
            "FvMesh1D: requested face count is too large.");

    faces.resize(n_cells + 1UL);

    const long double first = domain.Start_Coord();
    const long double extent = domain.Length();
    const long double count = static_cast<long double>(n_cells);

    faces.front() = domain.Start_Coord();
    faces.back() = domain.End_Coord();

    for (FaceId f = 1; f < n_cells; ++f)
    {
        faces[f] = static_cast<double>(
            first + extent * static_cast<long double>(f) / count);
    }

    return faces;
}
```

The zero-count branch implements V1 and throws `std::invalid_argument` with `"FvMesh1D: cell count must be at least one."`. The `max_size()` branch implements V2 and throws `std::length_error` with `"FvMesh1D: requested face count is too large."`. The check is against the vector size limit; an allocation inside that limit can still fail with `std::bad_alloc`.

The generator assigns `front()` and `back()` directly from the domain endpoints, implementing exact endpoint anchoring in [Section 2.3.1](#231-uniform-construction). Every interior face uses `long double` arithmetic for the weighted position and is then cast back to `double`, implementing the rounded map of [Section 2.3.1](#231-uniform-construction). `FaceId` is a `std::size_t` alias, so the loop index has the same type as $N_f$.

## 3.5 Graded construction

The public declaration is

```cpp
/// \brief Constructs a graded (non-uniform) 1D finite-volume mesh.
/// \param domain Spatial domain interval [x_start, x_end].
/// \param n_cells Number of cells (control volumes).
/// \param grading_type Expansion/contraction grading profile.
/// \param grading_ratio Ratio between end-cell and start-cell widths.
///
/// Face generation is delegated to `grading::Make_Faces_With_Local_Ratio`. `n_cells == 1`
/// is accepted for every grading type and yields the same single cell as
/// the uniform constructor.
FvMesh1D(
    const geometry::Domain1D& domain,
    std::size_t n_cells,
    GradingType grading_type,
    double grading_ratio
);
```

The constructor is

```cpp
FvMesh1D::FvMesh1D(
    const geometry::Domain1D& domain,
    std::size_t n_cells,
    GradingType grading_type,
    double grading_ratio)
    : face_coords_(cfd::mesh::grading::Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, grading_ratio))
{
    build_cell_geometry(face_coords_, cell_center_coords_, cell_volumes_, face_areas_);
}
```

`grading_ratio` is passed unchanged as the fourth argument of `Make_Faces_With_Local_Ratio()`. In the notation of [Grading1D.md](Grading1D.md), that fourth argument is $r$. The constructor performs no total-ratio conversion.

The parameter comment in the excerpt above is historical; the current header identifies the local ratio. Callers must pass $r$, or compute it from their intended $R$ first. See also [Section 3.14](Grading1D.md#314-relationships-to-other-components).

The grading function checks $N_c$, vector size limit, factor, pattern and representability of the generated faces. Its exact checks and messages are documented in [Grading1D.md](Grading1D.md). The mesh constructor then applies V3–V7 again while constructing cell geometry.

## 3.6 Shared geometry construction and validation

```cpp
void build_cell_geometry(
    const std::vector<double>& face_coords,
    std::vector<double>& cell_center_coords,
    std::vector<double>& cell_volumes,
    std::vector<double>& face_areas)
{
    if (face_coords.size() < 2UL)
        throw std::invalid_argument(
            "FvMesh1D: requires at least two faces (>= 1 cell).");

    const std::size_t n_cells = face_coords.size() - 1UL;
    const std::size_t n_faces = face_coords.size();

    cell_center_coords.resize(n_cells);
    cell_volumes.resize(n_cells);
    face_areas.resize(n_faces, 1.0);

    for (CellId c = 0; c < n_cells; ++c)
    {
        const double face_p = face_coords[c];           // Lower-indexed face of cell c
        const double face_p_plus_1 = face_coords[c + 1]; // Higher-indexed face of cell c

        if (!std::isfinite(face_p) || !std::isfinite(face_p_plus_1))
            throw std::invalid_argument(
                "FvMesh1D: face coordinates must be finite.");

        const double cell_width = face_p_plus_1 - face_p;

        if (cell_width <= 0.0 || !std::isfinite(cell_width))
            throw std::invalid_argument(
                "FvMesh1D: faces must increase strictly with finite cell widths.");

        const double cell_center_coord =
            std::midpoint(face_p, face_p_plus_1);

        if (!std::isfinite(cell_center_coord) ||
            cell_center_coord <= face_p ||
            cell_center_coord >= face_p_plus_1)
            throw std::invalid_argument(
                "FvMesh1D: cell has no distinct representable interior center.");

        if (c > 0 && cell_center_coord <= cell_center_coords[c - 1])
            throw std::invalid_argument(
                "FvMesh1D: cell centers must be strictly increasing.");

        cell_center_coords[c] = cell_center_coord;
        cell_volumes[c] = cell_width;
    }
}
```

The helper is shared so the two constructors cannot produce different centre and volume conventions from the same face sequence ([Section 2.2](#22-stored-state-and-derived-quantities)). Its branches implement V3–V7 in the order of [Section 2.4](#24-geometry-invariants-in-source-order):

| Check | Invariant | Exception and exact message |
|---|---|---|
| `face_coords.size() < 2UL` | V3 | `std::invalid_argument`: `FvMesh1D: requires at least two faces (>= 1 cell).` |
| either bounding face is non-finite | V4 | `std::invalid_argument`: `FvMesh1D: face coordinates must be finite.` |
| width is non-positive or non-finite | V5 | `std::invalid_argument`: `FvMesh1D: faces must increase strictly with finite cell widths.` |
| midpoint is non-finite or not strictly interior | V6 | `std::invalid_argument`: `FvMesh1D: cell has no distinct representable interior center.` |
| current centre is not greater than the previous one | V7 | `std::invalid_argument`: `FvMesh1D: cell centers must be strictly increasing.` |

The width check orders `cell_width <= 0.0` before `!std::isfinite(cell_width)`; either a collapsed/reversed interval or an overflowed finite difference reaches the same exception. The centre uses `std::midpoint()`, implementing the midpoint map in [Section 2.1](#21-symbols-and-the-valid-mesh) without directly averaging the coordinates of faces $c$ and $c+1$, which can overflow for large same-sign coordinates.

`face_areas.resize(n_faces, 1.0)` initializes every newly appended area to one, implementing $A_f=1$ in [Section 2.1](#21-symbols-and-the-valid-mesh). The helper writes each centre and volume only after all checks for that cell pass. If a later cell fails, the temporary output vectors may already contain earlier values, but they belong to a constructor whose object never completes and are not observable as a valid mesh.

The helper has no public declaration. Its anonymous-namespace placement keeps both the validation order and the geometry construction local to `fv_mesh1d.cpp`.

## 3.7 Counts and extents

```cpp
[[nodiscard]] std::size_t N_Cells() const noexcept
{
    return cell_center_coords_.size();
}

[[nodiscard]] std::size_t N_Faces() const noexcept
{
    return face_coords_.size();
}
```

These inline queries report $N_c$ and $N_f$ as the stored sizes in [Section 2.2](#22-stored-state-and-derived-quantities). They are `noexcept` because `std::vector::size()` cannot throw. On an ordinary moved-from mesh they both return zero; on the current moved-to mesh they return the transferred counts while `face_areas_` remains empty ([Section 2.9](#29-copy-and-move-states)).

The extent queries are

```cpp
double FvMesh1D::Start_Coord() const
{
    if (face_coords_.empty())
        throw std::logic_error("FvMesh1D: mesh is empty (moved-from).");

    return face_coords_.front();
}

double FvMesh1D::End_Coord() const
{
    if (face_coords_.empty())
        throw std::logic_error("FvMesh1D: mesh is empty (moved-from).");

    return face_coords_.back();
}

double FvMesh1D::Length() const
{
    return End_Coord() - Start_Coord();
}
```

`Start_Coord()` and `End_Coord()` return $x^{\mathrm{face}}_{0}$ and $x^{\mathrm{face}}_{N_c}$ when a face sequence exists. An empty face sequence throws `std::logic_error` with `"FvMesh1D: mesh is empty (moved-from)."`. `Length()` calls both endpoints, so it inherits the same rejection and otherwise returns the represented length $x^{\mathrm{face}}_{N_c}-x^{\mathrm{face}}_{0}$ of [Section 2.2](#22-stored-state-and-derived-quantities). It does not cache or return a requested length.

## 3.8 Owner and neighbour topology

```cpp
[[nodiscard]] CellId Owner_Index(FaceId f) const
{
    if (f >= N_Faces())
    {
        throw std::out_of_range("Invalid face index");
    }

    return (f == 0) ? 0 : f - 1;
}

[[nodiscard]] std::optional<CellId> Neighbour_Index(FaceId f) const
{
    if (f >= N_Faces())
    {
        throw std::out_of_range("Invalid face index");
    }

    if (f == 0 || f == N_Cells())
    {
        return std::nullopt;
    }

    return CellId{f};
}
```

These inline functions implement the maps of [Section 2.5](#25-face-to-cell-topology). Both first compare the face index with `N_Faces()`, so an index outside $0,\dots,N_c$ throws `std::out_of_range` with `"Invalid face index"` on an ordinary mesh.

The face argument is a mesh face index. The returned `CellId` is a cell index in this mesh connectivity, not a cell object, face index, logical coordinate, field storage offset, degree of freedom, matrix row, or guaranteed persistent global ID. Connectivity in other mesh layouts can be explicit. Both accessors throw `std::out_of_range` for an invalid face.

`Owner_Index(f)` always returns a cell index for a valid face. At face zero it returns cell zero; otherwise it returns $f-1$, including at the end boundary $f=N_c$. `Neighbour_Index(f)` returns `std::nullopt` at faces zero and $N_c$, and cell $f$ at every internal face. The optional result makes the absent neighbour an explicit state rather than a sentinel cell index.

On an ordinary moved-from mesh, `N_Faces()` is zero, so every face index is rejected by the explicit bounds check. On the moved-to mesh, the face sequence is intact and these topology queries operate normally.

## 3.9 Span views and indexed geometry queries

The three non-owning views are

```cpp
[[nodiscard]] std::span<const double> Face_Coords() const noexcept
{
    return face_coords_;
}

[[nodiscard]] std::span<const double> Cell_Center_Coords() const noexcept
{
    return cell_center_coords_;
}

[[nodiscard]] std::span<const double> Cell_Volumes() const noexcept
{
    return cell_volumes_;
}
```

Each returns a view over its stored vector without copying, implementing the sequence access of [Section 2.6](#26-indexed-geometry-and-non-owning-views). The views are `const`, so they do not permit mutation through the returned span. They are `noexcept` because constructing a span from a vector does not throw.

These views do not expose `face_areas_`. Areas are queried by index through `Face_Area()`. The spans refer to the vectors' elements and do not own them. Moving a mesh transfers the face, centre and volume storage to the destination, so existing spans refer to elements now owned by that destination and must not outlive it. The previous revision stated that moving the source invalidates these spans; the vector swaps transfer their element storage instead.

The indexed queries are

```cpp
[[nodiscard]] double Face_Area(FaceId f) const;

[[nodiscard]] double Face_Coord(FaceId f) const
{
    return face_coords_.at(f);
}

[[nodiscard]] double Cell_Center_Coord(CellId c) const
{
    return cell_center_coords_.at(c);
}

[[nodiscard]] double Cell_Volume(CellId c) const
{
    return cell_volumes_.at(c);
}
```

The coordinate, centre and volume queries implement the corresponding indexed maps in [Section 2.6](#26-indexed-geometry-and-non-owning-views) using `std::vector::at()`, so an out-of-range index throws `std::out_of_range`. They do not add a second explicit check or change the diagnostic produced by the vector.

The area definition is

```cpp
double FvMesh1D::Face_Area(FaceId f) const
{
    if (f >= N_Faces())
    {
        throw std::out_of_range("Invalid face index in Face_Area query");
    }
    return face_areas_.at(f);
}
```

The explicit check produces `"Invalid face index in Face_Area query"` when $f\ge N_c+1$ in an ordinary mesh. It then uses the checked vector access for the valid index. This two-step check has an observable consequence for the current move defect: a moved-to mesh has $N_c+1$ faces but an empty area vector, so a face index smaller than `N_Faces()` passes the explicit check and then throws from `face_areas_.at(f)` ([Section 2.9](#29-copy-and-move-states)). A moved-from mesh has zero faces, so even index zero fails the explicit check.

## 3.10 Cell-face incidence and distances

```cpp
std::array<FaceId, 2> FvMesh1D::Cell_Face_Indices(CellId c) const
{
    if (c >= N_Cells())
        throw std::out_of_range("FvMesh1D: cell index out of range.");

    return {c, c + 1};
}

double FvMesh1D::d_CF(CellId c, FaceId f) const
{
    const auto faces = Cell_Face_Indices(c);
    if (f != faces[0] && f != faces[1])
        throw std::out_of_range("FvMesh1D: face is not incident to cell.");

    return f == faces[0] ? Cell_Center_Coord(c) - Face_Coord(f)
                         : Face_Coord(f) - Cell_Center_Coord(c);
}
```

`Cell_Face_Indices()` implements $\{c,c+1\}$ from [Section 2.5](#25-face-to-cell-topology). An invalid cell throws `std::out_of_range` with `"FvMesh1D: cell index out of range."`. The returned array is ordered by increasing face index and coordinate.

`d_CF()` first obtains the bounding pair and rejects a face that is not incident to the cell with `std::out_of_range` and `"FvMesh1D: face is not incident to cell."`. This check also rejects an invalid face for a valid cell. For face $c$ it returns $x^{\mathrm{cell}}_{c}-x^{\mathrm{face}}_{c}$; for face $c+1$ it returns $x^{\mathrm{face}}_{c+1}-x^{\mathrm{cell}}_{c}$, implementing the two cases of $D(c,f)$ in [Section 2.7](#27-distances).

The owner and neighbour distances are

```cpp
[[nodiscard]] double FvMesh1D::d_OF(FaceId f) const
{
    return d_CF(Owner_Index(f), f);
}

[[nodiscard]] double FvMesh1D::d_NF(FaceId f) const
{
    if (f == 0 || f >= N_Cells())
        throw std::out_of_range("FvMesh1D: face is not internal.");

    return d_CF(*Neighbour_Index(f), f);
}

[[nodiscard]] double FvMesh1D::d_ON(FaceId f) const
{
    return d_OF(f) + d_NF(f);
}
```

`d_OF()` implements $d_{OF}$ for every valid face by asking the owner cell for its incident-face distance. `Owner_Index()` supplies the invalid-face diagnostic if needed. Boundaries are included because every boundary face has an owner.

`d_NF()` implements $d_{NF}$ only on $1\le f<N_c$. The explicit condition rejects both boundaries and out-of-range faces with `std::out_of_range` and `"FvMesh1D: face is not internal."`. It then dereferences the optional returned by `Neighbour_Index()`, which is known to hold a cell because the face is internal.

`d_ON()` implements the sum $d_{OF}+d_{NF}$ from [Section 2.7](#27-distances). Its internal-face restriction comes from `d_NF()`, so a boundary call throws that function's diagnostic rather than adding an independent check.

## 3.11 Internal unit direction

The header declaration and definition are

```cpp
[[nodiscard]] double e_ON(FaceId f) const
{
    if (f == 0 || f >= N_Cells())
    {
        throw std::out_of_range("FvMesh1D::e_ON: face is not internal.");
    }

    // Owner is the lower-indexed cell, neighbour is the higher-indexed cell
    CellId owner = f - 1;
    CellId neighbour = f;

    // Get cell center coordinates
    double x_owner = cell_center_coords_[owner];
    double x_neighbour = cell_center_coords_[neighbour];

    // Compute direction vector from owner to neighbour
    double dx = x_neighbour - x_owner;

    // Mesh validation: neighbour must be strictly greater than owner
    if (dx <= 0.0)
    {
        throw std::logic_error(
            "FvMesh1D::e_ON: invalid mesh ordering—neighbour cell center must be "
            "strictly greater than owner cell center");
    }

    // Unit vector in 1D: e_ON = dx / |dx|
    // Since dx > 0, |dx| = dx, so e_ON = dx / dx = +1.0
    double distance = dx;  // In 1D, |dx| = dx when dx > 0
    return dx / distance;  // Always +1.0 in valid 1D mesh
}
```

The first branch defines the domain of $e_{\mathrm{ON}}$ as internal faces $1\le f<N_c$. A boundary or out-of-range index throws `std::out_of_range` with `"FvMesh1D::e_ON: face is not internal."`.

For an internal face the code reads the two adjacent centre coordinates, computes $\Delta x_f$, and rejects $\Delta x_f\le 0$ with `std::logic_error` and the exact message

```text
FvMesh1D::e_ON: invalid mesh ordering—neighbour cell center must be strictly greater than owner cell center
```

For a valid mesh, $\Delta x_f>0$, so the returned ratio is one. The validation cannot normally fail after successful construction because V7 established strictly increasing centres. It remains a local defensive check if the stored ordering is corrupted or observed after an unsupported state change.

## 3.12 Signed surface vectors

The header declaration is

```cpp
[[nodiscard]] double Sf(FaceId f) const;
```

The implementation is

```cpp
[[nodiscard]] double FvMesh1D::Sf(FaceId f) const
{
    // ========================================================================
    // Purpose: Compute the surface vector component for face f.
    //
    // Surface vector Sf represents the directed area of a face:
    //   Sf = unit_normal × face_area
    //
    // Convention:
    //   - For internal faces: normal points from owner → neighbour
    //   - For boundary faces: normal points outward from domain
    //
    // In 1D Cartesian:
    //   - Face 0 (start boundary): normal = -1.0 (outward = toward -x)
    //   - Face N (end boundary):   normal = +1.0 (outward = toward +x)
    //   - Internal faces: unit_normal = +1.0 (x_neighbour > x_owner)
    //   - Sf = normal × face_area
    //
    // For internal faces the coordinate difference checks the ordering;
    // the positive sign is then selected directly, not by normalisation.
    // In more dimensions the centre displacement need not be a face normal.
    // ========================================================================

    // Boundary face: start (f == 0)
    if (f == 0)
    {
        // Normal points outward from domain (toward -x direction)
        double area = Face_Area(f);
        return -1.0 * area;  // Outward = negative direction
    }

    // Boundary face: end (f == N_Cells())
    if (f >= N_Cells())
    {
        // Validate face index
        if (f != N_Cells())
        {
            throw std::out_of_range(
                "FvMesh1D::Sf: face index out of range");
        }

        // Normal points outward from domain (toward +x direction)
        double area = Face_Area(f);
        return +1.0 * area;  // Outward = positive direction
    }

    // Internal face: owner → neighbour convention
    // Owner is always the lower-indexed cell adjacent to face f
    // Neighbour is always the higher-indexed cell
    CellId owner = f - 1;
    CellId neighbour = f;

    // Get cell center coordinates
    double x_owner = cell_center_coords_[owner];
    double x_neighbour = cell_center_coords_[neighbour];

    // Compute direction vector from owner to neighbour
    double dx = x_neighbour - x_owner;

    // Mesh validation: neighbour coordinate must be strictly greater than owner
    // If this fails, the mesh is invalid or mis-ordered, and face normal is undefined
    if (dx <= 0.0)
    {
        throw std::logic_error(
            "FvMesh1D::Sf: invalid mesh ordering—neighbour cell center must be "
            "strictly greater than owner cell center");
    }

    // In 1D, the unit normal from owner to neighbour is:
    //   n̂ = dx / |dx| = dx / dx = +1.0  (since dx > 0)
    //
    // Surface vector is:
    //   Sf = n̂ × face_area = 1.0 × face_area
    //
    // For a unit cross-section in 1D, face_area = 1.0, so Sf = +1.0.

    double area = Face_Area(f);
    return 1.0 * area;  // Always +1.0 for internal face in 1D unit mesh
}
```

The branches implement the piecewise map of [Section 2.8](#28-unit-direction-and-signed-surface-vectors):

| Index | Branch | Result |
|---|---|---|
| $f=0$ | start boundary | $-A_0$ |
| $1\le f<N_c$ | internal | $+A_f$, after checking $\Delta x_f>0$ |
| $f=N_c$ | end boundary | $+A_{N_c}$ |
| $f>N_c$ | out-of-range branch | `std::out_of_range` with `FvMesh1D::Sf: face index out of range` |

The implementation accepts both boundaries. Earlier header comments called `Sf()` an internal-face query and said boundaries throw; those comments have been corrected. Face zero returns the outward negative area, face $N_c$ returns the outward positive area, and only indices greater than $N_c$ are rejected by `Sf()` itself. Face zero calls `Face_Area(0)` before any range branch; the end face calls `Face_Area(f)` after checking that the index is not greater than $N_c$.

On an internal face, the ordering check throws `std::logic_error` with

```text
FvMesh1D::Sf: invalid mesh ordering—neighbour cell center must be strictly greater than owner cell center
```

For a valid mesh the internal branch returns $+A_f$. The multiplication by one records the unit-normal component without adding a second rounding step.

The perspective helpers are

```cpp
[[nodiscard]] double FvMesh1D::Sf_Owner(FaceId f) const
{
    // Owner-outward area component; Sf also handles both boundaries.
    return Sf(f);
}

[[nodiscard]] double FvMesh1D::Sf_Neighbour(FaceId f) const
{
    // Negation gives the neighbour-outward area on an internal face.
    // At a boundary this is only a negated value; no neighbour exists.
    return -Sf(f);
}
```

These implement the relations in [Section 2.8](#28-unit-direction-and-signed-surface-vectors):

$$
S_f^{\mathrm{owner}}=S_f, \qquad S_f^{\mathrm{neighbour}}=-S_f.
$$

Neither helper contains a separate internal-face check. Consequently both accept boundaries through `Sf()`. At an internal face, their values are opposite; at either boundary, the neighbour helper returns the negation of the outward boundary vector even though the face has no neighbour.

## 3.13 Copy and move construction

The declarations are

```cpp
FvMesh1D(const FvMesh1D&) = default;
FvMesh1D(FvMesh1D&& other) noexcept;
FvMesh1D& operator=(const FvMesh1D&) = delete;
FvMesh1D& operator=(FvMesh1D&&) = delete;
~FvMesh1D() = default;
```

Copy construction is defaulted and therefore copies `face_coords_`, `cell_center_coords_`, `cell_volumes_` and `face_areas_` componentwise. The copy owns independent vectors and represents the same valid mesh ([Section 2.9](#29-copy-and-move-states)).

The move definition is

```cpp
FvMesh1D::FvMesh1D(FvMesh1D&& other) noexcept
{
    face_coords_.swap(other.face_coords_);
    cell_center_coords_.swap(other.cell_center_coords_);
    cell_volumes_.swap(other.cell_volumes_);
}
```

The constructor swaps the face, centre and volume vectors. It does not swap `face_areas_`. For a default-constructed destination of this constructor, `face_areas_` is initially empty. After the move:

| State | Faces | Centres | Volumes | Areas |
|---|---|---|---|---|
| destination | old source faces | old source centres | old source volumes | empty |
| source | empty | empty | empty | old source areas |

This is the implementation defect described in [Section 2.9](#29-copy-and-move-states). `N_Cells()` and `N_Faces()` report the transferred counts on the destination and zero on the source, while `Face_Area()` on the destination reaches `face_areas_.at(f)` with an empty vector. The source retains an area vector whose size no longer agrees with its reported zero faces. Copy construction does not have this defect.

Both assignment operators are deleted. A mesh may be constructed by copy or move, but an existing mesh cannot be rebound to another mesh's storage. Assignment therefore cannot silently replace referenced data. A move transfers the storage behind existing spans to the destination, so its lifetime governs those spans; a reference to the source mesh still refers to the moved-from object ([Section 1.5](#15-a-snapshot-with-stable-query-relationships), [Section 3.9](#39-span-views-and-indexed-geometry-queries)). The previous revision described span lifetime solely in terms of the source mesh object's lifetime, which does not account for a move.

The destructor is defaulted and destroys all four vectors normally.

## 3.14 Geometry detail printing

```cpp
void FvMesh1D::Print_Details(std::ostream& output) const
{
    const auto flags = output.flags();
    const auto precision = output.precision();

    if (face_coords_.empty())
        throw std::logic_error("FvMesh1D: mesh is empty (moved-from).");

    output << std::fixed << std::setprecision(6)
           << "FvMesh1D Geometry Details\n"
           << "=========================\n"
           << "Domain bounds: [" << Start_Coord() << ", " << End_Coord() << "]\n"
           << "Cells (N):     " << N_Cells() << '\n'
           << "Faces (N+1):   " << N_Faces() << "\n\n"
           << "Cell    Face[p]          Center[p]        Face[p+1]        Volume (dx)\n";

    for (std::size_t i = 0; i < N_Cells(); ++i)
    {
        output << std::fixed << std::setprecision(6)
               << std::setw(4) << i << "    "
               << std::setw(14) << face_coords_[i] << "    "
               << std::setw(14) << cell_center_coords_[i] << "    "
               << std::setw(14) << face_coords_[i + 1] << "    "
               << std::scientific << std::setprecision(6)
               << std::setw(14) << cell_volumes_[i] << '\n';
    }

    output.flags(flags);
    output.precision(precision);
}
```

The function records the stream's formatting flags and precision before changing them and restores both at the end on normal completion. An exception during output bypasses those final restoration calls. Coordinates and centres use `std::fixed` with precision six; each volume switches to `std::scientific` with precision six. `std::setw(4)` and `std::setw(14)` set field widths for the following insertion only, implementing the column layout described in [Section 2.10](#210-detail-printing).

The empty-face check throws `std::logic_error` with `"FvMesh1D: mesh is empty (moved-from)."`. On a current moved-to mesh the face sequence is present, so printing succeeds without accessing the missing area vector.

## 3.15 Qualifiers and diagnostics

The declaration qualifiers record which operations can fail and how long the
returned views remain tied to the mesh:

| Qualifier or declaration | Meaning in this class |
|---|---|
| `[[nodiscard]]` | Applied to every returning query except `Print_Details`. Ignoring a count, coordinate, area, topology result or geometric value discards information the caller requested. |
| `const` | Every query and `Print_Details` is a const member. A query does not change the stored vectors. |
| `noexcept` | `N_Cells()`, `N_Faces()`, the three span accessors and the move constructor are declared `noexcept`. The coordinate, topology, geometry and printing operations are not, because they validate indices or throw on an empty mesh. |
| `= default` on copy construction and destruction | Copy construction copies the four vectors into a new object. Destruction releases the vectors normally. |
| Custom move construction | The declaration is `noexcept`, but the definition transfers only three of the four vectors ([Section 2.9](#29-copy-and-move-states), [Section 3.13](#313-copy-and-move-construction)). |
| Deleted copy and move assignment | Neither form of assignment exists, so an existing object cannot rebind its storage ([Section 1.5](#15-a-snapshot-with-stable-query-relationships)). |

Construction can fail in `make_uniform_faces()`, `grading::Make_Faces_With_Local_Ratio()` or
`build_cell_geometry()`. A failed constructor produces no object. There are no
public mutators, so `FvMesh1D` has no validate-then-commit operation to compare
with a partially changed state. This differs from mutable classes that must
leave an existing object unchanged after a rejected update.

The source-defined diagnostics are:

| Operation or helper | Exception | Exact message |
|---|---|---|
| Uniform face helper, zero count | `std::invalid_argument` | `"FvMesh1D: cell count must be at least one."` |
| Uniform face helper, unrepresentable allocation count | `std::length_error` | `"FvMesh1D: requested face count is too large."` |
| Shared geometry helper, fewer than two faces | `std::invalid_argument` | `"FvMesh1D: requires at least two faces (>= 1 cell)."` |
| Shared geometry helper, non-finite face | `std::invalid_argument` | `"FvMesh1D: face coordinates must be finite."` |
| Shared geometry helper, non-positive or non-finite width | `std::invalid_argument` | `"FvMesh1D: faces must increase strictly with finite cell widths."` |
| Shared geometry helper, non-interior or non-finite centre | `std::invalid_argument` | `"FvMesh1D: cell has no distinct representable interior center."` |
| Shared geometry helper, non-increasing centres | `std::invalid_argument` | `"FvMesh1D: cell centers must be strictly increasing."` |
| `Start_Coord()`, `End_Coord()`, `Length()`, `Print_Details()` | `std::logic_error` | `"FvMesh1D: mesh is empty (moved-from)."` |
| `Owner_Index()`, `Neighbour_Index()` | `std::out_of_range` | `"Invalid face index"` |
| `Face_Area()` | `std::out_of_range` | `"Invalid face index in Face_Area query"` |
| `Cell_Face_Indices()` | `std::out_of_range` | `"FvMesh1D: cell index out of range."` |
| `d_CF()` for a non-incident face | `std::out_of_range` | `"FvMesh1D: face is not incident to cell."` |
| `d_NF()` for a boundary face | `std::out_of_range` | `"FvMesh1D: face is not internal."` |
| `e_ON()` for a boundary face | `std::out_of_range` | `"FvMesh1D::e_ON: face is not internal."` |
| `e_ON()` for unordered centres | `std::logic_error` | `"FvMesh1D::e_ON: invalid mesh ordering—neighbour cell center must be strictly greater than owner cell center"` |
| `Sf()` beyond the last face | `std::out_of_range` | `"FvMesh1D::Sf: face index out of range"` |
| `Sf()` for unordered centres | `std::logic_error` | `"FvMesh1D::Sf: invalid mesh ordering—neighbour cell center must be strictly greater than owner cell center"` |

`Face_Coord()`, `Cell_Center_Coord()` and `Cell_Volume()` delegate invalid
indices to `std::vector::at()`. They throw `std::out_of_range`, but the
standard library supplies `what()`; this source does not define that text.
`Face_Area()` adds its own face check before calling `face_areas_.at(f)`. A
move-constructed destination can therefore pass the face-count check and then
throw from `std::vector::at()` because its area vector is empty ([Section 2.9](#29-copy-and-move-states)).

`d_OF()` delegates to `Owner_Index()` and
`d_CF()`. `d_ON()` delegates to both face-distance operations,
so an invalid face reaches the owner error first and a boundary face reaches
the neighbour error after the owner distance succeeds. `Sf_Owner()` and
`Sf_Neighbour()` delegate to `Sf()` without an additional check. These paths
are consequences of the definitions in [Section 3.10](#310-cell-face-incidence-and-distances)–[Section 3.12](#312-signed-surface-vectors).

`Print_Details()` does not format numeric error text. It sets `std::fixed` or
`std::scientific` and precision six, and restores the stream's flags and
precision after a normal return. It does not install
`std::locale::classic()` and does not use `max_digits10`; the displayed values
therefore follow the stream's locale and are rounded to six digits after the
decimal point in the selected notation. If the stream has an exception mask
that makes an insertion throw, the normal restoration statements are not
reached.

## 3.16 Design decisions

| Decision | Alternative not taken | Why (see also) |
|---|---|---|
| Store faces, centres, volumes and areas | Recompute all derived geometry from face coordinates on every query | Construction performs the representability checks once and indexed queries return stored values. The four arrays must remain mutually consistent ([Section 2.2](#22-stored-state-and-derived-quantities), [Section 2.4](#24-geometry-invariants-in-source-order)). |
| Use face indices to define topology | Store an explicit owner-neighbour table or a cell-to-face container | In this one-dimensional mesh, internal face $f$ has owner $f-1$ and neighbour $f$, while faces $0$ and $N_c$ are boundaries. The arrays already encode this order ([Section 2.5](#25-face-to-cell-topology)). |
| Make the lower-indexed adjacent cell the owner | Choose ownership independently of index order | A single index convention fixes both topology and orientation. For an internal face, the owner is cell $f-1$ and the neighbour is cell $f$ ([Section 1.3](#13-numbering-ownership-and-neighbour-relationships), [Section 2.5](#25-face-to-cell-topology)). |
| Validate orientation from cell-centre coordinates | Hard-code `e_ON` and `Sf` without checking order | The code checks that the neighbour centre coordinate is strictly greater than the owner centre coordinate before deriving the unit direction. This preserves the owner-to-neighbour contract and exposes inconsistent geometry ([Section 2.8](#28-unit-direction-and-signed-surface-vectors)). |
| Check strict face and centre ordering without a tolerance | Accept small negative widths or coincident centres | A tolerance changes which face sequences form a valid mesh. Positive width and distinct interior centres are the stated invariants V1–V7 ([Section 2.4](#24-geometry-invariants-in-source-order)). |
| Return `std::span<const double>` views | Return the private vectors or copy an array on every call | A span gives zero-copy read access and keeps ownership in the mesh. The view is valid only while the owning mesh object lives and its storage is not replaced ([Section 1.5](#15-a-snapshot-with-stable-query-relationships), [Section 2.6](#26-indexed-geometry-and-non-owning-views)). |
| Store a unit area for every face | Omit face area because this class is one-dimensional | Flux expressions retain the face-area factor used by the finite-volume formulation. The value is still stored and queried as a geometric field ([Section 1.2](#12-faces-cells-and-control-volume-data), [Section 2.2](#22-stored-state-and-derived-quantities)). |
| Permit copy construction | Delete every copy operation | A copy owns independent arrays and represents the same valid mesh, so it does not alias the original mesh's storage ([Section 2.9](#29-copy-and-move-states)). |
| Delete both assignment operators | Permit an existing mesh to be rebound | Fields, matrices and spans may refer to a mesh. Assignment would replace the vectors behind an established reference or view ([Section 1.5](#15-a-snapshot-with-stable-query-relationships), [Section 3.17](#317-relationships-in-the-one-dimensional-pipeline)). |
| Provide a hand-written move constructor | Default the move constructor | The source provides no justification for the custom swaps. A defaulted move would transfer all four vectors; the current custom definition omits `face_areas_` and creates the defect in [Section 2.9](#29-copy-and-move-states). |
| Share `build_cell_geometry()` after either face generator | Duplicate centre, volume, area and validation logic in both constructors | Both construction paths must apply the same V1–V7 checks and produce the same stored quantities for an accepted face sequence ([Section 2.3](#23-construction-maps), [Section 2.4](#24-geometry-invariants-in-source-order)). |
| Keep grading and flux work outside the class | Add boundary conditions, interpolation or discretisation to `FvMesh1D` | The class represents geometry and topology. Flux expressions consume its quantities, but choosing a scheme or boundary condition belongs to later components ([Section 1.6](#16-what-the-mesh-deliberately-does-not-describe)). |

## 3.17 Relationships in the one-dimensional pipeline

The construction chain is:

1. [Domain1D.md](../Domain1D/Domain1D.md) supplies the
   authoritative endpoints $x_0$ and $x_1$ and the represented length
   $L = x_1 - x_0$.
2. [Grading_Type.md](Grading_Type.md) names the
   distribution pattern $g$ and determines the exponent pattern used by the
   grading functions.
3. [Grading1D.md](Grading1D.md) converts a requested
   width contrast $R$ to $r$ when that conversion is
   needed, then generates the ordered face sequence $x^{\mathrm{face}}_{0},\ldots,x^{\mathrm{face}}_{N_c}$.
4. `FvMesh1D` accepts the domain and either calls its uniform face helper or
   passes the graded inputs to `grading::Make_Faces_With_Local_Ratio()`. It then derives cell
   centres, cell volumes, face areas, topology, distances and signed face
   geometry.

The graded constructor does not interpret `grading_ratio` as the total
contrast $R$. It passes the argument unchanged as $r$. For positive exponent
span $S$, a caller starting from $R$ can compute $r=R^{1/S}$, subject to
representability checks ([Section 2.3](#23-construction-maps), [Section 3.5](#35-graded-construction)).

The mesh is a snapshot of the domain bounds. Changing the domain after
construction does not update the mesh. Conversely, `FvMesh1D` owns its four
vectors, so changing the original domain does not invalidate spans returned
from the mesh.

In the repository, `Field1D` and `FvMatrix1D` store a const `FvMesh1D`
reference and require the mesh object to outlive them. `BoundaryCondition1D`
does not store a mesh reference; its assembly context obtains the mesh from
the matrix for each application. This is why assignment is forbidden and why
the move-area defect matters: moving the referenced mesh or calling
`Face_Area()` on the destination can invalidate or break the geometry those
consumers expect ([Section 1.5](#15-a-snapshot-with-stable-query-relationships), [Section 2.9](#29-copy-and-move-states)).

`FvMesh1D` does not apply boundary conditions, evaluate fluxes, assemble a
matrix, choose interpolation, store material properties or advance time. It
provides the geometry, topology and orientation on which those later
operations depend ([Section 1.6](#16-what-the-mesh-deliberately-does-not-describe)).

## 3.18 Pitfalls and best practices

### 3.18.1 Passing $R$ where $r$ is required

```cpp
FvMesh1D mesh(domain, 5, GradingType::Forward, 10.0);
// `10.0` is r, so the represented end/start width contrast is near 10^4,
// not the requested total contrast R = 10.
```

The mesh constructor forwards the value to `grading::Make_Faces_With_Local_Ratio()` unchanged.
It does not convert $R$ to $r$.

*Best practice:* convert the total contrast first:

```cpp
#include <cmath>
const double r =
    std::pow(10.0, 1.0 / 4.0);
FvMesh1D mesh(domain, 5, GradingType::Forward, r);
```

See [Section 2.3.2](#232-graded-construction) and [Grading1D.md](Grading1D.md).

### 3.18.2 Expecting a mesh to follow later domain changes

```cpp
geometry::Domain1D domain(0.0, 1.0);
mesh::FvMesh1D mesh(domain, 10);
domain.Set_End_Coord(2.0);
// mesh.End_Coord() is still 1.0: the mesh took a snapshot.
```

The mesh stores the face coordinates produced at construction and has no link
that tracks later domain mutations.

*Best practice:* construct a new mesh after changing the domain, and rebuild
any component that references the old mesh. See [Section 1.5](#15-a-snapshot-with-stable-query-relationships) and [Section 3.4](#34-uniform-construction)–[Section 3.5](#35-graded-construction).

### 3.18.3 Calling `.at()` on a span

```cpp
auto volumes = mesh.Cell_Volumes();
double value = volumes.at(0);  // compile error: std::span has no at()
```

A `std::span` has `operator[]` and `size()`, but no checked `.at()` member.
Its `operator[]` does not perform the range check of `std::vector::at()`.

*Best practice:* use an index loop with `c < mesh.N_Cells()` for a span, or
call `mesh.Cell_Volume(c)` when a checked indexed query is wanted. See [Section 2.6](#26-indexed-geometry-and-non-owning-views)
and [Section 3.9](#39-span-views-and-indexed-geometry-queries).

### 3.18.4 Using `Face_Area()` after move construction

```cpp
mesh::FvMesh1D original(domain, 10);
mesh::FvMesh1D moved(std::move(original));
double area = moved.Face_Area(0);  // throws: destination area vector is empty
```

The custom move constructor swaps faces, centres and volumes but leaves
`face_areas_` in the source. The destination reports ten cells and eleven
faces yet has no stored areas.

*Best practice:* do not move an `FvMesh1D` that will be queried through
`Face_Area()` until the source defect is corrected. Copy construction
transfers all four vectors correctly. See [Section 2.9](#29-copy-and-move-states) and [Section 3.13](#313-copy-and-move-construction).

### 3.18.5 Treating a boundary face as an internal face

```cpp
double normal = mesh.e_ON(0);       // throws: face 0 is a boundary
double area = mesh.Sf(0);           // returns -1.0; it does not throw
double opposite = mesh.Sf_Neighbour(0);
// returns +1.0 even though face 0 has no neighbour
```

`e_ON()` explicitly rejects both boundaries. `Sf()` explicitly handles both
boundaries, as described by the current header.
`Sf_Owner()` and `Sf_Neighbour()` delegate to `Sf()` without a boundary check.

*Best practice:* test `Neighbour_Index(f)` before asking for an owner-to-neighbour
direction or neighbour perspective. Treat `Sf()` as boundary-aware geometry,
and do not call `Sf_Neighbour()` where no neighbour exists. See [Section 2.5](#25-face-to-cell-topology) and
[Section 2.8](#28-unit-direction-and-signed-surface-vectors).

### 3.18.6 Assuming stored lengths equal requested lengths

```cpp
auto domain =
    geometry::Domain1D::From_Start_And_Length(1.0e16, 4.0);
// The requested length is 4.0; use domain.Length() for the represented length.
mesh::FvMesh1D mesh(domain, 1);
// Use mesh.Length() and mesh.Cell_Volumes() for what the mesh represents.
```

Floating-point addition and subtraction can round an endpoint or a difference.
The domain endpoints and the mesh's face coordinates are authoritative.

*Best practice:* query the represented values from the domain or mesh instead
of reusing a requested length as though it were exact. See [Section 2.3](#23-construction-maps) and [Section 2.4](#24-geometry-invariants-in-source-order).

### 3.18.7 Indexing a span without checking its size

```cpp
auto volumes = mesh.Cell_Volumes();
double value = volumes[mesh.N_Cells()];  // out of bounds: undefined behaviour
```

The span accessor supplies a non-owning view. Subscripting does not validate
the index.

*Best practice:* keep the index below `N_Cells()` in a loop, or use
`Cell_Volume(c)` for a checked indexed query. See [Section 2.6](#26-indexed-geometry-and-non-owning-views) and [Section 3.9](#39-span-views-and-indexed-geometry-queries).

## 3.19 Complete C++20 usage example

The example uses only the current public interface and iterates spans by
index. It constructs a graded mesh from a requested total contrast $R$,
queries its geometry and topology, prints boundary-aware surface vectors, and
handles an invalid cell query.

```cpp
#include <cmath>
#include "cfd/geometry/domain/domain1d.hpp"
#include "cfd/mesh/grading_type.hpp"
#include "cfd/mesh/mesh1d/fv_mesh1d.hpp"
#include "cfd/mesh/mesh1d/grading1d.hpp"

#include <cstddef>
#include <exception>
#include <iostream>
#include <stdexcept>

int main()
{
    try
    {
        const auto domain =
            cfd::geometry::Domain1D::From_Start_And_Length(0.0, 10.0);
        constexpr std::size_t n_cells = 12;
        constexpr auto grading_type = cfd::mesh::GradingType::Backward;
        constexpr double total_ratio = 16.0;

        const double local_ratio = std::pow(total_ratio, 1.0 / static_cast<double>(n_cells - 1U));
        const cfd::mesh::FvMesh1D mesh(
            domain, n_cells, grading_type, local_ratio);

        std::cout << "Domain: [" << mesh.Start_Coord() << ", "
                  << mesh.End_Coord() << "]\n"
                  << "Length: " << mesh.Length() << '\n'
                  << "Cells: " << mesh.N_Cells()
                  << ", Faces: " << mesh.N_Faces() << '\n';

        const auto centres = mesh.Cell_Center_Coords();
        const auto volumes = mesh.Cell_Volumes();
        for (std::size_t c = 0; c < mesh.N_Cells(); ++c)
        {
            const auto bounds = mesh.Cell_Face_Indices(c);
            std::cout << "Cell " << c
                      << ": [" << mesh.Face_Coord(bounds[0])
                      << ", " << mesh.Face_Coord(bounds[1]) << "]"
                      << ", centre " << centres[c]
                      << ", volume " << volumes[c] << '\n';
        }

        for (std::size_t f = 0; f < mesh.N_Faces(); ++f)
        {
            const auto neighbour = mesh.Neighbour_Index(f);
            std::cout << "Face " << f
                      << ": coordinate " << mesh.Face_Coord(f)
                      << ", area " << mesh.Face_Area(f)
                      << ", owner " << mesh.Owner_Index(f)
                      << ", surface vector " << mesh.Sf(f);

            if (neighbour.has_value())
            {
                std::cout << ", neighbour " << *neighbour
                          << ", e_ON " << mesh.e_ON(f)
                          << ", owner distance "
                          << mesh.d_OF(f)
                          << ", neighbour distance "
                          << mesh.d_NF(f)
                          << ", d_ON " << mesh.d_ON(f)
                          << ", owner surface " << mesh.Sf_Owner(f)
                          << ", neighbour surface "
                          << mesh.Sf_Neighbour(f);
            }
            else
            {
                std::cout << ", boundary";
            }
            std::cout << '\n';
        }

        mesh.Print_Details(std::cout);

        try
        {
            (void)mesh.Cell_Face_Indices(mesh.N_Cells());
        }
        catch (const std::out_of_range& error)
        {
            std::cerr << "Rejected cell query: " << error.what() << '\n';
        }
    }
    catch (const std::exception& error)
    {
        std::cerr << "Mesh construction or query failed: "
                  << error.what() << '\n';
        return 1;
    }

    return 0;
}
```

The outer catch handles a rejected domain, conversion or construction. The
inner catch demonstrates the source-defined
`"FvMesh1D: cell index out of range."` diagnostic without allowing it to
terminate the example. The code never assigns the mesh and does not use
`std::views::enumerate`, which would require C++23.

## 3.20 Preserved earlier-revision records

The material in this section records content from the earlier version of this
document so that no fact, numeric value, message or example is lost. It is
historical documentation. Where an entry is labelled **superseded**, the
current contract is the one stated in [Section 1](#1-physics-control-volumes-and-faces-on-a-one-dimensional-region)–[Section 3.19](#319-complete-c20-usage-example).

### 3.20.1 Earlier graded-construction example

The graded constructor passes its $r$ directly to `grading::Make_Faces_With_Local_Ratio()` and builds cell geometry from the resulting faces, as described in [Section 2.3.2](#232-graded-construction). Consider this worked example:

```text
Domain: [0, 1]
N = 5
g = Forward (cells grow toward +x)
R = 10 (largest cell is 10× smallest)

Grading algorithm computes r ≈ 1.778

Exponent pattern: [0, 1, 2, 3, 4]
Relative weights: [1, 1.778, 3.161, 5.623, 10.0]
Normalized: [0.0416, 0.0738, 0.1312, 0.2334, 0.4150]

Resulting faces:
  Face 0: 0.0000  (exact start)
  Face 1: 0.0416
  Face 2: 0.1154
  Face 3: 0.2466
  Face 4: 0.4800
  Face 5: 1.0000  (exact end)

Cell widths: [0.0416, 0.0738, 0.1312, 0.2334, 0.5200]
Ratio check: 0.5200 / 0.0416 ≈ 12.5 ≈ 10 ✓ (within floating-point precision)
```

This record is **superseded**. The constructor passes `grading_ratio`
unchanged as $r$; it does not convert $R$ to $r$.
The displayed cell widths also do not agree with the displayed normalized
weights: the last listed width is `0.5200`, while the listed normalized last
weight is `0.4150`. The listed `12.5` contrast is not equal to `10` within
rounding at that precision. The current construction and validation rules are
in [Section 2.3.2](#232-graded-construction) and [Section 3.5](#35-graded-construction).

The earlier rationale for having both constructors was retained in the
current design: the uniform path avoids grading parameter overhead and
expresses the common equal-width case directly ([Section 3.4](#34-uniform-construction), [Section 3.16](#316-design-decisions)). The old text
also stated that a caller could generate face coordinates manually and pass
them to `FvMesh1D`:

```text
You can generate faces using Grading1D, then pass them to FvMesh1D. Or you
could generate faces manually (from an adaptive refinement algorithm, file
I/O, etc.) and still build a valid mesh.
```

That statement is **superseded**. The current public constructors accept a
domain and either a uniform $N_c$ or grading inputs. Neither accepts a
caller-supplied face vector. `grading::Make_Faces_With_Local_Ratio()` can be called directly to
obtain a face vector, but `FvMesh1D` does not expose a constructor that
consumes one.

### 3.20.2 Earlier move and copy explanation

The earlier document contained these declarations and explanations:

```cpp
FvMesh1D(const FvMesh1D&) = default;        // copy constructor: allowed
FvMesh1D(FvMesh1D&& other) noexcept;        // move constructor: custom
FvMesh1D& operator=(const FvMesh1D&) = delete;  // copy assignment: forbidden
FvMesh1D& operator=(FvMesh1D&&) = delete;      // move assignment: forbidden
```

```cpp
class NavierStokesSolver {
    FvMesh1D mesh_;          // owns a mesh instance
    std::span<const double> face_coords_;  // references into mesh_

    NavierStokesSolver(const geometry::Domain1D& domain, std::size_t n_cells)
        : mesh_(domain, n_cells),
          face_coords_(mesh_.Face_Coords())  // bind to mesh's data via span
    {}
};
```

The earlier text explained that assignment would invalidate the reference and
that copy construction creates independent data. It also said:

> Move construction swaps the three vectors with an rvalue, efficiently
> transferring ownership to a new FvMesh1D. A moved-from mesh is empty (all
> vectors cleared), and querying it throws `std::logic_error`.

The ownership and lifetime rationale remains valid ([Section 1.5](#15-a-snapshot-with-stable-query-relationships), [Section 2.9](#29-copy-and-move-states), [Section 3.13](#313-copy-and-move-construction),
[Section 3.17](#317-relationships-in-the-one-dimensional-pipeline)). The statement that the moved-from mesh has **all vectors cleared** is
**superseded** by the current implementation. The move constructor swaps the
face, centre and volume vectors and does not swap `face_areas_`. The source
therefore retains the old area vector, while the destination has no areas
([Section 2.9](#29-copy-and-move-states), [Section 3.13](#313-copy-and-move-construction)).

The earlier document also asked why `FvMesh1D` is not copy-assignable and gave
this scenario:

```cpp
class Solver {
    FvMesh1D mesh_;
    std::span<const double> face_coords_ = mesh_.Face_Coords();  // references into mesh_

    void Remesh(const FvMesh1D& new_mesh) {
        mesh_ = new_mesh;  // ← if allowed: face_coords_ now references deleted memory!
    }
};
```

The lifetime argument remains accurate. Assignment is forbidden because it
could replace storage behind an existing reference or span. The source's
deleted copy and move assignment operators implement that constraint ([Section 1.5](#15-a-snapshot-with-stable-query-relationships),
[Section 3.13](#313-copy-and-move-construction), [Section 3.17](#317-relationships-in-the-one-dimensional-pipeline)).

### 3.20.3 Earlier span explanation

The earlier document stated that `std::span` provides:

```text
1. Zero-copy: Returns a view into the underlying vector without copying
2. Bounds-aware: Span carries size information, enabling range-for loops and `.size()` queries
3. Interoperability: Functions accepting `std::span<const double>` work seamlessly with any contiguous container
4. Safety: `.at()` on a span is bounds-checked; `.operator[]` is not
```

The first three statements describe the current span views and remain useful:
they avoid a copy, carry a size and interoperate with contiguous storage.
The fourth statement is **superseded and incorrect**: `std::span` has no
`.at()` member. Its `operator[]` is unchecked. The checked indexed queries in
the class are `Face_Coord()`, `Cell_Center_Coord()`, `Cell_Volume()` and
`Face_Area()` ([Section 2.6](#26-indexed-geometry-and-non-owning-views), [Section 3.9](#39-span-views-and-indexed-geometry-queries)).

The earlier document also showed this C++23 iteration:

```cpp
for (auto [i, vol] : std::views::enumerate(mesh.Cell_Volumes())) {
    std::cout << "  Cell " << i << ": " << vol << "\n";
}
```

The expression is preserved as an earlier-revision snippet, but it is not a
C++20 example: `std::views::enumerate` is a C++23 facility. The complete
C++20 example in [Section 3.19](#319-complete-c20-usage-example) uses an index loop.

### 3.20.4 Earlier diagnostics and header snippets

The earlier document showed an `e_ON()` body with these messages:

```cpp
if (f == 0 || f >= N_Cells())
    throw std::out_of_range("Face is not internal");

if (dx <= 0.0)
    throw std::logic_error("Invalid mesh ordering");
```

It also showed an `Sf()` body with:

```cpp
if (dx <= 0.0)
    throw std::logic_error("Invalid mesh ordering");
```

Those message strings are **superseded**. The current source uses the longer
messages quoted in [Section 3.15](#315-qualifiers-and-diagnostics). The earlier `Sf()` description called the operation
an internal-face query even though the same section described the two
boundary branches. The current source and [Section 2.8](#28-unit-direction-and-signed-surface-vectors) establish that `Sf()` accepts
both boundary faces.

The mesh and domain includes are:

```cpp
#include "cfd/geometry/domain/domain1d.hpp"
#include "cfd/mesh/mesh1d/fv_mesh1d.hpp"
```

They are used in [Section 3.19](#319-complete-c20-usage-example).

The earlier query summary said all indexed operations used `.at()`, including
the inline expression:

```cpp
double Face_Area(FaceId f) const { return face_areas_.at(f); }
```

That simplified snippet is retained as an earlier revision. In the current
implementation, `Face_Area()` first checks `f >= N_Faces()` and then calls
`face_areas_.at(f)` ([Section 3.9](#39-span-views-and-indexed-geometry-queries)).

### 3.20.5 Earlier printed output

The earlier document showed this excerpt from `Print_Details()`:

```text
FvMesh1D Geometry Details
=========================
Domain bounds: [0.000000, 10.000000]
Cells (N):     20
Faces (N+1):   21

Cell    Face[p]          Center[p]        Face[p+1]        Volume (dx)
   0    0.000000         0.084503         0.169006         1.690060e-01
   1    0.169006         0.388881         0.608755         4.397495e-01
   2    0.608755         0.996894         1.385033         7.762784e-01
  ...
```

The table layout matches the current `Print_Details()` implementation
([Section 2.10](#210-detail-printing), [Section 3.14](#314-geometry-detail-printing)). The earlier explanation listed the intended checks: strictly
increasing face coordinates, centres interior to their bounding faces,
positive widths and detection of `NaN`, `Inf`, repeated values or ordering
problems. Those remain the purposes of the construction checks in [Section 2.4](#24-geometry-invariants-in-source-order); the
printing operation itself only displays the stored values.

### 3.20.6 Earlier usage example and output

The earlier document used this example. Its historical label “Unit normal (e_ON)” means the centre-line unit direction, which happens to equal the normal on this 1D mesh; it is not a general definition of a normal:

```cpp
#include "cfd/geometry/domain/domain1d.hpp"
#include "cfd/mesh/mesh1d/fv_mesh1d.hpp"
#include <iostream>

using namespace cfd;

int main() {
    // Create a domain: [0, 10]
    geometry::Domain1D domain = geometry::Domain1D::From_Start_And_Length(0.0, 10.0);

    // Build a graded mesh: 20 cells, forward grading, 50x expansion
    mesh::FvMesh1D mesh(domain, 20, mesh::GradingType::Forward, 50.0);

    // Query mesh extent
    std::cout << "Mesh span: [" << mesh.Start_Coord() << ", "
              << mesh.End_Coord() << "]\n";
    std::cout << "Cells: " << mesh.N_Cells() << ", Faces: " << mesh.N_Faces() << "\n\n";

    // Find cell containing x = 5.0
    for (std::size_t p = 0; p < mesh.N_Cells(); ++p) {
        double lower = mesh.Face_Coord(p);
        double upper = mesh.Face_Coord(p + 1);
        if (lower <= 5.0 && 5.0 < upper) {
            std::cout << "x=5.0 is in cell " << p << "\n"
                      << "  Bounds: [" << lower << ", " << upper << "]\n"
                      << "  Center: " << mesh.Cell_Center_Coord(p) << "\n"
                      << "  Width (volume): " << mesh.Cell_Volume(p) << "\n";
            break;
        }
    }

    // Inspect face 10 (internal)
    std::size_t f = 10;
    std::cout << "\nFace " << f << ":\n"
              << "  Coordinate: " << mesh.Face_Coord(f) << "\n"
              << "  Area: " << mesh.Face_Area(f) << "\n"
              << "  Owner cell: " << mesh.Owner_Index(f) << "\n";
    if (auto nb = mesh.Neighbour_Index(f)) {
        std::cout << "  Neighbour cell: " << *nb << "\n";
        std::cout << "  Distance owner-face: " << mesh.d_OF(f) << "\n";
        std::cout << "  Distance neighbour-face: " << mesh.d_NF(f) << "\n";
        std::cout << "  Distance owner-neighbour (d_ON): " << mesh.d_ON(f) << "\n";
        std::cout << "  Unit normal (e_ON): " << mesh.e_ON(f) << "\n";
        std::cout << "  Surface vector (Sf): " << mesh.Sf(f) << "\n";
        std::cout << "  Surface vector (owner perspective): " << mesh.Sf_Owner(f) << "\n";
        std::cout << "  Surface vector (neighbour perspective): " << mesh.Sf_Neighbour(f) << "\n";
    }

    // Modern span iteration
    std::cout << "\nCell volumes (via span):\n";
    for (auto [i, vol] : std::views::enumerate(mesh.Cell_Volumes())) {
        std::cout << "  Cell " << i << ": " << vol << "\n";
    }

    // Print full mesh table
    mesh.Print_Details(std::cout);

    return 0;
}
```

The earlier output excerpt was:

```text
Mesh span: [0, 10]
Cells: 20, Faces: 21

x=5.0 is in cell 7
  Bounds: [4.213490, 5.321098]
  Center: 4.767294
  Width (volume): 1.107608

Face 10:
  Coordinate: 7.814726
  Area: 1.000000
  Owner cell: 9
  Neighbour cell: 10
  Distance owner-face: 0.945823
  Distance neighbour-face: 0.253091
  Distance owner-neighbour (d_ON): 1.198914
  Unit normal (e_ON): 1.000000
  Surface vector (Sf): 1.000000
  Surface vector (owner perspective): 1.000000
  Surface vector (neighbour perspective): -1.000000
```

The include paths and `std::views::enumerate` usage are **superseded**, as
explained above. The constructor call also passed `50.0` as though it were a
total contrast. In the current implementation that value is the per-step
factor $r$, so the example and its printed numbers belong to the earlier
interpretation and must not be used as a current reference output. The
queries, topology results, unit area, distances, unit direction and signs in
the output remain consistent with the current query definitions for the
geometry that produced those numbers ([Section 2.5](#25-face-to-cell-topology)–[Section 2.8](#28-unit-direction-and-signed-surface-vectors)).

### 3.20.7 Earlier orientation rationale and links

The earlier document justified the face-centred design by stating that each
flux is computed once per face, the owner-to-neighbour normal is unambiguous,
flux leaving the owner is the negative of flux entering the neighbour,
owner/neighbour orientation supports extension to unstructured meshes, and
matrix assembly obtains one face contribution for a cell pair. These are the
reasons reflected in [Section 1.4](#14-orientation-and-flux-conservation) and [Section 2.5](#25-face-to-cell-topology)–[Section 2.8](#28-unit-direction-and-signed-surface-vectors).
Here the opposite signs refer to the two **outward** balances; a positive
transfer leaving the owner is also positive when described as entering the
neighbour. The centre-line direction and face normal coincide for this 1D mesh.

It also explained that `e_ON()` derives the direction from coordinates rather
than hard-coding a sign, so the same geometric relation can be extended to
higher dimensions. That rationale remains in [Section 2.8](#28-unit-direction-and-signed-surface-vectors) and [Section 3.11](#311-internal-unit-direction). The source's
current validation requires the neighbour centre to be strictly greater than
the owner centre before returning the one-dimensional direction.

The related documents are
[Grading1D.md](Grading1D.md) and
[Grading_Type.md](Grading_Type.md), which are the
two preceding documents in the current pipeline.

### 3.20.8 Additional earlier-revision blocks

The remaining earlier code and display blocks are retained verbatim below for
provenance. They may show former declarations, validation text, or
explanations that have since been corrected; the active sections above and
the current source define present behaviour. Each label names the earlier
section in which the block appeared.

In those historical blocks, `n` denotes the cell count $N_c$ and source
parameter `p` denotes the cell $c$, not pressure. In blocks 10–11, face 2
is internal between cells 1 and 2; the end boundary is face 3. For positive
conductivity, the physical heat flux is $-k\,dT/dx$: the owner-outward
transfer at face 1 is $-k(100/d_{ON})A_f$, so it enters cell 0 and leaves
cell 1. The earlier positive sign in block 11 describes a gradient, not
the physical heat transfer. Blocks 8 and 16–19 likewise omit the minus sign
in the physical diffusive flux; the negative of the owner-outward transfer
is the neighbour-outward transfer, not a second reversal of the field.

The earlier revision also recorded this rationale for `std::midpoint()`:

> - `std::midpoint()` is designed to avoid overflow/underflow
> - It handles subnormal numbers correctly
> - In 1D, it simply returns `(a + b) / 2`, but the C++ standard guarantees robust behavior
> - For extreme coordinates (e.g., one face near 1e308, the other near -1e308), direct arithmetic would overflow; midpoint handles it

The finite-precision role of the midpoint and its failure conditions are
stated in [Section 2.1](#21-symbols-and-the-valid-mesh), [Section 2.4](#24-geometry-invariants-in-source-order) and [Section 3.6](#36-shared-geometry-construction-and-validation). The quoted paragraph is retained as an
earlier-revision record.

**Earlier block 1 — “Constructor 1: Uniform Mesh”.**

```cpp
FvMesh1D::FvMesh1D(
    const geometry::Domain1D& domain,
    std::size_t n_cells)
```

**Earlier block 2 — “Constructor 1: Uniform Mesh”.**

```
Domain: [0, 10]
n_cells = 4

Uniform spacing:
  Face 0: 0.0
  Face 1: 2.5
  Face 2: 5.0
  Face 3: 7.5
  Face 4: 10.0

Cell widths: [2.5, 2.5, 2.5, 2.5]
Cell centers: [1.25, 3.75, 6.25, 8.75]
```

**Earlier block 3 — “Constructor 1: Uniform Mesh”.**

```cpp
faces[f] = static_cast<double>(
    first + extent * static_cast<long double>(f) / count);
```

**Earlier block 4 — “Data Layout: Four Vectors”.**

```
face_coords_          [x^{\mathrm{face}}_{0}, x^{\mathrm{face}}_{1}, x^{\mathrm{face}}_{2}, ..., x^{\mathrm{face}}_{n}]          (n+1 values)
cell_center_coords_   [x^{\mathrm{cell}}_{0}, x^{\mathrm{cell}}_{1}, x^{\mathrm{cell}}_{2}, ..., x^{\mathrm{cell}}_{n-1}]   (n values)
cell_volumes_         [Δx_0, Δx_1, Δx_2, ..., Δx_{n-1}]   (n values)
face_areas_           [A_0, A_1, A_2, ..., A_n]            (n+1 values, all 1.0 in 1D)
```

**Earlier block 5 — “Face Numbering”.**

```
Cells:       [   Cell 0   |   Cell 1   |   Cell 2   ]
Faces:    Face 0        Face 1        Face 2        Face 3
           (boundary)   (internal)    (internal)   (boundary)
            x^{\mathrm{face}}_{0} = x_0       x^{\mathrm{face}}_{3} = x_1
```

**Earlier block 6 — “Owner and Neighbour”.**

```cpp
CellId Owner(FaceId f) {
    return (f == 0) ? 0 : f - 1;
}
```

**Earlier block 7 — “Owner and Neighbour”.**

```cpp
std::optional<CellId> Neighbour(FaceId f) {
    if (f == 0 || f == N_Cells()) return std::nullopt;  // boundary
    return CellId{f};  // the higher-indexed cell
}
```

**Earlier block 8 — “Face Normal and Flux Sign Convention”.**

```
Face normal: n̂ = +1.0 (from owner to neighbour, always +x in 1D)

Scalar flux out of owner = (gradient) · n̂ × (face area)
                         = (Φ_n - Φ_o) / d_ON × (+1.0) × A_f
                         = (Φ_n - Φ_o) / d_ON  [for unit cross-section in 1D]

Scalar flux into neighbour = −(flux out of owner)
                            = −[(Φ_n - Φ_o) / d_ON]
                            = (Φ_o - Φ_n) / d_ON
```

**Earlier block 9 — “Implementation: Signed Components and Unit Normal”.**

```cpp
[[nodiscard]] double e_ON(FaceId f) const {
    if (f == 0 || f >= N_Cells())
        throw std::out_of_range("Face is not internal");

    CellId owner = f - 1;
    CellId neighbour = f;
    
    double x_owner = cell_center_coords_[owner];
    double x_neighbour = cell_center_coords_[neighbour];
    double dx = x_neighbour - x_owner;
    
    if (dx <= 0.0)
        throw std::logic_error("Invalid mesh ordering");
    
    return dx / dx;  // Always +1.0 in valid 1D mesh
}
```

**Earlier block 10 — “Example: Flux Computation with Face Orientation”.**

```
Cells:    [Cell 0: T_0=300K]  [Cell 1: T_1=400K]  [Cell 2: T_2=350K]
Faces:         0                   1                     2
Indices:                       owner=0,            (not internal,
                               neighbour=1         no neighbour)
```

**Earlier block 11 — “Example: Flux Computation with Face Orientation”.**

```
Gradient at face 1 ≈ (T_n - T_o) / d_ON = (400 - 300) / d_ON = 100 / d_ON

Heat flux out of owner (cell 0) = k × gradient × A
                                = k × (100 / d_ON) × 1.0  [unit area in 1D]
                                = k × 100 / d_ON
                                > 0 (heat flows out of cell 0)

Heat flux into neighbour (cell 1) = −(flux out of owner)
                                   = −k × 100 / d_ON
                                   < 0 (heat flows in to cell 1)
```

**Earlier block 12 — “Example: Flux Computation with Face Orientation”.**

```
Row for cell 0 (source balance):
  ... + [+k × 100 / d_ON] × Δt = ...
        └─────── heat loss

Row for cell 1 (source balance):
  ... + [−k × 100 / d_ON] × Δt = ...
        └─────── heat gain (negative loss)
```

**Earlier block 13 — “Boundary Face Normal”.**

```
Face 0 (boundary at domain start):
  Owner: cell 0
  Normal: points outward in the −x direction

Face N_Cells (boundary at domain end):
  Owner: cell N_Cells−1
  Normal: points outward in the +x direction
```

**Earlier block 14 — “Method: Sf(FaceId f)”.**

```cpp
// Boundary face: start (f == 0)
if (f == 0) {
    double area = Face_Area(f);
    return -1.0 * area;  // Outward = negative direction
}

// Boundary face: end (f == N_Cells())
if (f >= N_Cells()) {
    double area = Face_Area(f);
    return +1.0 * area;  // Outward = positive direction
}

// Internal face: owner → neighbour convention
CellId owner = f - 1;
CellId neighbour = f;
double x_owner = cell_center_coords_[owner];
double x_neighbour = cell_center_coords_[neighbour];
double dx = x_neighbour - x_owner;

if (dx <= 0.0)
    throw std::logic_error("Invalid mesh ordering");

double area = Face_Area(f);
return 1.0 * area;  // Always +1.0 for internal face in 1D
```

**Earlier block 15 — “Method: Sf_Owner(FaceId f)”.**

```cpp
[[nodiscard]] double Sf_Owner(FaceId f) const
```

**Earlier block 16 — “Method: Sf_Owner(FaceId f)”.**

```cpp
// In FVM discretization for owner cell o at internal face f:
double flux_out_of_owner = Sf_Owner(f) × k × (T_neighbour - T_owner) / d_ON(f);
// flux_out_of_owner > 0 means heat leaves owner cell
```

**Earlier block 17 — “Method: Sf_Neighbour(FaceId f)”.**

```cpp
[[nodiscard]] double Sf_Neighbour(FaceId f) const
```

**Earlier block 18 — “Method: Sf_Neighbour(FaceId f)”.**

```cpp
flux_in_to_neighbour = Sf_Neighbour(f) × k × (T_neighbour - T_owner) / d_ON(f)
                     = -Sf_Owner(f) × k × (T_neighbour - T_owner) / d_ON(f)
                     = -flux_out_of_owner
```

**Earlier block 19 — “Method: Sf_Neighbour(FaceId f)”.**

```cpp
// In FVM discretization for neighbour cell n at internal face f:
double flux_into_neighbour = Sf_Neighbour(f) × k × (T_neighbour - T_owner) / d_ON(f);
// flux_into_neighbour < 0 means heat enters neighbour (arriving from outside)
```

**Earlier block 20 — “build_cell_geometry(): Four-Step Process”.**

```cpp
cell_center_coords_.resize(n_cells);
cell_volumes_.resize(n_cells);
face_areas_.resize(n_faces, 1.0);  // Initialize all to 1.0 for unit cross-section
```

**Earlier block 21 — “build_cell_geometry(): Four-Step Process”.**

```cpp
const double cell_center_coord = std::midpoint(lower_face, upper_face);
```

**Earlier block 22 — “build_cell_geometry(): Four-Step Process”.**

```cpp
const double cell_width = upper_face - lower_face;
```

**Earlier block 23 — “build_cell_geometry(): Four-Step Process”.**

```cpp
if (!std::isfinite(lower_face_coord) || !std::isfinite(upper_face_coord))
    throw std::invalid_argument("Face coordinates must be finite");

if (cell_width <= 0.0 || !std::isfinite(cell_width))
    throw std::invalid_argument("Faces must increase strictly");

if (!std::isfinite(cell_center_coord) ||
    cell_center_coord <= lower_face_coord ||
    cell_center_coord >= upper_face_coord)
    throw std::invalid_argument("Cell has no distinct interior center");

if (p > 0 && cell_center_coord <= cell_center_coords[p - 1])
    throw std::invalid_argument("Cell centers must be strictly increasing");
```

**Earlier block 24 — “Modern Span Views (C++20)”.**

```cpp
[[nodiscard]] std::span<const double> Face_Coords() const noexcept {
    return face_coords_;
}

[[nodiscard]] std::span<const double> Cell_Center_Coords() const noexcept {
    return cell_center_coords_;
}

[[nodiscard]] std::span<const double> Cell_Volumes() const noexcept {
    return cell_volumes_;
}
```

**Earlier block 25 — “Modern Span Views (C++20)”.**

```cpp
FvMesh1D mesh = ...;

// Iterate over all cell centers
for (double center : mesh.Cell_Center_Coords()) {
    std::cout << center << "\n";
}

// Pass to a function accepting span
void compute_fluxes(std::span<const double> centers) { ... }
compute_fluxes(mesh.Cell_Center_Coords());
```

**Earlier block 26 — “Cell and Face Coordinates”.**

```cpp
double Face_Coord(FaceId f) const { return face_coords_.at(f); }
double Cell_Center_Coord(CellId p) const { return cell_center_coords_.at(p); }
double Cell_Volume(CellId p) const { return cell_volumes_.at(p); }
double Face_Area(FaceId f) const { return face_areas_.at(f); }
```

**Earlier block 27 — “Cell-Face Relationships”.**

```cpp
std::array<FaceId, 2> Cell_Faces(CellId p) const;
```

**Earlier block 28 — “Cell-Face Relationships”.**

```cpp
double Cell_Face_Distance(CellId p, FaceId f) const;
```

**Earlier block 29 — “1. Distance_Owner_face(FaceId f)”.**

```cpp
[[nodiscard]] double Distance_Owner_face(FaceId f) const
```

**Earlier block 30 — “1. Distance_Owner_face(FaceId f)”.**

```
Cells and faces:
  [   Cell 0   |   Cell 1   ]
  x^{\mathrm{cell}}_{0}   x^{\mathrm{face}}_{1}   x^{\mathrm{cell}}_{1}

Distance_Owner_face(1) = |x^{\mathrm{cell}}_{0} - x^{\mathrm{face}}_{1}|  (distance from cell 0 center to face 1)
```

**Earlier block 31 — “2. Distance_Neighbour_face(FaceId f)”.**

```cpp
[[nodiscard]] double Distance_Neighbour_face(FaceId f) const
```

**Earlier block 32 — “2. Distance_Neighbour_face(FaceId f)”.**

```
Distance_Neighbour_face(1) = |x^{\mathrm{face}}_{1} - x^{\mathrm{cell}}_{1}|  (distance from cell 1 center to face 1)
```

**Earlier block 33 — “3. d_ON(FaceId f)”.**

```cpp
[[nodiscard]] double d_ON(FaceId f) const
```

**Earlier block 34 — “3. d_ON(FaceId f)”.**

```cpp
d_ON(f) = Distance_Owner_face(f) + Distance_Neighbour_face(f)
        = |x^{\mathrm{cell}}_{f-1} - x^{\mathrm{face}}_{f}| + |x^{\mathrm{face}}_{f} - x^{\mathrm{cell}}_{f}|
        = |x^{\mathrm{cell}}_{f-1} - x^{\mathrm{cell}}_{f}|  (for correctly ordered mesh)
```

**Earlier block 35 — “Why These Three Metrics?”.**

The historical wording below calls a centre-line derivative the gradient. It gives only a directional derivative in general; see the [registry](../../CFD_Symbol_Registry.md#face-geometry-gradients-and-physical-transfer). The following two historical flux expressions are flux densities for this 1D model; multiply by the cross-sectional area for integrated transfer.

```
Gradient at face f ≈ (Φ_neighbour - Φ_owner) / d_ON(f)
```

**Earlier block 36 — “Why These Three Metrics?”.**

```
Flux from owner = k × (Φ_owner - Φ_face) / Distance_Owner_face(f)
```

**Earlier block 37 — “Why These Three Metrics?”.**

```
Flux to neighbour = k × (Φ_face - Φ_neighbour) / Distance_Neighbour_face(f)
```

**Earlier block 38 — “Why copy is allowed, assignment is forbidden”.**

```cpp
class NavierStokesSolver {
    FvMesh1D mesh_;          // owns a mesh instance
    std::span<const double> face_coords_;  // references into mesh_
    
    NavierStokesSolver(const geometry::Domain1D& domain, std::size_t n_cells)
        : mesh_(domain, n_cells),
          face_coords_(mesh_.Face_Coords())  // bind to mesh's data via span
    {}
};
```

**Earlier block 39 — “Debugging: Print_Details()”.**

```cpp
void Print_Details(std::ostream& output) const
```

**Earlier block 40 — “Example: Building and Querying a Mesh”.**

```cpp
#include "cfd/geometry/domain/domain1d.hpp"
#include "cfd/mesh/mesh1d/fv_mesh1d.hpp"
#include <iostream>

using namespace cfd;

int main() {
    // Create a domain: [0, 10]
    geometry::Domain1D domain = geometry::Domain1D::From_Start_And_Length(0.0, 10.0);
    
    // Build a graded mesh: 20 cells, forward grading, 50x expansion
    mesh::FvMesh1D mesh(domain, 20, mesh::GradingType::Forward, 50.0);
    
    // Query mesh extent
    std::cout << "Mesh span: [" << mesh.Start_Coord() << ", " 
              << mesh.End_Coord() << "]\n";
    std::cout << "Cells: " << mesh.N_Cells() << ", Faces: " << mesh.N_Faces() << "\n\n";
    
    // Find cell containing x = 5.0
    for (std::size_t p = 0; p < mesh.N_Cells(); ++p) {
        double lower = mesh.Face_Coord(p);
        double upper = mesh.Face_Coord(p + 1);
        if (lower <= 5.0 && 5.0 < upper) {
            std::cout << "x=5.0 is in cell " << p << "\n"
                      << "  Bounds: [" << lower << ", " << upper << "]\n"
                      << "  Center: " << mesh.Cell_Center_Coord(p) << "\n"
                      << "  Width (volume): " << mesh.Cell_Volume(p) << "\n";
            break;
        }
    }
    
    // Inspect face 10 (internal)
    std::size_t f = 10;
    std::cout << "\nFace " << f << ":\n"
              << "  Coordinate: " << mesh.Face_Coord(f) << "\n"
              << "  Area: " << mesh.Face_Area(f) << "\n"
              << "  Owner cell: " << mesh.Owner(f) << "\n";
    if (auto nb = mesh.Neighbour(f)) {
        std::cout << "  Neighbour cell: " << *nb << "\n";
        std::cout << "  Distance owner-face: " << mesh.Distance_Owner_face(f) << "\n";
        std::cout << "  Distance neighbour-face: " << mesh.Distance_Neighbour_face(f) << "\n";
        std::cout << "  Distance owner-neighbour (d_ON): " << mesh.d_ON(f) << "\n";
        std::cout << "  Unit normal (e_ON): " << mesh.e_ON(f) << "\n";
        std::cout << "  Surface vector (Sf): " << mesh.Sf(f) << "\n";
        std::cout << "  Surface vector (owner perspective): " << mesh.Sf_Owner(f) << "\n";
        std::cout << "  Surface vector (neighbour perspective): " << mesh.Sf_Neighbour(f) << "\n";
    }
    
    // Modern span iteration
    std::cout << "\nCell volumes (via span):\n";
    for (auto [i, vol] : std::views::enumerate(mesh.Cell_Volumes())) {
        std::cout << "  Cell " << i << ": " << vol << "\n";
    }
    
    // Print full mesh table
    mesh.Print_Details(std::cout);
    
    return 0;
}
```

**Earlier block 41 — “Why FvMesh1D Is Not Copy-Assignable”.**

```cpp
class Solver {
    FvMesh1D mesh_;
    std::span<const double> face_coords_ = mesh_.Face_Coords();  // references into mesh_
    
    void Remesh(const FvMesh1D& new_mesh) {
        mesh_ = new_mesh;  // ← if allowed: face_coords_ now references deleted memory!
    }
};
```

## Summary

- **Physics:** `FvMesh1D` divides a one-dimensional domain into positive
  control volumes bounded by faces, with a face-centred owner-neighbour
  relation and a sign convention for flux leaving a cell.
- **Mathematics:** It stores the face sequence, centres, widths and unit face
  areas, checks V1–V7, and derives topology, distances, `e_ON`, `Sf` and the
  two cell-perspective surface vectors from that state.
- **C++:** Two constructors generate or consume face coordinates and share
  `build_cell_geometry()`; const queries expose the data, assignment is
  deleted, copy construction is defaulted, and the current custom move
  constructor omits `face_areas_`.

Key takeaways:

1. The graded constructor takes $r$. The total-ratio generator derives $r$
   from $R$ and the exponent span, including its zero-span validation.
2. Face coordinates are the authoritative stored geometry; centres, volumes
   and areas are constructed from them and checked for strict ordering.
3. Use checked indexed queries when an invalid index must throw. Spans are
   zero-copy views, and their `operator[]` is unchecked.
4. Do not rely on `Sf()` to reject boundaries or on `Sf_Neighbour()` to be
   meaningful where no neighbour exists.
5. Until the move constructor is corrected, moving a mesh leaves its
   destination without face areas. Keep the mesh alive while fields, matrices
   or spans refer to it; boundary assembly uses the matrix's mesh.

This completes the one-dimensional pipeline from the domain interval through
the grading type and face generator to the finite-volume mesh and its
geometric queries.
