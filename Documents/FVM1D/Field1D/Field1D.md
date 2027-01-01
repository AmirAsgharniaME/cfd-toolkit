# Field1D: Scalar and Vector Samples on a One-Dimensional Mesh

> **C++ implementation References**
> - `Field1D` Class — [field1d.hpp](../../../include/cfd/field/field1d/field1d.hpp) · [field1d.cpp](../../../src/field/field1d/field1d.cpp)
> - Field arithmetic Functions — [field1d_operators.hpp](../../../include/cfd/field/field1d/field1d_operators.hpp)
> - `FvMesh1D` Class — [fv_mesh1d.hpp](../../../include/cfd/mesh/mesh1d/fv_mesh1d.hpp) · [fv_mesh1d.cpp](../../../src/mesh/mesh1d/fv_mesh1d.cpp)
> - `Vector1D` value type — [vector1d.hpp](../../../include/cfd/math/vector/vector1d.hpp)

A one-dimensional finite-volume field stores scalar or one-component vector samples. At construction it assigns one value to each cell or to each face, including boundary faces. The defining constraint is that all samples have one location type and the field stays bound to the same live mesh object.

The three layers answer different questions, and every public function appears in all three. The physics layer explains the operations without code names.

## How to Read This Document

| Layer | Question it answers | Section |
|---|---|---|
| Physics | What quantity does a sample represent, and where? | [Section 1](#1-physics-fields-on-control-volumes-and-faces) |
| Mathematics | What are the index sets and pointwise maps? | [Section 2](#2-mathematics-indexed-samples-and-pointwise-maps) |
| C++ | How do storage, access, arithmetic, and validation implement those maps? | [Section 3](#3-c-implementation-storage-access-and-arithmetic) |

Use the API map in [Section 3.2](#32-api-map) to move between layers. See [Domain1D.md](../Domain1D/Domain1D.md) for the interval, [Mesh1D.md](../Mesh1D/Mesh1D.md) for its cells and faces, and the [symbol registry](../../CFD_Symbol_Registry.md) for shared notation.

# 1. Physics: Fields on Control Volumes and Faces

Finite-volume balances need a separate value for each place at which an unknown, property, or transfer is represented. Geometry alone gives the locations and their connectivity; it does not say what temperature, velocity, conductivity, or flux is associated with any of them. A field associates the chosen physical quantity with those locations so that a balance can retrieve corresponding values consistently. Without that association, an array of numbers has no intrinsic relationship to the cells or faces of a particular subdivision.

## 1.1. Sample location and value shape

A scalar sample describes a quantity such as temperature or diffusivity. A one-component vector sample describes a directed quantity such as axial velocity. The component is in the caller's coordinate convention; the field applies no coordinate transformation.

A cell sample represents a quantity assigned to a control volume and indexed at its centre. A face sample represents a quantity at an interface or an endpoint. Cell and face temperatures can have the same units while describing different sites, so pairing them by index cannot establish a physical correspondence.

Cell centres provide one representative site per control volume, where an unknown can stand for the cell state in its balance. Faces provide the shared interfaces across which neighbouring balances exchange a transfer, as well as the two interfaces with the surroundings. Neither placement alone supplies both kinds of information: a cell value does not by itself specify a face flux, and a face value does not by itself specify the state inside a cell.

For an ordinary one-dimensional subdivision, each cell is bounded by two consecutive faces. Adjacent cells share the face between them, and the two end faces occur only once. There is therefore one more face than cell: a cell field needs one stored sample per cell, whereas a face field needs one per face, including both boundary faces. Omitting an end-face sample would leave that boundary site unrepresented; storing two independent samples for an internal face would no longer guarantee that the same interfacial value is available to both cells.

The scalar and vector distinction describes the nature of a value, independently of its location. A scalar has magnitude and possibly a sign; a one-dimensional vector carries a component along the chosen axis. Neither a negative scalar nor a vector component alone specifies a face-normal flux. A signed scalar can also describe a directed transfer when its sign convention is supplied by the application.

On an internal face the orientation from the owner to the neighbour points from the lower-indexed cell toward the higher-indexed cell, along the positive coordinate direction. A face quantity interpreted in that direction has the opposite outward sign when viewed from the neighbour. At the first and last faces, outward directions instead point toward the negative and positive coordinate directions respectively. A field stores the face value; it does not attach an orientation, flip a sign, or multiply by area. Those geometric operations belong to the mesh and the balance that consumes the field.

The field object brings the selected location, value representation, name, and collection of samples together with a reference to the mesh that defines their sites. The mesh must remain alive and stationary while the field uses it. A geometrically identical but separate mesh is a separate collection of sites for field compatibility. The coordinate may represent $x$, $r$, or another one-dimensional coordinate chosen by the caller; the field does not transform components or provide higher-dimensional composition.

## 1.2. Initialisation and ownership

A uniform initial value gives each site of the chosen kind a starting sample. Duplicating a field gives separate sample storage over the same sites. Transferring its name and samples retains those sites. Replacing a field's data with another field's data requires the same mesh. Discarding a field releases its data while leaving the mesh available to other fields.

| Component | Physical role |
|---|---|
| Domain | Defines the spatial interval. |
| Mesh | Defines cells, faces, and connectivity. |
| Field | Associates a name and samples with the sites. |
| Discretisation and boundary models | Use geometry and sample values to construct the balance. |

## 1.3. Inspection and updates

The name identifies the data for the caller. The mesh and sample count identify the sites and the amount of data; a face field also reports its face count directly. A caller can read or replace one stored sample, view the sequence in mesh index order, or replace all stored samples with a uniform value. Checking an index prevents access to a site absent from the stored sequence.

## 1.4. Pointwise arithmetic

Addition and subtraction combine corresponding samples. Scaling applies a uniform factor, and negation reverses each sign or direction. The product and quotient of two scalar fields combine their samples individually; a zero denominator has no physical quotient. The result can update the original data or be returned as a separate field. Compatible units and interpretations are the caller's responsibility.

## 1.5. Responsibilities outside the field

The field does not interpolate between locations, enforce boundary conditions, specify material laws, assemble a discretisation, or advance time. It can hold boundary or material data, but their interpretation belongs to consumers. Finiteness, positivity, and units depend on the quantity and are not imposed here. The field provides no higher-dimensional composition.

## 1.6. Why finite volumes need fields

CFD predicts how quantities such as mass, momentum, and energy move and change. A finite-volume method divides the domain into control volumes and accounts for each quantity in every cell: accumulation and the net flow through its faces balance the sources within it. The two cells sharing an interior face use the same interfacial transfer with opposite outward directions. Consequently, those transfers cancel when the cell balances are added, leaving boundary transfers and sources in the overall balance. This local accounting is the physical reason for distinguishing cells from faces.

For heat conduction in a rod, cell temperatures can represent the unknown thermal state, while face heat fluxes describe energy passing between neighbouring cells or through the rod ends. Diffusivity or conductivity may vary from cell to cell. A solver uses these values together with geometry and boundary conditions to form and solve balances; a field is the data associated with the mesh sites, not itself a governing equation or a solution method. Storing a value at a boundary face does not impose a boundary condition.

A cell value may be interpreted by a particular discretisation as a cell average or as an approximation at the centre. The container does not calculate an average or decide which interpretation applies. Similarly, a face vector's component is measured along the chosen coordinate direction; converting it to an outward flux for a cell also needs that face's orientation and area. A scalar face value can instead represent a signed flux already defined by a caller's convention, or a nondirectional property; the type alone does not determine its meaning or units.

## 1.7. A two-cell picture

Imagine a rod split into two cells. There is one face at each end and one shared face between the cells:

```text
     face 0          face 1          face 2
        |               |               |
        |    cell 0     |    cell 1     |
        |      •        |        •      |
```

The dots mark the cell centres. A temperature field has two cell samples; a face-flux field has three face samples. Face 1 is one physical interface, not two independent interfaces: a transfer that leaves cell 0 enters cell 1. The end faces connect the rod to its surroundings, where a boundary model supplies the missing information needed for a balance.

The scalar/vector choice answers a different question from the cell/face choice. Temperature is a scalar even if its numerical value is negative; an axial velocity has a direction and can be represented by a one-component vector at either kind of site. Its component's sign indicates direction relative to the chosen coordinate axis. A face flux may also be stored as a signed scalar when the application defines its sign convention. Neither choice automatically converts a cell sample to a face sample or applies an outward normal; the discretisation must perform those steps. [Section 2.6](#26-a-shared-face-in-a-balance) works through the shared-face cancellation numerically.

## 1.8. Domain, mesh, and field

| Component | What it contributes |
|---|---|
| Domain | The continuous interval in which the problem is posed. |
| Mesh | The cells, faces, their connectivity, geometry, and orientations. |
| Field | A named collection of scalar or one-component vector values associated with one kind of mesh site. |

The same mesh supports several fields, and the same domain supports different meshes. A field borrows one mesh instead of defining the interval or subdivision itself.

## 1.9. What the Physics section deliberately does not describe

The section describes why samples and their locations matter, not the mechanics of a particular implementation. The following responsibilities belong to other parts of the problem:

| Excluded subject | Where its meaning or implementation belongs |
|---|---|
| Boundary conditions | Boundary models use mesh boundary sites and supply their own conditions. |
| Interpolation, gradients, and discretisation | Numerical schemes relate cell and face values and assemble balances. |
| Material laws and units | The problem setup or a consuming model interprets stored values. |
| Time evolution and solution | A time scheme or solver updates the physical state. |
| Storage, indexing, and checks | The mathematical and implementation layers describe these contracts. |

# 2. Mathematics: Indexed Samples and Pointwise Maps

## 2.1. Domain and state set

Let $x_{\mathrm{s}}<x_{\mathrm{e}}$ denote the mesh endpoints and $L$ the length; see [domain and boundary notation](../../CFD_Symbol_Registry.md#domain-and-boundary).

$$
\Omega=\{x\in\mathbb R:x_{\mathrm{s}}\le x\le x_{\mathrm{e}}\},\quad
\partial\Omega=\{x_{\mathrm{s}},x_{\mathrm{e}}\},\quad
\operatorname{int}\Omega=(x_{\mathrm{s}},x_{\mathrm{e}}),\quad L=x_{\mathrm{e}}-x_{\mathrm{s}}.
$$

Let $M$ identify the mesh, $N_c$ and $N_f$ count its cells and faces, $\ell$ and $T$ select the sample location and representation, and $n$, $u$, and $m$ denote the field name, samples, and current storage length. The sample index is $\alpha$, $v$ is an initial or fill value, $a$ is a uniform factor, and $w$ is the right operand's sequence. See [mesh counts and indices](../../CFD_Symbol_Registry.md#mesh-counts-and-indices) and [field storage](../../CFD_Symbol_Registry.md#field-storage).

$$
I_{\mathrm{cell}}=\{0,\ldots,N_c-1\},\qquad I_{\mathrm{face}}=\{0,\ldots,N_f-1\},
\qquad N_f=N_c+1.
$$

Face indices $0$ and $N_f-1$ denote the two boundary faces; the remaining face indices denote the interior faces. Let $\mathcal V_T$ be the representable samples for $T$: the set of `double` values, including nonfinite values, or those values wrapped as a one-component vector. With storage matching the mesh, the field state belongs to

$$
\mathcal F_{T,\ell}=\{(n,M,u): n\text{ is a string},\ M\text{ is a live mesh},\
u:I_\ell\to\mathcal V_T\}.
$$

Only the name, mesh binding, and sample sequence are stored. The sequence gives $m$; the mesh supplies geometry. The field type fixes $\ell$ and $T$. After a move the source still refers to its original mesh, but its storage is in a valid moved-from state and need not have the mesh's sample count.

## 2.2. Construction and assignment

Uniform construction, copying, and moving all retain the mesh identity.

$$
(n,M,v)\mapsto(n,M,(v)_{\alpha\in I_\ell}),\qquad
\operatorname{copy}(n,M,u)\mapsto(n,M,u).
$$

Copy construction duplicates storage; move construction transfers it. Destruction releases the field data without destroying the mesh. Assignment is a partial map that copies or transfers the source's name and sequence to the destination on the same $M$. Mesh rejection leaves the destination unchanged. Copy assignment updates the name before assigning the sequence, so it does not promise whole-object rollback if the second copy throws.

The equal-count relation is a postcondition of ordinary construction, not an invariant enforced after every operation. Assigning a moved-from field to another field on the same mesh copies or moves its current sequence without checking its length; the destination can consequently have a count different from the mesh. Constructing against an already moved-from mesh also uses its reported counts, which can both be zero. Operations use the actual stored length, and the field does not revalidate the mesh or rebuild its storage after the mesh is moved.

| ID | Condition or guard | Meaning of failure or branch |
|---|---|---|
| V1 | $T$ is `double` or `cfd::vector::Vector1D`. | Other representations fail at compile time. |
| V2 | $\ell$ is `CellCenter` or `FaceCenter`. | Other locations fail at compile time. |
| V3 | The deleted overload rejects a nonconst mesh rvalue; the caller must keep the mesh alive and stationary. | The overload blocks an ordinary temporary mesh, but cannot enforce lifetime in general. |
| V4 | Copy assignment: identical $M$. | Separate mesh objects describe distinct site identities, even if their coordinates match. |
| V5 | Move assignment: same field object. | Returns immediately for self move. |
| V6 | Move assignment after V5: identical $M$. | A mesh mismatch prevents the transfer. |

## 2.3. Observation and fill

The name, mesh, and count project parts of the state; the face count also returns $m$ when the location is face. Indexing reads or replaces $u_\alpha$. A span views the current sequence without owning it. Fill keeps the name, mesh, and length.

$$
(n,M,u)\mapsto n,\quad(n,M,u)\mapsto M,\quad(n,M,u)\mapsto m,\quad
(u,\alpha)\mapsto u_\alpha,\quad(u,v)\mapsto(v)_{0\le\alpha<m}.
$$

The index membership indicator is $\mathbf 1_{[0,m)}(\alpha)$ on the nonnegative integers. The exact storage bound gives the valid indices with no tolerance. Checked access is a partial map that throws before accessing storage on failure. There is no public coordinate membership predicate or equality operation; object identity for mesh compatibility is not field equality.

| ID | Condition | Meaning of failure |
|---|---|---|
| V7 | Face count requires $\ell=\mathrm{face}$. | A cell field has no face count member available. |
| V8 | Unchecked access requires $0\le\alpha<m$. | Violating the caller precondition causes undefined behaviour. |
| V9 | Checked access requires $0\le\alpha<m$. | An absent sample is rejected in either checked overload. |

## 2.4. Arithmetic and precision

Let $\operatorname{fl}$ denote the floating-point result of an operation. In each map the subscripts identify corresponding samples; for vectors the map operates on the single component. A product or quotient of two fields is defined only for scalar samples.

$$
u_\alpha\mapsto\operatorname{fl}(u_\alpha+w_\alpha),\quad
u_\alpha\mapsto\operatorname{fl}(u_\alpha-w_\alpha),\quad
u_\alpha\mapsto\operatorname{fl}(u_\alpha w_\alpha),\quad
u_\alpha\mapsto\operatorname{fl}(u_\alpha/w_\alpha).
$$

$$
u_\alpha\mapsto\operatorname{fl}(u_\alpha a),\qquad
u_\alpha\mapsto\operatorname{fl}(u_\alpha/a).
$$

Negation sets the factor to $-1$. Compound operators update $u$ and return the field. Free operators apply the map to their by-value field operand and return the result with its original name and mesh binding. Two field operands need matching $T$ and $\ell$ at compile time. The following checks, numbered continuously from [Section 2.3](#23-observation-and-fill), define the runtime domain of the operations. Compound operators perform the checks before modifying samples; a free operator returns no result on failure, but a caller's explicitly moved argument may already be moved from.

| ID | Condition in code order within each operation | Meaning of failure |
|---|---|---|
| V10 | Addition: identical $M$. | Sites belong to different mesh objects. |
| V11 | Addition: equal $m$. | Sequences cannot be paired by index. |
| V12 | Subtraction: identical $M$. | Sites belong to different mesh objects. |
| V13 | Subtraction: equal $m$. | Sequences cannot be paired by index. |
| V14 | Field product: $T$ is `double`. | A product of vector fields is unavailable. |
| V15 | Field product: identical $M$. | Sites belong to different mesh objects. |
| V16 | Field product: equal $m$. | Sequences cannot be paired by index. |
| V17 | Field quotient: $T$ is `double`. | A quotient of vector fields is unavailable. |
| V18 | Field quotient: identical $M$. | Sites belong to different mesh objects. |
| V19 | Field quotient: equal $m$. | Sequences cannot be paired by index. |
| V20 | Field quotient: every $w_\alpha$ compares unequal to zero. | A sample has a zero denominator. |
| V21 | Uniform division: $a$ compares unequal to zero. | The common denominator is zero. |

The arithmetic adds no wider intermediate or finite-result check. Under IEEE 754 comparisons, both signed zeros compare equal to zero; NaN and either infinity pass the zero check. No near-zero tolerance is used. A nonzero divisor can still yield an overflowed, underflowed, or otherwise rounded result.

The exact zero comparison gives division a precise domain and avoids choosing a scale-dependent threshold for quantities whose units and physical interpretation are unknown to the container. The index bound and mesh identity are exact discrete properties; adding a numerical tolerance to them would not give a meaningful site match. There is no field equality operation to which a value tolerance could apply.

## 2.5. Conservation and discrete values

For a cell $c$, let $\Omega_c$ be its region and $V_c$ its volume, $q$ a conserved quantity per unit volume, $s$ its source per unit volume, and $J_{x,f}$ a representative flux-density component along positive $x$. Let $S_{c,f}$ be the outward directed area of incident face $f$. See [conservation notation](../../CFD_Symbol_Registry.md#conservation) and [geometry, gradients and physical transfer](../../CFD_Symbol_Registry.md#face-geometry-gradients-and-physical-transfer). After integrating the balance, representative face quadrature gives

$$
\frac{d}{dt}\int_{\Omega_c} q\,dV + \sum_{f\in\mathcal F(c)} J_{x,f} S_{c,f}
\approx \int_{\Omega_c} s\,dV.
$$

For the unit cross-section used by this mesh, $V_c$ is the cell width, and the outward directed areas at its lower and upper coordinate faces are $-1$ and $+1$. The exact cell average is $\bar q_c=V_c^{-1}\int_{\Omega_c}q\,dV$; a cell field stores a number that an application may use to approximate $\bar q_c$ or a centre value. The field itself makes neither approximation. A face field can store $J_{x,f}$, but does not multiply it by $S_{c,f}$. For an internal face, $S_{O(f),f}=-S_{N(f),f}$, so a common $J_{x,f}$ gives equal and opposite contributions. Conservation depends on the assembly using that common flux consistently, not on the field container alone.

A normal flux density already includes the normal direction; multiply it by unsigned area once. Equivalently, $Q_f\approx J_{x,f}S_f=J_{n,f}A_f$, where $J_{n,f}=J_{x,f}n_f$. These are alternatives, not successive multiplications. At the start boundary a positive $J_{x,f}$ gives negative $J_{n,f}$. An oriented integrated transfer $Q_f$ already includes direction and area: on an internal face it contributes $+Q_f$ to $O(f)$ and $-Q_f$ to $N(f)$; on a boundary it contributes only to the owner balance.

For a steady diffusion example, take $J=-\gamma\,d\phi/dx$, with scalar property $\gamma$ and unknown $\phi$. A discretisation approximates the face gradient from neighbouring cell values and mesh distances, then adds the face contribution to both rows. The implemented Diffusion operator consumes a cell-centred scalar diffusivity field; it performs its own face calculation and matrix assembly rather than automatically creating a face field. Boundary conditions add the missing end-face contributions separately. These equations explain the roles of the two storage locations without implying that field arithmetic computes derivatives or fluxes.

## 2.6. A shared face in a balance

Consider the two cells in [Section 1.7](#17-a-two-cell-picture), with unit cross-sectional area. Let their three face flux densities in the positive coordinate direction be $J_{x,0}=2$, $J_{x,1}=5$, and $J_{x,2}=1$, in consistent units. These are illustrative values, not results calculated by the field. Multiplying by each cell's outward directed area gives its net outward transfer:

$$
\begin{aligned}
\text{cell 0:}\quad &-J_{x,0}+J_{x,1}=-2+5=3,\\
\text{cell 1:}\quad &-J_{x,1}+J_{x,2}=-5+1=-4.
\end{aligned}
$$

The shared-face terms $+J_{x,1}$ and $-J_{x,1}$ cancel. Adding the cell balances leaves the net boundary transfer $-J_{x,0}+J_{x,2}=-1$; accumulation and sources must still balance it. The negative result means net transfer into the two-cell region. Storing $J_{x,1}$ once makes reuse possible; assembly applies the orientations.

# 3. C++ Implementation: Storage, Access, and Arithmetic

## 3.1. File layout

| Header path | Implementation path | Namespace |
|---|---|---|
| `include/cfd/field/field1d/field1d.hpp` | `src/field/field1d/field1d.cpp` | `cfd::field` |
| `include/cfd/field/field1d/field1d_operators.hpp` | Same header | `cfd::field` |
| `include/cfd/math/vector/vector1d.hpp` | Same header | `cfd::vector` |
| `include/cfd/mesh/mesh1d/fv_mesh1d.hpp` | `src/mesh/mesh1d/fv_mesh1d.cpp` | `cfd::mesh` |

The class header declares the template, constrains its supported types, and declares the aliases and external instantiations. It forward declares the mesh because the state holds a reference. The source includes the complete mesh definition to query its counts, defines the out-of-line members, and explicitly instantiates all four specialisations. Free operator templates are defined in their header for use at the call site.

## 3.2. API map

| C++ element | Physics | Mathematics | Implementation role |
|---|---|---|---|
| `CellCenter` | [Section 1.1](#11-sample-location-and-value-shape) | [Section 2.1](#21-domain-and-state-set) | Empty tag selecting cell-centred storage at compile time. |
| `FaceCenter` | [Section 1.1](#11-sample-location-and-value-shape) | [Section 2.1](#21-domain-and-state-set) | Empty tag selecting face-centred storage at compile time. |
| `FieldValueType, StorageTag (internal)` | [Section 1.1](#11-sample-location-and-value-shape) | [Section 2.1](#21-domain-and-state-set) | Identifies or instantiates the supported specialisations. |
| `VolScalarField1D` | [Section 1.1](#11-sample-location-and-value-shape) | [Section 2.1](#21-domain-and-state-set) | Identifies or instantiates the supported specialisations. |
| `SurfaceScalarField1D` | [Section 1.1](#11-sample-location-and-value-shape) | [Section 2.1](#21-domain-and-state-set) | Identifies or instantiates the supported specialisations. |
| `VolVectorField1D` | [Section 1.1](#11-sample-location-and-value-shape) | [Section 2.1](#21-domain-and-state-set) | Identifies or instantiates the supported specialisations. |
| `SurfaceVectorField1D` | [Section 1.1](#11-sample-location-and-value-shape) | [Section 2.1](#21-domain-and-state-set) | Identifies or instantiates the supported specialisations. |
| `Explicit instantiations (internal)` | [Section 1.1](#11-sample-location-and-value-shape) | [Section 2.1](#21-domain-and-state-set) | Identifies or instantiates the supported specialisations. |
| `Field1D(name, mesh, initial_val)` | [Section 1.2](#12-initialisation-and-ownership) | [Section 2.2](#22-construction-and-assignment) | Controls construction, transfer, or destruction of field data. |
| `Field1D with mesh rvalue (deleted)` | [Section 1.2](#12-initialisation-and-ownership) | [Section 2.2](#22-construction-and-assignment) | Controls construction, transfer, or destruction of field data. |
| `Field1D(const Field1D&)` | [Section 1.2](#12-initialisation-and-ownership) | [Section 2.2](#22-construction-and-assignment) | Controls construction, transfer, or destruction of field data. |
| `Field1D(Field1D&&)` | [Section 1.2](#12-initialisation-and-ownership) | [Section 2.2](#22-construction-and-assignment) | Controls construction, transfer, or destruction of field data. |
| `operator=(const Field1D&)` | [Section 1.2](#12-initialisation-and-ownership) | [Section 2.2](#22-construction-and-assignment) | Controls construction, transfer, or destruction of field data. |
| `operator=(Field1D&&)` | [Section 1.2](#12-initialisation-and-ownership) | [Section 2.2](#22-construction-and-assignment) | Controls construction, transfer, or destruction of field data. |
| `~Field1D()` | [Section 1.2](#12-initialisation-and-ownership) | [Section 2.2](#22-construction-and-assignment) | Controls construction, transfer, or destruction of field data. |
| `name_, mesh_, values_ (internal)` | [Section 1.2](#12-initialisation-and-ownership) | [Section 2.2](#22-construction-and-assignment) | Stores name, non-owning binding, and samples. |
| `Name()` | [Section 1.3](#13-inspection-and-updates) | [Section 2.3](#23-observation-and-fill) | Returns the name by const reference. |
| `Mesh()` | [Section 1.3](#13-inspection-and-updates) | [Section 2.3](#23-observation-and-fill) | Returns the mesh by const reference. |
| `size()` | [Section 1.3](#13-inspection-and-updates) | [Section 2.3](#23-observation-and-fill) | Reports a storage count. |
| `N_Faces()` | [Section 1.3](#13-inspection-and-updates) | [Section 2.3](#23-observation-and-fill) | Reports a storage count. |
| `operator[] (mutable)` | [Section 1.3](#13-inspection-and-updates) | [Section 2.3](#23-observation-and-fill) | Returns a sample by reference without a check. |
| `operator[] (const)` | [Section 1.3](#13-inspection-and-updates) | [Section 2.3](#23-observation-and-fill) | Returns a sample by reference without a check. |
| `at (mutable)` | [Section 1.3](#13-inspection-and-updates) | [Section 2.3](#23-observation-and-fill) | Checks the index and returns a sample by reference. |
| `at (const)` | [Section 1.3](#13-inspection-and-updates) | [Section 2.3](#23-observation-and-fill) | Checks the index and returns a sample by reference. |
| `values() (mutable)` | [Section 1.3](#13-inspection-and-updates) | [Section 2.3](#23-observation-and-fill) | Returns a view of the sample buffer. |
| `values() (const)` | [Section 1.3](#13-inspection-and-updates) | [Section 2.3](#23-observation-and-fill) | Returns a view of the sample buffer. |
| `span() (mutable)` | [Section 1.3](#13-inspection-and-updates) | [Section 2.3](#23-observation-and-fill) | Returns a view of the sample buffer. |
| `span() (const)` | [Section 1.3](#13-inspection-and-updates) | [Section 2.3](#23-observation-and-fill) | Returns a view of the sample buffer. |
| `Values() (mutable)` | [Section 1.3](#13-inspection-and-updates) | [Section 2.3](#23-observation-and-fill) | Returns a view of the sample buffer. |
| `Values() (const)` | [Section 1.3](#13-inspection-and-updates) | [Section 2.3](#23-observation-and-fill) | Returns a view of the sample buffer. |
| `Fill(value)` | [Section 1.3](#13-inspection-and-updates) | [Section 2.3](#23-observation-and-fill) | Overwrites every stored sample. |
| `operator+=(field)` | [Section 1.4](#14-pointwise-arithmetic) | [Section 2.4](#24-arithmetic-and-precision) | Applies pointwise arithmetic in place. |
| `operator-=(field)` | [Section 1.4](#14-pointwise-arithmetic) | [Section 2.4](#24-arithmetic-and-precision) | Applies pointwise arithmetic in place. |
| `operator*=(field)` | [Section 1.4](#14-pointwise-arithmetic) | [Section 2.4](#24-arithmetic-and-precision) | Applies pointwise arithmetic in place. |
| `operator/=(field)` | [Section 1.4](#14-pointwise-arithmetic) | [Section 2.4](#24-arithmetic-and-precision) | Applies pointwise arithmetic in place. |
| `operator*=(double)` | [Section 1.4](#14-pointwise-arithmetic) | [Section 2.4](#24-arithmetic-and-precision) | Applies pointwise arithmetic in place. |
| `operator/=(double)` | [Section 1.4](#14-pointwise-arithmetic) | [Section 2.4](#24-arithmetic-and-precision) | Applies pointwise arithmetic in place. |
| `operator+(field, field)` | [Section 1.4](#14-pointwise-arithmetic) | [Section 2.4](#24-arithmetic-and-precision) | Applies pointwise arithmetic to the value parameter. |
| `operator-(field, field)` | [Section 1.4](#14-pointwise-arithmetic) | [Section 2.4](#24-arithmetic-and-precision) | Applies pointwise arithmetic to the value parameter. |
| `operator-(field)` | [Section 1.4](#14-pointwise-arithmetic) | [Section 2.4](#24-arithmetic-and-precision) | Applies pointwise arithmetic to the value parameter. |
| `operator*(field, double)` | [Section 1.4](#14-pointwise-arithmetic) | [Section 2.4](#24-arithmetic-and-precision) | Applies pointwise arithmetic to the value parameter. |
| `operator*(double, field)` | [Section 1.4](#14-pointwise-arithmetic) | [Section 2.4](#24-arithmetic-and-precision) | Applies pointwise arithmetic to the value parameter. |
| `operator/(field, double)` | [Section 1.4](#14-pointwise-arithmetic) | [Section 2.4](#24-arithmetic-and-precision) | Applies pointwise arithmetic to the value parameter. |
| `operator*(field, field)` | [Section 1.4](#14-pointwise-arithmetic) | [Section 2.4](#24-arithmetic-and-precision) | Applies pointwise arithmetic to the value parameter. |
| `operator/(field, field)` | [Section 1.4](#14-pointwise-arithmetic) | [Section 2.4](#24-arithmetic-and-precision) | Applies pointwise arithmetic to the value parameter. |

## 3.3. State, tags, and specialisations


```cpp
    std::string name_;
    const cfd::mesh::FvMesh1D& mesh_;
    std::vector<FieldValueType> values_;
```

The string names the data, the reference fixes mesh identity without copying geometry, and the vector owns contiguous sample storage. Counts are derived from storage ([Section 2.1](#21-domain-and-state-set)).


```cpp
struct CellCenter {};
struct FaceCenter {};

template<typename FieldValueType, typename StorageTag>
class Field1D
{
    static_assert(std::is_same_v<FieldValueType, double> ||
                  std::is_same_v<FieldValueType, cfd::vector::Vector1D>, "Unsupported field type");
    static_assert(std::is_same_v<StorageTag, CellCenter> ||
                  std::is_same_v<StorageTag, FaceCenter>, "Unsupported field storage tag");

```

The excerpt combines the tag and class declarations and omits documentation comments and member declarations. The compile-time assertions enforce V1 and V2 using the exact diagnostics `Unsupported field type` and `Unsupported field storage tag`. The tags select the indexed sites without adding per-field storage ([Section 1.1](#11-sample-location-and-value-shape)).

The previous revision described `CellLocation`, `FaceLocation`, and a separate `FieldLocation` enum in `types.hpp`. Those names and that file no longer describe the current sources: the class now uses `CellCenter` and `FaceCenter` as its storage tags.


```cpp
extern template class Field1D<double, CellCenter>;
extern template class Field1D<double, FaceCenter>;
extern template class Field1D<cfd::vector::Vector1D, CellCenter>;
extern template class Field1D<cfd::vector::Vector1D, FaceCenter>;

using VolScalarField1D = Field1D<double, CellCenter>;
using SurfaceScalarField1D = Field1D<double, FaceCenter>;
using VolVectorField1D = Field1D<cfd::vector::Vector1D, CellCenter>;
using SurfaceVectorField1D = Field1D<cfd::vector::Vector1D, FaceCenter>;
```

| Alias | Representation | Location |
|---|---|---|
| `VolScalarField1D` | `double` | Cell |
| `SurfaceScalarField1D` | `double` | Face |
| `VolVectorField1D` | `Vector1D` | Cell |
| `SurfaceVectorField1D` | `Vector1D` | Face |

The header excerpt omits documentation comments between declarations. The external declarations pair with these explicit instantiation definitions. Consumers link the field implementation for the out-of-line methods ([Section 3.1](#31-file-layout)).


```cpp
template class Field1D<double, CellCenter>;
template class Field1D<double, FaceCenter>;
template class Field1D<cfd::vector::Vector1D, CellCenter>;
template class Field1D<cfd::vector::Vector1D, FaceCenter>;
```

These definitions supply the same four type and location combinations ([Section 2.1](#21-domain-and-state-set)).

## 3.4. Construction and assignment contracts

### 3.4.1. Initial construction

**Purpose:** Allocate one sample per cell or face.

```cpp
    explicit Field1D
    (
        std::string name,
        const cfd::mesh::FvMesh1D& mesh,
        const FieldValueType& initial_val = FieldValueType{}
    );
    Field1D(std::string, cfd::mesh::FvMesh1D&&, const FieldValueType& = FieldValueType{}) = delete;
```

The excerpt omits the header's documentation comments. The declaration supplies `explicit` and the default value, neither of which repeats in the definition. The rvalue overload is deleted at its declaration.

| Parameter | Meaning |
|---|---|
| `name` | Field label, taken by value. |
| `mesh` | Mesh to reference. |
| `initial_val` | Value copied into each sample; defaults to value initialisation (scalar zero or a vector with a zero component). |

**Output**

- A field bound to the given mesh.

| Phase | Work | Where |
|---|---|---|
| Bind | Move the name and bind the reference. | Member initialisers. |
| Populate | Select the mesh count and fill storage. | Constructor body. |

```cpp
template<typename FieldValueType, typename StorageTag>
Field1D<FieldValueType, StorageTag>::Field1D(std::string name, const cfd::mesh::FvMesh1D& mesh,
                                   const FieldValueType& initial_val)
    : name_(std::move(name)), mesh_(mesh)
{
    if constexpr (std::is_same_v<StorageTag, CellCenter>)
        values_.assign(mesh.N_Cells(), initial_val);
    else
        values_.assign(mesh.N_Faces(), initial_val);
}
```

The definition omits its explanatory comments. The constructor selects the count at compile time from V2. V3 leaves the lifetime obligation with the caller ([Section 2.2](#22-construction-and-assignment)).

### 3.4.2. Copy and move construction

**Purpose:** Duplicate or transfer field data.

```cpp
    Field1D(const Field1D&) = default;
    Field1D(Field1D&&) noexcept = default;
```

Both definitions are defaulted at their declarations; the move constructor is `noexcept`.

| Parameter | Meaning |
|---|---|
| `(unnamed)` | Source field, by const reference for copy or rvalue reference for move. |

**Output**

- A field bound to the source mesh, with copied or moved data.
The reference member keeps the same mesh identity in both cases ([Section 2.2](#22-construction-and-assignment)).

### 3.4.3. Copy and move assignment

**Purpose:** Replace field data on the same mesh.

```cpp
    Field1D& operator=(const Field1D& rhs);
    Field1D& operator=(Field1D&& rhs);
```

Neither declaration adds a qualifier absent from its definition.

| Parameter | Meaning |
|---|---|
| `rhs` | Field of the same specialisation. |

**Output**

- A reference to the destination field.

| Phase | Work | Where |
|---|---|---|
| Guard | Handle self move, when applicable, and compare mesh addresses. | Before member assignments. |
| Commit | Copy or move the name and vector. | After the guard. |

```cpp
template<typename FieldValueType, typename StorageTag>
Field1D<FieldValueType, StorageTag>& Field1D<FieldValueType, StorageTag>::operator=(const Field1D<FieldValueType, StorageTag>& rhs)
{
    if (&mesh_ != &rhs.mesh_)
    {
        throw std::invalid_argument("Field1D<Type, StorageTag>::operator=: mesh mismatch");
    }
    name_ = rhs.name_;
    values_ = rhs.values_;
    return *this;
}

template<typename FieldValueType, typename StorageTag>
Field1D<FieldValueType, StorageTag>& Field1D<FieldValueType, StorageTag>::operator=(Field1D<FieldValueType, StorageTag>&& rhs)
{
    if (this == &rhs) return *this;
    if (&mesh_ != &rhs.mesh_)
    {
        throw std::invalid_argument("Field1D<Type, StorageTag>::operator=: mesh mismatch");
    }
    name_ = std::move(rhs.name_);
    values_ = std::move(rhs.values_);
    return *this;
}
```

The definitions omit explanatory comments. Copy checks V4 before the two assignments. Move takes the V5 early return for self move, checks V6, and then transfers both members. Rejection precedes mutation, with the copy allocation limitation described in [Section 2.2](#22-construction-and-assignment).

### 3.4.4. Destruction

**Purpose:** Release field-owned data.

```cpp
    ~Field1D() = default;
```

The destructor is defaulted at its declaration.

| Parameter | Meaning |
|---|---|
| — | No parameters. |

**Output**

- No return value; field data is destroyed.
The reference does not own the mesh ([Section 2.2](#22-construction-and-assignment)).

## 3.5. Inspection and update contracts

### 3.5.1. Name

**Purpose:** A const reference to the stored name.

```cpp
    [[nodiscard]] const std::string& Name() const noexcept;
```

The declarations add `[[nodiscard]]`; the out-of-line definitions retain the other shown qualifiers.

| Parameter | Meaning |
|---|---|
| — | No parameters. |

**Output**

- A const reference to the stored name.

```cpp
template<typename FieldValueType, typename StorageTag>
const std::string& Field1D<FieldValueType, StorageTag>::Name() const noexcept
{ return name_; }
```

The name is read directly. See [Section 2.3](#23-observation-and-fill).

### 3.5.2. Mesh

**Purpose:** A const reference to the bound mesh.

```cpp
    [[nodiscard]] const cfd::mesh::FvMesh1D& Mesh() const noexcept;
```

The declarations add `[[nodiscard]]`; the out-of-line definitions retain the other shown qualifiers.

| Parameter | Meaning |
|---|---|
| — | No parameters. |

**Output**

- A const reference to the bound mesh.

```cpp
template<typename FieldValueType, typename StorageTag>
const cfd::mesh::FvMesh1D& Field1D<FieldValueType, StorageTag>::Mesh() const noexcept
{ return mesh_; }
```

The reference exposes mesh identity without copying geometry. See [Section 2.3](#23-observation-and-fill).

### 3.5.3. size

**Purpose:** The number of elements currently stored.

```cpp
    [[nodiscard]] std::size_t size() const noexcept;
```

The declarations add `[[nodiscard]]`; the out-of-line definitions retain the other shown qualifiers.

| Parameter | Meaning |
|---|---|
| — | No parameters. |

**Output**

- The number of elements currently stored.

```cpp
template<typename FieldValueType, typename StorageTag>
std::size_t Field1D<FieldValueType, StorageTag>::size() const noexcept
{ return values_.size(); }
```

The vector supplies the count. See [Section 2.3](#23-observation-and-fill).

### 3.5.4. N_Faces

**Purpose:** The number of elements currently stored in a face field.

```cpp
    [[nodiscard]] std::size_t N_Faces() const noexcept requires std::is_same_v<StorageTag, FaceCenter>;
```

The declarations add `[[nodiscard]]`; the out-of-line definitions retain the other shown qualifiers.

| Parameter | Meaning |
|---|---|
| — | No parameters. |

**Output**

- The number of elements currently stored in a face field.

```cpp
template<typename FieldValueType, typename StorageTag>
std::size_t Field1D<FieldValueType, StorageTag>::N_Faces() const noexcept requires std::is_same_v<StorageTag, FaceCenter>
{ return values_.size(); }
```

V7 restricts this query to face fields. It reports the vector length, including after a move, and does not query mesh geometry. See [Section 2.3](#23-observation-and-fill).

### 3.5.5. Unchecked indexing

**Purpose:** Read or update one sample with a valid index.

```cpp
    [[nodiscard]] FieldValueType& operator[](std::size_t index) noexcept;
    [[nodiscard]] const FieldValueType& operator[](std::size_t index) const noexcept;
```

The declarations add `[[nodiscard]]`; the out-of-line definitions retain the other shown qualifiers.

| Parameter | Meaning |
|---|---|
| `index` | Zero based index in the current sequence. |

**Output**

- A mutable reference on a mutable field or a const reference on a const field.

```cpp
template<typename FieldValueType, typename StorageTag>
FieldValueType& Field1D<FieldValueType, StorageTag>::operator[](std::size_t index) noexcept
{ return values_[index]; }

template<typename FieldValueType, typename StorageTag>
const FieldValueType& Field1D<FieldValueType, StorageTag>::operator[](std::size_t index) const noexcept
{ return values_[index]; }
```

The vector is indexed directly, so V8 is a caller precondition ([Section 2.3](#23-observation-and-fill)).

### 3.5.6. Checked indexing

**Purpose:** Read or update a sample after checking its index.

```cpp
    [[nodiscard]] FieldValueType& at(std::size_t index);
    [[nodiscard]] const FieldValueType& at(std::size_t index) const;
```

The declarations add `[[nodiscard]]`; the out-of-line definitions retain the other shown qualifiers.

| Parameter | Meaning |
|---|---|
| `index` | Zero based index in the current sequence. |

**Output**

- A mutable or const reference; an invalid index throws `std::out_of_range`.

```cpp
template<typename FieldValueType, typename StorageTag>
FieldValueType& Field1D<FieldValueType, StorageTag>::at(std::size_t index)
{
    if (index >= values_.size()) throw std::out_of_range("Field1D<Type, StorageTag>::at: index out of range");
    return values_[index];
}

template<typename FieldValueType, typename StorageTag>
const FieldValueType& Field1D<FieldValueType, StorageTag>::at(std::size_t index) const
{
    if (index >= values_.size()) throw std::out_of_range("Field1D<Type, StorageTag>::at: index out of range");
    return values_[index];
}
```

Both overloads check V9 before indexing ([Section 2.3](#23-observation-and-fill)).

### 3.5.7. values

**Purpose:** View the current sample buffer.

```cpp
    [[nodiscard]] std::span<FieldValueType> values() noexcept;
    [[nodiscard]] std::span<const FieldValueType> values() const noexcept;
```

The declarations add `[[nodiscard]]`; the out-of-line definitions retain the other shown qualifiers.

| Parameter | Meaning |
|---|---|
| — | No parameters. |

**Output**

- A mutable or const span with the field's current length.

```cpp
template<typename FieldValueType, typename StorageTag>
std::span<FieldValueType> Field1D<FieldValueType, StorageTag>::values() noexcept
{ return values_; }

template<typename FieldValueType, typename StorageTag>
std::span<const FieldValueType> Field1D<FieldValueType, StorageTag>::values() const noexcept
{ return values_; }
```

The vector converts directly to a span. All three spellings view the same storage without copying or extending its lifetime ([Section 2.3](#23-observation-and-fill)).

### 3.5.8. span

**Purpose:** View the current sample buffer.

```cpp
    [[nodiscard]] std::span<FieldValueType> span() noexcept;
    [[nodiscard]] std::span<const FieldValueType> span() const noexcept;
```

The declarations add `[[nodiscard]]`; the out-of-line definitions retain the other shown qualifiers.

| Parameter | Meaning |
|---|---|
| — | No parameters. |

**Output**

- A mutable or const span with the field's current length.

```cpp
template<typename FieldValueType, typename StorageTag>
std::span<FieldValueType> Field1D<FieldValueType, StorageTag>::span() noexcept
{ return values_; }

template<typename FieldValueType, typename StorageTag>
std::span<const FieldValueType> Field1D<FieldValueType, StorageTag>::span() const noexcept
{ return values_; }
```

The vector converts directly to a span. All three spellings view the same storage without copying or extending its lifetime ([Section 2.3](#23-observation-and-fill)).

### 3.5.9. Values

**Purpose:** View the current sample buffer.

```cpp
    [[nodiscard]] std::span<FieldValueType> Values() noexcept;
    [[nodiscard]] std::span<const FieldValueType> Values() const noexcept;
```

The declarations add `[[nodiscard]]`; the out-of-line definitions retain the other shown qualifiers.

| Parameter | Meaning |
|---|---|
| — | No parameters. |

**Output**

- A mutable or const span with the field's current length.

```cpp
template<typename FieldValueType, typename StorageTag>
std::span<FieldValueType> Field1D<FieldValueType, StorageTag>::Values() noexcept
{ return values_; }

template<typename FieldValueType, typename StorageTag>
std::span<const FieldValueType> Field1D<FieldValueType, StorageTag>::Values() const noexcept
{ return values_; }
```

The vector converts directly to a span. All three spellings view the same storage without copying or extending its lifetime ([Section 2.3](#23-observation-and-fill)).

### 3.5.10. Fill

**Purpose:** Replace every sample with a uniform value.

```cpp
    void Fill(const FieldValueType& value);
```

The declaration adds no qualifiers.

| Parameter | Meaning |
|---|---|
| `value` | Replacement sample. |

**Output**

- No return value; the existing entries are overwritten.

```cpp
template<typename FieldValueType, typename StorageTag>
void Field1D<FieldValueType, StorageTag>::Fill(const FieldValueType& value) { std::fill(values_.begin(), values_.end(), value); }
```

The fill uses the current storage range and preserves its length ([Section 2.3](#23-observation-and-fill)).

## 3.6. Compound arithmetic contracts

### 3.6.1. Field addition

**Purpose:** Add corresponding samples.

```cpp
    Field1D& operator+=(const Field1D& rhs);
```

The declaration adds no qualifiers absent from the definition.

| Parameter | Meaning |
|---|---|
| `rhs` | Field of the same specialisation. |

**Output**

- A reference to the updated field.

| Phase | Work | Where |
|---|---|---|
| Validate | Compare mesh addresses and lengths. | Before the loop. |
| Update | Apply the operation sample by sample. | Loop body. |

```cpp
template<typename FieldValueType, typename StorageTag>
Field1D<FieldValueType, StorageTag>& Field1D<FieldValueType, StorageTag>::operator+=(const Field1D<FieldValueType, StorageTag>& rhs)
{
    if (&mesh_ != &rhs.mesh_) throw std::invalid_argument("Field1D<Type, StorageTag>::operator+=: mesh mismatch");
    if (values_.size() != rhs.values_.size()) throw std::invalid_argument("Field1D<Type, StorageTag>::operator+=: size mismatch");
    for (std::size_t i = 0; i < values_.size(); ++i) values_[i] += rhs.values_[i];
    return *this;
}
```

V10 and V11 apply before any writes. The loop updates the corresponding stored values ([Section 2.4](#24-arithmetic-and-precision)).

### 3.6.2. Field subtraction

**Purpose:** Subtract corresponding samples.

```cpp
    Field1D& operator-=(const Field1D& rhs);
```

The declaration adds no qualifiers absent from the definition.

| Parameter | Meaning |
|---|---|
| `rhs` | Field of the same specialisation. |

**Output**

- A reference to the updated field.

| Phase | Work | Where |
|---|---|---|
| Validate | Compare mesh addresses and lengths. | Before the loop. |
| Update | Apply the operation sample by sample. | Loop body. |

```cpp
template<typename FieldValueType, typename StorageTag>
Field1D<FieldValueType, StorageTag>& Field1D<FieldValueType, StorageTag>::operator-=(const Field1D<FieldValueType, StorageTag>& rhs)
{
    if (&mesh_ != &rhs.mesh_) throw std::invalid_argument("Field1D<Type, StorageTag>::operator-=: mesh mismatch");
    if (values_.size() != rhs.values_.size()) throw std::invalid_argument("Field1D<Type, StorageTag>::operator-=: size mismatch");
    for (std::size_t i = 0; i < values_.size(); ++i) values_[i] -= rhs.values_[i];
    return *this;
}
```

V12 and V13 apply before any writes. The loop updates the corresponding stored values ([Section 2.4](#24-arithmetic-and-precision)).

### 3.6.3. Field multiplication

**Purpose:** Multiply corresponding scalar samples.

```cpp
    Field1D& operator*=(const Field1D& rhs) requires std::is_same_v<FieldValueType, double>;
```

The declaration adds no qualifiers absent from the definition.

| Parameter | Meaning |
|---|---|
| `rhs` | Field of the same specialisation. |

**Output**

- A reference to the updated field.

| Phase | Work | Where |
|---|---|---|
| Validate | Restrict the type, then compare mesh addresses and lengths. | Before the loop. |
| Update | Apply the operation sample by sample. | Loop body. |

```cpp
template<typename FieldValueType, typename StorageTag>
Field1D<FieldValueType, StorageTag>& Field1D<FieldValueType, StorageTag>::operator*=(const Field1D<FieldValueType, StorageTag>& rhs) requires std::is_same_v<FieldValueType, double>
{
    if (&mesh_ != &rhs.mesh_) throw std::invalid_argument("Field1D<Type, StorageTag>::operator*=: mesh mismatch");
    if (values_.size() != rhs.values_.size()) throw std::invalid_argument("Field1D<Type, StorageTag>::operator*=: size mismatch");
    for (std::size_t i = 0; i < values_.size(); ++i) values_[i] *= rhs.values_[i];
    return *this;
}
```

V14, then V15 and V16 at runtime govern availability and validation. The loop updates the corresponding stored values ([Section 2.4](#24-arithmetic-and-precision)).

### 3.6.4. Field division

**Purpose:** Divide corresponding scalar samples.

```cpp
    Field1D& operator/=(const Field1D& rhs) requires std::is_same_v<FieldValueType, double>;
```

The declaration adds no qualifiers absent from the definition.

| Parameter | Meaning |
|---|---|
| `rhs` | Field of the same specialisation. |

**Output**

- A reference to the updated field.

| Phase | Work | Where |
|---|---|---|
| Validate | Restrict the type, compare mesh and length, then scan all denominators. | Before the loop. |
| Update | Apply the operation sample by sample. | Loop body. |

```cpp
template<typename FieldValueType, typename StorageTag>
Field1D<FieldValueType, StorageTag>& Field1D<FieldValueType, StorageTag>::operator/=(const Field1D<FieldValueType, StorageTag>& rhs) requires std::is_same_v<FieldValueType, double>
{
    if (&mesh_ != &rhs.mesh_) throw std::invalid_argument("Field1D<Type, StorageTag>::operator/=: mesh mismatch");
    if (values_.size() != rhs.values_.size()) throw std::invalid_argument("Field1D<Type, StorageTag>::operator/=: size mismatch");
    if (std::find(rhs.values_.begin(), rhs.values_.end(), 0.0) != rhs.values_.end())
    {
        throw std::invalid_argument("Field1D<Type, StorageTag>::operator/=: division by zero");
    }
    for (std::size_t i = 0; i < values_.size(); ++i)
    {
        values_[i] /= rhs.values_[i];
    }
    return *this;
}
```

V17, then V18, V19, and V20 at runtime govern availability and validation. The loop updates the corresponding stored values ([Section 2.4](#24-arithmetic-and-precision)).

### 3.6.5. Uniform multiplication

**Purpose:** Scale all samples.

```cpp
    Field1D& operator*=(double scalar);
```

The declaration adds no qualifiers absent from the definition.

| Parameter | Meaning |
|---|---|
| `scalar` | Uniform double factor or denominator. |

**Output**

- A reference to the updated field.

```cpp
template<typename FieldValueType, typename StorageTag>
Field1D<FieldValueType, StorageTag>& Field1D<FieldValueType, StorageTag>::operator*=(double scalar)
{
    for (FieldValueType& value : values_) value *= scalar;
    return *this;
}
```

No compatibility check is needed for a uniform factor. The loop updates the corresponding stored values ([Section 2.4](#24-arithmetic-and-precision)).

### 3.6.6. Uniform division

**Purpose:** Divide every sample by the same number.

```cpp
    Field1D& operator/=(double scalar);
```

The declaration adds no qualifiers absent from the definition.

| Parameter | Meaning |
|---|---|
| `scalar` | Uniform double factor or denominator. |

**Output**

- A reference to the updated field.

| Phase | Work | Where |
|---|---|---|
| Validate | Check the common denominator for zero. | Before the loop. |
| Update | Apply the operation sample by sample. | Loop body. |

```cpp
template<typename FieldValueType, typename StorageTag>
Field1D<FieldValueType, StorageTag>& Field1D<FieldValueType, StorageTag>::operator/=(double scalar)
{
    if (scalar == 0.0) throw std::invalid_argument("Field1D<Type, StorageTag>::operator/=: division by zero");
    for (FieldValueType& value : values_) value /= scalar;
    return *this;
}
```

V21 applies before any writes. The loop updates the corresponding stored values ([Section 2.4](#24-arithmetic-and-precision)).

## 3.7. Free arithmetic contracts

### 3.7.1. Field addition

**Purpose:** Add two fields with matching mesh and location.

```cpp
template<typename FieldValueType, typename StorageTag>
[[nodiscard]] Field1D<FieldValueType, StorageTag> operator+
(
    Field1D<FieldValueType, StorageTag> lhs,
    const Field1D<FieldValueType, StorageTag>& rhs
)
```

The signature is shown as an excerpt; the header defines the function in place with `[[nodiscard]]`. The leading comment is omitted from the definition because the purpose above covers it.

| Parameter | Meaning |
|---|---|
| `lhs` | Field value parameter; supplies the result name and mesh. |
| `rhs` | Field of the same specialisation. |

**Output**

- A field value containing the result, with the name and mesh of the by-value operand.

| Phase | Work | Where |
|---|---|---|
| Apply | Call the compound operator on the value parameter. | Operator body. |
| Return | Return the updated field. | Return statement. |

```cpp
template<typename FieldValueType, typename StorageTag>
[[nodiscard]] Field1D<FieldValueType, StorageTag> operator+
(
    Field1D<FieldValueType, StorageTag> lhs,
    const Field1D<FieldValueType, StorageTag>& rhs
)
{
    lhs += rhs;
    return lhs;
}
```

The operator delegates to `operator+=`; V10 and V11 apply ([Section 2.4](#24-arithmetic-and-precision)).

### 3.7.2. Field subtraction

**Purpose:** Subtract one field from another with matching mesh and location.

```cpp
template<typename FieldValueType, typename StorageTag>
[[nodiscard]] Field1D<FieldValueType, StorageTag> operator-
(
    Field1D<FieldValueType, StorageTag> lhs,
    const Field1D<FieldValueType, StorageTag>& rhs
)
```

The signature is shown as an excerpt; the header defines the function in place with `[[nodiscard]]`. The leading comment is omitted from the definition because the purpose above covers it.

| Parameter | Meaning |
|---|---|
| `lhs` | Field value parameter; supplies the result name and mesh. |
| `rhs` | Field of the same specialisation. |

**Output**

- A field value containing the result, with the name and mesh of the by-value operand.

| Phase | Work | Where |
|---|---|---|
| Apply | Call the compound operator on the value parameter. | Operator body. |
| Return | Return the updated field. | Return statement. |

```cpp
template<typename FieldValueType, typename StorageTag>
[[nodiscard]] Field1D<FieldValueType, StorageTag> operator-
(
    Field1D<FieldValueType, StorageTag> lhs,
    const Field1D<FieldValueType, StorageTag>& rhs
)
{
    lhs -= rhs;
    return lhs;
}
```

The operator delegates to `operator-=`; V12 and V13 apply ([Section 2.4](#24-arithmetic-and-precision)).

### 3.7.3. Negation

**Purpose:** Negate every value in a field.

```cpp
template<typename FieldValueType, typename StorageTag>
[[nodiscard]] Field1D<FieldValueType, StorageTag> operator-(Field1D<FieldValueType, StorageTag> field)
```

The signature is shown as an excerpt; the header defines the function in place with `[[nodiscard]]`. The leading comment is omitted from the definition because the purpose above covers it.

| Parameter | Meaning |
|---|---|
| `field` | Field value parameter; supplies the result name and mesh. |

**Output**

- A field value containing the result, with the name and mesh of the by-value operand.

| Phase | Work | Where |
|---|---|---|
| Apply | Call the compound operator on the value parameter. | Operator body. |
| Return | Return the updated field. | Return statement. |

```cpp
template<typename FieldValueType, typename StorageTag>
[[nodiscard]] Field1D<FieldValueType, StorageTag> operator-(Field1D<FieldValueType, StorageTag> field)
{
    field *= -1.0;
    return field;
}
```

The operator delegates to `operator*=` with a factor of −1; no compatibility check is needed ([Section 2.4](#24-arithmetic-and-precision)).

### 3.7.4. Field times scalar

**Purpose:** Multiply a field by a scalar.

```cpp
template<typename FieldValueType, typename StorageTag>
[[nodiscard]] Field1D<FieldValueType, StorageTag> operator*(Field1D<FieldValueType, StorageTag> lhs, double scalar)
```

The signature is shown as an excerpt; the header defines the function in place with `[[nodiscard]]`. The leading comment is omitted from the definition because the purpose above covers it.

| Parameter | Meaning |
|---|---|
| `lhs` | Field value parameter; supplies the result name and mesh. |
| `scalar` | Uniform double factor or denominator. |

**Output**

- A field value containing the result, with the name and mesh of the by-value operand.

| Phase | Work | Where |
|---|---|---|
| Apply | Call the compound operator on the value parameter. | Operator body. |
| Return | Return the updated field. | Return statement. |

```cpp
template<typename FieldValueType, typename StorageTag>
[[nodiscard]] Field1D<FieldValueType, StorageTag> operator*(Field1D<FieldValueType, StorageTag> lhs, double scalar)
{
    lhs *= scalar;
    return lhs;
}
```

The operator delegates to `operator*=`; no compatibility check is needed ([Section 2.4](#24-arithmetic-and-precision)).

### 3.7.5. Scalar times field

**Purpose:** Multiply a field by a scalar.

```cpp
template<typename FieldValueType, typename StorageTag>
[[nodiscard]] Field1D<FieldValueType, StorageTag> operator*(double scalar, Field1D<FieldValueType, StorageTag> rhs)
```

The signature is shown as an excerpt; the header defines the function in place with `[[nodiscard]]`. The leading comment is omitted from the definition because the purpose above covers it.

| Parameter | Meaning |
|---|---|
| `scalar` | Uniform double factor or denominator. |
| `rhs` | Field value parameter; supplies the result name and mesh. |

**Output**

- A field value containing the result, with the name and mesh of the by-value operand.

| Phase | Work | Where |
|---|---|---|
| Apply | Call the compound operator on the value parameter. | Operator body. |
| Return | Return the updated field. | Return statement. |

```cpp
template<typename FieldValueType, typename StorageTag>
[[nodiscard]] Field1D<FieldValueType, StorageTag> operator*(double scalar, Field1D<FieldValueType, StorageTag> rhs)
{
    rhs *= scalar;
    return std::move(rhs);
}
```

The operator delegates to `operator*=` and explicitly moves the local result on return; no compatibility check is needed ([Section 2.4](#24-arithmetic-and-precision)).

### 3.7.6. Field divided by scalar

**Purpose:** Divide a field by a scalar.

```cpp
template<typename FieldValueType, typename StorageTag>
[[nodiscard]] Field1D<FieldValueType, StorageTag> operator/(Field1D<FieldValueType, StorageTag> lhs, double scalar)
```

The signature is shown as an excerpt; the header defines the function in place with `[[nodiscard]]`. The leading comment is omitted from the definition because the purpose above covers it.

| Parameter | Meaning |
|---|---|
| `lhs` | Field value parameter; supplies the result name and mesh. |
| `scalar` | Uniform double factor or denominator. |

**Output**

- A field value containing the result, with the name and mesh of the by-value operand.

| Phase | Work | Where |
|---|---|---|
| Apply | Call the compound operator on the value parameter. | Operator body. |
| Return | Return the updated field. | Return statement. |

```cpp
template<typename FieldValueType, typename StorageTag>
[[nodiscard]] Field1D<FieldValueType, StorageTag> operator/(Field1D<FieldValueType, StorageTag> lhs, double scalar)
{
    lhs /= scalar;
    return lhs;
}
```

The operator delegates to `operator/=`; V21 applies ([Section 2.4](#24-arithmetic-and-precision)).

### 3.7.7. Field times field

**Purpose:** Multiply two scalar fields with matching mesh and location.

```cpp
template<typename FieldValueType, typename StorageTag>
    requires std::is_same_v<FieldValueType, double>
[[nodiscard]] Field1D<FieldValueType, StorageTag> operator*
(
    Field1D<FieldValueType, StorageTag> lhs,
    const Field1D<FieldValueType, StorageTag>& rhs
)
```

The signature is shown as an excerpt; the header defines the function in place with `[[nodiscard]]`. The leading comment is omitted from the definition because the purpose above covers it.

| Parameter | Meaning |
|---|---|
| `lhs` | Field value parameter; supplies the result name and mesh. |
| `rhs` | Field of the same specialisation. |

**Output**

- A field value containing the result, with the name and mesh of the by-value operand.

| Phase | Work | Where |
|---|---|---|
| Apply | Call the compound operator on the value parameter. | Operator body. |
| Return | Return the updated field. | Return statement. |

```cpp
template<typename FieldValueType, typename StorageTag>
    requires std::is_same_v<FieldValueType, double>
[[nodiscard]] Field1D<FieldValueType, StorageTag> operator*
(
    Field1D<FieldValueType, StorageTag> lhs,
    const Field1D<FieldValueType, StorageTag>& rhs
)
{
    lhs *= rhs;
    return lhs;
}
```

The operator delegates to `operator*=`; V14–V16 apply ([Section 2.4](#24-arithmetic-and-precision)).

### 3.7.8. Field divided by field

**Purpose:** Divide one scalar field by another with matching mesh and location.

```cpp
template<typename FieldValueType, typename StorageTag>
    requires std::is_same_v<FieldValueType, double>
[[nodiscard]] Field1D<FieldValueType, StorageTag> operator/
(
    Field1D<FieldValueType, StorageTag> lhs,
    const Field1D<FieldValueType, StorageTag>& rhs
)
```

The signature is shown as an excerpt; the header defines the function in place with `[[nodiscard]]`. The leading comment is omitted from the definition because the purpose above covers it.

| Parameter | Meaning |
|---|---|
| `lhs` | Field value parameter; supplies the result name and mesh. |
| `rhs` | Field of the same specialisation. |

**Output**

- A field value containing the result, with the name and mesh of the by-value operand.

| Phase | Work | Where |
|---|---|---|
| Apply | Call the compound operator on the value parameter. | Operator body. |
| Return | Return the updated field. | Return statement. |

```cpp
template<typename FieldValueType, typename StorageTag>
    requires std::is_same_v<FieldValueType, double>
[[nodiscard]] Field1D<FieldValueType, StorageTag> operator/
(
    Field1D<FieldValueType, StorageTag> lhs,
    const Field1D<FieldValueType, StorageTag>& rhs
)
{
    lhs /= rhs;
    return lhs;
}
```

The operator delegates to `operator/=`; V17–V20 apply ([Section 2.4](#24-arithmetic-and-precision)).

## 3.8. Validation and diagnostics

There is no shared validator or anonymous-namespace helper. The compound operators check their own operands, and the free operators reuse those checks by delegation ([Section 3.7](#37-free-arithmetic-contracts)). The checks below run from left to right within each operation. Messages are fixed string literals, so no locale or numeric formatting is involved.

| Operation | Check order | Exception type |
|---|---|---|
| Assignment | Copy: V4. Move: V5 early return, then V6. | `std::invalid_argument` for mesh mismatch. |
| Checked indexing | V9 in each overload. | `std::out_of_range` |
| Compound addition | V10 → V11 | `std::invalid_argument` |
| Compound subtraction | V12 → V13 | `std::invalid_argument` |
| Compound field multiplication | V14 at compile time; V15 → V16 at runtime. | `std::invalid_argument` at runtime. |
| Compound field division | V17 at compile time; V18 → V19 → V20 at runtime. | `std::invalid_argument` at runtime. |
| Compound scalar division | V21 | `std::invalid_argument` |

The full message strings appear in the definitions in [Section 3.4](#34-construction-and-assignment-contracts), [Section 3.5](#35-inspection-and-update-contracts), and [Section 3.6](#36-compound-arithmetic-contracts). Assertions V1 and V2, the deleted overload V3, and the constraint V7 are compile-time checks. V8 is a caller precondition.

Field division validates all divisors before modifying any sample. For example, with a zero in the final denominator, the operation throws `std::invalid_argument` and even the earlier numerator entries remain unchanged (V20; [Section 2.4](#24-arithmetic-and-precision)). Failed mesh checks and failed checked access also leave the state unchanged. Copy assignment's allocation limitation is described in [Section 2.2](#22-construction-and-assignment).

## 3.9. Qualifiers and guarantees

| Qualifier | Meaning here |
|---|---|
| `[[nodiscard]]` | Marks queries, accessors, and free arithmetic results as intended for use. |
| `explicit` | Prevents implicit use of the primary constructor in copy initialisation. |
| `const` | Exposes the mesh read-only and lets const field accessors return read-only samples or spans. |
| `noexcept` | Marks move construction and the unchecked query and access operations as nonthrowing. It does not make an invalid index safe. |
| `requires` | Gates the face count and field-to-field product or quotient at compile time (V7, V14, V17). |
| `= default` / `= delete` | Uses memberwise copy construction, move construction, and destruction, and rejects the nonconst mesh rvalue overload. |
| `constexpr` | No field operation is declared `constexpr`; the separate vector value type does declare constant-expression operations. |
| `friend` | No field operator is a friend; free field operators use public compound members. The separate vector type declares friend arithmetic operators. |

| Guarantee after success | Statement |
|---|---|
| Initial construction | Storage has the mesh's selected count and starts with copies of the requested initial value ([Section 2.2](#22-construction-and-assignment)). |
| Copy or transfer | The destination refers to the same mesh as the source. Assignment replaces name and values without rebinding the mesh. |
| Access and fill | Checked access returns an existing sample. Fill overwrites the current entries without changing the count ([Section 2.3](#23-observation-and-fill)). |
| Arithmetic | Compound operations preserve mesh, name, and count. Free operations produce a result on the by-value field operand's mesh with that operand's name. Validation does not guarantee finite values ([Section 2.4](#24-arithmetic-and-precision)). |

## 3.10. Design decisions and relationships

| Decision | Alternative not taken | Why (see also) |
|---|---|---|
| Mesh reference | Own or duplicate geometry. | All samples identify sites on the original object ([Section 2.1](#21-domain-and-state-set)). |
| Vector storage, derived count | Cache a redundant count. | Access and iteration use the actual buffer length, including on moved-from fields ([Section 2.3](#23-observation-and-fill)). |
| Location tags | Store a runtime location value on every field. | The type prevents ordinary mixed-location arithmetic and removes the need to store location per instance ([Section 3.3](#33-state-tags-and-specialisations)). |
| Exact mesh identity | Compare mesh coordinates. | Compatibility means sharing the same site identity ([Section 2.2](#22-construction-and-assignment)). |
| Division preflight | Reject a zero after earlier entries are overwritten. | The scan leaves all samples unchanged on a zero divisor ([Section 3.8](#38-validation-and-diagnostics)). |
| Free operators reuse compound operators | Maintain separate validation and loops. | The same checks and arithmetic apply to both forms ([Section 3.7](#37-free-arithmetic-contracts)). |
| Native component arithmetic | Widen calculations or impose a tolerance or finite-value rule. | The field implements the component operations and exact zero check; physical value constraints belong to consumers ([Section 2.4](#24-arithmetic-and-precision)). |
| Separate scalar and vector values | Represent every physical quantity as a bare number. | A one-component vector distinguishes a directed coordinate component from a scalar, while both remain usable at either location ([Section 1.1](#11-sample-location-and-value-shape)). |
| Separate cell and face locations | Use one array and infer its sites from a name. | The location fixes the sites and count and makes incompatible site-by-site arithmetic a type error ([Section 1.6](#16-why-finite-volumes-need-fields)). |

[FvMesh1D](../Mesh1D/Mesh1D.md) supplies sites and counts. [Diffusion](../../../include/cfd/finite_volume/fvm/fvm1d/diffusion1d.hpp) consumes a cell scalar field for diffusivity and uses its own assembly requirements. As described in [Section 1.5](#15-responsibilities-outside-the-field), neither geometry nor boundary assembly is part of the field.

### 3.10.1. Relationships to other components

| Component | Relationship and source limitation |
|---|---|
| [Domain1D](../Domain1D/Domain1D.md) | Supplies the interval from which the mesh is built; the field does not retain the domain. |
| [Mesh1D](../Mesh1D/Mesh1D.md) | Supplies the borrowed mesh identity and initial site counts. Move construction preserves the destination's face count and face-area values; source face-area storage is not guaranteed. A mesh used by a field must remain alive and stationary. |
| `Vector1D` | Supplies the one-component vector representation and its componentwise arithmetic. |
| `Diffusion` | Consumes a cell scalar diffusivity field and performs its own geometric and numerical checks. |

## 3.11. Pitfalls and best practices

The fragments use names from [Section 3.12](#312-worked-usage-example).

```cpp
const cfd::mesh::FvMesh1D other_mesh{domain, 3};
const cfd::field::VolScalarField1D other{"other", other_mesh, 2.0};
temperature += other;  // Throws std::invalid_argument for mesh mismatch.
```

*Best practice:* Construct related operands on the same mesh object ([Section 2.4](#24-arithmetic-and-precision)).

```cpp
temperature.at(temperature.size());  // Throws std::out_of_range.
```

*Best practice:* Use checked access for an index from outside the loop. Unchecked access at the same index has undefined behaviour ([Section 2.3](#23-observation-and-fill)).

```cpp
const auto view = temperature.values();
temperature.at(0) = 99.0;
const double observed = view[0];  // Reads 99.0; the span is not a snapshot.
```

*Best practice:* Copy the samples for a snapshot. Reacquire spans after assigning or moving a field; its storage may change ([Section 2.3](#23-observation-and-fill)).

```cpp
temperature /= -0.0;  // Throws std::invalid_argument and preserves all samples.
```

*Best practice:* Validate any additional application limits on divisors and results at the call site. The field rejects exact zero ([Section 2.4](#24-arithmetic-and-precision)).

```cpp
cfd::field::VolScalarField1D dangling{"bad", cfd::mesh::FvMesh1D{domain, 3}};
// Compilation fails: the mesh rvalue overload is deleted.
```

*Best practice:* Construct a named mesh and keep it alive and stationary for the field's lifetime ([Section 2.2](#22-construction-and-assignment)).

The deleted overload rejects non-const mesh rvalues. A const rvalue can bind to the const-reference constructor, so the overload does not enforce lifetime in every case. Moving a mesh already referenced by a field also leaves the field bound to the original, moved-from object; moving the field does not move or rebind the mesh ([Section 2.2](#22-construction-and-assignment)).

## 3.12. Worked usage example

Compile as C++20 and link the `cfd::toolkit` library target. The mesh has three cells and four faces. Initially the temperature samples are $(10,10,10)$. Updating the middle value yields $(10,12,10)$; multiplying by the uniform scalar field of twos gives $(20,24,20)$. The scalar product keeps the temperature name. The vector example negates three axial components of $2$ to $-2$. The quotient attempt has a zero final denominator and leaves the product unchanged, as specified in [Section 2.4](#24-arithmetic-and-precision).

```cpp
#include <iostream>
#include <stdexcept>

#include <cfd/field/field1d/field1d.hpp>
#include <cfd/field/field1d/field1d_operators.hpp>
#include <cfd/geometry/domain/domain1d.hpp>
#include <cfd/mesh/mesh1d/fv_mesh1d.hpp>
#include <cfd/math/vector/vector1d.hpp>

int main()
{
    const cfd::geometry::Domain1D domain{0.0, 3.0};
    const cfd::mesh::FvMesh1D mesh{domain, 3};

    cfd::field::VolScalarField1D temperature{"temperature", mesh, 10.0};
    temperature.at(1) = 12.0;
    cfd::field::VolScalarField1D factor{"factor", mesh};
    factor.Fill(2.0);
    auto scaled = temperature * factor;

    cfd::field::SurfaceScalarField1D face_values{"face values", mesh};
    const cfd::field::VolVectorField1D velocity{
        "velocity", mesh, cfd::vector::Vector1D{2.0}};
    const auto reversed = -velocity;

    std::cout << scaled.Name() << ':';
    for (const double value : scaled.values())
        std::cout << ' ' << value;
    std::cout << "\nCells: " << scaled.size()
              << "\nFaces: " << face_values.N_Faces()
              << "\nReversed component: " << reversed.at(0).x << '\n';

    factor.at(2) = 0.0;
    try
    {
        scaled /= factor;
    }
    catch (const std::invalid_argument& error)
    {
        std::cout << error.what() << '\n';
    }
}
```

## 3.13. Usage examples

The complete C++20 program in [Section 3.12](#312-worked-usage-example) is also the usage example: it includes the required headers, constructs cell and face fields, queries and updates values, performs scalar and vector arithmetic, and handles a rejected division. It links against `cfd::toolkit`; no higher-dimensional field composition is declared by the documented sources.

## Summary

| Layer | Key takeaway |
|---|---|
| Physics | Scalar and one-component vector samples describe cells or faces. |
| Mathematics | Arithmetic acts pointwise on matching types, mesh identities, and sequence lengths where two fields are paired. |
| C++ | Four aliases select the supported combinations; the field owns its values and borrows the mesh. |

- Use `at()` for a checked index and treat every span as a view.
- Keep the mesh alive and stationary. Construct related fields on the same object.
- Scalar field division checks every denominator before writing any result.
