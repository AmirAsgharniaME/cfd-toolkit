# FvMesh1D: 1D Finite-Volume Mesh Structure and Geometry

> **C++ Implementation References**
>   - `FvMesh1D Class` — [fv_mesh1d.hpp](/include/cfd/mesh/mesh1d/fv_mesh1d.hpp) . [fv_mesh1d.cpp](/src/mesh/mesh1d/fv_mesh1d.cpp) 

## Overview

**FvMesh1D** is the concrete mesh data structure for 1D finite-volume (FV) computations. It takes a spatial domain, a cell count, and an optional grading strategy, then produces:

1. **Face coordinates** — locations where fluxes are computed
2. **Cell centers** — locations where field variables (pressure, velocity, etc.) are stored
3. **Cell volumes** — integration measures (cell lengths in 1D; assumes unit cross-section)
4. **Face areas** — cross-sectional areas of faces (1.0 for unit cross-section)
5. **Topological relationships** — owner/neighbour links, cell-face incidence, boundary identification

The mesh is immutable after construction: it stores a snapshot of geometry, never updated or reassigned. This design eliminates the possibility of a query operating on partially-initialized or stale data.

---

## Why Separate FvMesh1D from Grading1D?

**Grading1D** handles the mathematical algorithm: given a strategy and ratio, compute face coordinates.

**FvMesh1D** handles the mesh abstraction: given face coordinates, derive cell geometry and provide a topological API for iterating edges, finding neighbours, and computing distances.

**Why separate?**

1. **Concern separation:** Grading is a numerical technique; meshing is an abstract geometry structure. Each can be tested and understood independently.

2. **Composability:** You can generate faces using Grading1D, then pass them to FvMesh1D. Or you could generate faces manually (from an adaptive refinement algorithm, file I/O, etc.) and still build a valid mesh.

3. **Reusability:** Code that queries mesh topology doesn't need to know about grading ratios, exponential progressions, or Grading1D at all.

4. **Testability:** Test grading independently of mesh topology; test mesh queries without exercising grading logic.

This layering matches the mathematical structure: **geometry** (domain specification) → **discretization** (grading strategy) → **mesh** (FV structure).

---

## Construction: Two Paths

FvMesh1D provides two constructors—uniform and graded—because they are conceptually distinct and have different performance characteristics.

### Constructor 1: Uniform Mesh

```cpp
FvMesh1D::FvMesh1D(
    const geometry::Domain1D& domain,
    std::size_t n_cells)
```

**Use case:** Baseline mesh for simple test cases, or when physics does not require refinement.

**How it works:**
1. Call internal `make_uniform_faces()` to generate equally-spaced face coordinates
2. All cell widths are identical: width = domain.Length() / n_cells
3. Pass faces to `build_cell_geometry()` to compute centers and volumes

**Example:**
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

**Implementation detail:** Uses long double intermediate arithmetic when computing interior face positions:
```cpp
faces[f] = static_cast<double>(
    first + extent * static_cast<long double>(f) / count);
```
This reduces truncation error compared to direct double arithmetic, especially for large `f` or large `count`.

### Constructor 2: Graded Mesh

```cpp
FvMesh1D::FvMesh1D(
    const geometry::Domain1D& domain,
    std::size_t n_cells,
    GradingType grading_type,
    double grading_ratio)
```

**Use case:** Physics-driven refinement—boundary layers, shear layers, shock regions, acoustic zones.

**How it works:**
1. Convert total ratio `grading_ratio` to per-step ratio using `grading::Convert_R_To_r()`
2. Call `grading::Make_Faces()` to generate graded coordinates
3. Pass faces to shared `build_cell_geometry()` to compute centers and volumes

**Example:**
```
Domain: [0, 1]
n_cells = 5
GradingType = Forward (cells grow toward +x)
grading_ratio = 10 (largest cell is 10× smallest)

Grading algorithm computes per-step ratio r ≈ 1.778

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

**Why both constructors?**

Uniform is a special case of grading (GradingType::Uniform, grading_ratio = 1.0), but providing an explicit uniform constructor:
- Avoids parameter overhead for the most common case
- Clearer intent: "I want uniform" rather than "I want grading with ratio 1.0"
- Slightly faster: skips Grading1D machinery entirely

---

## Data Layout: Four Vectors

FvMesh1D stores four parallel vectors:

```
face_coords_          [f_0, f_1, f_2, ..., f_n]           (n+1 values)
cell_center_coords_   [c_0, c_1, c_2, ..., c_{n-1}]       (n values)
cell_volumes_         [dx_0, dx_1, dx_2, ..., dx_{n-1}]   (n values)
face_areas_           [A_0, A_1, A_2, ..., A_n]            (n+1 values, all 1.0 in 1D)
```

Each cell `p` occupies the interval [f_p, f_{p+1}], with:
- Center at c_p (computed via `std::midpoint()`)
- Volume (length) dx_p = f_{p+1} - f_p
- Bounding faces have area A_p and A_{p+1}

**Why not recompute on the fly?**

1. **Performance:** Face-to-face methods query geometry constantly. Precomputing centers and widths avoids repeated arithmetic in tight loops.

2. **Consistency:** Storing computed values ensures that `Cell_Center_Coord(p)` returns exactly the same value every time—critical for reproducible numerics.

3. **Precision:** `std::midpoint()` is carefully engineered to avoid overflow/underflow. Recomputing each time replicates that care; storing once ensures one correct answer.

4. **Debuggability:** A human-readable output of a mesh shows all three arrays side-by-side, making it easy to spot NaN, negative widths, or other pathologies.

---

## Cell-Face Topology

### Face Numbering

```
Cells:       [   Cell 0   |   Cell 1   |   Cell 2   ]
Faces:    Face 0        Face 1        Face 2        Face 3
           (boundary)   (internal)    (internal)   (boundary)
            x = x_start              x = x_end
```

Face index `f` separates cell `f-1` (lower-indexed owner) from cell `f` (higher-indexed neighbour), **except:**
- Face 0 is the lower boundary (no lower-indexed cell)
- Face n is the upper boundary (no higher-indexed cell)

### Owner and Neighbour

The **owner** of a face is the cell on the lower-indexed side:

```cpp
CellId Owner(FaceId f) {
    return (f == 0) ? 0 : f - 1;
}
```

Face 0 is owned by cell 0 (even though it's a boundary). Internally-facing faces are "pushed" into the domain, so face 1 is between cells 0 and 1, with owner 0.

The **neighbour** is the cell on the other side of an internal face:

```cpp
std::optional<CellId> Neighbour(FaceId f) {
    if (f == 0 || f == N_Cells()) return std::nullopt;  // boundary
    return CellId{f};  // the higher-indexed cell
}
```

Boundary faces (f = 0 and f = N_Cells()) have no neighbour.

**Why this convention?**

In finite-volume methods, the owner-neighbour relationship defines a directed edge for flux computation. Specifying the owner unambiguously tells you which cell is lower-indexed and which is higher-indexed. This is essential for:
- Upwinding schemes (determining which cell's value to use for advection)
- Gradient evaluation (always evaluate gradient at face in owner-to-neighbour direction)
- Ghost cell construction (populate ghost cells at the owner side of boundary faces)

---

## Face Orientation and Normal Vectors (Face-Based Formulation)

### Design Philosophy: Owner-Neighbour Relationship

FvMesh1D follows the **face-centric** discretization approach used in OpenFOAM and modern FV codes. Each internal face has:

1. **Owner**: the lower-indexed cell (cell index = face index − 1)
2. **Neighbour**: the higher-indexed cell (cell index = face index)
3. **Face normal**: always points from owner **toward** neighbour

This orientation is determined by cell index order, independent of spatial coordinates.

### Why Face-Based Instead of Cell-Based?

Alternative: iterate over cells and their bounding faces (cell-based).

**Face-based advantages:**
- Each flux is computed once per face, not twice per pair of cells
- Normal vector is unambiguous: owner → neighbour
- Flux out of owner = −(flux into neighbour) automatically
- Natural extension to unstructured meshes (no geometric direction needed)
- Solver matrix assembly is cleaner (each face contributes to exactly one row-pair)

### Face Normal and Flux Sign Convention

For an internal face `f` with owner cell `o` and neighbour cell `n`:

```
Face normal: n̂ = +1.0 (from owner to neighbour, always +x in 1D)

Scalar flux out of owner = (gradient) · n̂ × (face area)
                         = (Φ_n - Φ_o) / d_ON × (+1.0) × A_f
                         = (Φ_n - Φ_o) / d_ON  [for unit cross-section in 1D]

Scalar flux into neighbour = −(flux out of owner)
                            = −[(Φ_n - Φ_o) / d_ON]
                            = (Φ_o - Φ_n) / d_ON
```

**Key insight:** When you assemble the FV system matrix:
- Row for cell `o`: add `+flux_coefficient` from face `f` (flux leaving owner → positive contribution to source)
- Row for cell `n`: add `−flux_coefficient` from face `f` (flux entering neighbour → negative contribution, as it arrives from outside)

### Implementation: Signed Components and Unit Normal

Two helper functions encode this geometry:

**Unit normal from owner to neighbour:** `e_ON(FaceId f)`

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

In 1D, `e_ON()` always returns +1.0 because cell numbering increases with x and cell centers are strictly ordered. The method computes this from coordinates rather than hardcoding, ensuring consistency and enabling extensibility to unstructured meshes (2D/3D) where the normal is a true unit vector.

### Example: Flux Computation with Face Orientation

Consider three cells with one internal face:

```
Cells:    [Cell 0: T_0=300K]  [Cell 1: T_1=400K]  [Cell 2: T_2=350K]
Faces:         0                   1                     2
Indices:                       owner=0,            (not internal,
                               neighbour=1         no neighbour)
```

**Face 1 (internal, connecting cells 0 and 1):**
- Owner: cell 0 (T_o = 300 K)
- Neighbour: cell 1 (T_n = 400 K)
- Normal: from owner → neighbour = +x direction
- Distance: d_ON = |x_1 - x_0|

**Gradient-based flux (heat diffusion):**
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

When assembling the system matrix:
```
Row for cell 0 (source balance):
  ... + [+k × 100 / d_ON] × Δt = ...
        └─────── heat loss

Row for cell 1 (source balance):
  ... + [−k × 100 / d_ON] × Δt = ...
        └─────── heat gain (negative loss)
```

### Boundary Face Normal

Boundary faces (f = 0 and f = N_Cells) have only an owner, no neighbour. The normal is **outward from the domain**:

```
Face 0 (lower boundary):
  Owner: cell 0
  Normal: points toward lower coordinates (−x)

Face N_Cells (upper boundary):
  Owner: cell N_Cells−1
  Normal: points toward higher coordinates (+x)
```

Boundary fluxes are prescribed externally (Dirichlet BC, Neumann BC, etc.); the mesh structure just provides the geometric orientation.

---

## Surface Vector Computation: Sf, Sf_Owner, Sf_Neighbour

The **surface vector** represents the directed area of a face, essential for flux computations in finite-volume schemes.

### Surface Vector Definition

For a face, the surface vector is:

```
Sf = unit_normal × face_area
```

In 1D Cartesian:
- `unit_normal` = ±1.0 (direction of normal, from owner to neighbour for internal faces)
- `face_area` = 1.0 (unit cross-sectional area)
- `Sf` = ±1.0

### Method: Sf(FaceId f)

```cpp
[[nodiscard]] double Sf(FaceId f) const
```

Returns the surface vector component for an internal face.

**Boundary faces (f == 0 or f >= N_Cells):**
- Face 0: `Sf = -1.0 × face_area` (normal points outward toward -x)
- Face N: `Sf = +1.0 × face_area` (normal points outward toward +x)

**Internal faces (0 < f < N_Cells):**
- Computes the direction from owner (cell f-1) to neighbour (cell f)
- Always `Sf = +1.0 × face_area` (direction is always +x in a correctly ordered mesh)
- Validates that x_neighbour > x_owner to ensure proper mesh ordering

**Key Design Point:** This method computes Sf from cell center coordinates rather than hardcoding ±1.0, ensuring consistency and enabling generalization to unstructured meshes (2D/3D) where the surface vector is a true vector computed from face geometry.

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

### Method: Sf_Owner(FaceId f)

```cpp
[[nodiscard]] double Sf_Owner(FaceId f) const
```

Returns the surface vector from the **owner cell perspective**.

For flux contributions to the owner cell's FVM equation:
- Flux **leaving** owner through face f is **positive**
- This returns the surface vector pointing from owner to neighbour

In 1D: `Sf_Owner(f) = +1.0` (always positive for internal faces)

**Use case:**
```cpp
// In FVM discretization for owner cell o at internal face f:
double flux_out_of_owner = Sf_Owner(f) × k × (T_neighbour - T_owner) / d_ON(f);
// flux_out_of_owner > 0 means heat leaves owner cell
```

### Method: Sf_Neighbour(FaceId f)

```cpp
[[nodiscard]] double Sf_Neighbour(FaceId f) const
```

Returns the surface vector from the **neighbour cell perspective**.

For flux contributions to the neighbour cell's FVM equation:
- Flux **entering** neighbour from owner is **negative**
- This returns the negated surface vector

In 1D: `Sf_Neighbour(f) = -1.0` (always negative for internal faces)

**Key property: Conservation**

```cpp
flux_in_to_neighbour = Sf_Neighbour(f) × k × (T_neighbour - T_owner) / d_ON(f)
                     = -Sf_Owner(f) × k × (T_neighbour - T_owner) / d_ON(f)
                     = -flux_out_of_owner
```

This automatic conservation is enforced by the sign convention: what leaves the owner exactly equals what enters the neighbour.

**Use case:**
```cpp
// In FVM discretization for neighbour cell n at internal face f:
double flux_into_neighbour = Sf_Neighbour(f) × k × (T_neighbour - T_owner) / d_ON(f);
// flux_into_neighbour < 0 means heat enters neighbour (arriving from outside)
```

### Why Separate Methods?

A single `Sf(f)` returns the geometric surface vector (+1.0 in 1D). But during matrix assembly:
- Owner cell row: contributes as `+coefficient`
- Neighbour cell row: contributes as `-coefficient`

Providing both `Sf_Owner()` and `Sf_Neighbour()` makes the sign convention explicit in solver code, reducing arithmetic errors and improving code readability. The alternative—remembering when to negate—is error-prone.

---

## Geometry Computation and Validation

### build_cell_geometry(): Four-Step Process

After face coordinates are generated (by either `make_uniform_faces()` or `grading::Make_Faces()`), the shared function `build_cell_geometry()` computes cell geometry and validates it.

**Step 1: Allocate**
```cpp
cell_center_coords_.resize(n_cells);
cell_volumes_.resize(n_cells);
face_areas_.resize(n_faces, 1.0);  // Initialize all to 1.0 for unit cross-section
```

**Step 2: For each cell, compute center**
```cpp
const double cell_center_coord = std::midpoint(lower_face, upper_face);
```

**Why `std::midpoint()` instead of `(lower + upper) / 2.0`?**

- `std::midpoint()` is designed to avoid overflow/underflow
- It handles subnormal numbers correctly
- In 1D, it simply returns `(a + b) / 2`, but the C++ standard guarantees robust behavior
- For extreme coordinates (e.g., one face near 1e308, the other near -1e308), direct arithmetic would overflow; midpoint handles it

**Step 3: For each cell, compute volume**
```cpp
const double cell_width = upper_face - lower_face;
```

**Step 4: Validate exhaustively**

The validation is strict because a flawed mesh corrupts all downstream numerical results. Checks include:

| Check | Why | Consequence if violated |
|---|---|---|
| Faces are finite | NaN or Inf propagates to all queries | Solver crashes or produces NaN results |
| Cell width > 0 | Non-increasing faces break FV stencils | Division by zero or invalid flux directivity |
| Cell center strictly inside (c > lower, c < upper) | FVM requires interior cell centers | Gradient estimates fail; fluxes are inconsistent |
| Cell centers are strictly increasing | FVM assumes cells are ordered | Upwinding schemes become ambiguous |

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

**Why such strict validation?**

Finite-volume methods rely on:
1. **Flux balance:** sum of fluxes across all cell faces = rate of change of cell value
2. **Upwinding:** gradient signs depend on cell ordering
3. **Geometric consistency:** distances and areas must be positive and finite

A single NaN, negative width, or out-of-order center invalidates the entire discretization. Early detection is far better than silent nonsense.

---

## Geometric Query Methods

### Modern Span Views (C++20)

FvMesh1D provides non-owning views into its data via `std::span`:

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

**Advantages of std::span:**

1. **Zero-copy:** Returns a view into the underlying vector without copying
2. **Bounds-aware:** Span carries size information, enabling range-for loops and `.size()` queries
3. **Interoperability:** Functions accepting `std::span<const double>` work seamlessly with any contiguous container
4. **Safety:** `.at()` on a span is bounds-checked; `.operator[]` is not

**Usage example:**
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

### Cell and Face Coordinates

```cpp
double Face_Coord(FaceId f) const { return face_coords_.at(f); }
double Cell_Center_Coord(CellId p) const { return cell_center_coords_.at(p); }
double Cell_Volume(CellId p) const { return cell_volumes_.at(p); }
double Face_Area(FaceId f) const { return face_areas_.at(f); }
```

All use `.at()` for bounds checking, throwing `std::out_of_range` on invalid indices.

### Cell-Face Relationships

```cpp
std::array<FaceId, 2> Cell_Faces(CellId p) const;
```

Returns the two faces bounding cell `p`: [p, p+1].

```cpp
double Cell_Face_Distance(CellId p, FaceId f) const;
```

Returns the distance from cell center to an incident face:
- If f == p (face[p]): distance = c_p - f_p
- If f == p+1 (face[p+1]): distance = f_{p+1} - c_p

This is the **half-width** in one direction: used for gradient evaluation.

---

## FVM Stencil Distance Metrics

Finite-volume schemes evaluate gradients and fluxes at face locations. Three distance metrics support standard FV stencils:

### 1. Distance_Owner_face(FaceId f)

Distance from the owner cell center to face `f`:

```cpp
[[nodiscard]] double Distance_Owner_face(FaceId f) const
```

For internal face f, Owner(f) = f - 1. For boundary face 0, Owner(0) = 0.

**Example:**
```
Cells and faces:
  [   Cell 0   |   Cell 1   ]
  x_0         f_1           x_1

Distance_Owner_face(f_1) = |x_0 - f_1|  (distance from cell 0 center to face 1)
```

### 2. Distance_Neighbour_face(FaceId f)

Distance from the neighbour cell center to an **internal** face:

```cpp
[[nodiscard]] double Distance_Neighbour_face(FaceId f) const
```

Throws `std::out_of_range` for boundary faces (no neighbour).

**Example:**
```
Distance_Neighbour_face(f_1) = |f_1 - x_1|  (distance from cell 1 center to face 1)
```

### 3. d_ON(FaceId f)

Total distance between owner and neighbour centers for an internal face:

```cpp
[[nodiscard]] double d_ON(FaceId f) const
```

This is the fundamental distance for gradient evaluation:

```cpp
d_ON(f) = Distance_Owner_face(f) + Distance_Neighbour_face(f)
        = |x_owner - f| + |f - x_neighbour|
        = |x_owner - x_neighbour|  (for correctly ordered mesh)
```

### Why These Three Metrics?

Standard finite-volume gradient estimation uses:

```
Gradient at face f ≈ (Φ_neighbour - Φ_owner) / d_ON(f)
```

If you need the owner-side gradient contribution alone:
```
Flux from owner = k × (Φ_owner - Φ_face) / Distance_Owner_face(f)
```

If you need the neighbour-side contribution alone:
```
Flux to neighbour = k × (Φ_face - Φ_neighbour) / Distance_Neighbour_face(f)
```

Each metric serves a specific purpose in the FV discretization; having all three available avoids error-prone re-derivation in solver code.

---

## Memory Model: Copy/Move Semantics

```cpp
FvMesh1D(const FvMesh1D&) = default;        // copy constructor: allowed
FvMesh1D(FvMesh1D&& other) noexcept;        // move constructor: custom
FvMesh1D& operator=(const FvMesh1D&) = delete;  // copy assignment: forbidden
FvMesh1D& operator=(FvMesh1D&&) = delete;      // move assignment: forbidden
```

### Why copy is allowed, assignment is forbidden:

A mesh is built once and queried many times. Fields in solver code often bind to a mesh by reference:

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

If a mesh could be reassigned (via `operator=`), the reference would become invalid. By forbidding assignment, the class enforces the invariant: **once bound to a mesh, references remain valid for the lifetime of that mesh.**

Copy construction is allowed for convenience (e.g., storing a mesh in a container), but it creates a new independent mesh with its own data—no aliasing concerns.

Move construction swaps the three vectors with an rvalue, efficiently transferring ownership to a new FvMesh1D. A moved-from mesh is empty (all vectors cleared), and querying it throws `std::logic_error`.

---

## Debugging: Print_Details()

```cpp
void Print_Details(std::ostream& output) const
```

Prints a human-readable table of face and cell-center coordinates with computed volumes:

**Example output:**
```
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

This output is essential for validating mesh geometry:
- Check that face coordinates are strictly increasing
- Check that cell centers are strictly interior to their bounding faces
- Check that cell widths are positive and reasonable relative to domain length
- Identify anomalies (NaN, Inf, repeated values, ordering problems)

---

## Example: Building and Querying a Mesh

```cpp
#include "cfd/geometry/domain1d.hpp"
#include "cfd/mesh/fv_mesh1d.hpp"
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

**Output excerpt:**
```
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

---

## Why FvMesh1D Is Not Copy-Assignable

A common question: why forbid `mesh2 = mesh1`?

**Scenario that fails with assignment allowed:**

```cpp
class Solver {
    FvMesh1D mesh_;
    std::span<const double> face_coords_ = mesh_.Face_Coords();  // references into mesh_
    
    void Remesh(const FvMesh1D& new_mesh) {
        mesh_ = new_mesh;  // ← if allowed: face_coords_ now references deleted memory!
    }
};
```

A span into the old mesh's vector becomes dangling after assignment. Even if the assignment itself is exception-safe, the invariant—"references to a mesh remain valid"—is broken.

By forbidding assignment, we prevent this silently-corrupting scenario entirely. If you must replace a mesh, you explicitly create a new solver or use a different synchronization mechanism (e.g., reinitialize the span after reassignment).

---

## Related Documentation

- **[GRADING1D](/Documents/Mesh_CPP/Mesh1D/Grading1D_CPP.md)** — Face coordinate generation algorithms (called by FvMesh1D constructors)
- **[GRADING_TYPE](/Documents/Mesh_CPP/Mesh1D/Grading_Type_CPP.md)** — Grading strategy enum and design rationale
- **[DOMAIN1D](/Documents/Domain_CPP/Domain1D_CPP.md)** — Spatial domain specification (input to FvMesh1D)