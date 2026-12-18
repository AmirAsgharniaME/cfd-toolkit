# Domain3D: Three-Dimensional Computational Domain

> **C++ implementation References**
>   - `Domain3D Class` — [domain3d.hpp](/include/cfd/geometry/domain/domain3d.hpp) · [domain3d.cpp](/src/geometry/domain/domain3d.cpp)

## Overview

`Domain3D` represents a three-dimensional computational domain as an axis-aligned closed cuboid region. It is composed of three independent `Domain1D` objects—one for each axis—forming a 3D Cartesian product.

**Files:**
- Header: `include/cfd/geometry/domain/domain3d.hpp`
- Implementation: `src/geometry/domain/domain3d.cpp`

**Namespace:** `cfd::geometry`

**Key property:** Domain3D is a **thin wrapper** around three independent `Domain1D` instances, following the same pattern as Domain2D but extended to three dimensions.

---

## Physical and Mathematical Foundation

### What is a 3D Computational Domain?

In 3D CFD simulations, the domain is a rectangular cuboid (box) in x-y-z space:

$$
\Omega = [x_0, x_1] \times [y_0, y_1] \times [z_0, z_1], \quad x_0 < x_1, \quad y_0 < y_1, \quad z_0 < z_1
$$

This represents:
- **Physical space**: A 3D solid region (e.g., a channel, combustor, reactor, aerodynamic domain)
- **Coordinate space**: The range of independent variables in your 3D PDE
- **Boundary**: Six rectangular faces forming the cuboid's surface

### Axis-Aligned Cuboids

**Constraint:** The domain is **always axis-aligned**.

```
      z
      ^
     /|      [x0,y1,z1] +----------+ [x1,y1,z1]
    / |             /|          /|
   /  |            / |         / |
  +---+----> y    /  |        /  |
  |  /         [x0,y0,z1] +----------+ [x1,y0,z1]
  | /              |   |     |   |
  |/           [x0,y1,z0] +--|--+ [x1,y1,z0]
  x               |  /      |  /
                  | /       | /
              [x0,y0,z0] +----------+ [x1,y0,z0]
```

**Why axis-aligned?**

1. **Simplicity**: Easiest to implement, mesh, and validate
2. **Efficiency**: Cubic/structured grids are standard in CFD
3. **Clear boundaries**: Each face is perpendicular to an axis
4. **Scalability**: Extensions to unstructured domains need separate design
5. **Physical intuition**: Many engineering problems naturally align with axes

**What we do NOT support:**
- Rotated cuboids (tilted domains)
- Non-cuboid shapes (spheres, cylinders, irregular polyhedra)
- Non-uniform or curvilinear boundaries

If you need a tilted or complex domain, construct the cuboid in a rotated/transformed coordinate system and transform results afterward.

### Cartesian Product Semantics

The domain is the **3D Cartesian product** of three 1D intervals:

$$
\Omega = I_x \times I_y \times I_z = [x_0, x_1] \times [y_0, y_1] \times [z_0, z_1]
$$

A point $(x, y, z)$ belongs to $\Omega$ if and only if:
$$
x \in [x_0, x_1] \quad \text{AND} \quad y \in [y_0, y_1] \quad \text{AND} \quad z \in [z_0, z_1]
$$

This **complete factorization** means each axis is **completely independent**:
- Validation of x-axis doesn't depend on y or z
- Mutation of z-axis doesn't affect x or y
- Each axis can be queried, extracted, or updated independently

### Hierarchy: Building 3D from Lower Dimensions

Domain classes form a composition hierarchy:

```
Domain1D (1D axis segment)
  ↓
Domain2D (2D rectangular region = Domain1D × Domain1D)
  ↓
Domain3D (3D cuboid = Domain1D × Domain1D × Domain1D)
```

**Three views of Domain3D:**

1. **Composite of Domain2D + Domain1D:**
   ```
   Domain3D ≈ Domain2D (x-y rectangle) + Domain1D (z-axis)
   ```

2. **Composite of three Domain1D:**
   ```
   Domain3D ≈ Domain1D (x) + Domain1D (y) + Domain1D (z)
   ```

3. **Cartesian product:**
   ```
   Domain3D = [x₀, x₁] × [y₀, y₁] × [z₀, z₁]
   ```

All three perspectives are correct and useful.

### Volume of the Domain (Geometric Interpretation)

While Domain3D does **not** store or compute volume, the geometry is:

$$
V = (x_1 - x_0) \times (y_1 - y_0) \times (z_1 - z_0)
$$

This is a **reference formula** for understanding the domain. The actual volume computation (if needed) belongs elsewhere:
- In a mesh class if discretized
- In a geometry utility if for reference
- In a solver if computing integrals

Domain3D only stores the **bounds**, not the volume.

---

## Class Design: Triple Composition

### Private Members

```cpp
private:
    Domain1D x_domain_;
    Domain1D y_domain_;
    Domain1D z_domain_;
```

**Design pattern: Composition of three Domain1D objects**

Domain3D is built from **three complete, independent `Domain1D` objects**, one per axis.

**Why composition instead of storing six doubles?**

```cpp
// NOT WHAT WE DO (six raw doubles):
private:
    double x_start_;
    double x_end_;
    double y_start_;
    double y_end_;
    double z_start_;
    double z_end_;
```

**Problems with raw doubles:**
- Validation logic duplicated (or missing)
- No reusable axis objects
- If x-axis updates, can't extract new domain easily
- No semantic grouping (which endpoints form which interval?)
- Harder to maintain invariants across six values

**Our design:**
```cpp
private:
    Domain1D x_domain_;  // [x₀, x₁] with validation
    Domain1D y_domain_;  // [y₀, y₁] with validation
    Domain1D z_domain_;  // [z₀, z₁] with validation
```

**Benefits:**
- **Reuse**: Each axis is a proper Domain1D with its own methods
- **Validation**: Inherited from Domain1D automatically
- **Semantics**: Crystal clear which endpoints belong together
- **Mutation**: Can extract, update, and replace individual axes
- **Consistency**: Two-level composition (Domain3D → Domain2D + Domain1D, or Domain3D → three Domain1D)

### Size and Memory Layout

Each `Domain3D` stores:
- Six `double` values (x_start_, x_end_, y_start_, y_end_, z_start_, z_end_)
- **Total:** 6 × 8 bytes = **48 bytes**

This is small and cache-friendly. No performance concerns passing by value.

---

## Construction

### Single Constructor

```cpp
Domain3D(Domain1D x_domain, Domain1D y_domain, Domain1D z_domain) noexcept;
```

**Behavior:**
- Takes three `Domain1D` objects
- Stores them as internal axis domains
- No additional validation
- Never throws (all axes are already valid)

**Example:**

```cpp
#include "cfd/geometry/domain/domain1d.hpp"
#include "cfd/geometry/domain/domain3d.hpp"

using cfd::geometry::Domain1D;
using cfd::geometry::Domain3D;

// Construct three 1D domains
Domain1D x_axis(0.0, 10.0);    // [0, 10]
Domain1D y_axis(-5.0, 5.0);    // [-5, 5]
Domain1D z_axis(0.0, 2.0);     // [0, 2] (thin domain in z)

// Compose into 3D domain
Domain3D cuboid(x_axis, y_axis, z_axis);
// [0,10] × [-5,5] × [0,2]
```

### Implementation (Direct Assignment)

```cpp
Domain3D::Domain3D(Domain1D x_domain, Domain1D y_domain, Domain1D z_domain) noexcept
    : x_domain_(x_domain),
      y_domain_(y_domain),
      z_domain_(z_domain) {}
```

**Note:** Unlike Domain2D, this does **not** use `std::move`.

**Why?**

```cpp
// Domain2D (uses std::move):
: x_domain_(std::move(x_domain)),
  y_domain_(std::move(y_domain)) {}

// Domain3D (direct copy):
: x_domain_(x_domain),
  y_domain_(y_domain),
  z_domain_(z_domain) {}
```

**Reason:** Domain3D parameters are passed by value (not by reference), so:
- If we write `std::move(x_domain)`, we're expressing intent "transfer ownership"
- But the parameter goes out of scope anyway (by-value semantics)
- The compiler can elide all moves/copies regardless
- Direct assignment is simpler and equally efficient
- Both approaches are valid; this one is more pragmatic

**Either way:** The compiler optimizes the same (likely return value optimization, copy elision, etc.).

### Why No Validation?

```cpp
Domain3D::Domain3D(Domain1D x_domain, Domain1D y_domain, Domain1D z_domain) noexcept
```

**Note:** This is `noexcept`. Why don't we validate?

**Answer:** Validation already happened when each `Domain1D` was constructed:

```cpp
Domain1D x = Domain1D(0.0, 10.0);    // Throws if invalid
Domain1D y = Domain1D(-5.0, 5.0);    // Throws if invalid
Domain1D z = Domain1D(0.0, 2.0);     // Throws if invalid

// By this point, all three are guaranteed valid
Domain3D cuboid(x, y, z);  // No need to validate again
```

**Three-level inheritance of validity:**
1. Each Domain1D validated independently
2. Domain2D (if used) trusts Domain1D validation
3. Domain3D trusts both Domain1D and Domain2D

### Why Only One Constructor?

**Question:** Why not factory methods for Domain3D like for Domain1D?

**Answer:** 
1. **Delegation model**: Users construct three Domain1D objects, then compose
2. **Flexibility**: Users have full control over each axis independently
3. **Prevents mistakes**: Can't create invalid cuboid if you must validate each axis first
4. **Clear semantics**: Parameters are objects, not raw numbers
5. **Simplicity**: One constructor is enough

**If users need convenience:**

```cpp
// Easy to write helpers (not in core library):
Domain3D make_unit_cube() {
    return Domain3D(Domain1D(0, 1), Domain1D(0, 1), Domain1D(0, 1));
}

Domain3D make_channel(double length, double height, double depth) {
    return Domain3D(
        Domain1D(0, length),
        Domain1D(-height/2, height/2),
        Domain1D(0, depth)
    );
}
```

These helpers are application-specific, not part of the core domain class.

---

## Snapshots: Independence and Mutation Semantics

### Why Getters Return Copies, Not References

```cpp
[[nodiscard]] Domain1D X_Domain() const noexcept { return x_domain_; }
[[nodiscard]] Domain1D Y_Domain() const noexcept { return y_domain_; }
[[nodiscard]] Domain1D Z_Domain() const noexcept { return z_domain_; }
```

**Key observation:** These return **copies**, not references.

### Why Snapshots? (Same reasoning as Domain2D)

Consider this scenario:

```cpp
Domain3D domain(Domain1D(0, 10), Domain1D(-5, 5), Domain1D(0, 2));

// Extract snapshots of axes
Domain1D saved_x = domain.X_Domain();  // Copy!
Domain1D saved_y = domain.Y_Domain();  // Copy!
Domain1D saved_z = domain.Z_Domain();  // Copy!

// Later, change the domain's axes
domain.Set_Domains(
    Domain1D(50, 150),
    Domain1D(0, 100),
    Domain1D(-10, 10)
);

// What are saved_x, saved_y, saved_z?
// Answer: Unchanged! Still [0, 10], [-5, 5], [0, 2]
```

**Three-dimensional geometric independence:**

1. **Independent extraction**: Each axis snapshot is independent
2. **Mesh stability**: Mesh built from extracted axes is unaffected by domain mutations
3. **Decoupling**: Code using an axis doesn't track domain changes

**Use case example:**

```cpp
// Step 1: Extract axes as snapshots
Domain1D x_snap = domain.X_Domain();
Domain1D y_snap = domain.Y_Domain();
Domain1D z_snap = domain.Z_Domain();

// Step 2: Build mesh from snapshots
Mesh3D mesh(x_snap, y_snap, z_snap, 100, 50, 10);

// Step 3: Mutation doesn't affect mesh
domain.Set_Domains(
    Domain1D(100, 200),
    Domain1D(-50, 50),
    Domain1D(-5, 5)
);

// mesh still uses original [0,10] × [-5,5] × [0,2]
// Independent snapshot semantics
```

---

## Inspection Methods

### Extracting Axis Domains

```cpp
[[nodiscard]] Domain1D X_Domain() const noexcept { return x_domain_; }
[[nodiscard]] Domain1D Y_Domain() const noexcept { return y_domain_; }
[[nodiscard]] Domain1D Z_Domain() const noexcept { return z_domain_; }
```

**Use cases:**

```cpp
Domain3D cuboid(Domain1D(0, 10), Domain1D(-5, 5), Domain1D(0, 2));

// Extract individual axes
Domain1D x = cuboid.X_Domain();  // [0, 10]
Domain1D y = cuboid.Y_Domain();  // [-5, 5]
Domain1D z = cuboid.Z_Domain();  // [0, 2]

// Query an axis
double x_start = x.Start_Coord();  // 0.0
double y_length = y.Length();      // 10.0
double z_end = z.End_Coord();      // 2.0

// Use in mesh construction
Mesh1D x_mesh(x, 100);
Mesh1D y_mesh(y, 50);
Mesh1D z_mesh(z, 10);
```

### Membership Testing

```cpp
[[nodiscard]] bool IsContain(double x, double y, double z) const noexcept {
    return x_domain_.IsContain(x) &&
           y_domain_.IsContain(y) &&
           z_domain_.IsContain(z);
}
```

**Implementation:**
- Delegates to each axis's `IsContain`
- Requires **all three** coordinates to be in their respective intervals

**Examples:**

```cpp
Domain3D cuboid(Domain1D(0, 10), Domain1D(-5, 5), Domain1D(0, 2));

cuboid.IsContain(5.0, 0.0, 1.0);    // true  (inside)
cuboid.IsContain(0.0, -5.0, 0.0);   // true  (on corner)
cuboid.IsContain(10.0, 5.0, 2.0);   // true  (on opposite corner)
cuboid.IsContain(5.0, 0.0, 3.0);    // false (z outside)
cuboid.IsContain(15.0, 0.0, 1.0);   // false (x outside)
cuboid.IsContain(5.0, -6.0, 1.0);   // false (y outside)
cuboid.IsContain(5.0, 0.0, NaN);    // false (NaN in z)
cuboid.IsContain(5.0, Inf, 1.0);    // false (Inf in y)
```

**Closed boundaries:**

Notice that all corners, edges, and faces are **included**:
- `IsContain(0.0, -5.0, 0.0)` is `true` (corner)
- `IsContain(10.0, 0.0, 1.0)` is `true` (face)
- `IsContain(5.0, 5.0, 2.0)` is `true` (edge)

This matches the closed-interval semantics from Domain1D, extended to 3D.

### No Geometric Operations

Domain3D provides **only membership testing**, not:
- Volume computation
- Surface area
- Centroid
- Cell dimensions
- Discretization

These belong in mesh or geometry utility classes, not the domain itself.

---

## Mutation Operations

Domain3D provides four mutation methods, following the same patterns as Domain2D.

### Principle: Pass-by-Value and Direct Assignment

```cpp
void Domain3D::Set_X_Domain(Domain1D x_domain) noexcept { 
    x_domain_ = x_domain; 
}
```

**Pattern:**
1. **Arguments by value**: `Domain1D x_domain`
2. **Direct assignment**: `x_domain_ = x_domain`

**Why direct assignment (not `std::move`)?**

For Domain3D, direct assignment is pragmatic because:
- By-value parameters already express intent
- Compiler optimizes regardless
- Simpler and equally efficient
- Three parameters don't add complexity like Domain2D's move-semantics discussion

Both approaches work; this one is more straightforward.

### Set_Domains: Atomic Three-Axis Update

```cpp
void Domain3D::Set_Domains(Domain1D x_domain, Domain1D y_domain, Domain1D z_domain) noexcept {
    x_domain_ = x_domain;
    y_domain_ = y_domain;
    z_domain_ = z_domain;
}
```

**Behavior:**
- All three axes updated atomically
- Use this when replacing the entire cuboid

**Example:**

```cpp
Domain3D domain(Domain1D(0, 10), Domain1D(-5, 5), Domain1D(0, 2));

// Replace entirely
domain.Set_Domains(
    Domain1D(50, 150),    // New x: [50, 150]
    Domain1D(0, 20),      // New y: [0, 20]
    Domain1D(-10, 10)     // New z: [-10, 10]
);
// Now: [50,150] × [0,20] × [-10,10]
```

### Set_X_Domain, Set_Y_Domain, Set_Z_Domain: Single-Axis Updates

```cpp
void Domain3D::Set_X_Domain(Domain1D x_domain) noexcept { x_domain_ = x_domain; }
void Domain3D::Set_Y_Domain(Domain1D y_domain) noexcept { y_domain_ = y_domain; }
void Domain3D::Set_Z_Domain(Domain1D z_domain) noexcept { z_domain_ = z_domain; }
```

**Behavior:**
- Each method replaces one axis only
- Other two axes remain unchanged

**Examples:**

```cpp
Domain3D domain(Domain1D(0, 10), Domain1D(-5, 5), Domain1D(0, 2));

// Update only x-axis
domain.Set_X_Domain(Domain1D(100, 200));
// Now: [100,200] × [-5,5] × [0,2]

// Update only z-axis
domain.Set_Z_Domain(Domain1D(-5, 5));
// Now: [100,200] × [-5,5] × [-5,5]

// y-axis unchanged throughout
```

### Why Four Setters (Not One)?

**Why not just `Set_Domains` and have users extract unchanged axes?**

```cpp
// COULD WORK (but verbose):
domain.Set_Domains(
    new_x,
    domain.Y_Domain(),  // Extract unchanged y
    domain.Z_Domain()   // Extract unchanged z
);

// CLEARER:
domain.Set_X_Domain(new_x);  // Intent is obvious
```

**Reasons for four methods:**
1. **Clarity**: `Set_X_Domain` unambiguous; intention crystal clear
2. **Convenience**: User doesn't extract unchanged axes
3. **API principle**: Each conceptual operation gets a method
4. **Efficiency**: No unnecessary extractions
5. **Cognitive load**: Three independent setters easier to understand

---

## Equality Comparison

```cpp
friend bool operator==(const Domain3D& a, const Domain3D& b) noexcept {
    return a.x_domain_ == b.x_domain_ &&
           a.y_domain_ == b.y_domain_ &&
           a.z_domain_ == b.z_domain_;
}

friend bool operator!=(const Domain3D& a, const Domain3D& b) noexcept {
    return !(a == b);
}
```

### Exact Comparison by Delegation

**Strategy:** Compare two 3D domains by comparing all three axes.

```cpp
a == b  ⟺  (a.x_domain_ == b.x_domain_) AND 
           (a.y_domain_ == b.y_domain_) AND 
           (a.z_domain_ == b.z_domain_)
```

Each axis comparison uses `Domain1D::operator==`, which is exact.

### Examples

```cpp
Domain3D d1(Domain1D(0, 10), Domain1D(-5, 5), Domain1D(0, 2));
Domain3D d2(Domain1D(0, 10), Domain1D(-5, 5), Domain1D(0, 2));
assert(d1 == d2);  // true (identical cuboids)

Domain3D d3(Domain1D(0, 10), Domain1D(-5, 5), Domain1D(0, 2));
Domain3D d4(Domain1D(0, 10), Domain1D(-5, 5), Domain1D(0, 3));  // Different z
assert(d3 != d4);  // true (z-axes differ)

Domain3D d5(Domain1D(0, 10), Domain1D(-5, 5), Domain1D(0, 2));
Domain3D d6(Domain1D(0, 10.0 + 1e-15), Domain1D(-5, 5), Domain1D(0, 2));
assert(d5 != d6);  // true (x differs by epsilon)
```

### Why Exact Comparison?

Same reasoning as Domain1D and Domain2D:

1. **Value semantics**: Two domains equal if they define the **exact same cuboid**
2. **Testing**: Unit tests need exact comparison
3. **Deterministic**: No tolerance ambiguity
4. **User choice**: Users can implement fuzzy comparison if needed

---

## Relationships in the Domain Hierarchy

### Composition Structure

```
Domain1D ← 1D axis
  ↓
Domain2D ← Composition: Domain1D × Domain1D (rectangle)
  ↓
Domain3D ← Composition: Domain1D × Domain1D × Domain1D (cuboid)
```

Alternatively:

```
Domain3D ← Composition: Domain2D + Domain1D (rectangle + axis)
```

Both views are valid:
- **View 1**: Domain3D = three independent Domain1D axes
- **View 2**: Domain3D = one Domain2D rectangle extended in z

### Hierarchy Benefits

1. **Code reuse**: Validation logic in Domain1D used everywhere
2. **Consistency**: All domains follow same patterns
3. **Extensibility**: Each level builds on lower levels
4. **Testability**: Can test each level independently

### Potential Future Extensions

If the library extends beyond axis-aligned cuboids:
- **Domain2D_Rotated**: Rotated rectangle (would need rotation matrix)
- **Domain2D_Irregular**: Polygon or other shapes
- **Domain3D_Curved**: Non-planar surfaces

These would be **separate classes**, not subclasses of Domain3D. Each domain type has its own implementation.

---

## Usage Examples

### Basic Construction and Querying

```cpp
#include "cfd/geometry/domain/domain1d.hpp"
#include "cfd/geometry/domain/domain3d.hpp"

using cfd::geometry::Domain1D;
using cfd::geometry::Domain3D;

// Construct a cuboid domain
Domain1D x_axis(0.0, 100.0);
Domain1D y_axis(-25.0, 25.0);
Domain1D z_axis(0.0, 50.0);
Domain3D channel(x_axis, y_axis, z_axis);

// Query bounds
Domain1D x = channel.X_Domain();  // [0, 100]
Domain1D y = channel.Y_Domain();  // [-25, 25]
Domain1D z = channel.Z_Domain();  // [0, 50]

double x_len = x.Length();     // 100.0
double y_len = y.Length();     // 50.0
double z_len = z.Length();     // 50.0
```

### Membership Testing

```cpp
Domain3D cuboid(Domain1D(0, 10), Domain1D(-5, 5), Domain1D(0, 2));

// Test various points
bool in_center = cuboid.IsContain(5.0, 0.0, 1.0);    // true
bool on_corner = cuboid.IsContain(0.0, -5.0, 0.0);  // true
bool on_face = cuboid.IsContain(10.0, 2.0, 1.0);    // true
bool outside = cuboid.IsContain(15.0, 0.0, 1.0);    // false
bool edge_outside = cuboid.IsContain(10.1, 0.0, 1.0);  // false
```

### Domain Mutation

```cpp
Domain3D domain(Domain1D(0, 10), Domain1D(-5, 5), Domain1D(0, 2));

// Update all three axes at once
domain.Set_Domains(
    Domain1D(50, 150),
    Domain1D(0, 100),
    Domain1D(-10, 10)
);
// Now: [50,150] × [0,100] × [-10,10]

// Update only x-axis
domain.Set_X_Domain(Domain1D(-10, 10));
// Now: [-10,10] × [0,100] × [-10,10]

// Update only y-axis
domain.Set_Y_Domain(Domain1D(-50, 50));
// Now: [-10,10] × [-50,50] × [-10,10]

// Update only z-axis
domain.Set_Z_Domain(Domain1D(-5, 5));
// Now: [-10,10] × [-50,50] × [-5,5]
```

### Working with 3D Meshes

```cpp
#include "cfd/geometry/mesh/mesh1d.hpp"
#include "cfd/geometry/mesh/mesh3d.hpp"

// Create domain
Domain3D domain(Domain1D(0, 10), Domain1D(-5, 5), Domain1D(0, 2));

// Extract axes as snapshots
Domain1D x_snap = domain.X_Domain();
Domain1D y_snap = domain.Y_Domain();
Domain1D z_snap = domain.Z_Domain();

// Create meshes from snapshots
Mesh1D x_mesh(x_snap, 100);  // 100 cells in x
Mesh1D y_mesh(y_snap, 50);   // 50 cells in y
Mesh1D z_mesh(z_snap, 20);   // 20 cells in z
Mesh3D mesh(x_mesh, y_mesh, z_mesh);

// Now, change domain (meshes are unaffected!)
domain.Set_Domains(
    Domain1D(0, 20),
    Domain1D(-10, 10),
    Domain1D(-5, 5)
);

// Mesh still uses original [0,10] × [-5,5] × [0,2]
// Independent snapshot semantics
```

### Comparing 3D Domains

```cpp
Domain3D d1(Domain1D(0, 10), Domain1D(-5, 5), Domain1D(0, 2));
Domain3D d2(Domain1D(0, 10), Domain1D(-5, 5), Domain1D(0, 2));

if (d1 == d2) {
    std::cout << "Identical cuboid domains\n";
}

Domain3D d3(Domain1D(0, 10), Domain1D(-5, 5), Domain1D(0, 3));
if (d1 != d3) {
    std::cout << "Different z-extents\n";
}
```

### Domain Scaling (Example Pattern)

```cpp
Domain3D scale_domain(const Domain3D& domain, double factor) {
    Domain1D x = domain.X_Domain();
    Domain1D y = domain.Y_Domain();
    Domain1D z = domain.Z_Domain();
    
    // Scale each axis (preserving start, scaling length)
    Domain3D scaled(
        Domain1D(x.Start_Coord(), x.Start_Coord() + x.Length() * factor),
        Domain1D(y.Start_Coord(), y.Start_Coord() + y.Length() * factor),
        Domain1D(z.Start_Coord(), z.Start_Coord() + z.Length() * factor)
    );
    return scaled;
}

// Usage:
Domain3D domain(Domain1D(0, 10), Domain1D(-5, 5), Domain1D(0, 2));
Domain3D doubled = scale_domain(domain, 2.0);
// [0, 20] × [-10, 10] × [0, 4]
```

---

## Design Rationale and Key Decisions

### 1. Why Composition Over Alternatives?

**Decision:** Domain3D composes three Domain1D objects.

**Rationale:**
- **Clear semantics**: Domain3D IS three independent axes
- **Reusable components**: Each axis is a proper Domain1D
- **Validation inherited**: Each axis validated independently
- **Flexibility**: Can extract and manipulate axes separately
- **Natural hierarchy**: Domain1D → Domain2D → Domain3D

**Alternative considered:**
```cpp
// NOT IMPLEMENTED:
class Domain3D : public Domain2D { Domain1D z_domain_; }
```

Rejected because:
- Domain3D is not a "kind of" Domain2D
- Would require a base class (complexity)
- Composition is cleaner and more idiomatic

### 2. Why Three Dimensions (Not Four or More)?

**Decision:** Stop at Domain3D; no Domain4D (four spatial dimensions).

**Rationale:**
- **Physical domains**: CFD operates in 3D or less
- **Practical scope**: 3D is the highest dimension in engineering simulations
- **Implementation complexity**: 4D+ adds complexity without practical benefit
- **Future extension**: If needed, can add via separate design

### 3. Why Snapshots?

**Decision:** Getters return copies, not references.

**Rationale:**
- **Independence**: Extracted axis unaffected by domain mutations
- **Mesh stability**: Mesh built from snapshot remains valid
- **Clear semantics**: "Snapshot" implies point-in-time record
- **Prevents dangling references**: No stale reference risk

### 4. Why Four Setters?

**Decision:** Provide Set_Domains + three single-axis setters.

**Rationale:**
- **Convenience**: User doesn't extract unchanged axes
- **Clarity**: Intent of each operation unambiguous
- **Efficiency**: No unnecessary work
- **API principle**: One method per conceptual operation

### 5. Why No Validation?

**Decision:** Domain3D trusts Domain1D validation.

**Rationale:**
- **No redundancy**: Each axis already validated
- **Single responsibility**: Each component validates its own invariants
- **Efficiency**: Avoid checking valid objects twice
- **Separation of concerns**: Domain1D validates 1D properties

### 6. Why Direct Assignment (Not std::move)?

**Decision:** Use direct assignment `x_domain_ = x_domain` (not `std::move`).

**Rationale:**
- **Pragmatic**: Compiler optimizes anyway
- **Simpler**: No move semantics needed for three parameters
- **By-value parameters**: Already express intent
- **Equally efficient**: Result is identical

### 7. Why Pass-by-Value?

**Decision:** Setters take Domain1D by value, not by reference.

**Rationale:**
- **Idiomatic C++**: Standard practice for small value types
- **Flexible**: Works with temporaries and existing objects
- **Semantic**: Parameters "owned" by the function
- **Enables natural calling:**
  ```cpp
  domain.Set_X_Domain(Domain1D(0, 50));           // Temporary
  domain.Set_X_Domain(std::move(my_domain));      // Existing
  ```

### 8. Why Exact Equality?

**Decision:** `operator==` uses exact floating-point comparison.

**Rationale:**
- **Value semantics**: Domains are equal if cuboids identical
- **Testing**: Tests need exact comparison
- **Deterministic**: No tolerance ambiguity
- **User choice**: Can implement fuzzy comparison if needed

### 9. Why Only Axis-Aligned?

**Decision:** Only support axis-aligned cuboid domains.

**Rationale:**
- **Simplicity**: No rotation matrices or transforms needed
- **Efficiency**: Aligned grids most common in CFD
- **Clarity**: Axes have obvious meaning
- **Implementation**: Straightforward meshing

**What we do NOT support:**
- Rotated cuboids
- Non-cuboid shapes
- Curvilinear domains

### 10. Why Delegate All Operations to Axes?

**Decision:** Domain3D methods delegate to Domain1D axes.

**Rationale:**
- **Code reuse**: Logic lives in Domain1D
- **Consistency**: All dimensions follow same patterns
- **Maintainability**: Change one place, works everywhere
- **Testability**: Can test axis logic independently

---

## Common Pitfalls and Best Practices

### ✗ Pitfall: Forgetting That Getters Return Copies

```cpp
Domain3D domain(Domain1D(0, 10), Domain1D(-5, 5), Domain1D(0, 2));

// WRONG:
Domain1D& x_ref = domain.X_Domain();  // ERROR: Can't bind reference to temporary

// Also wrong:
Domain1D* x_ptr = &domain.X_Domain();  // Dangling pointer!
```

**✓ Best practice:** Always assign to a variable:

```cpp
Domain1D x = domain.X_Domain();  // Copy stored in x
```

### ✗ Pitfall: Modifying After Mesh Creation

```cpp
Domain3D domain(Domain1D(0, 10), Domain1D(-5, 5), Domain1D(0, 2));
Mesh3D mesh(domain, 100, 50, 20);  // Build mesh

// User changes domain
domain.Set_Domains(
    Domain1D(50, 150),
    Domain1D(0, 100),
    Domain1D(-10, 10)
);

// WRONG ASSUMPTION: Mesh changed
// REALITY: Mesh is STILL on [0,10] × [-5,5] × [0,2]
```

**✓ Best practice:** Reconstruct the mesh:

```cpp
domain.Set_Domains(...);
Mesh3D new_mesh(domain, 100, 50, 20);  // Fresh mesh
```

### ✗ Pitfall: Exact Equality on Computed Domains

```cpp
auto d1 = Domain3D(
    Domain1D::from_start_and_length(0, 10),
    Domain1D::from_start_and_length(-5, 10),
    Domain1D::from_start_and_length(0, 2)
);
auto d2 = Domain3D(
    Domain1D(0, 10),
    Domain1D(-5, 10),
    Domain1D(0, 2)
);
assert(d1 == d2);  // Might fail due to rounding
```

**✓ Best practice:** Understand floating-point rounding:

```cpp
bool approx_equal = std::abs(d1.X_Domain().Length() - d2.X_Domain().Length()) < 1e-10;
```

### ✓ Best Practice: Extract Axes Before Mesh Construction

```cpp
// GOOD:
Domain3D domain(Domain1D(0, 10), Domain1D(-5, 5), Domain1D(0, 2));
Domain1D x = domain.X_Domain();  // Snapshot
Domain1D y = domain.Y_Domain();  // Snapshot
Domain1D z = domain.Z_Domain();  // Snapshot
Mesh3D mesh(x, y, z, 100, 50, 20);

// Now domain can change without affecting mesh
domain.Set_Domains(...);  // No impact on mesh
```

### ✓ Best Practice: Validate Domain1D Before Composing

```cpp
try {
    Domain1D x(user_x_start, user_x_end);    // Validate
    Domain1D y(user_y_start, user_y_end);    // Validate
    Domain1D z(user_z_start, user_z_end);    // Validate
    Domain3D domain(x, y, z);                 // Guaranteed valid
    // Proceed with mesh generation
} catch (const std::invalid_argument& e) {
    // Handle invalid input
}
```

### ✓ Best Practice: Use Meaningful Variable Names

```cpp
// CLEAR:
Domain1D length_extent(0.0, 100.0);
Domain1D height_extent(-25.0, 25.0);
Domain1D depth_extent(0.0, 50.0);
Domain3D channel(length_extent, height_extent, depth_extent);

// CONFUSING:
Domain1D d1(0, 100);
Domain1D d2(-25, 25);
Domain1D d3(0, 50);
Domain3D d(d1, d2, d3);
```

### ✓ Best Practice: Test All Eight Corners

```cpp
Domain3D cuboid(Domain1D(0, 10), Domain1D(-5, 5), Domain1D(0, 2));

// Test all 8 corners (they should all be inside)
assert(cuboid.IsContain(0, -5, 0));    // Min corner
assert(cuboid.IsContain(10, 5, 2));    // Max corner
assert(cuboid.IsContain(0, 5, 0));     // Other corners...
assert(cuboid.IsContain(10, -5, 0));
assert(cuboid.IsContain(0, -5, 2));
assert(cuboid.IsContain(10, 5, 0));
assert(cuboid.IsContain(0, 5, 2));
assert(cuboid.IsContain(10, -5, 2));

// Test just outside each corner
assert(!cuboid.IsContain(-0.1, -5, 0));
assert(!cuboid.IsContain(10.1, 5, 2));
// ... etc
```

---

## Comparison Table: Domain1D vs. Domain2D vs. Domain3D

| Aspect | Domain1D | Domain2D | Domain3D |
|--------|----------|----------|----------|
| **Representation** | `[x₀, x₁]` | `[x₀,x₁]×[y₀,y₁]` | `[x₀,x₁]×[y₀,y₁]×[z₀,z₁]` |
| **Dimension** | 1D | 2D | 3D |
| **Members** | 2 doubles | 2 Domain1D | 3 Domain1D |
| **Memory** | 16 bytes | 32 bytes | 48 bytes |
| **Validation** | ✅ Extensive | ❌ None | ❌ None |
| **Constructor** | Multiple | One | One |
| **Getters** | 3 (start, end, length) | 2 (x, y axes) | 3 (x, y, z axes) |
| **Getters return** | Primitive | Copies | Copies |
| **Setters** | 3 (bounds, start, end, length) | 3 (domains, x, y) | 4 (domains, x, y, z) |
| **Membership test** | `IsContain(x)` | `IsContain(x, y)` | `IsContain(x, y, z)` |
| **Equality** | Exact endpoint | Exact axis | Exact axis |
| **Exception safety** | Strong | None (noexcept) | None (noexcept) |
| **Validation** | In constructor | None | None |
| **Throws** | ✅ Yes | ❌ No | ❌ No |
| **Used by** | Domain2D, Mesh1D | Domain3D, Mesh2D | Mesh3D, Solver3D |

---

## Relationship to Complete Domain Ecosystem

### The Domain Hierarchy

```
Domain1D
  ↓
  └─→ Domain2D = Domain1D × Domain1D
        ↓
        └─→ Domain3D = Domain1D × Domain1D × Domain1D
```

### Composition vs. Specialization

**Key design principle:** Each domain class is **independent** and **orthogonal**.

```cpp
// NOT A HIERARCHY:
class Domain1D { ... };
class Domain2D : public Domain1D { ... };  // DON'T DO THIS
class Domain3D : public Domain2D { ... };  // DON'T DO THIS

// ACTUAL HIERARCHY (composition):
class Domain1D { ... };
class Domain2D { Domain1D x; Domain1D y; };
class Domain3D { Domain1D x; Domain1D y; Domain1D z; };
```

**Why composition instead of inheritance?**

1. **Clear semantics**: Each is a distinct geometric object
2. **No "is-a" relationship**: Domain3D is NOT a "kind of" Domain2D
3. **Independent evolution**: Each can change without affecting others
4. **Multiple composition**: Domain3D can be viewed as Domain2D + Domain1D

### Ecosystem Integration

```
User Input (command line, config file, etc.)
  ↓
Validation Layer (Domain1D constructors throw)
  ↓
Domain1D objects (validated axes)
  ↓
Domain2D/Domain3D composition
  ↓
Mesh construction (uses axis snapshots)
  ↓
CFD Solver (operates on mesh, not domain)
```

---

## Summary

`Domain3D` is a **lean, composable wrapper** that:

- ✓ Represents a 3D axis-aligned cuboid domain
- ✓ Composes three independent `Domain1D` objects
- ✓ Delegates validation to `Domain1D`
- ✓ Returns independent snapshots (not references)
- ✓ Provides single or triple-axis mutation
- ✓ Enables geometric independence (domain ≠ mesh)
- ✓ Maintains exact equality semantics
- ✓ Never throws (all axes pre-validated)

**Key design principle:** Domain3D is **minimal, focused, and delegating**. It doesn't validate, mesh, or compute geometry. It simply manages three orthogonal 1D intervals into a 3D cuboid region.

**Three levels of composition:**
1. **Domain1D**: Validates individual axes, provides basic queries
2. **Domain2D**: Composes x and y axes into a 2D rectangle
3. **Domain3D**: Composes x, y, and z axes into a 3D cuboid

**Why three levels?**
- Reusability: Mesh1D uses Domain1D, Mesh2D uses Domain2D (or axes), Mesh3D uses Domain3D
- Consistency: Same patterns scale from 1D to 3D
- Extensibility: Can add Domain4D later if needed
- Clarity: Each class has focused responsibility

---

## For More Information

- **Domain1D theory:** See Domain1D_README.md for validation logic and floating-point handling
- **Domain2D design:** See Domain2D_README.md for snapshot semantics and independence
- **CFD theory:** See Theory Guide section on Computational Domain
- **Mesh construction:** See Mesh1D/Mesh2D/Mesh3D documentation for how domains are discretized
