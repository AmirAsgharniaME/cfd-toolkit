# Domain2D: Two-Dimensional Computational Domain

> **C++ implementation References**
>   - `Domain2D Class` — [domain2d.hpp](/include/cfd/geometry/domain/domain2d.hpp) · [domain2d.cpp](/src/geometry/domain/domain2d.cpp)

## Overview

`Domain2D` represents a two-dimensional computational domain as an axis-aligned closed rectangular region. It is composed of two independent `Domain1D` objects—one for each axis—forming a Cartesian product.

**Files:**
- Header: `include/cfd/geometry/domain/domain2d.hpp`
- Implementation: `src/geometry/domain/domain2d.cpp`

**Namespace:** `cfd::geometry`

**Key property:** Domain2D is a **thin wrapper** around two independent `Domain1D` instances. It does not add its own validation logic; validation is delegated entirely to `Domain1D`.

---

## Physical and Mathematical Foundation

### What is a 2D Computational Domain?

In 2D CFD simulations, the domain is a rectangular region in the x-y plane:

$$
\Omega = [x_0, x_1] \times [y_0, y_1], \quad x_0 < x_1, \quad y_0 < y_1
$$

This represents:
- **Physical space**: A rectangular area (e.g., a channel, airfoil cross-section, reactor cross-section)
- **Coordinate space**: The range of independent variables in your 2D PDE
- **Boundary**: Four line segments forming the rectangle's perimeter

### Axis-Aligned Rectangles

**Constraint:** The domain is **always axis-aligned**.

```
  y
  ^
  |     [x0,y1] +-----------+ [x1,y1]
  |             |           |
  |             |  Domain   |
  |             |           |
  |     [x0,y0] +-----------+ [x1,y0]
  +------ > x
```

**Why axis-aligned?**

1. **Simplicity**: Easier to implement, mesh, and validate
2. **Efficiency**: Rectangular meshes are most common in CFD
3. **Clear boundaries**: Each face is perpendicular to an axis
4. **Compatibility**: Natural for structured grids and spectral methods
5. **Generalization**: Can rotate to other orientations in preprocessing if needed

**What we do NOT support:**
- Rotated rectangles (tilted domains)
- Non-rectangular shapes (circles, polygons, etc.)
- Non-uniform boundaries

If you need a tilted or irregular domain, construct the rectangle in a rotated coordinate system and transform afterward.

### Cartesian Product Semantics

The domain is literally the **Cartesian product** of two 1D intervals:

$$
\Omega = I_x \times I_y = [x_0, x_1] \times [y_0, y_1]
$$

A point $(x, y)$ belongs to $\Omega$ if and only if:
$$
x \in [x_0, x_1] \quad \text{AND} \quad y \in [y_0, y_1]
$$

This **factorization** is key to Domain2D's design: each axis is **completely independent**.

### Domain vs. Mesh vs. Solution

Three distinct objects in a 2D CFD pipeline:

| Concept | Purpose | Example |
|---------|---------|---------|
| **Domain2D** | Geometric extent | `[0, 10] × [-5, 5]` |
| **Mesh2D** | Discrete points/cells | 100 × 50 grid cells |
| **Solution** | Computed values | Temperature, velocity at each cell |

Domain2D only defines the region; it does not discretize it.

---

## Class Design: Composition and Delegation

### Private Members

```cpp
private:
    Domain1D x_domain_;
    Domain1D y_domain_;
```

**Design pattern: Composition**

Domain2D is **not** built from raw endpoints; it's built from two complete `Domain1D` objects.

**Why composition instead of storing four doubles?**

```cpp
// NOT WHAT WE DO (four raw doubles):
private:
    double x_start_;
    double x_end_;
    double y_start_;
    double y_end_;
```

**Problems with raw doubles:**
- Validation logic duplicated (or missing)
- No reusable axis objects for mesh generation
- If x-axis needs to update, we can't get the new domain easily
- Loses semantic grouping (which endpoints go together?)

**Our design:**
```cpp
private:
    Domain1D x_domain_;  // Encapsulates [x0, x1] with validation
    Domain1D y_domain_;  // Encapsulates [y0, y1] with validation
```

**Benefits:**
- **Reuse**: Both axes are proper `Domain1D` objects
- **Validation**: Inherited from Domain1D automatically
- **Semantics**: Clear which endpoints belong together
- **Mutation**: Can extract and update individual axes as needed

### Size and Memory Layout

Each `Domain2D` stores:
- Two `double` values (x_start_, x_end_) in x_domain_
- Two `double` values (y_start_, y_end_) in y_domain_
- **Total:** 4 × 8 bytes = **32 bytes**

This is small enough to pass by value or return by value without overhead concerns.

---

## Construction

### Single Constructor

```cpp
Domain2D(Domain1D x_domain, Domain1D y_domain) noexcept;
```

**Behavior:**
- Takes two `Domain1D` objects
- Stores them as internal axis domains
- No additional validation
- Never throws (both domains are already valid)

**Example:**

```cpp
#include "cfd/geometry/domain/domain2d.hpp"

using cfd::geometry::Domain1D;
using cfd::geometry::Domain2D;

// Construct two 1D domains
Domain1D x_axis(0.0, 10.0);    // [0, 10]
Domain1D y_axis(-5.0, 5.0);    // [-5, 5]

// Compose into 2D domain
Domain2D rect(x_axis, y_axis); // [0,10] × [-5,5]
```

### Implementation with std::move

```cpp
Domain2D::Domain2D(Domain1D x_domain, Domain1D y_domain) noexcept
    : x_domain_(std::move(x_domain)),
      y_domain_(std::move(y_domain)) {}
```

**Why `std::move`?**

```cpp
// Alternative (without move):
: x_domain_(x_domain),
  y_domain_(y_domain) {}
```

This would copy the `Domain1D` objects. Using `std::move`:

1. **Semantic**: "Transfer ownership" (even though these are value types)
2. **Efficiency**: Avoids unnecessary copies (compiler can optimize better)
3. **Consistency**: Matches modern C++ practice
4. **Future-proof**: If `Domain1D` ever has expensive members, we're ready

**In practice:** Since `Domain1D` is small (4 doubles), the compiler likely elides all copies anyway, but `std::move` is the right intention.

### Why No Validation?

```cpp
Domain2D::Domain2D(Domain1D x_domain, Domain1D y_domain) noexcept
```

**Note:** This is `noexcept`. Why don't we validate?

**Answer:** Validation already happened when each `Domain1D` was constructed:

```cpp
Domain1D x = Domain1D(0.0, 10.0);  // Throws if invalid (finite, increasing, etc.)
Domain1D y = Domain1D(-5.0, 5.0);  // Throws if invalid

// By this point, we know both are valid
Domain2D rect(x, y);  // No need to validate again
```

**Why not re-validate?**

1. **Redundancy**: Would duplicate validation code
2. **Efficiency**: Each axis validated once at construction
3. **Trust**: We trust that Domain1D maintains its invariants
4. **Separation of concerns**: Domain2D doesn't validate 1D intervals; that's Domain1D's job

This is a form of **composition hygiene**: the composed object trusts its components.

### Why Only One Constructor?

Domain2D provides only one public constructor. Why not variations?

**Alternatives not implemented:**

```cpp
// NOT PROVIDED:
Domain2D(double x_start, double x_end, double y_start, double y_end);
Domain2D(double x_len, double y_len);  // Assumes both start at 0
Domain2D::from_starts_and_lengths(double x_start, double x_len, ...);
```

**Reasons:**

1. **Delegation**: Users should construct `Domain1D` objects first
   ```cpp
   auto d = Domain2D(Domain1D(0, 10), Domain1D(-5, 5));
   ```
   This is explicit and clear.

2. **Flexibility**: Users have full control over each axis
   ```cpp
   auto x = Domain1D::from_start_and_length(100.0, 50.0);  // Handle floating-point
   auto y = Domain1D(0.0, 10.0);                           // Simple
   auto rect = Domain2D(x, y);
   ```

3. **Prevents mistakes**: Avoids accidentally creating invalid domains
   ```cpp
   // Can't pass invalid axes if you must construct Domain1D first
   ```

4. **Clear semantics**: Each parameter's meaning is unambiguous (they're objects, not raw numbers)

---

## Snapshots: Independence and Mutation Semantics

### Why Getters Return Copies, Not References

```cpp
[[nodiscard]] Domain1D X_Domain() const noexcept {
    return x_domain_;  // Returns a copy!
}

[[nodiscard]] Domain1D Y_Domain() const noexcept {
    return y_domain_;  // Returns a copy!
}
```

**Key observation:** These return **copies**, not references.

**Contrast with what we could do:**

```cpp
// NOT WHAT WE DO (returning reference):
const Domain1D& X_Domain() const noexcept {
    return x_domain_;
}
```

### Why Snapshots?

Consider this scenario:

```cpp
Domain1D x1 = Domain1D(0.0, 10.0);
Domain1D y1 = Domain1D(-5.0, 5.0);
Domain2D domain(x1, y1);

// Save a snapshot of the x-axis
Domain1D saved_x = domain.X_Domain();  // Copy!

// Later, change the domain's axes
Domain1D new_x = Domain1D(100.0, 150.0);
domain.Set_X_Domain(new_x);

// What is saved_x now?
// Answer: Still [0, 10] (the old x-axis)
// It's independent and unchanged!
```

**Without snapshots (if we returned references):**

```cpp
// HYPOTHETICAL (not what we do):
const Domain1D& saved_x = domain.X_Domain();  // Reference

domain.Set_X_Domain(new_x);  // Changes internal x_domain_

// Now saved_x would point to... where?
// If x_domain_ was replaced, the reference is invalid!
```

### Geometric Independence

Snapshots provide **geometric independence**:

1. **Immutable records**: Once extracted, a snapshot axis cannot change
2. **Mesh stability**: A mesh built from an extracted axis is not affected by later domain mutations
3. **Decoupling**: Code that uses an axis doesn't need to track domain changes

**Use case example:**

```cpp
// Step 1: Create a mesh from the domain
Domain1D x_axis = domain.X_Domain();  // Snapshot
Domain1D y_axis = domain.Y_Domain();  // Snapshot
Mesh2D mesh(x_axis, y_axis, 100, 50);

// Step 2: User changes the domain
domain.Set_X_Domain(Domain1D(50.0, 150.0));  // Different range

// Step 3: Mesh is still valid!
// Its axes are still [0, 10] and [-5, 5]
// Not affected by the domain change
```

This is intentional design: **domains and meshes are independent snapshots, not linked references**.

---

## Inspection Methods

### Extracting Axis Domains

```cpp
[[nodiscard]] Domain1D X_Domain() const noexcept {
    return x_domain_;
}

[[nodiscard]] Domain1D Y_Domain() const noexcept {
    return y_domain_;
}
```

**Use cases:**

```cpp
Domain2D rect(Domain1D(0, 10), Domain1D(-5, 5));

// Extract individual axes
Domain1D x = rect.X_Domain();  // [0, 10]
Domain1D y = rect.Y_Domain();  // [-5, 5]

// Query an axis
double x_start = x.Start_Coord();  // 0.0
double y_length = y.Length();      // 10.0

// Use in mesh construction
Mesh1D x_mesh(x, 100);
Mesh1D y_mesh(y, 50);
```

### Membership Testing

```cpp
[[nodiscard]] bool IsContain(double x, double y) const noexcept {
    return x_domain_.IsContain(x) && y_domain_.IsContain(y);
}
```

**Implementation:**
- Delegates to each axis's `IsContain`
- Requires **both** coordinates to be in their respective intervals

**Examples:**

```cpp
Domain2D rect(Domain1D(0, 10), Domain1D(-5, 5));

rect.IsContain(5.0, 0.0);    // true  (inside)
rect.IsContain(0.0, -5.0);   // true  (on corner)
rect.IsContain(10.0, 5.0);   // true  (on opposite corner)
rect.IsContain(5.0, 6.0);    // false (y outside)
rect.IsContain(11.0, 0.0);   // false (x outside)
rect.IsContain(-1.0, 0.0);   // false (x outside)
rect.IsContain(5.0, NaN);    // false (NaN in y)
```

**Closed boundaries:**

Notice that corners and edges are **included**:
- `IsContain(0.0, -5.0)` is `true` (corner)
- `IsContain(10.0, 0.0)` is `true` (right edge)

This matches the closed-interval semantics from Domain1D.

---

## Mutation Operations

Domain2D provides three mutation methods, all delegating to the axis objects.

### Principle: Pass-by-Value and Move

```cpp
void Domain2D::Set_Domains(Domain1D x_domain, Domain1D y_domain) noexcept {
    x_domain_ = std::move(x_domain);
    y_domain_ = std::move(y_domain);
}
```

**Pattern:**

1. **Arguments by value**: `Domain1D x_domain, Domain1D y_domain`
2. **Move into members**: `std::move(x_domain)`

**Why not by reference?**

```cpp
// NOT WHAT WE DO (reference):
void Set_Domains(const Domain1D& x_domain, const Domain1D& y_domain) noexcept {
    x_domain_ = x_domain;      // Copy
    y_domain_ = y_domain;      // Copy
}
```

Problems:
- User still creates temporary objects in most cases
- We're forced to copy instead of move
- Less idiomatic C++

**Our pattern** (pass-by-value and move):

```cpp
void Set_Domains(Domain1D x_domain, Domain1D y_domain) noexcept {
    x_domain_ = std::move(x_domain);  // Transfer
    y_domain_ = std::move(y_domain);  // Transfer
}
```

Benefits:
- User can pass temporaries: `domain.Set_Domains(Domain1D(...), Domain1D(...))`
- User can move their own objects: `domain.Set_Domains(std::move(x), std::move(y))`
- We efficiently move into place
- Clear semantics: parameters are owned by the function

### Set_Domains: Atomic Two-Axis Update

```cpp
void Domain2D::Set_Domains(Domain1D x_domain, Domain1D y_domain) noexcept {
    x_domain_ = std::move(x_domain);
    y_domain_ = std::move(y_domain);
}
```

**Behavior:**
- Both axes are updated atomically
- Use this when you want to replace the entire rectangular domain

**Example:**

```cpp
Domain2D domain(Domain1D(0, 10), Domain1D(-5, 5));  // [0,10] × [-5,5]

// Replace entirely
domain.Set_Domains(
    Domain1D(50, 150),    // New x: [50, 150]
    Domain1D(0, 20)       // New y: [0, 20]
);
// Now: [50,150] × [0,20]
```

**Why atomic?**

Notice the implementation does not check validity or throw. But validation already occurred when the new `Domain1D` objects were constructed. By the time we reach `Set_Domains`, we know the axes are valid.

If validation were needed, it would happen in the constructor of the temporary `Domain1D` objects, before this method is even called.

### Set_X_Domain: Update One Axis

```cpp
void Domain2D::Set_X_Domain(Domain1D x_domain) noexcept {
    x_domain_ = std::move(x_domain);
}
```

**Behavior:**
- Replaces only the x-axis domain
- Y-axis remains unchanged

**Example:**

```cpp
Domain2D domain(Domain1D(0, 10), Domain1D(-5, 5));

// Update only x-axis
domain.Set_X_Domain(Domain1D(100, 200));

// Result: [100,200] × [-5,5]
// Y-axis unchanged!
```

### Set_Y_Domain: Update One Axis

```cpp
void Domain2D::Set_Y_Domain(Domain1D y_domain) noexcept {
    y_domain_ = std::move(y_domain);
}
```

**Behavior:**
- Replaces only the y-axis domain
- X-axis remains unchanged

**Example:**

```cpp
Domain2D domain(Domain1D(0, 10), Domain1D(-5, 5));

// Update only y-axis
domain.Set_Y_Domain(Domain1D(0, 50));

// Result: [0,10] × [0,50]
// X-axis unchanged!
```

### Why Three Setters?

**Question:** Why have all three when we could just have one?

```cpp
// HYPOTHETICALLY ONE METHOD:
void Set_Domain(Domain1D x, Domain1D y) { ... }
// User would do: domain.Set_Domain(x, domain.Y_Domain());
```

**Reasons for three:**

1. **Clarity**: `Set_X_Domain` is clearer than `Set_Domain(x, domain.Y_Domain())`
2. **Efficiency**: User doesn't need to extract the unchanged axis
3. **API surface**: Matches user mental model (each axis independently)
4. **Prevents mistakes**: Can't accidentally mix up which axis to update

### Why noexcept?

```cpp
void Set_Domains(Domain1D x_domain, Domain1D y_domain) noexcept;
```

All mutation methods are `noexcept` because:

1. **Arguments already valid**: Domain1D validation happened in their constructors
2. **Simple assignment**: `x_domain_ = std::move(x_domain)` cannot throw
3. **No validation here**: This method trusts its parameters

---

## Equality Comparison

```cpp
friend bool operator==(const Domain2D& a, const Domain2D& b) noexcept {
    return a.x_domain_ == b.x_domain_ &&
           a.y_domain_ == b.y_domain_;
}

friend bool operator!=(const Domain2D& a, const Domain2D& b) noexcept {
    return !(a == b);
}
```

### Exact Comparison by Delegation

**Strategy:** Compare two 2D domains by comparing their axes.

```cpp
a == b  ⟺  (a.x_domain_ == b.x_domain_) AND (a.y_domain_ == b.y_domain_)
```

Each axis comparison uses `Domain1D::operator==`, which is exact (no tolerance).

### Examples

```cpp
Domain2D d1(Domain1D(0, 10), Domain1D(-5, 5));
Domain2D d2(Domain1D(0, 10), Domain1D(-5, 5));
assert(d1 == d2);  // true (same domains)

Domain2D d3(Domain1D(0, 10), Domain1D(-5, 5));
Domain2D d4(Domain1D(0, 10), Domain1D(-5, 6));  // Different y
assert(d3 != d4);  // true (y-axes differ)

Domain2D d5(Domain1D(0, 10), Domain1D(-5, 5));
Domain2D d6(Domain1D(0, 10.0 + 1e-15), Domain1D(-5, 5));
assert(d5 != d6);  // true (x differs by epsilon)
```

### Why Exact Comparison?

Same reasoning as `Domain1D`:

1. **Value semantics**: Two domains are equal if they define the **exact same rectangle**
2. **Testing**: Unit tests need exact comparison to verify correctness
3. **Deterministic**: No tolerance magic
4. **User choice**: Users can implement fuzzy comparison if needed

### Implementation Note: Friend Functions

The equality operators are **friend functions** (not members):

```cpp
friend bool operator==(const Domain2D& a, const Domain2D& b) noexcept;
```

**Why friend?**
- Symmetric access to private members
- Both domains treated equally (not `a` as `*this` and `b` as parameter)
- Enables implicit conversions on both sides (if any were defined)

---

## Relationship to Domain1D and Domain3D

### Composition Hierarchy

```
Domain1D (1D axis)
    ↑
Domain2D (2D rectangular region = Domain1D × Domain1D)
    ↑
Domain3D (3D rectangular box = Domain1D × Domain1D × Domain1D)
```

### Domain2D Composed from Domain1D

```cpp
Domain2D = Domain1D (x-axis) + Domain1D (y-axis)
```

Each axis is a **complete, independent** Domain1D object:
- Full validation happened
- Can be extracted and used separately
- Can be mutated independently

### How Higher Dimensions Build on 2D

Domain3D will follow the same pattern:

```cpp
Domain3D = Domain2D (x-y rectangle) + Domain1D (z-axis)
// Or equivalently:
Domain3D = Domain1D (x) + Domain1D (y) + Domain1D (z)
```

---

## Usage Examples

### Basic Construction and Querying

```cpp
#include "cfd/geometry/domain/domain1d.hpp"
#include "cfd/geometry/domain/domain2d.hpp"

using cfd::geometry::Domain1D;
using cfd::geometry::Domain2D;

// Construct a rectangular domain
Domain1D x_axis(0.0, 10.0);
Domain1D y_axis(-5.0, 5.0);
Domain2D rect(x_axis, y_axis);  // [0,10] × [-5,5]

// Query bounds
Domain1D x = rect.X_Domain();  // [0, 10]
Domain1D y = rect.Y_Domain();  // [-5, 5]

double x_len = x.Length();     // 10.0
double y_len = y.Length();     // 10.0
```

### Membership Testing

```cpp
Domain2D rect(Domain1D(0, 10), Domain1D(-5, 5));

// Test various points
bool in_center = rect.IsContain(5.0, 0.0);     // true
bool on_corner = rect.IsContain(0.0, -5.0);   // true
bool on_edge = rect.IsContain(10.0, 2.0);     // true
bool outside = rect.IsContain(15.0, 0.0);     // false
bool boundary_outside = rect.IsContain(10.1, 0.0);  // false
```

### Domain Mutation

```cpp
Domain2D domain(Domain1D(0, 10), Domain1D(-5, 5));

// Update both axes at once
domain.Set_Domains(
    Domain1D(50, 150),
    Domain1D(0, 100)
);
// Now: [50,150] × [0,100]

// Update only x-axis
domain.Set_X_Domain(Domain1D(-10, 10));
// Now: [-10,10] × [0,100]

// Update only y-axis
domain.Set_Y_Domain(Domain1D(-50, 50));
// Now: [-10,10] × [-50,50]
```

### Working with Meshes

```cpp
#include "cfd/geometry/mesh/mesh1d.hpp"

// Create domain
Domain2D domain(Domain1D(0, 10), Domain1D(-5, 5));

// Extract axes as snapshots (independent of future domain mutations)
Domain1D x_snap = domain.X_Domain();
Domain1D y_snap = domain.Y_Domain();

// Create meshes from snapshots
Mesh1D x_mesh(x_snap, 100);  // 100 cells in x
Mesh1D y_mesh(y_snap, 50);   // 50 cells in y

// Now, change domain (meshes are unaffected!)
domain.Set_Domains(
    Domain1D(0, 20),          // Different extent
    Domain1D(-10, 10)
);

// Meshes are still based on the original [0,10] × [-5,5]
// They were independent snapshots!
```

### Comparing Domains

```cpp
Domain2D d1(Domain1D(0, 10), Domain1D(-5, 5));
Domain2D d2(Domain1D(0, 10), Domain1D(-5, 5));

if (d1 == d2) {
    std::cout << "Same rectangular domain\n";
}

Domain2D d3(Domain1D(0, 10), Domain1D(-5, 6));  // Different y
if (d1 != d3) {
    std::cout << "Different domains\n";
}
```

---

## Design Rationale and Key Decisions

### 1. Why Composition Over Inheritance?

**Decision:** Domain2D composes two Domain1D objects, not inherits from something.

**Rationale:**
- **Clear semantics**: Domain2D IS a composition (Cartesian product)
- **Reusable components**: Each axis is a proper Domain1D with its own methods
- **Flexibility**: Can extract and manipulate axes independently
- **Avoids hierarchy complexity**: Composition is simpler than deep inheritance

**Alternative considered:**
```cpp
// NOT IMPLEMENTED:
class Domain2D : public SomeDomainBase { ... }
```

Rejected because:
- Domain2D is fundamentally different from Domain1D (not a "kind of" Domain1D)
- Would require a base class with virtual methods and other complexity
- Composition is more idiomatic for this design

### 2. Why Snapshots (Copy-Return) for Getters?

**Decision:** `X_Domain()` and `Y_Domain()` return copies, not references.

**Rationale:**
- **Geometric independence**: Extracted axis is not affected by future mutations
- **Mesh stability**: Meshes built from snapshots remain valid
- **Semantic clarity**: "Snapshot" implies a point-in-time record
- **Prevents dangling references**: No way to hold a stale reference

**Alternative considered:**
```cpp
// NOT IMPLEMENTED:
const Domain1D& X_Domain() const;  // Return reference
```

Rejected because:
- References become stale when domain is mutated
- Code using the reference can't tell when it's invalid
- Complicates lifetime management

### 3. Why Three Separate Setters?

**Decision:** Provide `Set_Domains`, `Set_X_Domain`, and `Set_Y_Domain`.

**Rationale:**
- **User convenience**: `Set_X_Domain(x)` clearer than `Set_Domains(x, Y_Domain())`
- **Efficiency**: Don't require extracting unchanged axis
- **Clarity**: Each method's purpose is unambiguous
- **Matches API patterns**: One setter per conceptual operation

**Alternative considered:**
```cpp
// NOT IMPLEMENTED (only one method):
void Set_Domain(Domain1D x, Domain1D y);
// User would do: domain.Set_Domain(x, domain.Y_Domain());
```

Rejected because:
- More verbose and error-prone for single-axis changes
- Requires extracting unchanged axis
- Less intuitive API

### 4. Why No Additional Validation?

**Decision:** Domain2D does not validate; it trusts Domain1D.

**Rationale:**
- **No redundancy**: Domain1D already validated each axis
- **Single responsibility**: Domain1D validates 1D properties, Domain2D manages composition
- **Efficiency**: Avoid checking valid objects twice
- **Separation of concerns**: Each component validates its own invariants

**What we do NOT check:**
- Finiteness of endpoints (checked in Domain1D)
- Ordering of coordinates (checked in Domain1D)
- Zero-length intervals (checked in Domain1D)

### 5. Why Pass-by-Value and Move?

**Decision:** Setters take `Domain1D` by value and use `std::move`.

**Rationale:**
- **Idiomatic C++**: Modern standard practice for small value types
- **Efficient**: User can move their objects; we move into place
- **Flexible**: Works with temporaries and existing objects
- **Semantic**: Parameters are "owned" by the function

**Example idioms this enables:**
```cpp
// Works seamlessly:
domain.Set_X_Domain(Domain1D(0, 50));           // Temporary
domain.Set_X_Domain(std::move(my_domain));      // Move existing
domain.Set_Domains(x1, y1);                     // Both temporaries
```

### 6. Why Only Axis-Aligned?

**Decision:** Only support axis-aligned rectangular domains.

**Rationale:**
- **Simplicity**: No need for rotation matrices or coordinate transforms
- **Efficiency**: Most CFD codes use aligned grids
- **Clarity**: Axes have obvious meaning (x, y directions)
- **Implementation**: Straightforward to mesh and work with

**What we do NOT support:**
- Rotated domains (tilted rectangles)
- Non-rectangular shapes
- Curvilinear coordinates

**If needed:** User can construct in rotated frame and transform results.

### 7. Why Exact Equality (No Tolerance)?

**Decision:** `operator==` uses exact floating-point comparison.

**Rationale:**
- **Value semantics**: Two domains are equal if rectangles are identical
- **Testability**: Tests need exact comparison to verify correctness
- **Deterministic**: No tolerance ambiguity
- **User controlled**: Users can implement fuzzy comparison if desired

### 8. Why No Geometric Operations?

**Decision:** Domain2D does not compute area, subdivide, etc.

**Rationale:**
- **Single responsibility**: Only defines the rectangular extent
- **Mesh's job**: Discretization and subdivision belong in Mesh2D
- **Clear boundaries**: Each class has focused purpose
- **Future flexibility**: Can add operations later without changing core

**What we do NOT compute:**
- Area = `(x1 - x0) × (y1 - y0)`
- Perimeter
- Cell sizes
- Coordinates of mesh nodes

### 9. Why Not Inherit from Domain2D in Domain3D?

**Decision:** Domain3D will be independent (not inherit).

**Rationale:**
- **Orthogonal dimensions**: 2D and 3D are different cases, not specializations
- **Prevents confusion**: Clear API for each
- **Flexibility**: Each can have its own design choices
- **Standard practice**: Most geometry libraries do the same

**Pattern:**
```cpp
class Domain2D { Domain1D x_; Domain1D y_; };
class Domain3D { Domain1D x_; Domain1D y_; Domain1D z_; };
// Siblings, not parent-child
```

### 10. Why Delegate via Private Members?

**Decision:** Public methods are thin wrappers around private axis objects.

**Rationale:**
- **Encapsulation**: Implementation details (how axes stored) remain private
- **DRY principle**: Avoid code duplication (e.g., membership test)
- **Flexibility**: Can optimize internals later without changing API
- **Clear contracts**: Public interface is thin and focused

---

## Common Pitfalls and Best Practices

### ✗ Pitfall: Forgetting That Getters Return Copies

```cpp
Domain2D domain(Domain1D(0, 10), Domain1D(-5, 5));

// WRONG ASSUMPTION:
Domain1D& x_ref = domain.X_Domain();  // ERROR: Can't bind reference to temporary

// Even if it compiled, this would be wrong:
Domain1D* x_ptr = &domain.X_Domain();  // Dangling pointer!
```

**✓ Best practice:** Always assign to a variable:

```cpp
Domain1D x = domain.X_Domain();  // Copy stored in x
// Now x is independent and stable
```

### ✗ Pitfall: Confusing Domain Mutation with Mesh Updates

```cpp
Domain2D domain(Domain1D(0, 10), Domain1D(-5, 5));
Mesh2D mesh(domain, 100, 50);  // Build mesh

// User changes domain
domain.Set_Domains(Domain1D(50, 150), Domain1D(0, 100));

// WRONG: Assuming mesh changed
// Mesh is STILL on [0,10] × [-5,5]
// Domain and mesh are independent!
```

**✓ Best practice:** Reconstruct the mesh if domain changes:

```cpp
domain.Set_Domains(Domain1D(50, 150), Domain1D(0, 100));
Mesh2D new_mesh(domain, 100, 50);  // Fresh mesh on new domain
```

### ✗ Pitfall: Exact Equality on Computed Domains

```cpp
auto d1 = Domain2D(
    Domain1D::from_start_and_length(0, 10),
    Domain1D::from_start_and_length(-5, 10)
);
auto d2 = Domain2D(
    Domain1D::from_start_and_length(0, 5+5),  // Computed!
    Domain1D::from_start_and_length(-5, 10)
);
assert(d1 == d2);  // Might fail due to rounding
```

**✓ Best practice:** Understand floating-point rounding when comparing:

```cpp
// Compare with tolerance if computed:
bool approx_equal = (d1.X_Domain().Length() - d2.X_Domain().Length()) < 1e-10;
```

### ✓ Best Practice: Extract Axes Before Mesh Construction

```cpp
// GOOD:
Domain2D domain(Domain1D(0, 10), Domain1D(-5, 5));
Domain1D x = domain.X_Domain();  // Snapshot
Domain1D y = domain.Y_Domain();  // Snapshot
Mesh2D mesh(x, y, 100, 50);     // Mesh from snapshots

// Now domain can change without affecting mesh
domain.Set_Domains(...);  // No impact on mesh
```

### ✓ Best Practice: Validate Domain1D Before Composing

```cpp
try {
    Domain1D x(user_x_start, user_x_end);    // Validate early
    Domain1D y(user_y_start, user_y_end);    // Validate early
    Domain2D domain(x, y);                    // Guaranteed valid
    // Proceed with mesh generation
} catch (const std::invalid_argument& e) {
    // Handle invalid input before creating anything else
}
```

### ✓ Best Practice: Use Meaningful Variable Names

```cpp
// CLEAR:
Domain1D channel_extent(0.0, 100.0);
Domain1D channel_height(-5.0, 5.0);
Domain2D channel(channel_extent, channel_height);

// CONFUSING:
Domain1D d1(0.0, 100.0);
Domain1D d2(-5.0, 5.0);
Domain2D d(d1, d2);
```

### ✓ Best Practice: Test with Boundary Points

```cpp
Domain2D domain(Domain1D(0, 10), Domain1D(-5, 5));

// Test all boundaries:
bool corner1 = domain.IsContain(0, -5);    // Min corner
bool corner2 = domain.IsContain(10, 5);    // Max corner
bool edge_x = domain.IsContain(5, -5);     // Min y edge
bool edge_y = domain.IsContain(0, 2);      // Min x edge
bool outside_just = domain.IsContain(10.1, 0);  // Just outside
```

---

## Summary

`Domain2D` is a **thin, composable wrapper** that:

- ✓ Represents a 2D axis-aligned rectangular domain
- ✓ Composes two independent `Domain1D` objects
- ✓ Delegates validation to `Domain1D`
- ✓ Returns independent snapshots (not references)
- ✓ Provides single or dual-axis mutation
- ✓ Enables geometric independence (domain ≠ mesh)
- ✓ Maintains exact equality semantics

**Key design principle:** Domain2D is **lean and focused**. It doesn't try to validate, mesh, or compute geometry. It simply manages the composition of two orthogonal 1D intervals into a 2D rectangular region.

**Relationship to the ecosystem:**
- **Built on:** Domain1D (composition)
- **Used by:** Mesh2D, Solver2D, Domain3D
- **Independent of:** Mesh snapshots (by design)

---

## Comparison Table: Domain1D vs. Domain2D

| Aspect | Domain1D | Domain2D |
|--------|----------|----------|
| **Representation** | Closed interval `[x₀, x₁]` | Rectangular region `[x₀,x₁]×[y₀,y₁]` |
| **Members** | 2 doubles | 2 Domain1D objects |
| **Validation** | Extensive (3 checks) | None (delegated) |
| **Constructor** | Multiple (various overloads) | One (takes two Domain1D) |
| **Getters** | 3 (start, end, length) | 2 (x, y axes) |
| **Getters return** | Primitive (double) | Copies (Domain1D) |
| **Setters** | 3 (bounds, start, end, length) | 3 (domains, x, y) |
| **Membership test** | `IsContain(x)` (1D point) | `IsContain(x, y)` (2D point) |
| **Equality** | Exact endpoint comparison | Exact axis comparison |
| **Exception safety** | Strong (validate before update) | None (never throws) |
| **Used by** | Domain2D, Domain3D, Mesh1D | Domain3D, Mesh2D |

