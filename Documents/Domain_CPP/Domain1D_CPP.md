# Domain1D: One-Dimensional Computational Domain

> **C++ implementation References**
>   - `Domain1D Class` — [domain1d.hpp](/include/cfd/geometry/domain/domain1d.hpp) · [domain1d.cpp](/src/geometry/domain/domain1d.cpp)

## Overview

`Domain1D` represents a one-dimensional computational domain as a closed coordinate interval `[x₀, x₁]` where `x₀ < x₁`. This class serves as the geometric foundation for one-dimensional CFD simulations and as the building block for higher-dimensional domains (`Domain2D` and `Domain3D`).

**Files:**
- Header: `include/cfd/geometry/domain/domain1d.hpp`
- Implementation: `src/geometry/domain/domain1d.cpp`

**Namespace:** `cfd::geometry`

---

## Physical and Mathematical Foundation

### What is a Computational Domain?

In computational fluid dynamics, the **domain** defines the spatial region where the governing equations (Navier-Stokes, heat equation, etc.) are solved. Before discretizing the region into a mesh, we must first specify its geometric extent.

For one-dimensional problems, the domain is simply a line segment:

$$
\Omega = [x_0, x_1], \quad x_0 < x_1
$$

This interval represents:
- **Physical space**: The actual geometric region (e.g., a pipe of length L, a rod from 0 to 10 meters)
- **Coordinate space**: The range of the independent variable in your PDE

### Why Closed Intervals?

The domain uses **closed intervals** `[x₀, x₁]` (not open `(x₀, x₁)`) because:

1. **Boundary conditions**: Many physical problems require specifying values or fluxes at the endpoints
2. **Finite-volume discretization**: Cell faces at boundaries need to know they're on `∂Ω`
3. **Geometric completeness**: The domain includes its entire boundary

### Domain vs. Mesh

**Critical distinction:**
- **Domain** = continuous geometric region (this class)
- **Mesh** = discrete subdivision into finite volumes or elements

The domain does **not** specify:
- Number of cells
- Cell sizes
- Mesh topology
- Boundary conditions

It only defines the geometric extent.

---

## Class Design

### Private Members

```cpp
private:
    double start_coord_;
    double end_coord_;
```

**Design rationale:**

1. **Two endpoints, not start + length**: 
   - Endpoints are **authoritative**
   - Length is **derived** as `end_coord_ - start_coord_`
   - Avoids storing redundant data that could become inconsistent

2. **Why `double`?**
   - Standard for scientific computing
   - IEEE 754 binary64 has well-defined decimal round-trip guarantees (see below)
   - Compatible with most CFD solvers and libraries

3. **Why private?**
   - **Invariant enforcement**: All public setters validate before modifying
   - **Encapsulation**: Prevents external code from creating invalid states
   - **Future-proofing**: Internal representation can change without breaking API

### Public Interface

The class provides three categories of operations:

1. **Construction**: Multiple ways to create a domain
2. **Inspection**: Query bounds and test membership
3. **Mutation**: Update bounds with validation

---

## Construction Strategies

### Constructor 1: Default Start with Length

```cpp
explicit Domain1D(double domain_length);
```

**Use case:** Simple domains starting at origin

```cpp
Domain1D domain(10.0);  // Creates [0, 10]
```

**Implementation:**
```cpp
Domain1D::Domain1D(double domain_length)
    : Domain1D(0.0, domain_length) {}
```

Delegates to the two-argument constructor. The `explicit` keyword prevents accidental implicit conversions:

```cpp
void foo(Domain1D d);
foo(5.0);  // ERROR: would need explicit Domain1D(5.0)
```

### Constructor 2: Arbitrary Endpoints

```cpp
Domain1D(double start_coord, double end_coord);
```

**Use case:** Domain not starting at zero

```cpp
Domain1D domain(-5.0, 5.0);    // Creates [-5, 5]
Domain1D domain(100.0, 150.0); // Creates [100, 150]
```

**Implementation:**
```cpp
Domain1D::Domain1D(double start_coord, double end_coord)
    : start_coord_(start_coord), end_coord_(end_coord) {
    Validate_Bounds(start_coord_, end_coord_);
}
```

**Why validate after initialization?**
- Member initializer list runs **before** constructor body
- We initialize first, then validate
- If validation fails, the partially-constructed object is never returned (exception is thrown)
- This is safe because no external code sees the invalid state

### Static Factory: Start + Length

```cpp
[[nodiscard]] static Domain1D from_start_and_length(double start_coord, double domain_length);
```

**Use case:** Specify domain by start point and extent

```cpp
auto domain = Domain1D::from_start_and_length(100.0, 50.0);
// Creates [100, 150] exactly
```

**Why a static factory instead of a constructor?**

1. **Semantic clarity**: The name explicitly documents the construction method
2. **Avoids overload ambiguity**: 
   ```cpp
   Domain1D(double, double)  // Which is start+end or start+length?
   ```
3. **Signals floating-point concerns**: The name suggests computation is involved

**Implementation:**
```cpp
Domain1D Domain1D::from_start_and_length(double start_coord, double domain_length) {
    Validate_Length(domain_length);
    return Domain1D(start_coord, start_coord + domain_length);
}
```

**Critical implementation detail:**
```cpp
start_coord + domain_length  // This is a floating-point operation!
```

The floating-point examples assume IEEE 754 binary64 (`double`) and round-to-nearest, ties-to-even. If the exact result of an operation on the stored inputs is representable, rounding leaves it unchanged. The factory validates the floating-point sum as the candidate endpoint.

**The `[[nodiscard]]` attribute:**
```cpp
[[nodiscard]] static Domain1D from_start_and_length(...);
```

Compiler warning if you ignore the return value:
```cpp
Domain1D::from_start_and_length(0.0, 10.0);  // WARNING: result unused
```

This prevents accidental misuse thinking it modifies something.

---

## Floating-Point Arithmetic Considerations

### Why Endpoints Are Authoritative

Consider this sequence:

```cpp
(void)Domain1D::from_start_and_length(1e16, 1.0);  // Throws std::invalid_argument
```

**What happens?**

1. The exact sum `1e16 + 1.0` is halfway between `1e16` and the next representable value, `1e16 + 2.0`.
2. Ties-to-even rounds the computed end back to `1e16`, so the candidate endpoints are equal.
3. Validation throws before construction succeeds. There is no domain on which to call `Length()`.

**This is why validation checks:**
```cpp
if (end_coord <= start_coord) {
    throw std::invalid_argument(...);
}
```

**This is why the docs say:**
> "Finite precision (machine epsilon) can make the represented length differ from the request, especially at large coordinate magnitudes."

### Represented Length vs. Requested Length

```cpp
[[nodiscard]] constexpr double Length() const noexcept { 
    return end_coord_ - start_coord_; 
}
```

**Key principle:** 
- We **store** endpoints
- We **compute** length on demand
- Length is not cached

**Why?**

If we stored length separately:
```cpp
// BAD DESIGN (not what we do):
double start_coord_;
double length_;        // Redundant!
double end_coord_;     // Computed as start + length?
```

Problems:
- Three numbers must stay consistent
- Setters become complex
- Numerical drift possible

**Our design:**
- Two authoritative endpoints
- Length is `fl(end - start)` where `fl` means "floating-point result"

### Machine Epsilon and Practical Limits

For `double` (IEEE 754 binary64):
- `std::numeric_limits<double>::epsilon()` is the gap from `1.0` to the next representable `double` greater than `1.0`: 2⁻⁵² (about `2.22e-16`). The gap between adjacent values varies with coordinate magnitude.
- `digits10` is 15: within the normal range, a decimal input with up to 15 significant digits can round-trip through `double` back to the same decimal digits.
- `max_digits10` is 17: 17 significant decimal digits suffice to round-trip a finite `double` through text back to the same value.

Neither guarantee measures the accuracy of a computation.

**Practical implication:**

If `start_coord = 1e10` and you request `length = 1e-6`:

```cpp
auto d = Domain1D::from_start_and_length(1e10, 1e-6);
// End_Coord() is std::nextafter(1e10, std::numeric_limits<double>::infinity()).
// Length() is 1.9073486328125e-6.
```

Multiplying the start by machine epsilon only estimates the local spacing (about `2.22e-6`). With `start = 1e10`, `std::nextafter(start, std::numeric_limits<double>::infinity()) - start` gives the actual upward gap of `1.9073486328125e-6`. Under round-to-nearest, half the actual gap (`9.5367431640625e-7`) is the rounding boundary: below it the start is closer, above it the next value is closer for a sum between the two, and at the midpoint ties go to the even value. The increment `1e-6` rounds the end up to the next value. The increment `5e-7` rounds the end back to the start.

These calculations explain the rounding. `Domain1D` validates the computed endpoint without calculating the gap or its midpoint.

**Validation catches the collapse:**
```cpp
if (end_coord <= start_coord) {
    throw std::invalid_argument(...);
}
```

`std::isfinite(0.0)` is true. The separate extent check rejects a non-finite difference, such as overflow from subtracting widely separated finite endpoints.

---

## Validation Logic

### Internal Validation Functions

The implementation file contains two internal validators in an anonymous namespace:

```cpp
namespace {

void Validate_Bounds(double start_coord, double end_coord) {
    // Three checks...
}

void Validate_Length(double domain_length) {
    // One check...
}

} // anonymous namespace
```

**Why anonymous namespace?**
- These functions are **internal implementation details**
- Not exposed in the header
- Internal linkage (not visible outside this translation unit)
- Prevents name conflicts with other code

### Validate_Bounds: Three Invariants

```cpp
void Validate_Bounds(double start_coord, double end_coord) {
    if (!std::isfinite(start_coord) || !std::isfinite(end_coord)) {
        throw std::invalid_argument(...);
    }
    if (end_coord <= start_coord) {
        throw std::invalid_argument(...);
    }
    if (!std::isfinite(end_coord - start_coord)) {
        throw std::invalid_argument(...);
    }
}
```

#### Check 1: Finite Endpoints

```cpp
if (!std::isfinite(start_coord) || !std::isfinite(end_coord))
```

**Rejects:**
- `NaN` (Not a Number)
- `+∞` and `-∞`

**Why?**
- Infinite domains are not physically meaningful in CFD
- NaN would poison all subsequent computations
- Mesh construction requires finite bounds

#### Check 2: Strictly Increasing

```cpp
if (end_coord <= start_coord)
```

**Rejects:**
- Reversed bounds: `[5, 2]`
- Collapsed intervals: `[3, 3]`

**Why not `<` instead of `<=`?**

We need **strict inequality** because:
- Zero-length domains are meaningless for mesh generation
- Collapsed intervals can arise from floating-point rounding errors
- Cell sizes would be zero (division by zero in mesh construction)

#### Check 3: Finite Extent

```cpp
if (!std::isfinite(end_coord - start_coord))
```

**When could this fail if both endpoints are finite?**

Consider:
```cpp
double start = -1e308;
double end   = +1e308;
double length = end - start;  // Could overflow to +∞
```

Near the limits of `double` range (±1.8e308), differences can overflow.

**Why check this separately?**

It's possible (though rare) for both endpoints to be finite but their difference to overflow. This check ensures the **represented extent** is also finite.

### Validate_Length: Positive and Finite

```cpp
void Validate_Length(double domain_length) {
    if (!std::isfinite(domain_length) || domain_length <= 0.0) {
        throw std::invalid_argument(...);
    }
}
```

**Single check combines two conditions:**

1. **Finite**: Rejects `NaN`, `±∞`
2. **Positive**: Rejects zero and negative lengths

**Why `<= 0.0` instead of two separate checks?**
- More concise
- Both conditions are semantically related (invalid length)
- Same error message makes sense for both

---

## Diagnostic Formatting

### Format_Coordinate Helper

```cpp
std::string Format_Coordinate(double coord_value) {
    std::ostringstream output;
    output.imbue(std::locale::classic());
    output << std::setprecision(std::numeric_limits<double>::max_digits10) 
           << coord_value;
    return output.str();
}
```

**Purpose:** Generate precise error messages that preserve distinguishable finite `double` values.

#### Line-by-line breakdown:

```cpp
output.imbue(std::locale::classic());
```
- Uses C locale (`.` for decimal point, no thousands separators)
- **Why?** Ensures consistent formatting regardless of user's system locale
- Prevents errors like `1,5` (German) vs `1.5` (English)

```cpp
output << std::setprecision(std::numeric_limits<double>::max_digits10)
```
- `max_digits10` for `double` is typically 17
- **Why?** Ensures we can distinguish between distinct finite `double` values
- If we used default precision (6), many different doubles would format identically

**Example:**
```cpp
double a = 1.0;  // 1.0000000000000001 rounds to this same value
double b = 1.0000000000000002;

// Default stream format and precision (6):
// Both print as "1" - indistinguishable!

// max_digits10 (17):
// a prints as "1"
// b prints as "1.0000000000000002"
```

**Used in error messages:**
```cpp
"Domain1D bounds must be finite: start=" + Format_Coordinate(start_coord) +
", end=" + Format_Coordinate(end_coord)
```

This helps users debug exactly what values caused the error.

---

## Inspection Methods

### Getters

```cpp
[[nodiscard]] constexpr double Start_Coord() const noexcept;
[[nodiscard]] constexpr double End_Coord() const noexcept;
[[nodiscard]] constexpr double Length() const noexcept;
```

**Four keywords/attributes to understand:**

#### 1. `[[nodiscard]]`
```cpp
[[nodiscard]] constexpr double Start_Coord() const noexcept;
```

Compiler warns if you ignore the return value:
```cpp
domain.Start_Coord();  // WARNING: ignoring return value
```

Useful because these are pure queries - ignoring them is likely a mistake.

#### 2. `constexpr`
```cpp
constexpr double Start_Coord() const noexcept { return start_coord_; }
```

**Meaning:** This function **can** be evaluated at compile time if given a `constexpr` domain.

**Why?**
- Enables compile-time computations
- No runtime overhead
- Just returns a member - trivially `constexpr`

**Note:** The constructors that take coordinates or a length are not declared `constexpr`.

#### 3. `const`
```cpp
double Start_Coord() const noexcept;
```

**Meaning:** This method does not modify the object.

**Why important?**
- Can be called on `const Domain1D&` parameters
- Documents immutability of the query
- Enables compiler optimizations

#### 4. `noexcept`
```cpp
double Start_Coord() const noexcept { return start_coord_; }
```

**Meaning:** This function **never throws exceptions**.

**Why?**
- Simple member access cannot fail
- Enables compiler optimizations (no need for exception handling overhead)
- Used in containers and algorithms that have strong exception guarantees

**All four together:**
```cpp
[[nodiscard]] constexpr double Start_Coord() const noexcept
```

Translation: "This is a pure query that returns a value you should use, can be computed at compile time, doesn't modify the object, and never throws."

### Length Computation

```cpp
[[nodiscard]] constexpr double Length() const noexcept { 
    return end_coord_ - start_coord_; 
}
```

**Key point:** Length is **computed**, not stored.

**Implications:**
- Always consistent with endpoints
- Reflects the **represented** extent (after floating-point rounding)
- May differ from originally requested length

**Example:**
```cpp
auto d = Domain1D::from_start_and_length(0.0, 10.0);
double len = d.Length();  // Exactly 10.0

auto d2 = Domain1D::from_start_and_length(1e16, 3.0);
double len2 = d2.Length();  // 4.0 after endpoint rounding
```

---

## Membership Testing

```cpp
[[nodiscard]] bool IsContain(double coordinate) const noexcept {
    return coordinate >= start_coord_ && coordinate <= end_coord_;
}
```

### Closed-Interval Semantics

**Mathematical definition:** `x ∈ [x₀, x₁]` ⟺ `x₀ ≤ x ≤ x₁`

**Implementation uses `>=` and `<=`**, which means:
- Both endpoints are **included**
- This is a **closed interval** `[x₀, x₁]`

### NaN and Infinity Handling

**What happens for special values?**

```cpp
domain.IsContain(std::numeric_limits<double>::quiet_NaN());  // false (unordered)
domain.IsContain(std::numeric_limits<double>::infinity());   // false (∞ > end_coord_)
domain.IsContain(-std::numeric_limits<double>::infinity());  // false (-∞ < start_coord_)
```

**Why is this correct?**

IEEE 754 comparison rules:
- `NaN >= x` is always `false`
- `NaN <= x` is always `false`
- Therefore, the `&&` conjunction is `false`

**Physical interpretation:**
- Non-finite coordinates are not part of any physical domain
- NaN represents undefined/invalid computation
- Infinities are not in any bounded region

### No Geometric Tolerance

```cpp
return coordinate >= start_coord_ && coordinate <= end_coord_;
```

**Note:** This is **exact comparison**.

**No tolerance** like:
```cpp
// NOT IMPLEMENTED (deliberately):
return coordinate >= (start_coord_ - tolerance) && 
       coordinate <= (end_coord_ + tolerance);
```

**Why no tolerance?**

1. **Domain defines exact geometry**: The mesh will discretize this exact region
2. **Tolerance is context-dependent**: What tolerance? 1e-10? 1e-6? Depends on problem scale
3. **Separation of concerns**: Geometric tolerance belongs in mesh generation or boundary condition application, not domain definition
4. **Deterministic behavior**: No magic numbers

**What this method does NOT do:**
- **Does not** assign points to mesh cells
- **Does not** handle boundary conditions  
- **Does not** compute distance to boundary

It's a pure geometric query: "Is this coordinate in the interval?"

---

## Mutation Operations

### Philosophy: Validate Before Commit

All mutation methods follow the same pattern:

1. Validate the **new** state
2. If valid, update members
3. If invalid, throw exception and **leave object unchanged**

This ensures the domain is **always in a valid state**.

### Set_Bounds: Atomic Two-Endpoint Update

```cpp
void Domain1D::Set_Bounds(double start_coord, double end_coord) {
    Validate_Bounds(start_coord, end_coord);
    start_coord_ = start_coord;
    end_coord_ = end_coord;
}
```

**Order matters:**
1. Validate **first** (may throw)
2. Update **second** (only if validation passed)

**Strong exception guarantee:** If validation throws, the object is **unchanged**.

**Why validate before assignment?**

Consider the alternative:
```cpp
// BAD DESIGN (not what we do):
start_coord_ = start_coord;  // Update first
end_coord_ = end_coord;
Validate_Bounds(start_coord_, end_coord_);  // Validate second
```

If validation fails, we've already modified the object to an invalid state!

### Set_Start_Coord and set_End_Coord: Single-Endpoint Updates

```cpp
void Domain1D::Set_Start_Coord(double start_coord) { 
    Set_Bounds(start_coord, end_coord_); 
}

void Domain1D::set_End_Coord(double end_coord) { 
    Set_Bounds(start_coord_, end_coord); 
}
```

**Implementation strategy:** Delegate to `Set_Bounds`.

**Why?**
- **Code reuse**: Validation logic in one place
- **Consistency**: Both endpoints validated together
- **Prevents inconsistency**: Can't update one endpoint to create an invalid interval

**Example:**
```cpp
Domain1D d(0.0, 10.0);  // [0, 10]
d.Set_Start_Coord(15.0);  // Throws! Would create [15, 10] (reversed)
// d is still [0, 10] (unchanged)
```

### Set_Length: Length-Based Mutation

```cpp
void Domain1D::Set_Length(double domain_length) {
    Validate_Length(domain_length);
    Set_Bounds(start_coord_, start_coord_ + domain_length);
}
```

**Behavior:**
- **Preserves** `start_coord_`
- **Computes** new `end_coord_` as `start + length`
- **Validates** the computed endpoint

**Two-stage validation:**
1. `Validate_Length`: Checks length is finite and positive
2. `Set_Bounds`: Checks the computed endpoint creates a valid interval

**Why two validations?**

The length might be valid, but the computed endpoint might not be:
```cpp
Domain1D d(1e308, 1.5e308);
d.Set_Length(1e308);  // Throws: computed end is infinite
```

`Validate_Length(1e308)` passes (finite and positive). `Set_Bounds` rejects the non-finite endpoint and leaves the original bounds unchanged.

**Floating-point rounding applies:**
```cpp
Domain1D d(0.0, 10.0);
d.Set_Length(5.0);
// d is now [0, 5]

// But:
Domain1D d2(1e16, 1e16 + 2.0);
d2.Set_Length(5.0);  // Succeeds: end rounds to 1e16 + 4.0
// d2.Length() is 4.0.
d2.Set_Length(0.5);  // Throws: end rounds back to the start
```

---

## Equality Comparison

```cpp
friend bool operator==(const Domain1D& a, const Domain1D& b) noexcept {
    return a.start_coord_ == b.start_coord_ && a.end_coord_ == b.end_coord_;
}

friend bool operator!=(const Domain1D& a, const Domain1D& b) noexcept {
    return !(a == b);
}
```

### Friend Functions

```cpp
friend bool operator==(const Domain1D& a, const Domain1D& b) noexcept;
```

**What is `friend`?**
- Grants non-member function access to private members
- Allows natural syntax: `d1 == d2` (not `d1.operator==(d2)`)

**Why friend instead of member?**

As a member:
```cpp
// Member version (not what we do):
bool operator==(const Domain1D& other) const {
    return start_coord_ == other.start_coord_ && ...;
}
// Called as: d1.operator==(d2) or d1 == d2
// Asymmetric: d1 is *this, d2 is parameter
```

As a friend:
```cpp
// Friend version (what we do):
friend bool operator==(const Domain1D& a, const Domain1D& b) noexcept {
    return a.start_coord_ == b.start_coord_ && ...;
}
// Called as: d1 == d2
// Symmetric: both are parameters
```

**Benefits:**
- More symmetric
- Enables implicit conversions on both sides (not applicable here, but good practice)
- Clearer semantics: comparison is between two independent objects

### Exact Floating-Point Comparison

```cpp
return a.start_coord_ == b.start_coord_ && a.end_coord_ == b.end_coord_;
```

**This is EXACT comparison**, not:
```cpp
// NOT IMPLEMENTED (deliberately):
return std::abs(a.start_coord_ - b.start_coord_) < tolerance && ...;
```

**Why exact comparison?**

1. **Value-type semantics**: Two domains are equal if they represent the **exact same interval**
2. **Used in tests and config**: Testing infrastructure needs to verify exact values
3. **Tolerance is context-dependent**: What tolerance? Depends on problem scale
4. **Deterministic**: No surprises from tolerance choices

**Implications:**
```cpp
Domain1D d1(0.0, 10.0);
Domain1D d2(0.0, 10.0);
assert(d1 == d2);  // True: exact same endpoints

Domain1D d3 = Domain1D::from_start_and_length(0.0, 10.0);
Domain1D d4 = Domain1D::from_start_and_length(0.0, 10.0);
assert(d3 == d4);  // True: floating-point rounding is deterministic

Domain1D d5(0.0, 10.0);
Domain1D d6(0.0, 10.0 + 1e-15);
assert(d5 != d6);  // True: endpoints differ (even if by a tiny amount)
```

**Documentation note:**
```cpp
// Equality for tests and configuration comparisons (exact float compare).
```

This explicitly warns users about the exact-comparison semantics.

### Why noexcept?

```cpp
friend bool operator==(const Domain1D& a, const Domain1D& b) noexcept;
```

**Comparisons never throw:**
- Just comparing two doubles
- No validation, no allocation, no I/O
- Enables use in `noexcept` containers and algorithms

---

## Usage Examples

### Basic Construction

```cpp
#include "cfd/geometry/domain/domain1d.hpp"

using cfd::geometry::Domain1D;

// 1. Simple domain from origin
Domain1D pipe(5.0);  // [0, 5]

// 2. Arbitrary endpoints
Domain1D channel(-2.0, 3.0);  // [-2, 3]

// 3. Start + length
auto rod = Domain1D::from_start_and_length(10.0, 20.0);  // [10, 30]
```

### Querying Domain Properties

```cpp
Domain1D domain(-5.0, 5.0);

double x0 = domain.Start_Coord();  // -5.0
double x1 = domain.End_Coord();    // 5.0
double L  = domain.Length();       // 10.0
```

### Membership Testing

```cpp
Domain1D domain(0.0, 10.0);

bool in1 = domain.IsContain(5.0);    // true (inside)
bool in2 = domain.IsContain(0.0);    // true (on boundary)
bool in3 = domain.IsContain(10.0);   // true (on boundary)
bool in4 = domain.IsContain(-1.0);   // false (outside)
bool in5 = domain.IsContain(11.0);   // false (outside)
bool in6 = domain.IsContain(std::numeric_limits<double>::quiet_NaN());  // false (non-finite)
```

### Updating Domain Bounds

```cpp
Domain1D domain(0.0, 10.0);  // [0, 10]

// Update both endpoints
domain.Set_Bounds(-5.0, 15.0);  // Now [-5, 15]

// Update just the start
domain.Set_Start_Coord(-10.0);  // Now [-10, 15]

// Update just the end
domain.set_End_Coord(20.0);     // Now [-10, 20]

// Update by length (preserving start)
domain.Set_Length(50.0);        // Now [-10, 40]
```

### Error Handling

```cpp
try {
    Domain1D bad1(10.0, 5.0);  // Throws: reversed bounds
} catch (const std::invalid_argument& e) {
    // Handle error
}

try {
    Domain1D bad2(0.0, NAN);   // Throws: non-finite endpoint
} catch (const std::invalid_argument& e) {
    // Handle error
}

try {
    auto bad3 = Domain1D::from_start_and_length(0.0, -5.0);  // Throws: negative length
} catch (const std::invalid_argument& e) {
    // Handle error
}

Domain1D domain(0.0, 10.0);
try {
    domain.Set_Start_Coord(15.0);  // Throws: would reverse bounds
} catch (const std::invalid_argument& e) {
    // domain is UNCHANGED (still [0, 10])
}
```

### Using with Higher-Dimensional Domains

```cpp
#include "cfd/geometry/domain/domain2d.hpp"

using cfd::geometry::Domain1D;
using cfd::geometry::Domain2D;

// 2D rectangular domain [0,10] × [-5,5]
Domain1D x_domain(0.0, 10.0);
Domain1D y_domain(-5.0, 5.0);
Domain2D rect(x_domain, y_domain);

// Extract axis domains
Domain1D x = rect.X_Domain();  // Returns copy of x_domain
Domain1D y = rect.Y_Domain();  // Returns copy of y_domain
```

---

## Design Rationale and Key Decisions

### 1. Why Store Endpoints, Not Start + Length?

**Decision:** Store `(start_coord_, end_coord_)` instead of `(start_coord_, length_)`.

**Rationale:**
- **Endpoints are fundamental**: The interval is `[x₀, x₁]`, not "start + length"
- **Avoid redundancy**: Storing three numbers (start, end, length) requires maintaining invariants
- **Floating-point consistency**: Length is derived from endpoints, not cached
- **Mesh generation needs endpoints**: Most algorithms use `x₀` and `x₁` directly

### 2. Why Validation in Constructors?

**Decision:** All constructors validate and throw on invalid input.

**Rationale:**
- **Class invariant**: A `Domain1D` object is **always valid**
- **No need to check validity**: Users can trust any `Domain1D` instance
- **Early failure**: Better to fail at construction than during mesh generation
- **Clear error messages**: Validation provides actionable diagnostics

**Alternative considered:** 
```cpp
// NOT IMPLEMENTED:
bool IsValid() const;  // User must check after construction
```

**Rejected because:**
- Users might forget to check
- Opens possibility of invalid domains propagating through code
- Error handling becomes distributed and inconsistent

### 3. Why Named Factory for Start + Length?

**Decision:** `from_start_and_length` is a static factory, not a constructor.

**Rationale:**
- **Avoids overload ambiguity**: 
  ```cpp
  Domain1D(double, double)  // Could mean (start, end) or (start, length)
  ```
- **Signals computation**: The name hints at floating-point rounding
- **Self-documenting**: Clear what each argument means
- **Follows C++ Core Guidelines**: Prefer named constructors for clarity

### 4. Why Not Cache Length?

**Decision:** Compute `Length()` on demand, don't store it.

**Rationale:**
- **Endpoints are authoritative**: Only one source of truth
- **Avoids inconsistency**: Can't have length disagree with `end - start`
- **Minimal state**: Smaller object (2 doubles vs. 3)
- **Trivial computation**: Subtraction is fast, no need to cache

### 5. Why Strong Exception Guarantee?

**Decision:** Failed mutations leave the object unchanged.

**Rationale:**
- **Safety**: Prevents invalid states
- **Predictability**: After `catch`, object is still usable
- **Atomic semantics**: Update succeeds completely or not at all
- **Defensive programming**: Protects against partial updates

### 6. Why Exact Equality Comparison?

**Decision:** `operator==` uses exact floating-point comparison.

**Rationale:**
- **Value semantics**: Domains are value types, not fuzzy regions
- **Testability**: Unit tests need exact comparison
- **Deterministic**: No tolerance magic numbers
- **User-controlled tolerance**: Users can implement fuzzy comparison if needed

### 7. Why Anonymous Namespace for Validation?

**Decision:** Validation functions are in anonymous namespace in `.cpp` file.

**Rationale:**
- **Internal implementation**: Not part of public API
- **Internal linkage**: Not visible outside translation unit
- **Name hygiene**: Avoids polluting global namespace
- **Encapsulation**: Header remains clean and focused

### 8. Why Coordinate-Agnostic?

**Decision:** No assumptions about coordinate system (Cartesian, cylindrical, etc.).

**Rationale:**
- **Generality**: Works for any 1D coordinate
- **Separation of concerns**: Coordinate system is a mesh or solver concern
- **Reusability**: Same class for x, y, z, r, θ, etc.
- **Future-proofing**: Can add coordinate-system-aware functionality later

**Documentation states:**
> "Coordinate-agnostic one-dimensional domain"

### 9. Why No Geometric Operations?

**Decision:** Domain does not compute area, subdivisions, etc.

**Rationale:**
- **Single responsibility**: Domain defines extent, not discretization
- **Mesh's responsibility**: Subdivision belongs in mesh classes
- **Avoids complexity**: Domain remains simple and focused
- **Clearer boundaries**: Separation between geometry and discretization

### 10. Why Double, Not Template?

**Decision:** Use `double`, not `template<typename T>`.

**Rationale:**
- **Standard for CFD**: Scientific computing uses doubles
- **Complexity vs. benefit**: Templates add complexity for rare use cases
- **Validation logic**: Finite checks assume floating-point
- **Pragmatic**: Can template later if needed (YAGNI principle)

---

## Relationship to Other Components

### Domain1D is used by:

1. **Domain2D**: Composed of two `Domain1D` objects (x and y axes)
2. **Domain3D**: Composed of three `Domain1D` objects (x, y, z axes)
3. **FvMesh1D**: Takes a `Domain1D` to define the meshing region
4. **Solver configurations**: Specifies the problem's spatial extent

### Domain1D does NOT:

- Create meshes
- Store boundary conditions
- Perform discretization
- Solve equations
- Handle time-dependent domains

**This is intentional.** Each class has a focused responsibility.

---

## Common Pitfalls and Best Practices

### ✗ Pitfall: Ignoring Floating-Point Rounding

```cpp
(void)Domain1D::from_start_and_length(1e16, 1.0);
// Throws std::invalid_argument: the rounded end equals the start.
```

**✓ Best practice:** Be aware of coordinate magnitude vs. length scale.

### ✗ Pitfall: Assuming Length is Exact

```cpp
auto d = Domain1D::from_start_and_length(1.0, 0.3);
assert(d.Length() == 0.3);  // Fails: Length() is 0.30000000000000004
```

**✓ Best practice:** Use tolerance when comparing floating-point values.

### ✗ Pitfall: Modifying After Mesh Construction

```cpp
#include "cfd/mesh/mesh1d/fv_mesh1d.hpp"

Domain1D domain(0.0, 10.0);
cfd::mesh::FvMesh1D mesh(domain, 100);  // Mesh captures [0, 10]
domain.Set_Length(20.0);   // Does NOT update mesh!
```

**✓ Best practice:** Construct new mesh if domain changes.

### ✗ Pitfall: Exact Equality for Computed Domains

```cpp
auto d1 = Domain1D::from_start_and_length(0.0, 0.3);
auto d2 = Domain1D::from_start_and_length(0.0, 0.1 + 0.2);
assert(d1 == d2);  // Fails: the represented endpoints differ
```

**✓ Best practice:** Understand when exact equality is appropriate.

### ✓ Best Practice: Validate Early

```cpp
// Good: Fail fast at domain construction
try {
    Domain1D domain(user_start, user_end);
    // Proceed with valid domain
} catch (const std::invalid_argument& e) {
    // Handle invalid input before creating mesh
}
```

### ✓ Best Practice: Use Named Factory for Clarity

```cpp
// Clear intent:
auto domain = Domain1D::from_start_and_length(100.0, 50.0);

// Less clear:
Domain1D domain(100.0, 150.0);  // Is 150 the end or the length?
```

---

## Summary

`Domain1D` is a **simple, robust, and focused** class that:

- ✓ Represents a one-dimensional closed interval with strict validation
- ✓ Handles floating-point arithmetic carefully and transparently
- ✓ Provides clear construction, inspection, and mutation interfaces
- ✓ Maintains class invariants through defensive validation
- ✓ Serves as the building block for higher-dimensional domains
- ✓ Separates geometric extent from mesh discretization

**Key takeaways:**
- Endpoints are authoritative, length is derived
- Validation ensures domains are always valid
- Floating-point rounding is acknowledged and handled
- Strong exception guarantees protect against invalid states
- Simple design with clear responsibilities

For theoretical background and physical interpretation, see the Theory Guide section on Computational Domain.
