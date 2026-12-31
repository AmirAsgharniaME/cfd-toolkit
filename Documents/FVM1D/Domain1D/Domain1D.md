# Domain1D: One-Dimensional Computational Domain

> **C++ implementation References**
>   - `Domain1D Class` — [domain1d.hpp](../../../include/cfd/geometry/domain/domain1d.hpp) · [domain1d.cpp](../../../src/geometry/domain/domain1d.cpp)

`Domain1D` represents a closed one-dimensional coordinate interval for the geometry and mesh stack. Its represented endpoints and their difference are finite, with $x_{\mathrm{s}} < x_{\mathrm{e}}$.

The domain supplies the interval; [Grading_Type.md](../Mesh1D/Grading_Type.md) names a resolution distribution; [Grading1D.md](../Mesh1D/Grading1D.md) produces face coordinates; and [Mesh1D.md](../Mesh1D/Mesh1D.md) adds control-volume geometry, orientation and topology.

## How to Read This Document

The class is described in three layers. Each layer answers a different question; the implementation map connects public operations to shared physical and mathematical ideas.

| Layer | Question it answers | Section |
|---|---|---|
| **1. Physics** | What physical object does this class stand for, and why does that object have this shape? | [Section 1](#1-physics-the-region-where-the-equations-are-solved) |
| **2. Mathematics** | What set, invariants and arithmetic describe that object? | [Section 2](#2-mathematics-the-closed-interval-and-its-arithmetic) |
| **3. C++** | How is that description realised in code, and why is each detail there? | [Section 3](#3-c-implementation-physics-and-mathematics-in-code) |

If you are reading the code and meet an unfamiliar function or rule, start at the **map in [Section 3.2](#32-implementation-map)**, which links every C++ element to the physical and mathematical paragraph that justifies it. Shared notation is in the [symbol registry](../../CFD_Symbol_Registry.md).

---

# 1. Physics: The Region Where the Equations Are Solved

## 1.1 What a computational domain is

In computational fluid dynamics, governing equations describe quantities such as velocity and temperature over a spatial region. That region is the **domain**. Its boundary separates the region from its surroundings; boundary conditions specify how the model behaves there, for example a wall temperature or an inlet velocity.

The domain is therefore the answer to the first question of any simulation: *where does the physics take place?* It comes before the mesh, because the region exists as a continuous object whether or not it is ever discretised.

## 1.2 In one dimension the region is a segment

For a one-dimensional model, the extent is represented by a line segment. Its two ends identify the two boundaries of the modelled region.

Examples that occur in practice:

- heat conduction along a rod ten metres long;
- the axial coordinate of a pipe or duct, from inlet to outlet;
- the normal coordinate across a slab;
- a radial or angular coordinate, if the model is one-dimensional in that variable.

The coordinate need not be Cartesian: an axial, radial or angular coordinate can describe the segment. Choosing the coordinate and its unit belongs to the model ([Section 2.1](#21-the-set)).

## 1.3 The interval is closed

This representation includes both endpoints. That is a modelling convention: other mathematical formulations can describe an open interior and impose conditions on its boundary. In a finite-volume subdivision, physical boundary faces lie at the two ends; the boundary treatment specifies what happens there.

The representation requires the end to follow the start and a nonzero extent. A collapsed segment has no interior to subdivide into positive-width control volumes, while reversed bounds do not describe the chosen ordered interval. These are requirements of this representation, not universal laws of physics.

## 1.4 A domain is not a mesh

These are distinct objects:

| Domain | Mesh |
|---|---|
| The continuous region where the equations hold | A subdivision of that region into finitely many cells |
| Answers *where* | Answers *how finely* |
| Geometric extent | Cell count, widths, faces and connectivity |
| Exists before any discretisation | Constructed from the domain |
| Says nothing about cell count or widths | Describes the subdivision of a given extent |

A single domain can be meshed many ways (uniform, graded toward a wall, graded at both ends), and the domain is unchanged by that choice. Rectangular and cuboidal regions can be described as products of independent intervals.

## 1.5 What the domain deliberately does not describe

- **No boundary conditions** — only the boundary locations, not the data placed on them.
- **No discretisation** — no cell count, no spacing, no topology.
- **No material properties, no time, no units** — those belong to the problem setup.
- **No coordinate system** — see [Section 2.1](#21-the-set).

The mathematics must specify the endpoints, boundary, interior, extent and admissible changes before a mesh or boundary treatment is chosen.

---

# 2. Mathematics: The Closed Interval and Its Arithmetic

## 2.1 The set

The [registered domain notation](../../CFD_Symbol_Registry.md#domain-and-boundary) identifies the closed interval and its boundary and interior:

$$
\Omega=[x_{\mathrm{s}},x_{\mathrm{e}}],\qquad \partial\Omega=\{x_{\mathrm{s}},x_{\mathrm{e}}\},\qquad \operatorname{int}\Omega=(x_{\mathrm{s}},x_{\mathrm{e}}).
$$

The endpoints are included in the domain but excluded from its interior. A coordinate belongs to the domain exactly when it is at least the start and at most the end. The chosen coordinate can measure axial distance, radius, or angle; its units are chosen by the model and apply to both endpoints and their difference. The independent 1D coordinate is denoted by $x$.

## 2.2 Admissible states and length

The registered represented length is $L=x_{\mathrm{e}}-x_{\mathrm{s}}$, the endpoint difference. In exact arithmetic it measures the interval; in the implementation the subtraction is performed in `double` arithmetic. It is derived from the stored endpoints, not a separate input held in the state. A requested length $L_{req}$ is an input to some transformations and can differ from the represented length after rounding.

| Condition | Requirement | Origin and consequence |
|---|---|---|
| V1 | Both endpoints are finite. | The representation excludes non-finite locations. |
| V2 | $x_{\mathrm{s}}<x_{\mathrm{e}}$. | This ordered, nondegenerate representation has a nonempty interior. |
| V3 | The computed endpoint difference is finite. | Finite machine values can have a difference outside the representable range. |
| V4 | A requested length is finite and strictly positive. | A length-based operation also requires its rounded candidate endpoints to satisfy V1–V3. |

V1–V3 are implementation admissibility conditions, not physical laws. Exact finite real endpoints have a finite real difference, but for binary64, endpoints near minus and plus the largest finite value can produce an infinite floating-point difference. Adjacent representable endpoints or a positive subnormal difference can be accepted; this does not establish that a mesh can represent its faces and centres. Mesh construction checks its own geometry.

## 2.3 Transformations and comparisons

Construction can take both endpoints directly, use zero as the start and a supplied value as the end, or compute the end by adding a requested length to the supplied start. A bounds update replaces both endpoints; a single-endpoint update retains the other; a length update retains the start and adds the request to it. Each candidate pair must satisfy V1–V3, and the latter two length-based operations also require V4. These operations are partial: invalid candidates are rejected. In the implementation, rejected updates preserve the old pair.

Containment includes both endpoints and uses exact comparisons without a tolerance. Two valid intervals are equal exactly when their respective start endpoints and their respective end endpoints compare equal; inequality is the negation. This relation does not treat nearby values as equal. A tolerance can be useful in an application, but its choice changes the comparison and depends on that application.

## 2.4 Finite precision and worked case

An addition of a positive requested length can round back to the start, advance to a nearby representable value, or overflow. Subsequent subtraction produces the represented length; it need not reproduce the request. For IEEE-754 binary64 with round-to-nearest, ties-to-even, the spacing immediately above $10^{16}$ is 2. A request of 3 gives a sum halfway between the values 2 and 4 above the start; ties-to-even selects the latter. The end is therefore 10000000000000004 and the represented length is 4. A request of 1 is halfway between the start and its successor and rounds back to the start, so V2 rejects it. These results depend on the format and rounding mode, neither of which C++ universally fixes. The same case is traced in the [standalone program](#318-standalone-usage).

Likewise, finite endpoints approximately minus and plus $10^{308}$ have a difference outside binary64's finite range. The class checks the result rather than assuming that finite inputs imply a finite computed extent. These limitations are numerical, not additional physical boundaries.

---

# 3. C++ Implementation: Physics and Mathematics in Code

## 3.1 Sources and representation

The [header](../../../include/cfd/geometry/domain/domain1d.hpp) declares `cfd::geometry::Domain1D` and defines its small queries and comparisons inline. The [source](../../../src/geometry/domain/domain1d.cpp) defines construction, updates, and validation helpers in an anonymous namespace. The [focused check](../../../tests/test_geometry/test_domain/test_domain1d/test_domain1d.cpp) exercises the contracts, including rounding and rejected updates.

The following source excerpt is from the header; it shows the entire private data section:

```cpp
private:
    double start_coord_;
    double end_coord_;
```

These owned `double` values are the authoritative endpoints; `Length()` computes their difference on demand. No references to caller data are retained. A constructed object has passed V1–V3. Copies and moves are implicitly supplied by C++, rather than explicitly declared public callables in this header. The mesh takes its own bounds snapshot as stated in the header; changing the domain does not update an existing mesh.

## 3.2 Implementation map

Each row links a physical idea, its mathematical basis and the individual implementation contract. Internal helpers have their own row.

| C++ element | Physical role | Mathematical basis | Implementation responsibility |
|---|---|---|---|
| `Domain1D(double)` | [segment](#12-in-one-dimension-the-region-is-a-segment) | [transformations](#23-transformations-and-comparisons) | [origin constructor](#34-origin-constructor) |
| `Domain1D(double, double)` | [segment](#12-in-one-dimension-the-region-is-a-segment) | [admissibility](#22-admissible-states-and-length) | [bounds constructor](#35-bounds-constructor) |
| `From_Start_And_Length` | [segment](#12-in-one-dimension-the-region-is-a-segment) | [rounded length](#24-finite-precision-and-worked-case) | [factory](#36-factory) |
| `Start_Coord` | [boundary](#13-the-interval-is-closed) | [set](#21-the-set) | [start query](#37-start-query) |
| `End_Coord` | [boundary](#13-the-interval-is-closed) | [set](#21-the-set) | [end query](#38-end-query) |
| `Length` | [extent](#12-in-one-dimension-the-region-is-a-segment) | [length](#22-admissible-states-and-length) | [length query](#39-length-query) |
| `IsContain` | [closed region](#13-the-interval-is-closed) | [containment](#23-transformations-and-comparisons) | [membership query](#310-membership-query) |
| `Set_Bounds` | [segment](#12-in-one-dimension-the-region-is-a-segment) | [transformation](#23-transformations-and-comparisons) | [bounds update](#311-bounds-update) |
| `Set_Start_Coord` | [boundary](#13-the-interval-is-closed) | [transformation](#23-transformations-and-comparisons) | [start update](#312-start-update) |
| `Set_End_Coord` | [boundary](#13-the-interval-is-closed) | [transformation](#23-transformations-and-comparisons) | [end update](#313-end-update) |
| `Set_Length` | [extent](#12-in-one-dimension-the-region-is-a-segment) | [rounded length](#24-finite-precision-and-worked-case) | [length update](#314-length-update) |
| `operator==` | [same region](#13-the-interval-is-closed) | [equality](#23-transformations-and-comparisons) | [equality operator](#315-equality-operator) |
| `operator!=` | [same region](#13-the-interval-is-closed) | [inequality](#23-transformations-and-comparisons) | [inequality operator](#316-inequality-operator) |
| `Validate_Bounds` (internal) | [representation constraints](#13-the-interval-is-closed) | [V1–V3](#22-admissible-states-and-length) | [bounds validation](#33-validation-and-diagnostics) |
| `Validate_Length` (internal) | [representation constraints](#13-the-interval-is-closed) | [V4](#22-admissible-states-and-length) | [request validation](#33-validation-and-diagnostics) |
| `Format_Coordinate` (internal) | [segment endpoints](#12-in-one-dimension-the-region-is-a-segment) | [finite precision](#24-finite-precision-and-worked-case) | [diagnostic formatting](#33-validation-and-diagnostics) |

## 3.3 Validation and diagnostics

`Validate_Bounds` checks V1, V2, then V3, stopping at the first failure. `Validate_Length` checks V4 before a length-based factory or setter computes the end. The one-argument constructor instead delegates directly to the bounds constructor. The helpers are internal to the source translation unit. They throw `std::invalid_argument` for invalid inputs, with the following literal prefixes and inserted values:

| Failure | Literal message prefix | Inserted values |
|---|---|---|
| V1 | `Domain1D bounds must be finite: start=` | start, then `, end=` and end |
| V2 | `Domain1D bounds must be strictly increasing: start=` | start, then `, end=` and end |
| V3 | `Domain1D interval length must be finite: start=` | start, then `, end=` and end |
| V4 | `Domain1D length must be finite and > 0: length=` | requested length |

`Format_Coordinate` streams values using the classic locale and `std::numeric_limits<double>::max_digits10` precision. This supports recovery of finite values from decimal text under suitable conversion conditions; formatting does not improve calculation accuracy. Stream or allocation failures may propagate independently of validation. In a constructor the members are initialized before the body checks them, but a throwing constructor produces no completed object. Updates validate before assignment, so even a failure while forming a diagnostic leaves the prior endpoints unchanged.

All declaration and definition blocks in the following contracts are excerpts from the linked header and source, respectively; class-member indentation is removed for display. In inline definitions the header declaration is also the complete definition. Parameters representing coordinates or lengths use the caller's chosen coordinate units.

## 3.4 Origin constructor

**Purpose:** Construct the [segment](#23-transformations-and-comparisons) beginning at zero.

Header declaration and source definition:

```cpp
explicit Domain1D(double domain_length);

Domain1D::Domain1D(double domain_length)
    : Domain1D(0.0, domain_length) {}
```

**Inputs and preconditions:** `domain_length` is the proposed end; the pair `(0.0, domain_length)` must meet V1–V3, which are checked.

**Result and effects:** Constructs that pair; no return value. **Failure behaviour:** Invalid bounds throw `std::invalid_argument` as described in [validation](#33-validation-and-diagnostics); no object is constructed.

**Implementation walkthrough:** Delegation invokes the bounds constructor, which validates the pair. `explicit` prevents implicit conversion from a single `double` to a domain.

## 3.5 Bounds constructor

**Purpose:** Construct the interval from its [endpoints](#21-the-set).

Header declaration and source definition:

```cpp
Domain1D(double start_coord, double end_coord);

Domain1D::Domain1D(double start_coord, double end_coord)
    : start_coord_(start_coord), end_coord_(end_coord) {
    Validate_Bounds(start_coord_, end_coord_);
}
```

**Inputs and preconditions:** `start_coord` and `end_coord` are checked against V1–V3. **Result and effects:** Stores the supplied pair; no return value. **Failure behaviour:** Invalid pairs throw `std::invalid_argument` with the [corresponding diagnostic](#33-validation-and-diagnostics); no object is constructed.

**Implementation walkthrough:** The initializer list copies the values into members before the body calls `Validate_Bounds`. An exception prevents completion of construction.

## 3.6 Factory

**Purpose:** Construct from a start and a [requested length](#23-transformations-and-comparisons).

Header declaration and source definition:

```cpp
[[nodiscard]] static Domain1D From_Start_And_Length(double start_coord, double domain_length);

Domain1D Domain1D::From_Start_And_Length(double start_coord, double domain_length) {
    Validate_Length(domain_length);
    // Store the rounded endpoint; validate overflow/collapse and derive length
    // from those authoritative bounds rather than caching the requested length.
    return Domain1D(start_coord, start_coord + domain_length);
}
```

**Inputs and preconditions:** `start_coord` is the start; `domain_length` is the request. V4 and then V1–V3 for the computed pair are checked. **Result and effects:** Returns a new domain with the supplied start and rounded sum as end. **Failure behaviour:** Invalid length or candidate bounds throw `std::invalid_argument` with the [matching diagnostic](#33-validation-and-diagnostics); no domain is returned.

**Implementation walkthrough:** The static function needs no existing object. It checks the request, computes the candidate sum, then invokes the bounds constructor. Overflow or rounding to the start can invalidate a positive request. `[[nodiscard]]` requests a diagnostic if the result is discarded; it does not change the computation.

## 3.7 Start query

**Purpose:** Return the [start endpoint](#21-the-set).

Header declaration and inline definition:

```cpp
[[nodiscard]] constexpr double Start_Coord() const noexcept { return start_coord_; }
```

**Inputs and preconditions:** No arguments; called on a valid object. **Result and effects:** Returns the stored start by value without mutation. **Failure behaviour:** No input rejection; `noexcept` promises no exception. **Implementation walkthrough:** The inline body reads the member. `const` permits calls on a const domain; `constexpr` allows constant evaluation when otherwise possible, and `[[nodiscard]]` requests a diagnostic for an ignored result.

## 3.8 End query

**Purpose:** Return the [end endpoint](#21-the-set).

Header declaration and inline definition:

```cpp
[[nodiscard]] constexpr double End_Coord() const noexcept { return end_coord_; }
```

**Inputs and preconditions:** No arguments; called on a valid object. **Result and effects:** Returns the stored end by value without mutation. **Failure behaviour:** No input rejection; `noexcept` promises no exception. **Implementation walkthrough:** The body reads the member; `const`, `constexpr`, and `[[nodiscard]]` have the same roles as in the [start query](#37-start-query).

## 3.9 Length query

**Purpose:** Return the [represented endpoint difference](#22-admissible-states-and-length).

Header declaration and inline definition:

```cpp
[[nodiscard]] constexpr double Length() const noexcept { return end_coord_ - start_coord_; }
```

**Inputs and preconditions:** No arguments; called on a valid object. **Result and effects:** Returns the computed `double` difference without mutation. **Failure behaviour:** No input rejection; `noexcept` promises no exception. **Implementation walkthrough:** Subtraction is performed on each call; no requested length is stored. The qualifiers have the same roles as in the [start query](#37-start-query).

## 3.10 Membership query

**Purpose:** Test [closed containment](#23-transformations-and-comparisons).

Header declaration and inline definition:

```cpp
[[nodiscard]] bool IsContain(double coordinate) const noexcept {
    return coordinate >= start_coord_ && coordinate <= end_coord_;
}
```

**Inputs and preconditions:** `coordinate` is the value to test; no finite-value precondition is checked. **Result and effects:** Returns true only if both comparisons pass; no mutation. Endpoints pass, while NaN and infinities fail for finite bounds. **Failure behaviour:** No rejection or exception; `noexcept` applies. **Implementation walkthrough:** `&&` combines inclusive comparisons, short-circuiting the second when the first fails. No tolerance or mesh cell lookup is involved.

## 3.11 Bounds update

**Purpose:** Replace [both endpoints](#23-transformations-and-comparisons).

Header declaration and source definition:

```cpp
void Set_Bounds(double start_coord, double end_coord);

void Domain1D::Set_Bounds(double start_coord, double end_coord) {
    Validate_Bounds(start_coord, end_coord);
    start_coord_ = start_coord;
    end_coord_ = end_coord;
}
```

**Inputs and preconditions:** `start_coord` and `end_coord` are checked as a pair against V1–V3. **Result and effects:** Returns `void` and stores both values on success. **Failure behaviour:** Invalid pairs throw `std::invalid_argument` with the [matching diagnostic](#33-validation-and-diagnostics); the original pair remains unchanged.

**Implementation walkthrough:** Validation precedes either assignment. The built-in `double` assignments then commit both values without throwing.

## 3.12 Start update

**Purpose:** Replace the start while retaining the end ([transformations](#23-transformations-and-comparisons)).

Header declaration and source definition:

```cpp
void Set_Start_Coord(double start_coord);

void Domain1D::Set_Start_Coord(double start_coord) { Set_Bounds(start_coord, end_coord_); }
```

**Inputs and preconditions:** `start_coord` and the current end must satisfy V1–V3; the delegated call checks them. **Result and effects:** Returns `void`; stores the new start and retains the end. **Failure behaviour:** Invalid candidate throws `std::invalid_argument` with the [bounds diagnostic](#33-validation-and-diagnostics); both endpoints remain unchanged. **Implementation walkthrough:** The method passes the proposed start and stored end to `Set_Bounds`, which validates before committing.

## 3.13 End update

**Purpose:** Replace the end while retaining the start ([transformations](#23-transformations-and-comparisons)).

Header declaration and source definition:

```cpp
void Set_End_Coord(double end_coord);

void Domain1D::Set_End_Coord(double end_coord) { Set_Bounds(start_coord_, end_coord); }
```

**Inputs and preconditions:** `end_coord` and the current start must satisfy V1–V3; the delegated call checks them. **Result and effects:** Returns `void`; stores the new end and retains the start. **Failure behaviour:** Invalid candidate throws `std::invalid_argument` with the [bounds diagnostic](#33-validation-and-diagnostics); both endpoints remain unchanged. **Implementation walkthrough:** The method passes the stored start and proposed end to `Set_Bounds`, which validates before committing.

## 3.14 Length update

**Purpose:** Replace the end using a [requested length](#23-transformations-and-comparisons), keeping the start.

Header declaration and source definition:

```cpp
void Set_Length(double domain_length);

void Domain1D::Set_Length(double domain_length) {
    Validate_Length(domain_length);
    // Set_Bounds validates the rounded endpoint before committing either bound.
    Set_Bounds(start_coord_, start_coord_ + domain_length);
}
```

**Inputs and preconditions:** `domain_length` must pass V4; the computed candidate must pass V1–V3. Both are checked. **Result and effects:** Returns `void`; preserves the start and stores the computed end. **Failure behaviour:** Invalid request or candidate throws `std::invalid_argument` with the [matching diagnostic](#33-validation-and-diagnostics); both original endpoints remain unchanged.

**Implementation walkthrough:** First validate the request, then add it to the current start, then delegate candidate validation and commit to `Set_Bounds`. A finite positive request can still overflow or collapse in the addition, as in the [worked case](#24-finite-precision-and-worked-case).

## 3.15 Equality operator

**Purpose:** Compare [endpoint pairs](#23-transformations-and-comparisons) exactly.

Header declaration and inline definition:

```cpp
friend bool operator==(const Domain1D& a, const Domain1D& b) noexcept {
    return a.start_coord_ == b.start_coord_ && a.end_coord_ == b.end_coord_;
}
```

**Inputs and preconditions:** `a` and `b` refer to valid domains and are borrowed for the call. **Result and effects:** Returns true when both corresponding endpoint comparisons succeed; neither object changes. Signed zeros compare equal. **Failure behaviour:** No input rejection; `noexcept` promises no exception. **Implementation walkthrough:** This non-member friend can read private members; `const` references avoid copying and prevent mutation, and `&&` short-circuits. No tolerance is applied.

## 3.16 Inequality operator

**Purpose:** Test the negation of [endpoint equality](#23-transformations-and-comparisons).

Header declaration and inline definition:

```cpp
friend bool operator!=(const Domain1D& a, const Domain1D& b) noexcept {
    return !(a == b);
}
```

**Inputs and preconditions:** `a` and `b` refer to valid domains and are borrowed for the call. **Result and effects:** Returns false precisely when equality returns true; no mutation. **Failure behaviour:** No input rejection; `noexcept` promises no exception. **Implementation walkthrough:** The friend delegates to `operator==` and negates its boolean result, so both comparisons use the same exact relation.

## 3.17 Pitfalls and caller responsibilities

- A requested length can be rounded or rejected even when positive. Inspect the returned endpoints and represented length when the distinction matters; the [worked case](#24-finite-precision-and-worked-case) states its platform assumptions.
- Exact domain equality does not compare values within a tolerance. If a calculation needs approximate comparison, the caller must choose a suitable tolerance and define what it means.
- Domain validity does not guarantee a usable mesh at every requested resolution. Mesh construction checks its own representability. A later domain update does not change a mesh already constructed from its bounds.

## 3.18 Standalone usage

This complete program uses the factory, successful mutation, containment, and a handled rejected mutation. The checks make state preservation observable. It also traces the [quantitative case](#24-finite-precision-and-worked-case) when the machine meets its stated binary64 and rounding assumptions. Compile with the project C++20 compiler, the repository `include` directory, and `src/geometry/domain/domain1d.cpp`. Expected output on that platform is `normal: -2 3 5`, `rejected: unchanged`, and `rounded: 10000000000000004 4`, each on its own line; exit status is zero.

```cpp
#include <cfd/geometry/domain/domain1d.hpp>
#include <iomanip>
#include <iostream>
#include <stdexcept>

int main() {
    using cfd::geometry::Domain1D;
    auto domain = Domain1D::From_Start_And_Length(-2.0, 5.0);
    domain.Set_End_Coord(3.0);
    if (!domain.IsContain(-2.0) || !domain.IsContain(3.0) || domain.Length() != 5.0)
        return 1;
    std::cout << "normal: " << domain.Start_Coord() << ' ' << domain.End_Coord()
              << ' ' << domain.Length() << '\n';
    const auto before = domain;
    try {
        domain.Set_Start_Coord(4.0);
        return 2;
    } catch (const std::invalid_argument&) {
        if (domain != before || domain.Start_Coord() != -2.0 || domain.End_Coord() != 3.0)
            return 3;
        std::cout << "rejected: unchanged\n";
    }
    const auto rounded = Domain1D::From_Start_And_Length(1e16, 3.0);
    std::cout << std::setprecision(17) << "rounded: " << rounded.End_Coord()
              << ' ' << rounded.Length() << '\n';
}
```

## Summary

A closed segment supplies the region for a one-dimensional model, independent of its mesh. Its finite ordered endpoints determine the represented length $L=x_{\mathrm{e}}-x_{\mathrm{s}}$. `Domain1D` stores those endpoints, validates construction and updates, and computes the difference on demand. A requested length can be changed by rounding; consumers must also establish that their mesh can represent the intended subdivision.
