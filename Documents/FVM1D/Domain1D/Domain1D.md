# Domain1D: One-Dimensional Computational Domain

> **C++ implementation References**
>   - `Domain1D Class` — [domain1d.hpp](../../../include/cfd/geometry/domain/domain1d.hpp) · [domain1d.cpp](../../../src/geometry/domain/domain1d.cpp)

`Domain1D` is the smallest geometric object in the toolkit: a closed one-dimensional coordinate interval `[x₀, x₁]` with `x₀ < x₁`. Everything else in the geometry and mesh stack is built from it. In the documented pipeline, the domain supplies the interval; [Grading_Type.md](../Mesh1D/Grading_Type.md) names how resolution is distributed over it; [Grading1D.md](../Mesh1D/Grading1D.md) converts that pattern into face coordinates; and [Mesh1D.md](../Mesh1D/Mesh1D.md) adds control-volume geometry, orientation and topology.

## How to Read This Document

The class is described in three layers. Each layer answers a different question, and every public function of the class appears in all three.

| Layer | Question it answers | Section |
|---|---|---|
| **1. Physics** | What physical object does this class stand for, and why does that object have this shape? | [Section 1](#1-physics-the-region-where-the-equations-are-solved) |
| **2. Mathematics** | What set, invariants and arithmetic describe that object? | [Section 2](#2-mathematics-the-closed-interval-and-its-arithmetic) |
| **3. C++** | How is that description realised in code, and why is each detail there? | [Section 3](#3-c-implementation-physics-and-mathematics-in-code) |

If you are reading the code and meet an unfamiliar function or rule, start at the **map in [Section 3.2](#32-map-every-c-element-and-the-paragraph-that-justifies-it)**, which links every C++ element to the physical and mathematical paragraph that justifies it. Shared notation is in the [symbol registry](../../CFD_Symbol_Registry.md).

---

# 1. Physics: The Region Where the Equations Are Solved

## 1.1 What a computational domain is

In computational fluid dynamics, the governing equations (Navier–Stokes, energy, species transport, and so on) are posed on a spatial region. That region is the **domain**, written `Ω`. Its boundary, written `∂Ω`, is where boundary conditions are imposed: an inlet velocity, a wall temperature, an outlet pressure, a symmetry condition. See [domain and boundary notation](../../CFD_Symbol_Registry.md#domain-and-boundary).

The domain is therefore the answer to the first question of any simulation: *where does the physics take place?* It comes before the mesh, because the region exists as a continuous object whether or not it is ever discretised.

## 1.2 In one dimension the region is a segment

For a one-dimensional model, `Ω` is a line segment:

$$
\Omega = [x_0, x_1], \qquad x_0 < x_1
$$

Examples that occur in practice:

- heat conduction in a rod extending from `x = 0` to `x = 10` m;
- the axial coordinate of a pipe or duct, from inlet to outlet;
- the normal coordinate of a boundary layer across a slab of thickness `L`;
- a radial or angular coordinate, if the model is one-dimensional in that variable.

The coordinate is not necessarily Cartesian. The class is deliberately **coordinate-agnostic** ([Section 2.9](#29-coordinate-systems-and-higher-dimensions)): it stores two numbers and never asks whether the axis is `x`, `y`, `z`, `r`, or `θ`. Choosing the axis, and giving the numbers a unit, is the caller's job.

## 1.3 The interval is closed

The domain includes its boundary:

$$
\Omega = [x_0, x_1] = (x_0, x_1) \cup \{x_0\} \cup \{x_1\}
$$

This is forced by the physics, not a stylistic choice:

1. **Boundary conditions live on the endpoints.** A wall at `x = 0` is a condition at `x = 0`; a condition cannot be applied to a point that is not part of the region.
2. **Finite-volume boundary faces lie on `∂Ω`.** The first and last cell faces of a mesh are subsets of the boundary; they belong to the domain.
3. **Geometric completeness.** `∂Ω` is part of the object being modelled — e.g. a rod of length 10 includes both ends.

Conversely, the domain must have a genuine interior. A degenerate segment `[3, 3]` has no interior, so there is no space in which a control volume of positive size could be placed; every cell would have zero width and the discretisation would divide by zero. A reversed pair `[5, 2]` is not a region at all. Both are why `x₀ < x₁` is strict.

Endpoints must also be finite numbers. `NaN` is not a location, and `±∞` is not a location inside any finite device; allowing either would poison every later computation (mesh spacing, cell centres, distances to boundaries).

## 1.4 A domain is not a mesh

These are two different physical objects and mixing them makes the code confusing:

| Domain (`Domain1D`) | Mesh (`FvMesh1D`) |
|---|---|
| The continuous region where the equations hold | A subdivision of that region into finitely many cells |
| Answers *where* | Answers *how finely* |
| Geometric extent: `[x₀, x₁]` | Cell count `N`, cell widths `Δx`, faces, connectivity |
| Exists before any discretisation | Constructed from the domain |
| Says nothing about `N` or `Δx` | Says nothing about the physical extent beyond the domain it is given |

A single domain can be meshed many ways (uniform, graded toward a wall, graded at both ends), and the domain is unchanged by that choice. In this toolkit the mesh *copies* the domain's bounds when it is built: later mutations of the domain neither update nor invalidate an existing mesh, so a changed domain requires a new mesh.

## 1.5 What the domain deliberately does not describe

- **No boundary conditions** — only the boundary locations, not the data placed on them.
- **No discretisation** — no cell count, no spacing, no topology.
- **No material properties, no time, no units** — those belong to the problem setup.
- **No coordinate system** — see [Section 2.9](#29-coordinate-systems-and-higher-dimensions).

This is by design: geometry is the shared foundation, and everything specific to a simulation stays in the solver or mesh layer.

---

# 2. Mathematics: The Closed Interval and Its Arithmetic

## 2.1 The set

The state of a `Domain1D` is the pair of real endpoints `(x₀, x₁)`; see [domain and boundary notation](../../CFD_Symbol_Registry.md#domain-and-boundary). The object it denotes is the closed interval

$$
\Omega = \{\, x \in \mathbb{R} : x_0 \le x \le x_1 \,\}, \qquad x_0 < x_1
$$

with

$$
\partial\Omega = \{x_0, x_1\}, \qquad \operatorname{int}\Omega = (x_0, x_1), \qquad |\Omega| = x_1 - x_0
$$

`Ω` is compact and connected, with non-empty interior because `x₀ < x₁`. A point `x` is in the domain exactly when `x₀ ≤ x ≤ x₁`.

## 2.2 The three invariants

A pair `(x₀, x₁)` is a valid domain state only if three conditions hold. They are numbered here in the same order in which the code checks them ([Section 3.5](#35-validation)):

| | Condition | Mathematical content | What failure means physically |
|---|---|---|---|
| **V1** | `x₀, x₁` finite | endpoints are real numbers | `NaN`/`±∞` is not a location |
| **V2** | `x₀ < x₁` | interval is non-degenerate (`int Ω ≠ ∅`) | zero or negative extent: no region |
| **V3** | `x₁ − x₀` finite | the extent is a finite number | an extent that cannot be represented in the number system used |

Over the exact reals, V3 follows from V1: the difference of two finite reals is finite. In IEEE-754 binary64 arithmetic it does **not**: `−1e308` and `+1e308` are finite, but their exact difference `2e308` exceeds the largest representable double (`≈ 1.7977e308`) and rounds to `+∞` ([Section 3.5](#35-validation)). V3 is therefore a genuinely additional invariant arising from finite precision, not a redundant restatement of V1.

## 2.3 Length is derived, not stored

The length is a function of the endpoints,

$$
L = L(x_0, x_1) = x_1 - x_0
$$

It is not an independent state variable. Storing `(x₀, x₁)` is a minimal coordinate choice on the set of non-degenerate intervals: any two of `{x₀, x₁, L}` determine the third, so storing all three would require maintaining the relation `L = x₁ − x₀` as an extra invariant. Computing `L` from the endpoints satisfies that relation identically, at every moment.

Note the distinction between the **requested** length `L_req` that a caller supplies and the **represented** length that the stored endpoints actually span:

$$
L_{\mathrm{rep}} = x_1 - x_0.
$$

They can differ ([Section 2.5](#25-represented-length-versus-requested-length)), and the class always reports the represented one.

## 2.4 Construction: three maps, one of them rounded

The class offers three ways to build a state:

$$
\begin{aligned}
(0, L) &\longmapsto [0, L] \\
(x_0, x_1) &\longmapsto [x_0, x_1] \\
(x_0, L) &\longmapsto [x_0,\ \operatorname{fl}(x_0 + L)]
\end{aligned}
$$

The first two are exact copies of their inputs (subject to V1–V3). The third involves a **floating-point sum**, written `fl(a + b)`: the exact sum `a + b` rounded to the nearest representable binary64 value, ties to even. When the exact sum is representable in the format, `fl` leaves it unchanged.

The rounding radius is half the distance to the next representable number:

$$
\operatorname{fl}(x_0 + L) \in \left\{ \operatorname{prev}(x_0),\ x_0,\ \operatorname{next}(x_0) \right\}
$$

for `L > 0` small compared with `x₀`; which of the three results depends on where the exact sum `x₀ + L` falls relative to the midpoint between `x₀` and `next(x₀)`. Three outcomes matter:

1. `fl(x₀ + L) = x₀` — the increment is lost, the candidate interval collapses, V2 fails;
2. `fl(x₀ + L) = next(x₀)` — the interval survives, but with `L_rep` equal to the local gap, larger than requested;
3. `fl(x₀ + L)` larger still — when `L` spans several representable values, the rounded sum lands on the nearest one.

The constructors do **not** predict which case occurs; they form the candidate endpoint and validate it ([Section 2.2](#22-the-three-invariants)). This is why the pair is said to be authoritative: whatever `fl` produces is what is stored, and validation accepts or rejects that stored pair.

## 2.5 Represented length versus requested length

### Spacing of the binary64 number line

Near a magnitude `x`, the gap between adjacent doubles is

$$
\operatorname{gap}(x) = 2^{\,\lfloor \log_2 |x| \rfloor - 52}
$$

for a normal `x`; for `x ∈ [2^e, 2^{e+1})` this is `2^{e−52}`. The **unit in the last place** is this gap. The machine epsilon `ε = 2⁻⁵² ≈ 2.22e-16` is only the *relative* spacing near `1`; multiplying `x` by `ε` gives an **estimate** of the local gap, not its exact value:

| `x` | `x · ε` (estimate) | `gap(x)` (exact) |
|---|---|---|
| `1.0` | `2.22e-16` | `2.220446049250313e-16` |
| `1e10` | `2.22e-6` | `1.9073486328125e-6` |
| `1e16` | `2.22` | `2.0` |

The round-to-nearest boundary between `x` and `next(x)` is half the gap. An increment smaller than `gap(x)/2` is lost; one larger rounds up to `next(x)`; an increment exactly at the midpoint is decided by ties-to-even.

### Examples

The examples below assume IEEE-754 binary64 (`double`) with round-to-nearest, ties-to-even.

**Rounding loses the increment (V2 violation).** For `x₀ = 1e16` the gap is `2`, so `1e16 + 1` lies exactly on the midpoint between `1e16` and `1e16 + 2`. Ties-to-even keeps the even significand, which is `1e16`:

$$
\operatorname{fl}(x_0 + 1) = x_0.
$$

The construction is rejected.

**Rounding inflates the length.** For `x₀ = 1e10` the gap is `1.9073486328125e-6`, half of it is `9.5367431640625e-7`. A request `L_req = 1e-6` is above that midpoint, giving:

$$
x_1 = \operatorname{next}(10^{10}), \qquad L_{\mathrm{rep}} = 1.9073486328125\times 10^{-6}.
$$

The represented length is roughly twice the request. A request `L_req = 5e-7` is below the midpoint, so the sum rounds back to `x₀` and the construction is rejected.

**Rounding is deterministic, hence repeatable.** `1e16 + 3` lies halfway between `1e16 + 2` and `1e16 + 4`; the even significand is `1e16 + 4`, so `L_rep = 4.0` for a request of `3.0`. The same inputs reproduce the same result on every conforming platform, which is what makes exact equality ([Section 2.8](#28-equality)) meaningful.

**Overflow of the difference (V3 violation).** Both endpoints below are finite, but their difference exceeds the largest double and rounds to `+∞`:

$$
x_0 = -10^{308}, \qquad x_1 = +10^{308}, \qquad x_1 - x_0 = 2\times10^{308}.
$$

The state is rejected even though V1 and V2 hold. Likewise a computed endpoint itself can overflow and be rejected by V1:

$$
\operatorname{fl}(10^{308} + 10^{308}) = +\infty.
$$

Two further facts about the binary64 format are used by the diagnostics ([Section 3.5](#35-validation)):

- `digits10 = 15`: an input of up to 15 significant decimal digits round-trips through the format;
- `max_digits10 = 17`: 17 significant decimal digits are enough to recover a finite `double` exactly from its decimal text. Distinct doubles therefore have distinct 17-digit decimal representations.

Neither guarantee measures the **accuracy** of a computation; they only say that a stored value can be recovered from its printed form.

## 2.6 Membership and special values

Membership is the indicator of the closed interval:

$$
x \in \Omega \iff x_0 \le x \le x_1
$$

No tolerance `δ` is added, i.e. the class does not test `x₀ − δ ≤ x ≤ x₁ + δ`. Enlarging the interval would change the set itself, and the appropriate `δ` depends on the physical scale of the problem — a decision that belongs to the mesh or boundary-condition layer, not to the definition of the region.

Special values are handled by the comparison rules of IEEE-754, not by special-case code. `NaN` compares unordered with everything, so both `NaN >= x₀` and `NaN <= x₁` are false and the point is outside — consistent with `NaN` not being a real number. `−∞` fails the lower comparison and `+∞` fails the upper one. A bounded closed interval contains neither.

## 2.7 Mutation as partial maps, and the strong guarantee

The valid-state set is:

$$
S = \{(x_0, x_1) : V1 \land V2 \land V3\}.
$$

Each mutator is a **partial** map on `S`:

$$
\begin{aligned}
\operatorname{Set\_Bounds}(x_0', x_1') &: (x_0, x_1) \mapsto (x_0', x_1') \\
\operatorname{Set\_Start}(x_0') &: (x_0, x_1) \mapsto (x_0', x_1) \\
\operatorname{Set\_End}(x_1') &: (x_0, x_1) \mapsto (x_0, x_1') \\
\operatorname{Set\_Length}(L) &: (x_0, x_1) \mapsto (x_0, \operatorname{fl}(x_0 + L))
\end{aligned}
$$

Each map is defined only where the **resulting** pair satisfies V1–V3. Where it is undefined, the state is left untouched: after a failed update the object is still the previous valid domain. This is the mathematical content of the *strong exception guarantee* — an update happens completely or not at all, never partially.

The single-endpoint setters are restrictions of `Set_Bounds` to one changed coordinate; sharing that map is what prevents an update from moving one endpoint into a reversed configuration.

## 2.8 Equality

Two closed non-degenerate intervals are equal as sets exactly when their endpoints coincide:

$$
[a, b] = [c, d] \iff a = c \ \wedge\ b = d, \qquad (a<b,\ c<d)
$$

Hence equality of domains is componentwise equality of the stored pairs, with no tolerance. A tolerance would also not be a proper equality: `|a − c| < δ` is not transitive, so domains could be "equal" to each other in a chain without the ends being equal. Tests and configuration comparisons rely on the exact relation, which is well defined and reproducible ([Section 2.5](#25-represented-length-versus-requested-length)).

## 2.9 Coordinate systems and higher dimensions

The interval lives in a **coordinate variable**; the letter `x` in this document is only a name for it. Nothing in the definition distinguishes a Cartesian `x` from a radius `r` or an angle `θ`; the mathematics is the same interval of reals. Mapping a physical region to a coordinate interval is the caller's modelling choice.

In higher dimensions, a rectangular domain is a Cartesian product of intervals:

$$
\Omega_{2D} = I_x \times I_y, \qquad \Omega_{3D} = I_x \times I_y \times I_z
$$

so the one-dimensional interval is the building block: `Domain2D` and `Domain3D` are composed from `Domain1D` objects ([Section 3.12](#312-relationship-to-other-components)), and all of the invariants above apply to each factor independently.

---

# 3. C++ Implementation: Physics and Mathematics in Code

## 3.1 Files and namespace

| | |
|---|---|
| Header | `include/cfd/geometry/domain/domain1d.hpp` |
| Implementation | `src/geometry/domain/domain1d.cpp` |
| Namespace | `cfd::geometry` |

The header carries the class, its invariants as documentation, the inline queries (`Start_Coord`, `End_Coord`, `Length`, `IsContain`) and the comparison operators. The `.cpp` carries the constructors, the factory, the mutators, and the two validators. Validation runs only where state is created or changed, so it lives with the `.cpp`; queries cannot fail and stay in the header.

## 3.2 Map: every C++ element and the paragraph that justifies it

| C++ element | Physics ([Section 1](#1-physics-the-region-where-the-equations-are-solved)) | Mathematics ([Section 2](#2-mathematics-the-closed-interval-and-its-arithmetic)) | Implementation role |
|---|---|---|---|
| `start_coord_`, `end_coord_` | the two ends of the segment ([Section 1.2](#12-in-one-dimension-the-region-is-a-segment)–1.3) | the pair `(x₀, x₁)` ([Section 2.1](#21-the-set)) | private state; enforcing place of V1–V3 ([Section 3.3](#33-private-state-and-class-invariants)) |
| `Domain1D(double domain_length)` | segment beginning at the origin ([Section 1.2](#12-in-one-dimension-the-region-is-a-segment)) | `(0, L) ↦ [0, L]` ([Section 2.4](#24-construction-three-maps-one-of-them-rounded)) | delegates to the two-argument constructor |
| `Domain1D(double start, double end)` | segment given by its two ends | direct pair, V1–V3 checked ([Section 2.2](#22-the-three-invariants)) | initialise, then `Validate_Bounds` |
| `From_Start_And_Length(start, length)` | start of the region and its extent | `(x₀, L) ↦ [x₀, fl(x₀+L)]` ([Section 2.4](#24-construction-three-maps-one-of-them-rounded)–2.5) | `Validate_Length`, then the two-argument constructor |
| `Start_Coord()`, `End_Coord()` | the endpoints | `x₀`, `x₁` ([Section 2.1](#21-the-set)) | inline getters, `constexpr noexcept` |
| `Length()` | size of the region | `L = x₁ − x₀`, derived ([Section 2.3](#23-length-is-derived-not-stored)) | inline subtraction, no stored length |
| `IsContain(x)` | "is this point in the modelled region?" | `x ∈ [x₀, x₁]` ([Section 2.6](#26-membership-and-special-values)) | inline two-sided comparison |
| `Set_Bounds(x₀', x₁')` | relocate/resize the region | partial map on `S` ([Section 2.7](#27-mutation-as-partial-maps-and-the-strong-guarantee)) | validate, then commit both |
| `Set_Start_Coord(x₀')` | move one end | restriction of `Set_Bounds` ([Section 2.7](#27-mutation-as-partial-maps-and-the-strong-guarantee)) | delegates to `Set_Bounds` |
| `Set_End_Coord(x₁')` | move the other end | restriction of `Set_Bounds` ([Section 2.7](#27-mutation-as-partial-maps-and-the-strong-guarantee)) | delegates to `Set_Bounds` |
| `Set_Length(L)` | change the extent, keeping the start | `(x₀, x₁) ↦ (x₀, fl(x₀+L))` ([Section 2.7](#27-mutation-as-partial-maps-and-the-strong-guarantee)) | `Validate_Length`, then `Set_Bounds` |
| `operator==`, `operator!=` | "same region" | componentwise equality ([Section 2.8](#28-equality)) | friend, exact comparison |
| `Validate_Bounds` (internal) | rejects non-physical regions ([Section 1.3](#13-the-interval-is-closed)) | checks V1, V2, V3 in order ([Section 2.2](#22-the-three-invariants)) | anonymous-namespace helper, `.cpp` |
| `Validate_Length` (internal) | rejects non-physical extents | finite `L` and `L > 0` ([Section 2.2](#22-the-three-invariants)) | anonymous-namespace helper, `.cpp` |
| `Format_Coordinate` (internal) | — | round-trip decimal of a double ([Section 2.5](#25-represented-length-versus-requested-length)) | error-message helper, `.cpp` |

## 3.3 Private state and class invariants

```cpp
private:
    double start_coord_;
    double end_coord_;
```

The two members are exactly the pair `(x₀, x₁)` of [Section 2.1](#21-the-set). There is no length member: `Length()` is the derived quantity of [Section 2.3](#23-length-is-derived-not-stored), so the class cannot hold an endpoint and a length that disagree.

Three design points follow directly from the mathematics:

1. **Two endpoints, not start + length.** Minimal state; the relation `L = x₁ − x₀` holds by construction.
2. **`double`.** IEEE-754 binary64 is the working type of the rest of the toolkit, and the round-trip guarantees of [Section 2.5](#25-represented-length-versus-requested-length) are what the diagnostics rely on. A template would add complexity for a use case that does not arise; the validation rules assume a floating-point format.
3. **`private`.** Every path that changes the pair passes through a validating function, so V1–V3 are a **class invariant**: they hold at the end of every operation of the class, not only at construction. This is what lets callers treat any `Domain1D` object as a valid region without re-checking it.

## 3.4 Construction

### Default start with a length

```cpp
explicit Domain1D(double domain_length);
```

```cpp
Domain1D::Domain1D(double domain_length)
    : Domain1D(0.0, domain_length) {}
```

Creates `[0, L]` by delegating to the two-argument constructor. `explicit` prevents a bare number from silently becoming a domain:

```cpp
void foo(Domain1D d);
foo(5.0);  // error: no implicit conversion from double to Domain1D
```

### Arbitrary endpoints

```cpp
Domain1D(double start_coord, double end_coord);
```

```cpp
Domain1D::Domain1D(double start_coord, double end_coord)
    : start_coord_(start_coord), end_coord_(end_coord) {
    Validate_Bounds(start_coord_, end_coord_);
}
```

```cpp
Domain1D domain(-5.0, 5.0);     // [-5, 5]
Domain1D domain(100.0, 150.0);  // [100, 150]
```

The members are initialised from the arguments and then validated. Validation comes after initialisation because the member initialiser list runs before the constructor body; if `Validate_Bounds` throws, the constructor never completes and no object is returned, so no caller can observe the invalid state. The thrown `std::invalid_argument` is the rejection of V1, V2 or V3 ([Section 2.2](#22-the-three-invariants)).

### Static factory for start and length

```cpp
[[nodiscard]] static Domain1D From_Start_And_Length(double start_coord, double domain_length);
```

```cpp
Domain1D Domain1D::From_Start_And_Length(double start_coord, double domain_length) {
    Validate_Length(domain_length);
    // Store the rounded endpoint; validate overflow/collapse and derive length
    // from those authoritative bounds rather than caching the requested length.
    return Domain1D(start_coord, start_coord + domain_length);
}
```

This is the rounded map `(x₀, L) ↦ [x₀, fl(x₀+L)]` of [Section 2.4](#24-construction-three-maps-one-of-them-rounded). The sum `start_coord + domain_length` is evaluated first; the result is passed as the candidate endpoint to the two-argument constructor, which applies V1–V3. If the sum collapses to the start, `Validate_Bounds` rejects it; if it overflows, V1 rejects it.

`Validate_Length` is called first for a clearer diagnostic: a non-positive or non-finite request is reported as "length must be finite and > 0" before any endpoint arithmetic is attempted.

Why a factory and not a third constructor:

- A two-argument constructor cannot distinguish `(start, end)` from `(start, length)`; the named factory makes the second interpretation explicit at every call site.
- The name signals that a computation (`fl`) is involved and therefore that the represented length may differ from the request ([Section 2.5](#25-represented-length-versus-requested-length)).

`[[nodiscard]]` makes an ignored result a compiler warning:

```cpp
Domain1D::From_Start_And_Length(0.0, 10.0);  // warning: result unused
```

The result is the domain itself; discarding it means the call had no effect.

## 3.5 Validation

### Why an anonymous namespace

```cpp
namespace {

std::string Format_Coordinate(double coord_value);
void Validate_Bounds(double start_coord, double end_coord);
void Validate_Length(double domain_length);

} // anonymous namespace
```

The helpers are part of the implementation, not the interface: they are absent from the header and have internal linkage, so they cannot collide with names in other translation units. The public surface remains the class alone.

### `Validate_Bounds`: the three invariants

```cpp
void Validate_Bounds(double start_coord, double end_coord) {
    if (!std::isfinite(start_coord) || !std::isfinite(end_coord)) {
        throw std::invalid_argument(
            "Domain1D bounds must be finite: start=" + Format_Coordinate(start_coord) +
            ", end=" + Format_Coordinate(end_coord));
    }
    if (end_coord <= start_coord) {
        throw std::invalid_argument(
            "Domain1D bounds must be strictly increasing: start=" + Format_Coordinate(start_coord) +
            ", end=" + Format_Coordinate(end_coord));
    }
    if (!std::isfinite(end_coord - start_coord)) {
        throw std::invalid_argument(
            "Domain1D interval length must be finite: start=" + Format_Coordinate(start_coord) +
            ", end=" + Format_Coordinate(end_coord));
    }
}
```

The checks are V1, V2 and V3 from [Section 2.2](#22-the-three-invariants), in that order:

| Check | Code | Rejects | Why it is there |
|---|---|---|---|
| V1 | `!std::isfinite(start) \|\| !std::isfinite(end)` | `NaN`, `±∞` | not a location ([Section 1.3](#13-the-interval-is-closed)) |
| V2 | `end <= start` | `[5, 2]`, `[3, 3]` | empty interior; zero-width cells ([Section 1.3](#13-the-interval-is-closed)) |
| V3 | `!std::isfinite(end − start)` | `[−1e308, 1e308]` | finite endpoints, unrepresentable extent ([Section 2.2](#22-the-three-invariants)) |

V2 uses `<=` rather than `<` because equality is exactly the degenerate case that must be rejected. V3 cannot be folded into V1: it is the case where both endpoints are finite but their difference is not ([Section 2.2](#22-the-three-invariants)).

### `Validate_Length`: finite and positive

```cpp
void Validate_Length(double domain_length) {
    if (!std::isfinite(domain_length) || domain_length <= 0.0) {
        throw std::invalid_argument(
            "Domain1D length must be finite and > 0: length=" + Format_Coordinate(domain_length));
    }
}
```

One test covers both bad cases: a length must be a finite, strictly positive real number for `[x₀, x₀+L]` to be a non-degenerate interval. A zero length would collapse the interval and a negative one would reverse it, so both are rejected here, before the sum.

### `Format_Coordinate`

```cpp
// Preserve distinguishable double values in validation diagnostics.
std::string Format_Coordinate(double coord_value) {
    std::ostringstream output;
    output.imbue(std::locale::classic());
    output << std::setprecision(std::numeric_limits<double>::max_digits10) << coord_value;
    return output.str();
}
```

- `std::locale::classic()` fixes the decimal point to `.` and removes thousands separators, so the message reads the same regardless of the user's locale (`1.5`, never `1,5`).
- `max_digits10` (= 17 for `double`, [Section 2.5](#25-represented-length-versus-requested-length)) is the smallest precision from which a finite `double` round-trips. With the default precision of 6, different doubles such as `1.0000000000000002` and `1.0` would print identically, and the diagnostic would hide the value that caused the failure.

The formatted values are appended to the exception messages quoted above, so a failed validation reports the exact coordinates it saw.

## 3.6 Inspection methods

```cpp
[[nodiscard]] constexpr double Start_Coord() const noexcept { return start_coord_; }
[[nodiscard]] constexpr double End_Coord() const noexcept { return end_coord_; }
[[nodiscard]] constexpr double Length() const noexcept { return end_coord_ - start_coord_; }
```

### The four qualifiers

| Qualifier | Meaning here |
|---|---|
| `[[nodiscard]]` | discarding the result is almost certainly a mistake, so the compiler warns (`domain.Start_Coord();`) |
| `constexpr` | the body is a constant expression if applied to an object usable in one: it is a single member read with no hidden work |
| `const` | does not modify the object; callable through a `const Domain1D&` |
| `noexcept` | cannot throw: it only reads a `double`, so no exception path exists |

A note on `constexpr`: neither constructor is `constexpr`, so no `Domain1D` object can be created inside a constant expression today. The specifier records that the query is a trivial read and keeps the door open; it does not currently provide a compile-time path through the public API.

## 3.7 Length

```cpp
[[nodiscard]] constexpr double Length() const noexcept {
    return end_coord_ - start_coord_;
}
```

This is [Section 2.3](#23-length-is-derived-not-stored) in one line: the length is recomputed from the authoritative endpoints on every call, never cached, so it always agrees with the stored pair and always reports the **represented** extent.

```cpp
auto d  = Domain1D::From_Start_And_Length(0.0, 10.0);
double len = d.Length();                    // 10.0

auto d2 = Domain1D::From_Start_And_Length(1e16, 3.0);
double len2 = d2.Length();                  // 4.0 (endpoint rounding, §2.5)
```

## 3.8 Membership testing

```cpp
[[nodiscard]] bool IsContain(double coordinate) const noexcept {
    return coordinate >= start_coord_ && coordinate <= end_coord_;
}
```

Two closed comparisons implement `x ∈ [x₀, x₁]` ([Section 2.6](#26-membership-and-special-values)): both endpoints are included. The IEEE-754 special cases need no extra code:

```cpp
Domain1D domain(0.0, 10.0);

domain.IsContain(5.0);    // true  (inside)
domain.IsContain(0.0);    // true  (on boundary)
domain.IsContain(10.0);   // true  (on boundary)
domain.IsContain(-1.0);   // false (outside)

domain.IsContain(std::numeric_limits<double>::quiet_NaN());  // false (unordered)
domain.IsContain(std::numeric_limits<double>::infinity());   // false
domain.IsContain(-std::numeric_limits<double>::infinity());  // false
```

`NaN` makes both comparisons false because `>=` and `<=` are unordered with `NaN`; `±∞` fail one comparison because the interval is bounded.

There is deliberately no tolerance: the predicate tests the set `Ω` exactly ([Section 2.6](#26-membership-and-special-values)). It does not assign a point to a cell, apply a boundary condition, or compute a distance — those are mesh and solver operations, and a tolerance would have to be chosen there, for the physical scale of that problem.

## 3.9 Mutation operations

The pattern in all four mutators is [Section 2.7](#27-mutation-as-partial-maps-and-the-strong-guarantee): **validate first, commit second**. If validation throws, no member has been written, and the object is unchanged.

### `Set_Bounds`

```cpp
void Domain1D::Set_Bounds(double start_coord, double end_coord) {
    Validate_Bounds(start_coord, end_coord);
    start_coord_ = start_coord;
    end_coord_ = end_coord;
}
```

The two assignments come after the validation for a reason: they cannot both be reached partially, so a rejected update never leaves one endpoint new and the other old. Writing first and validating later would expose exactly that invalid state.

### Single-endpoint updates

```cpp
void Domain1D::Set_Start_Coord(double start_coord) { Set_Bounds(start_coord, end_coord_); }
void Domain1D::Set_End_Coord(double end_coord) { Set_Bounds(start_coord_, end_coord); }
```

Both delegate to `Set_Bounds`, so the validation of [Section 3.5](#35-validation) applies to the pair that would result. This is what makes

```cpp
Domain1D d(0.0, 10.0);   // [0, 10]
d.Set_Start_Coord(15.0); // throws: would produce [15, 10]
```

leave `d` at `[0, 10]`: the reversal is detected before either member is written.

### `Set_Length`

```cpp
void Domain1D::Set_Length(double domain_length) {
    Validate_Length(domain_length);
    // Set_Bounds validates the rounded endpoint before committing either bound.
    Set_Bounds(start_coord_, start_coord_ + domain_length);
}
```

This is the map `(x₀, x₁) ↦ (x₀, fl(x₀+L))` of [Section 2.7](#27-mutation-as-partial-maps-and-the-strong-guarantee). The start is preserved, the end is computed with the same rounded sum as the factory ([Section 3.4](#34-construction)), and `Set_Bounds` checks the resulting pair. Two checks are needed because a valid length can still produce an invalid endpoint:

```cpp
Domain1D d(1e308, 1.5e308);
d.Set_Length(1e308);   // Validate_Length passes; the sum overflows; Set_Bounds throws (V1)
// d is still [1e308, 1.5e308]
```

Because endpoints remain authoritative, the stored length may differ from the request exactly as in [Section 2.5](#25-represented-length-versus-requested-length):

```cpp
Domain1D d(0.0, 10.0);
d.Set_Length(5.0);          // [0, 5]

Domain1D d2(1e16, 1e16 + 2.0);
d2.Set_Length(5.0);         // end rounds to 1e16 + 4.0; d2.Length() == 4.0
d2.Set_Length(0.5);         // throws: the sum rounds back to the start (V2)
```

## 3.10 Equality comparison

```cpp
friend bool operator==(const Domain1D& a, const Domain1D& b) noexcept {
    return a.start_coord_ == b.start_coord_ && a.end_coord_ == b.end_coord_;
}
friend bool operator!=(const Domain1D& a, const Domain1D& b) noexcept {
    return !(a == b);
}
```

This is the componentwise relation of [Section 2.8](#28-equality). `==` and `!=` are `friend`s rather than members so the operator is symmetric: both operands are ordinary parameters and `a == b` / `b == a` are the same test. The comparison is **exact** — no tolerance — which keeps the relation transitive and makes it usable in tests and configuration checks.

```cpp
Domain1D d1(0.0, 10.0), d2(0.0, 10.0), d3(0.0, 10.0 + 1e-15);
d1 == d2;   // true: identical endpoints
d1 == d3;   // false: endpoints differ, however slightly
```

`noexcept` holds because comparing two `double`s cannot throw, so the operators can be used in `noexcept` contexts.

## 3.11 Design decisions at a glance

| Decision | Alternative not taken | Why (see also) |
|---|---|---|
| Store `(x₀, x₁)` | store start + length, or all three | minimal state; `L = x₁ − x₀` holds identically ([Section 2.3](#23-length-is-derived-not-stored)) |
| Validate in every constructor | `IsValid()` checked by the caller afterwards | a `Domain1D` is always valid; failures surface at the point of error ([Section 2.2](#22-the-three-invariants)) |
| Named factory `From_Start_And_Length` | overloaded two-argument constructor | removes the `(start, end)`/`(start, length)` ambiguity; flags the rounding ([Section 2.4](#24-construction-three-maps-one-of-them-rounded)) |
| Compute `Length()` | cache the length | one source of truth; cannot drift from the endpoints ([Section 2.3](#23-length-is-derived-not-stored)) |
| Strong exception guarantee | allow partial updates | after a failed update the object is still a valid domain ([Section 2.7](#27-mutation-as-partial-maps-and-the-strong-guarantee)) |
| Exact equality | tolerance-based comparison | equality of closed intervals is componentwise; a tolerance is not transitive ([Section 2.8](#28-equality)) |
| Anonymous namespace for helpers | public validation API | helpers are implementation detail; internal linkage ([Section 3.1](#31-files-and-namespace)) |
| Coordinate-agnostic | a coordinate-system template/parameter | the interval is the same mathematics for `x`, `r`, `θ` ([Section 2.9](#29-coordinate-systems-and-higher-dimensions)) |
| No geometric operations | area, subdivision, distances in the domain | those belong to discretisation (`FvMesh1D`), not to the region ([Section 1.4](#14-a-domain-is-not-a-mesh)) |
| `double`, not a template | `template<typename T>` | binary64 is the toolkit's working type; the validation rules assume it ([Section 3.3](#33-private-state-and-class-invariants)) |

## 3.12 Relationship to other components

- **`Domain2D` / `Domain3D`**: built by composition from `Domain1D` axes, i.e. the Cartesian products of [Section 2.9](#29-coordinate-systems-and-higher-dimensions). Each axis carries its own invariant, so the product is valid iff all its factors are.
- **`FvMesh1D`**: takes a `Domain1D` as the region to discretise. The mesh copies the bounds when constructed; the header states that later domain mutation neither synchronises nor invalidates existing meshes, so the updated extent is used only by a newly constructed mesh.
- **Solver configurations**: use a domain to state the spatial extent of the problem.

`Domain1D` deliberately does **not**: create meshes, store boundary conditions, discretise, solve equations, or handle time-dependent domains. It hands the next stage only the closed interval and its derived length. The next document, [Grading_Type.md](../Mesh1D/Grading_Type.md), begins with the question of how that interval should be subdivided.

## 3.13 Common pitfalls and best practices

### Pitfall: assuming the requested length is the stored length

```cpp
(void)Domain1D::From_Start_And_Length(1e16, 1.0);
// throws std::invalid_argument: the sum rounds back to the start

auto d = Domain1D::From_Start_And_Length(1e10, 1e-6);
// d.Length() is 1.9073486328125e-6, not 1e-6
```

*Best practice:* compare the coordinate magnitude with the increment; keep the length well above `gap(start)/2`, and read the represented length from `Length()` when it matters ([Section 2.5](#25-represented-length-versus-requested-length)).

### Pitfall: asserting a computed length is exact

```cpp
auto d = Domain1D::From_Start_And_Length(1.0, 0.3);
assert(d.Length() == 0.3);   // fails: d.Length() == 0.30000000000000004
```

*Best practice:* use a tolerance when comparing computed floating-point quantities; use `==` only for identical stored endpoints ([Section 2.8](#28-equality)).

### Pitfall: expecting an existing mesh to follow the domain

```cpp
#include "cfd/mesh/mesh1d/fv_mesh1d.hpp"

Domain1D domain(0.0, 10.0);
cfd::mesh::FvMesh1D mesh(domain, 100);   // mesh takes a snapshot of [0, 10]
domain.Set_Length(20.0);                  // the mesh is unchanged
```

*Best practice:* construct a new mesh if the domain changes (see the header comment and [Section 1.4](#14-a-domain-is-not-a-mesh)).

### Pitfall: expecting `==` to tolerate rounding

```cpp
auto d1 = Domain1D::From_Start_And_Length(0.0, 0.3);
auto d2 = Domain1D::From_Start_And_Length(0.0, 0.1 + 0.2);
assert(d1 == d2);   // fails: the represented endpoints differ
```

*Best practice:* treat domain equality as exact endpoint equality ([Section 2.8](#28-equality)).

### Best practice: fail fast at construction

```cpp
try {
    Domain1D domain(user_start, user_end);   // validates before any mesh exists
} catch (const std::invalid_argument& e) {
    // handle invalid input here
}
```

### Best practice: choose the named factory when the second number is a length

```cpp
auto domain = Domain1D::From_Start_And_Length(100.0, 50.0);  // [100, 150]
// Domain1D domain(100.0, 150.0);  clear only to a reader who already knows the convention
```

## 3.14 Usage examples

### Basic construction

```cpp
#include "cfd/geometry/domain/domain1d.hpp"

using cfd::geometry::Domain1D;

Domain1D pipe(5.0);                                     // [0, 5]
Domain1D channel(-2.0, 3.0);                            // [-2, 3]
auto rod = Domain1D::From_Start_And_Length(10.0, 20.0); // [10, 30]
```

### Querying and updating

```cpp
Domain1D domain(-5.0, 5.0);

double x0  = domain.Start_Coord();  // -5.0
double x1  = domain.End_Coord();    //  5.0
double len = domain.Length();       // 10.0

domain.Set_Bounds(-5.0, 15.0);      // [-5, 15]
domain.Set_Start_Coord(-10.0);      // [-10, 15]
domain.Set_End_Coord(20.0);         // [-10, 20]
domain.Set_Length(50.0);            // [-10, 40]
```

### Error handling

```cpp
try {
    Domain1D bad1(10.0, 5.0);       // throws: reversed bounds (V2)
} catch (const std::invalid_argument&) { /* ... */ }

try {
    Domain1D bad2(0.0, NAN);        // throws: non-finite endpoint (V1)
} catch (const std::invalid_argument&) { /* ... */ }

try {
    auto bad3 = Domain1D::From_Start_And_Length(0.0, -5.0);  // throws: non-positive length
} catch (const std::invalid_argument&) { /* ... */ }

Domain1D domain(0.0, 10.0);
try {
    domain.Set_Start_Coord(15.0);   // throws: would reverse the bounds
} catch (const std::invalid_argument&) {
    // domain is unchanged: still [0, 10] (strong guarantee, §2.7)
}
```

### Using with higher-dimensional domains

```cpp
#include "cfd/geometry/domain/domain2d.hpp"

using cfd::geometry::Domain1D;
using cfd::geometry::Domain2D;

Domain1D x_domain(0.0, 10.0);
Domain1D y_domain(-5.0, 5.0);
Domain2D rect(x_domain, y_domain);   // [0,10] × [-5,5]

Domain1D x = rect.X_Domain();        // copy of x_domain
Domain1D y = rect.Y_Domain();        // copy of y_domain
```

## Summary

`Domain1D` is a closed interval with strict validation:

- **Physics:** it is the region where the equations are posed; [Section 1](#1-physics-the-region-where-the-equations-are-solved) fixes its shape (a closed segment) and its role (domain, not mesh).
- **Mathematics:** the state is the pair `(x₀, x₁)` with invariants V1–V3; length is derived; construction involving a sum is rounded, and that rounding is accepted and reported rather than hidden.
- **C++:** two private doubles, validating constructors and setters, inline `noexcept` queries, exact equality — each element mapped to [Section 1](#1-physics-the-region-where-the-equations-are-solved)–[Section 2](#2-mathematics-the-closed-interval-and-its-arithmetic) in [Section 3.2](#32-map-every-c-element-and-the-paragraph-that-justifies-it).

**Key takeaways:**

- Endpoints are authoritative; length is derived on demand.
- Every constructor and mutator validates; a rejected update leaves the object unchanged.
- Floating-point rounding is acknowledged and handled by validation and `max_digits10` diagnostics.
- The class is coordinate-agnostic and deliberately holds no geometry beyond its extent.

For the next step in the same pipeline, continue with [Grading_Type.md](../Mesh1D/Grading_Type.md). It names the width distribution without yet creating faces; [Grading1D.md](../Mesh1D/Grading1D.md) then produces the face coordinates and [Mesh1D.md](../Mesh1D/Mesh1D.md) assembles the finite-volume mesh from them.
