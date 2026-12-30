# GradingType: Cell-Width Distribution Strategy

> **C++ implementation References**
>   - `GradingType enum class` — [grading_type.hpp](../../../include/cfd/mesh/grading_type.hpp)

`GradingType` names — without quantifying — the spatial pattern by which cell widths vary across the one-dimensional interval supplied by [Domain1D.md](../Domain1D/Domain1D.md); $r$ and the coordinate transformation that realise the pattern are the responsibility of the code that consumes the value in [Section 2.5](Grading1D.md#25-face-generation-as-a-partial-map), and the resulting faces are assembled into a finite-volume mesh in [Mesh1D.md](Mesh1D.md).

## How to Read This Document

| Layer | Question it answers | Section |
|---|---|---|
| **Physics** | How is resolution distributed across a flow domain, and which flow features force each distribution? | [Section 1](#1-physics-where-resolution-must-be-concentrated) |
| **Mathematics** | What set is this, which monotonicity and symmetry properties define its elements, and what does the set deliberately leave undetermined? | [Section 2](#2-mathematics-a-finite-set-of-monotonicity-classes) |
| **C++** | How is that set represented in code, and why is it an `enum class : std::uint8_t` with these five enumerators? | [Section 3](#3-c-implementation-the-pattern-names-in-code) |

See the [symbol registry](../../CFD_Symbol_Registry.md) for shared notation.

---

# 1. Physics: Where Resolution Must Be Concentrated

## 1.1 The object named by this file

A finite-volume mesh divides a domain into cells, and a cell is only as informative as its width. `GradingType` answers exactly one physical question: **in which part of the domain must the cells be small?** It is a name for a resolution pattern, not a resolution value and not a mesh. Five patterns are named because five qualitatively different flow situations recur in CFD: gradients concentrated at one boundary, at both boundaries, in the interior, or nowhere in particular ([Section 1.3](#13-the-five-physical-situations)).

The type is dimension-agnostic by design: the same pattern can be applied along one or more coordinate directions of a mesh, and this file records only the pattern, not the direction to which it is applied ([Section 1.5](#15-a-strategy-name-not-a-mesh)).

## 1.2 Why a uniform mesh is not enough

The physical fields of a CFD problem — velocity, pressure, temperature, species — have gradients that are not distributed uniformly over the domain. Three situations dominate:

1. **Boundary layers.** At a no-slip wall the normal velocity gradient is steep and confined to a thin region whose thickness scales with $\mathrm{Re}^{-1/2}$ (laminar) or $\mathrm{Re}^{-1/5}$ (turbulent). Resolving it with uniform cells sized for the layer would place cells of the same size in the far field, where the field is nearly linear.
2. **Inlets and outlets.** Gradients grow or are imposed at a boundary — a developing boundary layer downstream of an inlet, a prescribed profile at an inlet plane, a recirculation zone at an outlet.
3. **Interior layers.** A free shear layer, a mixing layer, a jet or a flame front stands in the interior of the domain, with nearly uniform flow on both sides.

Because $N_c$ required by a uniform mesh to resolve the thinnest of these scales grows as the domain-to-layer thickness ratio, the cost of a uniform mesh is set by the smallest scale anywhere in the domain. A graded mesh spends cells where the field varies and coarsens where it does not; for a boundary-layer problem the saving in $N_c$ is typically one to two orders of magnitude at comparable accuracy.

## 1.3 The five physical situations

Each enumerator corresponds to one placement of the fine region. In the table, "start" and "end" are the two domain boundaries; the distinction between them is geometric, not physical — the flow may run in either sense ([Section 1.4](#14-what-this-file-does-not-describe)).

| Pattern | Fine region | Cell width along the domain | Physical driver | Typical application |
|---|---|---|---|---|
| `Uniform` | none | constant | no scale separation; a baseline | validation, grid-convergence studies, fully developed pipe flow far from inlet effects |
| `Forward` | start boundary | increasing monotonically | gradients prescribed or generated at the start: inlet profile, boundary layer growing from a start wall, a source region | developing boundary layer over a flat plate; channel inlet region |
| `Backward` | end boundary | decreasing monotonically | gradients imposed at the end: outlet plane, end wall, an outflow region with expected recirculation | channel outlet region; nozzle exit |
| `BothEnds` | both boundaries | smallest at both ends, largest in the interior, symmetric | a wall boundary layer on each of two opposite boundaries | channel flow between parallel walls; cavity; duct |
| `Center` | interior | smallest in the interior, largest at both boundaries, symmetric | a shear or mixing layer, a jet, a wake core or a flame front away from walls | free shear layer between two streams; symmetric impinging jet; flame front |

The symmetric patterns (`BothEnds`, `Center`) are useful when refinement is desired symmetrically about the midpoint. They are choices of width distribution, not requirements imposed by geometry or by a particular flow.

## 1.4 What this file does not describe

`GradingType` is a **name**, and the following are deliberately outside it:

- **The grading ratio.** How much wider the coarsest cell is than the finest is a numerical parameter, chosen per problem; the enum does not carry it ([Section 2.6](#26-the-elements-are-names-not-numbers)).
- **The coordinate transformation.** Which function of the logical index produces the face coordinates — a geometric progression in width, a stretched-coordinate map, a hyperbolic tangent — is an implementation choice of the mesh generator.
- **$N_c$.** The number of cells is independent of the pattern; the same pattern can be applied with ten or ten thousand cells.
- **The index order.** `Forward` means widths are non-decreasing as the cell index increases. The flow may enter at either boundary: a channel with its inlet at face $N_c$ and refinement at that inlet is a `Backward` case.
- **The boundaries themselves.** The endpoints of the domain are not named, stored or checked here; the domain type owns them ([Section 3.8](#38-design-decisions)).
- **The mesh.** No object is created, no array is allocated, no face coordinate exists at this stage.

## 1.5 A strategy name, not a mesh

The header states the intent in one sentence: *"This dimension-agnostic strategy type names the spatial pattern of cell sizes. A mesh generator may apply the pattern along one or more coordinate directions; the enum itself does not prescribe a grading ratio or a particular coordinate transformation."* Two consequences follow for the physical reading:

1. **One value, several directions.** A two- or three-dimensional mesh may apply the same pattern along more than one direction; nothing in this file restricts the pattern to a single axis.
2. **Resolution allocation is a separate step.** Deciding *where* the cells are small (this file) and computing *how small* and *where exactly* (the grading algorithm) are distinct responsibilities, and the boundary between them is drawn at this type.

---

# 2. Mathematics: A Finite Set of Monotonicity Classes

## 2.1 The set

The type denotes the set

$$\mathcal{G} = \{\, \text{Uniform},\ \text{Forward},\ \text{Backward},\ \text{BothEnds},\ \text{Center} \,\}, \qquad |\mathcal{G}| = 5 .$$

It is finite, ordered only by declaration ([Section 2.7](#27-representation-count)), and has no arithmetic structure: the elements are not numbers and are not added, compared or averaged ([Section 2.6](#26-the-elements-are-names-not-numbers)).

## 2.2 Formalisation of a cell-width distribution

Let the domain be partitioned by faces, with $N_c$ cells indexed from the start boundary to the end boundary; see [mesh counts and indices](../../CFD_Symbol_Registry.md#mesh-counts-and-indices):

$$
\Omega = [x_0, x_1], \qquad x^{\mathrm{face}}_{0}, \dots, x^{\mathrm{face}}_{N_c}, \qquad
x^{\mathrm{face}}_{0} = x_0, \quad x^{\mathrm{face}}_{N_c} = x_1, \quad c = 0, \dots, N_c-1.
$$

The cell widths are

$$Δx_c = x^{\mathrm{face}}_{c+1} - x^{\mathrm{face}}_{c} > 0 .$$

The same symbols are used in [Grading1D.md](Grading1D.md) and [Mesh1D.md](Mesh1D.md): $R$ is the requested largest-to-smallest width ratio, $r$ is the growth factor for one exponent step, $e_c$ is the exponent of cell $c$, and $S = \max_c e_c$ is the exponent span. See [grading ratios](../../CFD_Symbol_Registry.md#grading-ratios) and [grading indices and exponents](../../CFD_Symbol_Registry.md#grading-indices-and-exponents).

A *grading pattern* is a statement about the sequence $(Δx_0, \dots, Δx_{N_c-1})$. The five elements of $\mathcal{G}$ are the five qualitatively distinct statements that arise in practice, given in [Section 2.3](#23-the-elements-as-properties-of-the-width-sequence). Each is a property of the sequence, not a formula for it: the type fixes the class, the consumer fixes the member of the class ([Section 2.6](#26-the-elements-are-names-not-numbers)).

## 2.3 The elements as properties of the width sequence

| Element | Property of $(Δx_0, \dots, Δx_{N_c-1})$ | Formal statement |
|---|---|---|
| `Uniform` | all widths equal | $Δx_c = Δx$ for all $c$; $Δx_c / Δx_q = 1$ |
| `Forward` | non-decreasing | $Δx_0 \le Δx_1 \le \dots \le Δx_{N_c-1}$ |
| `Backward` | non-increasing | $Δx_0 \ge Δx_1 \ge \dots \ge Δx_{N_c-1}$ |
| `BothEnds` | mirror-symmetric, minimal at the ends, maximal in the interior | $Δx_c = Δx_{N_c-1-c}$; $Δx_c\le Δx_{c+1}$ for $0\le c<\lfloor(N_c-1)/2\rfloor$, and $Δx_c\ge Δx_{c+1}$ for $\lceil(N_c-1)/2\rceil\le c<N_c-1$ |
| `Center` | mirror-symmetric, maximal at the ends, minimal in the interior | $Δx_c = Δx_{N_c-1-c}$; $Δx_c\ge Δx_{c+1}$ for $0\le c<\lfloor(N_c-1)/2\rfloor$, and $Δx_c\le Δx_{c+1}$ for $\lceil(N_c-1)/2\rceil\le c<N_c-1$ |

`Forward` and `Backward` are the two orderings of one monotone class: reversing the index, $Δx_c \mapsto Δx_{N_c-1-c}$, interchanges them. `BothEnds` and `Center` are each invariant under that reversal: `BothEnds` has its minimum at the ends, while `Center` has its maximum there.

These are exact-arithmetic properties of the intended widths; rounding face coordinates can perturb represented widths and symmetry. For a growth factor $r>1$ and a nonzero exponent span, they describe the generated pattern. The implementation also accepts $r=1$ for every graded pattern; then the intended widths are equal even though the selected enumerator names a graded class. A one-cell mesh has zero exponent span and equal minimum and maximum width for any accepted local ratio. The enum therefore names the intended spatial class, while the ratio and span decide whether a non-uniform member of that class is present.

The anchored minimum-width entry point is an exception to the pattern-based exponent profiles: it uses the distance from the supplied anchor for every accepted enum value, and rejects `BothEnds`. Consequently its result need not have the symmetry or monotonicity named by the selected value. With one cell its exponent span is zero; a minimum width within the uniform tolerance succeeds and a smaller request is rejected.

The symmetry in the last two rows is an involution on the index set,

$$\sigma(c) = N_c - 1 - c, \qquad \sigma \circ \sigma = \mathrm{id},$$

and the condition is the invariance of $Δx$ under it:

$$
Δx \circ \sigma = Δx.
$$

For $N_c$ odd the central cell is fixed by $\sigma$ and no pair condition applies to it.

## 2.4 Invariants

The type has one invariant, in the sense of [Section 2.2](../../CFD_Documentation_Rules.md#2-rules-for-section-1--physics) of the documentation rules: a state is valid if and only if it holds a value of the enumerator list.

| ID | Condition | Mathematical content | Consequence of violation |
|---|---|---|---|
| V1 | the stored value is one of the five enumerators | $g \in \mathcal{G}$ | a pattern that no consumer can interpret; the value is representable in the underlying type but is not an element of $\mathcal{G}$ ([Section 3.7](#37-relationships-to-other-components)) |
| V2 | the pattern is interpreted for one direction at a time | the pattern applies to a single index sequence per application | — the type holds no direction and no per-direction state |
| V3 | the pattern does not imply a ratio | $r$ is not a function of $g$ | $g$ alone never determines the widths; $N_c$ and $r$ must be supplied by the consumer ([Section 2.6](#26-the-elements-are-names-not-numbers)) |

V1 is the only invariant the language helps to enforce, and only partly: `enum class` prevents implicit conversion from integers, not explicit `static_cast` ([Section 3.7](#37-relationships-to-other-components)).

## 2.5 What the set deliberately leaves undetermined

An element $g \in \mathcal{G}$ determines the *order* of the widths but not their *values*. The degrees of freedom left open are:

1. **The ratio.** For a geometric width progression,
   $$Δx_c = Δx_{\min} r^{e_c}, \qquad R = \frac{Δx_{\max}}{Δx_{\min}} = r^S,$$
   where $r=1$ produces equal widths and $S$ is the largest exponent in the selected pattern:

   $$
   S = \begin{cases}
   N_c-1, & \text{Forward and Backward}, \\
   \lfloor (N_c-1)/2\rfloor, & \text{BothEnds and Center}, \\
   0, & \text{Uniform}.
   \end{cases}
   $$

   The type does not choose either $R$ or $r$. The grading interface accepts either ratio directly; see [Section 2.4](Grading1D.md#24-ratio-conversion-as-a-partial-map) for the exponent and conversion rules. Choosing the contrast is a separate decision made by the consumer, from the physics of the layer to be resolved ([Section 1.3](#13-the-five-physical-situations)).
2. **The transformation family.** Whether $Δx_c$ is geometric or follows a stretched coordinate is not fixed. An example of the latter is:

   $$
   x = L\,\tanh(\eta)/\tanh(1).
   $$

   A transformation must be chosen separately to satisfy the desired class in [Section 2.3](#23-the-elements-as-properties-of-the-width-sequence); this example alone does not define all five patterns.
3. **The $N_c$.** Unconstrained by the pattern.
4. **The ratio convention for the symmetric classes.** For `BothEnds` and `Center` the progression is mirrored, so the ratio applies from the boundary to the centre; how that is expressed in terms of a single parameter is the consumer's convention.

This is not an omission: it is the reason the type can be shared by every grading algorithm in the codebase while each algorithm keeps its own parameterisation.

## 2.6 The elements are names, not numbers

The enumerators have no numerical content. Their underlying values (0–4) record declaration order only and are never the pattern's position in a continuum: `Forward` is not "more" than `Uniform` and the midpoint of `Forward` and `Backward` is meaningless. The qualitative width classes can overlap, for example at uniform widths. Use the enum for comparison by identity and dispatch, not arithmetic: an element is tested with `==` or a `switch`, and passed to a consumer as a selection.

## 2.7 Representation count

Five values need this many bits:

$$
\lceil \log_2 5 \rceil = 3.
$$

The smallest standard unsigned type, `std::uint8_t`, provides eight. The representation therefore holds 256 values, of which 5 are enumerators and 251 are unnamed ([Section 3.7](#37-relationships-to-other-components)). The choice of one byte is an implementation decision discussed at [Section 3.4](#34-underlying-type-stduint8_t).

---

# 3. C++ Implementation: The Pattern Names in Code

## 3.1 Location and language level

| Item | Value |
|---|---|
| Header | `include/cfd/mesh/grading_type.hpp` |
| Implementation file | none — the type is header-only |
| Namespace | `cfd::mesh` |
| Language level required | C++17 (nested namespace definition `namespace cfd::mesh`; the header also needs `<cstdint>`) |

The header contains no declaration that requires a definition in a translation unit, so there is no `.cpp`. Because the type is a class definition, the one-definition rule permits the identical definition in every translation unit that includes the header; `#pragma once` prevents multiple inclusion within one translation unit.

## 3.2 The header in full

```cpp
#pragma once
#include <cstdint>
namespace cfd::mesh
{

/// Describes how cell widths are distributed across a mesh domain.
///
/// This dimension-agnostic strategy type names the spatial pattern of cell
/// sizes. A mesh generator may apply the pattern along one or more coordinate
/// directions; the enum itself does not prescribe a grading ratio or a
/// particular coordinate transformation.
enum class GradingType : std::uint8_t
{
    /// Use equal-width cells throughout the domain.
    ///
    /// The cell width is constant from one boundary to the other, giving
    /// uniform spatial resolution with no preferential clustering.
    Uniform,

    /// Cluster cells at the domain start and expand toward the end.
    ///
    /// Cell widths increase monotonically from the start boundary toward the
    /// end boundary. This provides finer resolution near the start, for
    /// example near an inlet or a wall where steep solution gradients are
    /// expected, while using progressively coarser cells downstream.
    Forward,

    /// Cluster cells at the domain end and expand toward the start.
    ///
    /// Cell widths decrease monotonically from the start boundary toward the
    /// end boundary. This provides progressively finer resolution approaching
    /// the end, for example near an outlet or a wall where steep solution
    /// gradients are expected.
    Backward,

    /// Cluster cells symmetrically at both domain boundaries.
    ///
    /// Cell widths are smallest near the start and end boundaries and grow
    /// toward a maximum near the domain center. The mirrored distribution is
    /// commonly used for wall-bounded flows, such as channel flow, when strong
    /// gradients near both walls require fine near-wall resolution.
    BothEnds,

    /// Cluster cells symmetrically around the domain center.
    ///
    /// Cell widths are smallest near the center and grow toward both domain
    /// boundaries, where they are largest. This mirrored distribution is
    /// useful for shear layers and mixing layers when the strongest gradients
    /// are expected in the interior and the outer regions can use coarser
    /// resolution.
    Center
};

}  // namespace cfd::mesh
```

The comments are the normative description of each element: for `Forward` and `Backward` they state monotonicity in increasing cell-index order, and for `BothEnds` and `Center` they state both symmetry and the location of the extreme width — matching the formal statements of [Section 2.3](#23-the-elements-as-properties-of-the-width-sequence) element by element.

## 3.3 The map

| C++ element | Physics | Mathematics | Implementation role |
|---|---|---|---|
| `namespace cfd::mesh` | — | — | mesh-layer scope; the type belongs with the mesh, not with the domain |
| `enum class GradingType` | [Section 1.1](#11-the-object-named-by-this-file), [Section 1.5](#15-a-strategy-name-not-a-mesh) | [Section 2.1](#21-the-set), [Section 2.6](#26-the-elements-are-names-not-numbers) | declares the finite set $\mathcal{G}$ |
| `: std::uint8_t` | — | [Section 2.7](#27-representation-count) | fixes the representation at one byte |
| `Uniform` | [Section 1.3](#13-the-five-physical-situations) | [Section 2.3](#23-the-elements-as-properties-of-the-width-sequence) | $Δx_c = Δx$ |
| `Forward` | [Section 1.3](#13-the-five-physical-situations) | [Section 2.3](#23-the-elements-as-properties-of-the-width-sequence) | $Δx$ non-decreasing |
| `Backward` | [Section 1.3](#13-the-five-physical-situations) | [Section 2.3](#23-the-elements-as-properties-of-the-width-sequence) | $Δx$ non-increasing |
| `BothEnds` | [Section 1.3](#13-the-five-physical-situations), [Section 1.4](#14-what-this-file-does-not-describe) | [Section 2.3](#23-the-elements-as-properties-of-the-width-sequence), [Section 2.5](#25-what-the-set-deliberately-leaves-undetermined) | mirror-symmetric, minimum at $\partial\Omega$ |
| `Center` | [Section 1.3](#13-the-five-physical-situations) | [Section 2.3](#23-the-elements-as-properties-of-the-width-sequence), [Section 2.5](#25-what-the-set-deliberately-leaves-undetermined) | mirror-symmetric, maximum at $\partial\Omega$ |
| doc comment on the type | [Section 1.4](#14-what-this-file-does-not-describe), [Section 1.5](#15-a-strategy-name-not-a-mesh) | [Section 2.5](#25-what-the-set-deliberately-leaves-undetermined) | records the degrees of freedom left to the consumer |
| doc comment per enumerator | [Section 1.3](#13-the-five-physical-situations) | [Section 2.3](#23-the-elements-as-properties-of-the-width-sequence) | the property of the width sequence, in physical words |

## 3.4 Underlying type `std::uint8_t`

| Aspect | Consequence |
|---|---|
| size | 1 byte; five values occupy 3 bits, the other 5 are unused |
| standard | `std::uint8_t` exists only where an 8-bit unsigned type exists, and is then exactly 8 bits with no padding bits |
| platform independence | the object size and representation are the same on every platform that has the type ([Section 2.7](#27-representation-count)) |
| serialisation | a `GradingType` has a stable byte representation, so it can be written to and read from a binary buffer without conversion |
| no accident of interpretation | the stored scalar cannot be mistaken for a ratio or $N_c$, since the type system distinguishes it from `double` and `int` |
| enumerator values | declaration order gives `Uniform` = 0 … `Center` = 4, all within 0–255 |

The alternative, a `double` or an `int` carrying the same five choices, would allow arithmetic on the pattern and would accept every value of a much larger range; the narrow unsigned type makes the intent explicit and bounds the valid states.

## 3.5 `enum class` rather than plain `enum`

| Property | `enum class` (used here) | plain `enum` |
|---|---|---|
| implicit conversion to integer | none | yes — `GradingType::Uniform == 0` compiles |
| scope | `GradingType::Uniform` only; `Uniform` does not leak into `cfd::mesh` | enumerators injected into the enclosing scope and can collide with other names, e.g. with `Center` |
| forward declaration | possible | possible only with a fixed underlying type |
| overload resolution | distinct type, participates as `GradingType` | participates through integer promotion, so overloads can be ambiguous |
| conversion from an integer | explicit `static_cast` required | implicit |

The scoped form is the reason `switch` on a parameter `GradingType` cannot silently mix with an `int` parameter of an unrelated function, and the reason the enumerator `Center` does not collide with any other `Center` in the namespace.

## 3.6 Values, representation and unnamed states

The enumerators are implicitly numbered from 0 in declaration order. The underlying type holds 256 values, of which 251 are not enumerators. `static_cast<GradingType>(7)` is well-formed for a scoped enumeration with a fixed underlying type: the result has a value that is representable in the underlying type but is not one of the five enumerators (V1, [Section 2.4](#24-invariants)).

The practical consequences are:

- a `switch (g)` that lists the five enumerators still has no case for an unnamed value; a `default` branch is defensive, not redundant, so that an explicitly cast value is diagnosed rather than passed on;
- comparisons `g == GradingType::Forward` on unnamed values are `false`, silently — the value is neither rejected nor interpreted;
- no unnamed value arises from normal use; it requires an explicit `static_cast` or a cast from an unvalidated integer read from input.

Validation of a value arriving from outside the program is therefore the responsibility of the consumer; this header performs no check, which is consistent with it holding no function.

## 3.7 Relationships to other components

This file defines a name that other components consume, and depends on none. What the project documentation records about the consumers:

| Component | Relationship | Note |
|---|---|---|
| `Grading1D` | consumes a `GradingType`; `Make_Faces_With_Total_Ratio()` accepts $R$ and converts it internally; `Make_Faces_With_Local_Ratio()` accepts $r$ directly; `Make_Faces_With_Min_Width()` accepts the refined-cell width, and `Make_Faces_With_Max_Width()` accepts the widest-cell width, and `Make_Faces_With_Min_Width_At()` accepts a minimum width and index anchor; the width forms solve for $r$ internally, and all generate face coordinates | the mathematical content of [Section 2.3](#23-the-elements-as-properties-of-the-width-sequence) and [Section 2.5](#25-what-the-set-deliberately-leaves-undetermined) is realised in [Grading1D.md](Grading1D.md) |
| `FvMesh1D` | receives the pattern as a constructor parameter together with the domain, $N_c$ and a parameter named `grading_ratio` | the implementation passes that value unchanged to `grading::Make_Faces_With_Local_Ratio()` as $r$; a caller who wants faces from $R$ can use `Make_Faces_With_Total_Ratio()` directly (see [Mesh1D.md](Mesh1D.md)) |
| `Domain1D` | supplies the endpoints; the mesh constructor takes a snapshot of them | the domain does not pass through this type ([Section 1.4](#14-what-this-file-does-not-describe)) |

Two statements recorded in the project notes belong to the consumers, not to this file, and are repeated here only to prevent misreading:

1. an earlier revision stated that a grading ratio inconsistent with the pattern — its example was `Uniform` with $r \ne 1$ — is rejected by the grading code with `std::invalid_argument`. That is exact for `Make_Faces_With_Total_Ratio()`: it requires $R=1$ for `Uniform` and rejects a non-unity $R$. `Make_Faces_With_Local_Ratio()` accepts any positive finite $r$ for `Uniform` and ignores it when the exponents are zero;
2. changing a `Domain1D` after a mesh is built does not update the mesh, since the mesh took a snapshot of the endpoints at construction.

The chain is therefore explicit: [Domain1D.md](../Domain1D/Domain1D.md) supplies $\Omega$, this file selects the pattern, [Grading1D.md](Grading1D.md) produces the faces, and [Mesh1D.md](Mesh1D.md) assembles cell centres, volumes, areas and topology.

## 3.8 Design decisions

| Decision | Alternative not taken | Why |
|---|---|---|
| `enum class` | plain `enum` | no leak of `Uniform`, `Center`, … into `cfd::mesh`, no implicit integer conversion ([Section 3.5](#35-enum-class-rather-than-plain-enum)) |
| fixed underlying type `std::uint8_t` | default `int` | one byte, stable representation, type clearly a selection ([Section 3.4](#34-underlying-type-stduint8_t)) |
| the type names the pattern only | a `struct` with pattern and ratio | one responsibility per type; the ratio is a problem parameter, not a strategy ([Section 2.5](#25-what-the-set-deliberately-leaves-undetermined)) |
| five named cases | a continuous "skew" parameter | the physical situations of [Section 1.3](#13-the-five-physical-situations) are qualitatively distinct; a skew parameter would require conventions to name them |
| no functions | static helpers such as `Is_Symmetric(g)` | a query over five enumerators belongs with the consumer; the header stays declaration-only |
| no `.cpp` | out-of-line definitions | nothing to define ([Section 3.1](#31-location-and-language-level)) |

## 3.9 Pitfalls and best practices

**Pitfall 1 — using the ordinal as data.**

```cpp
int k = static_cast<int>(GradingType::BothEnds);   // 3, by declaration order
// k is not a parameter of the pattern; 3 has no meaning in the mathematics of the width sequence
```

*Best practice:* treat a `GradingType` as an indivisible tag; if a value must cross a serialisation boundary, use the enumerator explicitly and validate on read (V1, [Section 2.4](#24-invariants)).

**Pitfall 2 — assuming the pattern fixes the ratio.**

```cpp
GradingType g = GradingType::Forward;
// g says only that widths are non-decreasing in coordinate order;
// it says nothing about their ratio.
```

*Best practice:* pass the ratio alongside the pattern, and let the consumer check the combination ([Section 3.7](#37-relationships-to-other-components)).

**Pitfall 3 — unhandled unnamed value.**

```cpp
GradingType g = static_cast<GradingType>(7);   // well-formed, not an enumerator
switch (g) {
case GradingType::Uniform:  /* … */ break;
case GradingType::Forward:  /* … */ break;
case GradingType::Backward: /* … */ break;
case GradingType::BothEnds: /* … */ break;
case GradingType::Center:   /* … */ break;
}   // no branch taken; nothing is reported
```

*Best practice:* validate values read from input, or add a `default` that reports the value ([Section 3.6](#36-values-representation-and-unnamed-states)).

**Pitfall 4 — reading "Forward" as the flow direction.**

```cpp
// inlet at x = x₁ and outlet at x = x₀, but the mesh is Forward:
// fine cells are at x₀, the outlet — not at the inlet
```

*Best practice:* choose the enumerator from the geometric position of the region to be refined, after checking the span of the coordinate along which the pattern is applied.

## 3.10 Usage examples

Selecting a pattern from the physics:

```cpp
#include "cfd/mesh/grading_type.hpp"

cfd::mesh::GradingType pattern_for(bool inlet_gradients, bool wall_layers,
                                   bool interior_layer, bool symmetric)
{
    if (wall_layers)
        return cfd::mesh::GradingType::BothEnds;    // refinement pattern
    if (interior_layer)
        return cfd::mesh::GradingType::Center;      // refinement pattern
    if (inlet_gradients)
        return cfd::mesh::GradingType::Forward;     // refinement pattern
    return cfd::mesh::GradingType::Uniform;         // baseline
}
```

Comparison and dispatch:

```cpp
#include <string>
#include "cfd/mesh/grading_type.hpp"

std::string name(cfd::mesh::GradingType g)
{
    switch (g) {
    case cfd::mesh::GradingType::Uniform:  return "uniform width";
    case cfd::mesh::GradingType::Forward:  return "fine at start";
    case cfd::mesh::GradingType::Backward: return "fine at end";
    case cfd::mesh::GradingType::BothEnds: return "fine at both boundaries";
    case cfd::mesh::GradingType::Center:   return "fine in the interior";
    }
    return "unnamed value";   // reachable only via static_cast
}
```

The type is used together with a domain, $N_c$ and a ratio in mesh construction; the pattern is one argument of that call:

```cpp
#include "cfd/geometry/domain/domain1d.hpp"
#include "cfd/mesh/grading_type.hpp"
#include "cfd/mesh/mesh1d/fv_mesh1d.hpp"
#include "cfd/mesh/mesh1d/grading1d.hpp"

using cfd::geometry::Domain1D;
using cfd::mesh::FvMesh1D;
using cfd::mesh::GradingType;
namespace grading = cfd::mesh::grading;

Domain1D channel(0.0, 1.0);                       // the two walls: BothEnds

const auto faces = grading::Make_Faces_With_Total_Ratio(
    channel, 100, GradingType::BothEnds, 3.0);    // R = 3
```

The parameter named `grading_ratio` in `FvMesh1D` is passed directly to `grading::Make_Faces_With_Local_Ratio()` as $r$. The call above generates faces directly from $R$; the mesh constructor takes $r$ instead. The signatures are documented in [Grading1D.md](Grading1D.md) and [Mesh1D.md](Mesh1D.md); this file contributes the pattern argument.

The earlier revision illustrated the mesh constructor with `3.0` as the
consumer's $r$:

```cpp
Domain1D channel(0.0, 1.0);                       // the two walls: BothEnds

FvMesh1D mesh(
    channel,                                      // endpoints (snapshotted)
    100,                                          // N
    GradingType::BothEnds,                        // where the cells are small
    3.0                                           // how much smaller: the consumer's r
);
```

That snippet is retained as an earlier revision. Its `3.0` is a per-step
factor $r$, not the requested total contrast $R$; a caller who intends
$R=3.0$ can use `Make_Faces_With_Total_Ratio()` as in the current example above.

## Summary

- **Physics:** the type names where in a flow domain resolution must be concentrated — at one boundary, at both, in the interior, or nowhere in particular — because gradients are not uniformly distributed.
- **Mathematics:** a five-element set of monotonicity and symmetry classes of the width sequence $(Δx_c)$; it fixes the order and the mirror symmetry of the widths and leaves the ratio, the transformation family and $N_c$ open.
- **C++:** `enum class GradingType : std::uint8_t` in `cfd::mesh`, header-only, no functions and no state; the underlying type makes it one byte and the scoped form makes it a distinct type with no implicit arithmetic.

Key points: the pattern is a name, not a number (V1, [Section 2.4](#24-invariants)); the ratio $r$ is a separate parameter ([Section 2.5](#25-what-the-set-deliberately-leaves-undetermined)); a value obtained by `static_cast` may be unnamed ([Section 3.6](#36-values-representation-and-unnamed-states)); "Forward" and "Backward" describe width order by cell index, independently of the flow direction ([Section 1.4](#14-what-this-file-does-not-describe)).

The next stage, [Grading1D.md](Grading1D.md), turns the selected pattern and $r$ into the face coordinates $x^{\mathrm{face}}_{0},\dots,x^{\mathrm{face}}_{N_c}$. The final stage, [Mesh1D.md](Mesh1D.md), uses those coordinates to build the finite-volume mesh.
