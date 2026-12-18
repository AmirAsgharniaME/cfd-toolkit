# GradingType: Cell-Width Distribution Strategy

> **C++ implementation References**
>   - `Grading Type enum class` — [grading_type.hpp](/include/cfd/mesh/grading_type.hpp)

## Overview

`GradingType` is an **enum class** that specifies how cell widths are distributed across a one-dimensional domain in finite-volume mesh generation. This file defines the core strategies for creating non-uniform meshes tailored to complex flow physics in Computational Fluid Dynamics (CFD).

## Why Mesh Grading is Essential

### Physical Motivation

In CFD simulations, **physical gradients** (velocity, temperature, pressure) are rarely distributed uniformly:

- **Near walls (boundary layers)**: Steep gradients → require fine resolution
- **Domain interior**: Gradual changes → coarser cells acceptable
- **Localized phenomena** (jets, shear layers): Critical gradients → concentrated refinement needed

### The Problem with Uniform Meshes

```
❌ Uniform Mesh (Excessive cells):
   |------|------|------|------|------|  Total cells: 5000
   
   High computational cost for entire domain

✓ Graded Mesh (Efficient cells):
   |--|--|----|----|------|------|-------|  Total cells: 500
   
   Fine resolution where needed, coarse elsewhere, 70% fewer cells
```

**Result**: Mesh grading concentrates accuracy in physically important regions while reducing overall computational burden by 1–2 orders of magnitude for practical problems.

---

## C++ Implementation

```cpp
enum class GradingType : std::uint8_t
{
    Uniform,    // Equal-width cells throughout
    Forward,    // Refined start, coarsening toward end
    Backward,   // Coarse start, refined toward end
    BothEnds,   // Refined at both boundaries (symmetric)
    Center      // Refined at domain center (symmetric)
};
```

### Design Rationale: `std::uint8_t`

- **1 byte only** → memory-efficient, safe for transmission and serialization
- **5 discrete values** → ample space; enum value cannot be misinterpreted as a ratio
- **Type clarity** → emphasizes that this is a *strategy selection*, not a numerical parameter
- **Platform-independent** → consistent size across architectures

---

## Grading Types: Physical Applications

### 1️⃣ **Uniform** — Constant Cell Width

```
|---|---|---|---|---|  (all cells equal)

dx = constant throughout domain
```

**When to use:**
- Initial problem setup and code validation
- Academic problems with no dominant length scale
- Convergence studies as a baseline

**Physical context:**
Ideal flow with no localized phenomena; useful for understanding mesh-independent solutions.

**Example:**
Fully developed pipe flow far from inlet effects.

---

### 2️⃣ **Forward** — Start Refinement

```
|--|--|----|----|------|  (fine → coarse from left to right)

x_start [refined]  →  x_end [coarse]
```

**Grading ratio**: `r = dx_end / dx_start`
- If `r = 2`: final cell is 2× the first cell
- If `r = 1`: equivalent to Uniform

**When to use:**
- **Inlet boundary conditions** where initial conditions are prescribed and gradients develop
- **Wall at domain start** with strong boundary-layer growth
- **Source regions** where phenomena are initiated

**Physical context:**
```
Flow enters defined inlet → Boundary layer develops → Interior domain
      [Fine mesh]       →        [Transitional]      →    [Coarse]
```

**Example:**
Developing boundary layer over a flat plate; channel inlet region.

---

### 3️⃣ **Backward** — End Refinement

```
|------|----|----|--|--| (coarse → fine from left to right)

x_start [coarse]  →  x_end [refined]
```

**Grading ratio**: Opposite sense of Forward

**When to use:**
- **Outlet boundary conditions** with uncertain downstream behavior
- **Wall at domain end** with strong boundary-layer effects
- **Outflow regions** requiring fine resolution near exit

**Physical context:**
```
Far-field domain → Flow accelerates/converges → Exit/Wall [Fine mesh]
    [Coarse]     →     [Transitional]        →    [Fine]
```

**Example:**
Nozzle exit flow; channel outlet region capturing recirculation.

---

### 4️⃣ **BothEnds** — Symmetric Boundary Refinement

```
|--|----|----|--|  (fine at both ends, coarse at center)

x_start  [fine]  → center [coarse] → [fine]  x_end
```

**Pattern**: Symmetric refinement about domain center; exponent magnitude increases toward boundaries.

**When to use:**
- **Wall-bounded flows** (channel, cavity) with boundary layers at both walls
- **Symmetric physics** at two boundaries
- **Internal flows** where gradients concentrate at both surfaces

**Physical context:**
```
Wall boundary layer ↔ Core region ↔ Wall boundary layer
        [Fine mesh]  →   [Coarse]  →     [Fine mesh]
```

**Example:**
Channel flow between two parallel walls; heated cavity with opposing walls; backward-facing step near both walls.

---

### 5️⃣ **Center** — Interior Refinement

```
|------|----|----|--|  (coarse at both ends, fine at center)

x_start [coarse] → center [fine] → [coarse] x_end
```

**Pattern**: Symmetric refinement about domain center; exponent magnitude decreases toward boundaries.

**When to use:**
- **Shear layers and mixing zones** where gradients concentrate internally
- **Symmetric interior phenomena** (jets, wake cores, flame fronts)
- **Non-wall-bounded features** in domain interior

**Physical context:**
```
Uniform flow → Mixing layer [Fine] → Uniform flow
  [Coarse]   →     [gradient zone]   →   [Coarse]
```

**Example:**
Free shear layer between two parallel streams; symmetric jets meeting in domain center; combustion flame front.

---

## Decision Matrix

| **GradingType** | **Physical Drivers** | **Boundary Condition** | **Typical Application** |
|---|---|---|---|
| **Uniform** | None; baseline | Symmetric or unimportant | Validation, convergence studies |
| **Forward** | Inlet gradients | Prescribed inlet | Developing flow, nozzles |
| **Backward** | Outlet constraints | Pressure outlet | Channel exit, outflow regions |
| **BothEnds** | Wall layers, symmetric | Wall + symmetry | Channels, cavities, ducts |
| **Center** | Interior shear | Symmetric far-field | Shear layers, jets, wake cores |

---

## Practical Usage Example

```cpp
#include "cfd/mesh/grading_type.hpp"
#include "cfd/geometry/domain/domain1d.hpp"
#include "cfd/mesh/mesh1d/fv_mesh1d.hpp"

// Scenario: Flow through a channel with walls at both ends
Domain1D channel_domain(0.0, 1.0);  // Physical extent: [0, 1]

FvMesh1D mesh(
    channel_domain,
    n_cells=100,                    // Total number of cells
    GradingType::BothEnds,          // ← Refine near both walls
    grading_ratio=3.0               // ← End cells 3× interior cells
);
```

---

## Critical Design Notes

1. **GradingType is Strategy Only**: The actual grading ratio conversion and face coordinate generation are handled by:
   - `Convert_R_To_r()` — transforms total ratio `R` to per-step ratio `r`
   - `Make_Faces()` — generates strictly increasing face coordinates
   
   See [Grading1D documentation](/Documents/Mesh_CPP/Mesh1D/Grading1D_CPP.md) for mathematical details.

2. **Domain1D Sets Exact Boundaries**: The domain defines authoritative endpoints. Each mesh captures an independent snapshot of the domain at construction time. Subsequent domain modifications do not invalidate existing meshes; construct a new mesh if domain changes.

3. **Uniform is a Safe Starting Point**: Begin with `Uniform` for baseline solutions. Gradually introduce grading for convergence refinement or when physical requirements are well understood.

4. **Ratio Validation**: The grading ratio `r` is validated and converted mathematically. Invalid combinations (e.g., `Uniform` with `r ≠ 1.0`) throw `std::invalid_argument`.

---

## Related Documentation

- **[Grading1D](/Documents/Mesh_CPP/Mesh1D/Grading1D_CPP.md)** — Mathematical algorithms, ratio conversion, face generation
- **[Mesh1D](/Documents/Mesh_CPP/Mesh1D/Mesh1D_CPP.md)** — Mesh structure, geometry queries, cell/face relationships
- **[Domain1D](/Documents/Domain_CPP/Domain1D_CPP.md)** — Domain definition, boundary representation, validation
