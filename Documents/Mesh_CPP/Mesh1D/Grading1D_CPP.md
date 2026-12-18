# Grading1D: Face Coordinate Generation Algorithms

> **C++ implementation References**
>   - `Grading Type enum class` — [grading_type.hpp](/include/cfd/mesh/grading_type.hpp)

>   - `Grading1D Function` — [grading1d.hpp](/include/cfd/mesh/mesh1d/grading1d.hpp) . [grading1d.cpp](/src/mesh/mesh1d/grading1d.cpp)

## Overview

**Grading1D** implements the mathematical algorithms that convert a high-level grading strategy (Uniform, Forward, Backward, BothEnds, Center) into precise mesh face coordinates. It bridges the gap between user intent (expressed in `GradingType` and total cell-width ratio `R`) and the actual mesh geometry computed in `FvMesh1D`.

This module handles two critical computational challenges:
1. **Ratio conversion** — converting the user-specified total ratio into a per-cell growth factor
2. **Geometric progression** — distributing cell widths according to an exponential pattern while respecting exact domain boundaries

## Two-Function Architecture

### 1. Convert_R_To_r() — Ratio Conversion

**Purpose:** Transform the user-specified total cell-width ratio `R` into the per-step growth factor `r` used by `Make_Faces()`.

#### Mathematical Background: Geometric Progression

In a geometric series with `n` terms and common ratio `r`:
- Term 1: 1
- Term 2: r
- Term 3: r²
- ...
- Term n: r^(n-1)

For cell widths in a graded mesh:
- Smallest cell: width = w₀
- Next cell: width = w₀ · r
- Next cell: width = w₀ · r²
- ...

The **total ratio** is defined as:
```
R = (largest width) / (smallest width) = r^(max_exponent)
```

Therefore:
```
r = R^(1 / max_exponent)
```

The `max_exponent` depends on the grading type and cell count:

| Grading Type | max_exponent | Reasoning |
|---|---|---|
| Uniform | 0 | No progression; all cells identical |
| Forward | n - 1 | Exponents: 0, 1, 2, ..., n-1 |
| Backward | n - 1 | Exponents: n-1, n-2, ..., 1, 0 (reversed) |
| BothEnds | ⌊(n-1)/2⌋ | Exponents peak at center; symmetric |
| Center | ⌊(n-1)/2⌋ | Two central zeros; exponents rise away from center |

#### Implementation Details

```cpp
double Convert_R_To_r(
    std::size_t n_cells,
    GradingType type,
    const double R)
```

**Inputs:**
- `n_cells` — number of cells (must be ≥ 1)
- `type` — grading strategy (determines exponent span)
- `R` — total cell-width ratio (must be ≥ 1.0)

**Output:**
- Per-step growth factor `r` to pass to `Make_Faces()`

**Key Steps:**
1. Validate inputs (n_cells > 0, R ≥ 1.0, R finite)
2. Handle Uniform case: R must equal 1.0 (all cells identical), return r = 1.0
3. Determine max_exponent based on grading type and cell count
4. Compute `r = exp(log(R) / max_exponent)` using **logarithmic arithmetic** for numerical stability
5. Validate that the computed r is finite and representable as a double
6. Return r

**Why logarithmic arithmetic?**
Computing `r = R^(1/max_exponent)` directly via power function can amplify rounding errors, especially for small exponent spans. The logarithmic form `r = exp(log(R) / max_exponent)` decomposes the operation, allowing higher precision:
- Compute log_R = ln(R) with long double precision
- Divide by max_exponent (integer, exact)
- Exponentiate back using exp()

**Example:**
```
n_cells = 20, type = Forward, R = 100.0

max_exponent = 20 - 1 = 19
log_R = ln(100) ≈ 4.605
log_r = 4.605 / 19 ≈ 0.2424
r = exp(0.2424) ≈ 1.274

Verification:
  r^19 ≈ 1.274^19 ≈ 100 ✓
  Largest cell width ≈ 100 × smallest width
```

---

### 2. Make_Faces() — Mesh Generation

**Purpose:** Generate the face coordinates for all cells using a geometric progression pattern.

```cpp
std::vector<double> Make_Faces(
    const geometry::Domain1D& domain,
    std::size_t n_cells,
    GradingType type,
    double r)
```

**Inputs:**
- `domain` — Domain1D object specifying [start, end] with finite positive length
- `n_cells` — number of cells to create
- `type` — grading strategy (determines exponent pattern)
- `r` — per-step growth factor (from Convert_R_To_r())

**Output:**
- Vector of `n_cells + 1` strictly increasing face coordinates
- First face = domain start, last face = domain end (exact)
- All interior faces strictly between domain boundaries

#### Algorithm: Four-Phase Process

**Phase 1: Exponent Generation**

Build an array of exponents (`exponents[p]` for cell p = 0, 1, ..., n_cells-1) based on grading type:

```
Uniform:
  exponents = [0, 0, 0, ..., 0]

Forward:
  exponents = [0, 1, 2, ..., n-1]
  Cells grow as: width, width·r, width·r², ..., width·r^(n-1)

Backward:
  exponents = [n-1, n-2, ..., 2, 1, 0]
  Refined at end; cells grow backward

BothEnds:
  exponents = [0, 1, 2, ..., k, ..., 2, 1, 0]  where k = ⌊(n-1)/2⌋
  Symmetric: refined at both ends, coarse in middle

Center:
  exponents = [..., 1, 0, 0, 1, ...]
  Two central cells have exponent 0 (uniform reference)
  Exponents increase away from center
```

**Phase 2: Weight Normalization**

Convert raw exponents to normalized cell weights:

```cpp
weight[p] = exp(exponent[p] * log(r) - largest_log_weight)
```

The term `-largest_log_weight` is a numerical trick:
- Prevents overflow of exp() for large exponents and large r values
- Does not change the relative weights (we normalize by sum anyway)
- Maintains precision across the entire range

**Phase 3: Coordinate Calculation**

Accumulate normalized weights to compute fractions along the domain:

```
cumulative_weight[0] = 0
cumulative_weight[p] = sum of weights[0..p-1]

fraction[p] = cumulative_weight[p] / sum_of_all_weights

coordinate[p] = start + length * fraction[p]
```

**Phase 4: Validation**

Verify that:
1. All faces are finite doubles
2. Faces are **strictly increasing** (not equal): faces[i] < faces[i+1]
3. Every cell center (midpoint of its faces) is representable **strictly inside** the cell

This validation ensures that cell geometry calculations in `FvMesh1D` will not encounter numerical pathologies.

#### Long Double Precision

Intermediate calculations use `long double` (typically 80- or 128-bit precision) instead of standard `double` (64-bit) for three reasons:

1. **Accumulation error:** Summing cell weights iteratively can amplify rounding errors if done in single precision.
2. **Fraction evaluation:** The division `cumulative_weight / weight_sum` benefits from extra precision.
3. **Exact endpoint anchoring:** We set `faces[0] = start` and `faces[n_cells] = end` directly (exact), so all error is confined to interior faces—acceptable and controlled.

Final result is cast back to `double` for storage and return, but the precision gained during computation reduces truncation error at the double level.

---

## Example: BothEnds with 8 Cells and R = 20

**Setup:**
- Domain: [0, 1]
- n_cells = 8
- type = BothEnds
- R = 20 → Convert_R_To_r() computes r ≈ 1.520

**Exponent pattern:**
```
exponents = [0, 1, 2, 3, 3, 2, 1, 0]
              ↑                     ↑
           refined                refined
           at left                at right
```

**Resulting cell widths (approximate):**
```
Cell 0: width = 0.0540  (r^0 = 1)
Cell 1: width = 0.0821  (r^1 ≈ 1.52)
Cell 2: width = 0.1248  (r^2 ≈ 2.31)
Cell 3: width = 0.1898  (r^3 ≈ 3.51)
Cell 4: width = 0.1898  (r^3 ≈ 3.51)
Cell 5: width = 0.1248  (r^2 ≈ 2.31)
Cell 6: width = 0.0821  (r^1 ≈ 1.52)
Cell 7: width = 0.0540  (r^0 = 1)
        ────────────────
        Total = 1.0 ✓
```

**Faces:**
```
f[0] = 0.0000  (start)
f[1] = 0.0540
f[2] = 0.1361
f[3] = 0.2609
f[4] = 0.4507  (domain center, by symmetry)
f[5] = 0.6405
f[6] = 0.7653
f[7] = 0.8474
f[8] = 1.0000  (end)
```

---

## Computational Stability & Edge Cases

### Why Uniform Requires R = 1.0

For Uniform grading, max_exponent = 0, so the formula r = R^(1/0) is undefined. The function enforces the invariant: **all cells identical ⟹ R = 1.0 exactly**. Any other value is rejected.

```cpp
if (type == GradingType::Uniform && R != 1.0) {
    throw std::invalid_argument("Uniform grading cannot produce non-unity ratio");
}
```

### Single-Cell Mesh (n_cells = 1)

- Forward, Backward: max_exponent = 0, requires R = 1.0 ✓
- BothEnds, Center: max_exponent = 0, requires R = 1.0 ✓
- Uniform: returns r = 1.0 ✓

A single cell spans the entire domain regardless of grading type. This makes physical sense: without multiple cells, there is no "refinement."

### Two-Cell Mesh (n_cells = 2)

**Forward/Backward:**
```
exponents = [0, 1]
max_exponent = 1
r = R^1 = R
Widths: w₀ and w₀·R → ratio exactly R ✓
```

**BothEnds/Center:**
```
exponents = [0, 0]
max_exponent = 0
Requires R = 1.0, produces uniform mesh ✓
```

### Precision Loss in Extreme Ratios

For very large R (e.g., R > 10⁶) with many cells:
- The step ratio r becomes close to 1: r ≈ 1 + ε
- Rounding errors accumulate
- The code detects non-finite or non-increasing faces and throws

Recommendation: Avoid R > 1000 or use fewer cells. For extreme refinement, decompose the domain into sub-domains with moderate ratios.

---

## Validation Guarantees

After `Make_Faces()` succeeds:

1. **Exact endpoints:** `faces[0] == domain.Start_Coord()`, `faces[n_cells] == domain.End_Coord()`
2. **Strict increase:** `faces[i] < faces[i+1]` for all i
3. **Finite representation:** All face coordinates are finite doubles
4. **Valid cell geometry:** Each cell's center is strictly inside the cell (guaranteed by `std::midpoint()` check)

These guarantees are essential: `FvMesh1D` queries cell centers and widths without re-checking validity.

---

## Usage Pattern (from FvMesh1D)

```cpp
// User provides domain, cell count, grading type, and total ratio
Domain1D domain = ...;        // e.g., [0, 10]
std::size_t n_cells = 50;
GradingType type = GradingType::Forward;
double R = 100.0;

// Step 1: Convert total ratio to growth factor
double r = grading::Convert_R_To_r(n_cells, type, R);

// Step 2: Generate face coordinates
std::vector<double> faces = grading::Make_Faces(domain, n_cells, type, r);

// Step 3: Build mesh (cell centers, widths, etc.)
// — handled by FvMesh1D —
```

---

## Key Design Decisions

1. **Two-function interface:**
   - `Convert_R_To_r()` isolates the user-visible parameter (R) from internal implementation (r)
   - Allows caching/validation at a higher level
   - Makes the mathematical transformation explicit

2. **Private implementation (`make_faces()`):**
   - Anonymous namespace hides the internal algorithm
   - Cleaner public API; details are implementation-specific

3. **Long double intermediate precision:**
   - Traded for negligible runtime cost (most modern hardware supports fast long double)
   - Significantly reduces truncation error, especially for graded meshes with many cells
   - Exact endpoint anchoring ensures error is bounded and predictable

4. **Exhaustive validation:**
   - Geometric progressions can produce NaN or infinity for unlucky combinations of R, n_cells, and r
   - Early detection prevents cascading errors downstream in cell geometry calculations

---

## Related Documentation

- **[GRADING_TYPE](/Documents/Mesh_CPP/Mesh1D/Grading_Type_CPP.md)** — Strategy enum and grading modes
- **[Mesh1D](/Documents/Mesh_CPP/Mesh1D/Mesh1D_CPP.md)** — Mesh structure and cell geometry queries (uses Grading1D internally)
- **[Domain1D](/Documents/Domain_CPP/Domain1D_CPP.md)** — Spatial domain specification and boundary representation
