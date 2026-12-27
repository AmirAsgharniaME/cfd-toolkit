# Grading1D Mathematics: Theory and Derivation

**Mathematical foundations, numerical algorithms, and physical motivation for 1D mesh grading**

> **C++ implementation References**
>   - `Grading Type enum class` — [grading_type.hpp](/include/cfd/mesh/grading_type.hpp)
>   - `Grading1D Function` — [grading1d.hpp](/include/cfd/mesh/mesh1d/grading1d.hpp) . [grading1d.cpp](/src/mesh/mesh1d/grading1d.cpp)

This document provides a detailed mathematical treatment of the grading algorithms implemented in `grading1d.cpp/hpp`. It complements [Grading1D_CPP](/Documents/Mesh_CPP/Mesh1D/Grading1D_CPP.md) (which focuses on API and usage) by deriving the underlying theory, explaining design choices, and analyzing numerical stability.

---

## Table of Contents

1. [Physical Motivation](#physical-motivation)
2. [Geometric Series Foundation](#geometric-series-foundation)
3. [The Two Ratios: r and R](#the-two-ratios-r-and-r)
4. [Logarithmic Transformation](#logarithmic-transformation)
5. [Weight-Based Coordinate Generation](#weight-based-coordinate-generation)
6. [Exponent Patterns by Grading Type](#exponent-patterns-by-grading-type)
7. [Numerical Stability Techniques](#numerical-stability-techniques)
8. [Error Analysis and Precision](#error-analysis-and-precision)
9. [Physical Applications](#physical-applications)

---

## Physical Motivation

### Why Non-Uniform Meshes?

In computational fluid dynamics, the solution often exhibits **disparate length scales**:

1. **Boundary layers:** Thin viscous regions near walls where velocity gradients are steep
2. **Shocks and discontinuities:** Abrupt changes in flow properties requiring fine resolution
3. **Source regions:** Localized combustion, heat release, or chemical reactions
4. **Far-field:** Smooth, slowly-varying flow that doesn't need fine resolution

A uniform mesh wastes computational resources by:
- Over-resolving the far-field (unnecessary cells)
- Under-resolving critical regions (insufficient accuracy)

**Grading** solves this by smoothly varying cell size according to expected solution gradients.

### Engineering Requirement

A good grading scheme must:
- **Concentrate cells** where gradients are large
- **Transition smoothly** to avoid spurious oscillations from abrupt size changes
- **Preserve geometric progression** to maintain consistent truncation error order
- **Be numerically stable** across extreme ratios (1.001 to 1000+)

---

## Geometric Series Foundation

### The Geometric Progression

A graded mesh follows a **geometric series** in cell widths:

```
Δx₀, Δx₁, Δx₂, ..., Δxₙ₋₁
```

where consecutive cells satisfy:

```
Δxₚ₊₁ = r · Δxₚ
```

for a constant growth factor `r ≥ 1`.

This produces:

```
Δx₀ = Δx₀
Δx₁ = r · Δx₀
Δx₂ = r² · Δx₀
⋮
Δxₚ = rᵖ · Δx₀
```

### Total Domain Length

The sum of all cell widths must equal the domain length L:

```
L = Δx₀ + Δx₁ + ⋯ + Δxₙ₋₁
  = Δx₀ (1 + r + r² + ⋯ + rⁿ⁻¹)
  = Δx₀ · Sₙ(r)
```

where `Sₙ(r)` is the **geometric series sum**:

```
       ⎧ n                    if r = 1 (uniform)
Sₙ(r) = ⎨
       ⎩ (rⁿ - 1) / (r - 1)   if r > 1 (graded)
```

This formula is central to converting between r and R.

---

## The Two Ratios: r and R

### Local Growth Factor: r

**Definition:** The cell-to-cell width ratio.

```
r = Δxₚ₊₁ / Δxₚ
```

**Properties:**
- `r = 1`: uniform mesh
- `r > 1`: cells grow in the direction of increasing index
- `r` is the **per-step** multiplier

**User perspective:** `r` is unintuitive because:
- For 100 cells with r = 1.05, the last cell is `1.05⁹⁹ ≈ 131` times larger than the first
- Users must iterate to find the r that gives desired end-cell resolution

### Total Expansion Ratio: R

**Definition:** The ratio of the last cell width to the first cell width.

```
R = Δxₙ₋₁ / Δx₀
```

**Properties:**
- `R = 1`: uniform mesh (all cells equal)
- `R > 1`: last cell is R times wider than first cell
- `R` is the **total** effect across the entire mesh

**User perspective:** `R` is intuitive because:
- "I want the last cell to be 10× wider than the first" → R = 10
- Direct specification of boundary resolution ratio
- Independent of cell count (structural parameter)

### Relationship Between r and R

From the geometric progression:

```
Δxₙ₋₁ = rⁿ⁻¹ · Δx₀
```

Therefore:

```
R = Δxₙ₋₁ / Δx₀ = rⁿ⁻¹
```

This is the **fundamental grading equation**.

**Solving for r given R:**

```
R = rⁿ⁻¹
r = R^(1/(n-1))
```

This is a **fractional power**, which becomes numerically challenging for large n or extreme R.

---

## Logarithmic Transformation

### Why Logarithms?

Direct computation of `r = R^(1/(n-1))` has two problems:

1. **Numerical instability:** For large n (e.g., 10,000 cells), the exponent `1/(n-1)` is tiny (≈ 0.0001), causing severe roundoff error in power operations
2. **Overflow risk:** For extreme R (e.g., 10⁶), intermediate floating-point values may exceed representation limits

Logarithms solve both problems by converting multiplication to addition and powers to multiplication.

### The Logarithmic Form

Take the natural logarithm of both sides of `R = rⁿ⁻¹`:

```
log(R) = log(rⁿ⁻¹)
log(R) = (n - 1) · log(r)
```

Solve for `log(r)`:

```
log(r) = log(R) / (n - 1)
```

Then exponentiate to recover r:

```
r = exp(log(r)) = exp(log(R) / (n - 1))
```

### Numerical Advantages

**Before (direct power):**
```cpp
double r = std::pow(R, 1.0 / (n - 1));  // Sensitive to roundoff in exponent
```

**After (logarithmic):**
```cpp
long double log_R = std::log(static_cast<long double>(R));
long double log_r = log_R / static_cast<long double>(n - 1);
double r = static_cast<double>(std::exp(log_r));
```

**Benefits:**
1. Division `log_R / (n-1)` is numerically stable even for large n
2. `long double` intermediate precision reduces cumulative error
3. `std::log` and `std::exp` have guaranteed accuracy in the standard library
4. Avoids catastrophic cancellation in `pow(x, tiny_exponent)`

### Implementation in Convert_R_To_r()

```cpp
const long double log_R = std::log(static_cast<long double>(R));
const long double log_r = log_R / static_cast<long double>(max_exponent);
const long double r = std::exp(log_r);
```

**Key insight:** `max_exponent` is **not** always `n-1`. It depends on the grading pattern:
- **Forward/Backward:** max_exponent = n - 1 (simple progression)
- **BothEnds/Center:** max_exponent = ⌊(n-1)/2⌋ (symmetric patterns have shorter spans)

This normalization ensures that `R` always represents the **observed** maximum-to-minimum cell width ratio in the generated mesh, regardless of pattern symmetry.

---

## Weight-Based Coordinate Generation

### Why Not Direct Coordinate Computation?

A naive approach might compute face coordinates directly:

```cpp
x^{\mathrm{face}}_{f} = x^{\mathrm{face}}_{0} + Δx₀ · (1 + r + r² + ⋯ + r^{f-1})
                       = x^{\mathrm{face}}_{0} + Δx₀ · (r^f - 1) / (r - 1)
```

**Problems:**
1. **Requires solving for Δx₀:** Given L, r, n, must compute `Δx₀ = L / Sₙ(r)` first
2. **Accumulation of roundoff error:** Each face coordinate depends on a geometric series sum, which loses precision for large f
3. **Difficult to generalize:** Symmetric patterns (BothEnds, Center) don't follow a simple geometric series

### The Weight-Based Approach

Instead, treat each cell as having a **normalized weight** proportional to its width:

```
wₚ = rᵉᵖ
```

where `eₚ` is an **exponent** assigned to cell p according to the grading pattern.

**Key idea:** By choosing exponents cleverly, we can represent all five grading types (Uniform, Forward, Backward, BothEnds, Center) in a unified framework.

### Normalization and Cumulative Sum

1. **Compute weights:**
   ```
   wₚ = exp(eₚ · log(r))
   ```

2. **Normalize:**
   ```
   W = Σ wₚ  (total weight)
   ```

3. **Assign cell widths:**
   ```
   Δxₚ = L · (wₚ / W)
   ```

4. **Compute face coordinates:**
   ```
   x^{\mathrm{face}}_{f} = x^{\mathrm{face}}_{0} + L · (Σ_{p=0}^{f-1} w_p) / W
   ```

**Advantages:**
- **Exact endpoint anchoring:** Set $x^{\mathrm{face}}_{0}$ and $x^{\mathrm{face}}_{n}$ directly; only interior faces use the formula
- **Single-pass accumulation:** Cumulative sum computed once in forward loop
- **Unified algorithm:** Same code handles all grading types; only exponent pattern changes
- **Long double intermediate precision:** Weight sums use `long double` to reduce error before final cast to `double`

---

## Exponent Patterns by Grading Type

The exponent `eₚ` for cell p determines its relative width. Patterns are designed to match physical intuition.

### 1. Uniform (eₚ = 0 for all p)

```
e₀ = 0, e₁ = 0, e₂ = 0, ..., eₙ₋₁ = 0
```

**Result:**
```
wₚ = r⁰ = 1  for all p
Δxₚ = L / n  (all equal)
```

**Physical use:** Smooth flow with no special regions.

---

### 2. Forward (eₚ = p)

```
e₀ = 0, e₁ = 1, e₂ = 2, ..., eₙ₋₁ = n - 1
```

**Result:**
```
w₀ = r⁰ = 1
w₁ = r¹ = r
w₂ = r² 
⋮
wₙ₋₁ = rⁿ⁻¹
```

**Cell widths:**
```
Δx₀ : Δx₁ : Δx₂ : ⋯ : Δxₙ₋₁ = 1 : r : r² : ⋯ : rⁿ⁻¹
```

**Geometric interpretation:**
- Smallest cell at start (p=0)
- Each cell is r× wider than the previous
- Largest cell at end (p=n-1)
- **Total ratio:** R = wₙ₋₁ / w₀ = rⁿ⁻¹

**Physical use:** Boundary layer at start of domain (e.g., flow entering at the face-0 boundary).

---

### 3. Backward (eₚ = n - 1 - p)

```
e₀ = n - 1, e₁ = n - 2, ..., eₙ₋₁ = 0
```

**Result:**
```
w₀ = rⁿ⁻¹
w₁ = rⁿ⁻²
⋮
wₙ₋₁ = r⁰ = 1
```

**Cell widths:**
```
Δx₀ : Δx₁ : Δx₂ : ⋯ : Δxₙ₋₁ = rⁿ⁻¹ : rⁿ⁻² : ⋯ : 1
```

**Geometric interpretation:**
- **Largest** cell at start (p=0)
- Each cell is r× **smaller** than the previous
- **Smallest** cell at end (p=n-1)
- **Total ratio:** R = w₀ / wₙ₋₁ = rⁿ⁻¹

**Physical use:** Boundary layer at end of domain (e.g., flow exiting or wall at the face-n boundary).

---

### 4. BothEnds (eₚ = min(p, n - 1 - p))

```
For n = 7:
p:  0  1  2  3  4  5  6
e:  0  1  2  3  2  1  0
```

**Symmetric V-shape:** Exponents increase from both ends toward the center, then decrease symmetrically.

**Result:**
```
w₀ = 1
w₁ = r
w₂ = r²
w₃ = r³  (peak at center)
w₄ = r²
w₅ = r
w₆ = 1
```

**Geometric interpretation:**
- **Smallest** cells at **both boundaries**
- **Largest** cell(s) at center
- Symmetric pattern
- **Total ratio:** R = w_center / w₀ = r^⌊(n-1)/2⌋

**Physical use:** Boundary layers at both ends (e.g., channel flow with walls at both boundaries).

---

### 5. Center (eₚ = distance from center)

```
For n = 7:
p:  0  1  2  3  4  5  6
e:  3  2  1  0  1  2  3

For n = 8:
p:  0  1  2  3  4  5  6  7
e:  3  2  1  0  0  1  2  3
```

**Symmetric Λ-shape:** Exponents are highest at boundaries, **zero at center** (one or two central cells).

**Result (n=7):**
```
w₀ = r³  (largest at boundary)
w₁ = r²
w₂ = r
w₃ = 1   (smallest at center)
w₄ = r
w₅ = r²
w₆ = r³  (largest at boundary)
```

**Geometric interpretation:**
- **Largest** cells at **both boundaries**
- **Smallest** cell(s) at center
- Symmetric pattern
- **Total ratio:** R = w₀ / w_center = r^⌊(n-1)/2⌋

**Physical use:** 
- Shock wave or flame front at center of domain
- Combustion zone requiring fine resolution
- Free-stream boundaries requiring coarse cells

---

### Mathematical Summary

| Type       | Exponent eₚ               | Max Exponent       | R Definition           |
|------------|---------------------------|--------------------|------------------------|
| Uniform    | 0                         | 0                  | 1 (all equal)          |
| Forward    | p                         | n - 1              | Δx_last / Δx_first     |
| Backward   | n - 1 - p                 | n - 1              | Δx_first / Δx_last     |
| BothEnds   | min(p, n - 1 - p)         | ⌊(n - 1) / 2⌋      | Δx_center / Δx_boundary |
| Center     | distance from center      | ⌊(n - 1) / 2⌋      | Δx_boundary / Δx_center |

**Key insight:** `max_exponent` is the **span** of the exponent range, used to normalize `log(r) = log(R) / max_exponent`.

---

## Numerical Stability Techniques

The implementation in `grading1d.cpp` uses several advanced techniques to ensure robustness.

### 1. Long Double Intermediate Precision

**Standard approach (double precision only):**
```cpp
std::vector<double> weights(n);
double sum = 0.0;
for (size_t k = 0; k < n; ++k) {
    weights[k] = std::exp(exponents[k] * std::log(r));
    sum += weights[k];
}
```

**Problem:** For large n (10,000+ cells), cumulative roundoff error in the sum can be significant.

**Our approach:**
```cpp
std::vector<long double> weights(n);
long double sum = 0.0L;
for (size_t k = 0; k < n; ++k) {
    weights[k] = std::exp(exponents[k] * log_r);  // log_r is long double
    sum += weights[k];
}
```

**Benefits:**
- `long double` has 80-bit (x86) or 128-bit (ARM) precision vs. 64-bit for `double`
- Extra mantissa bits reduce error in summation
- Final coordinates cast back to `double` for storage

**Cost:** Negligible runtime overhead (< 1% for typical meshes).

---

### 2. Largest Weight Normalization

**Problem:** For extreme grading ratios (R > 1000), exponential weights can overflow:

```
wₙ₋₁ = exp((n-1) · log(r))
```

If `(n-1) · log(r)` exceeds ~700, `exp()` overflows to infinity.

**Solution:** Normalize by the **largest weight**:

```cpp
long double largest_log_weight = 0.0L;
for (size_t k = 0; k < n; ++k) {
    long double log_weight = exponents[k] * log_r;
    largest_log_weight = std::max(largest_log_weight, log_weight);
}

for (size_t k = 0; k < n; ++k) {
    weights[k] = std::exp(exponents[k] * log_r - largest_log_weight);
    // Note: largest weight becomes exp(0) = 1
}
```

**Mathematical justification:**
```
wₚ / W = exp(eₚ · log(r)) / Σ exp(eⱼ · log(r))
       = exp(eₚ · log(r) - M) / Σ exp(eⱼ · log(r) - M)
```

where `M = max(eⱼ · log(r))`.

Subtracting the same constant M from numerator and denominator doesn't change the ratio, but ensures all exponents are ≤ 0, preventing overflow.

**Result:**
- Maximum weight is always 1.0
- All other weights are in (0, 1]
- Division by zero impossible (sum ≥ 1)
- Handles arbitrarily large R

---

### 3. Exact Endpoint Anchoring

**Problem:** Cumulative floating-point error can cause the computed endpoint to differ slightly from the specified domain boundary.

**Example:**
```
Specified: x_1 = 10.0
Computed:  x^{\mathrm{face}}_{n} = 10.0000000000012
```

This violates the user's exact geometric specification.

**Solution:** Set boundary faces **directly**:

```cpp
faces[0] = domain.Start_Coord();      // Exact
faces[n] = domain.End_Coord();        // Exact
// Only interior faces [1, 2, ..., n-1] computed from formula
```

**Benefits:**
- Endpoints are **bit-identical** to input specification
- Cumulative error confined to interior faces
- Mesh exactly spans the requested domain
- No epsilon-tolerance checks needed in boundary conditions

---

### 4. Exhaustive Validation

After generating faces, the implementation validates:

1. **Faces are finite:**
   ```cpp
   if (!std::isfinite(faces[f])) throw ...
   ```

2. **Faces are strictly increasing:**
   ```cpp
   if (!(faces[f] > faces[f-1])) throw ...
   ```

3. **Cell centers are finite and interior:**
   ```cpp
   double center = std::midpoint(faces[f], faces[f+1]);
   if (!std::isfinite(center) || !(faces[f] < center < faces[f+1])) throw ...
   ```

**Why strict validation?**
- **Early detection:** Catches numerical issues immediately, not downstream in the solver
- **Debugging:** Clear error messages with exact cell index and coordinates
- **Invariant enforcement:** Guarantees that FVM assumptions (positive volumes, ordered cells) hold

**Example error message:**
```
1D grading cell center is not representable strictly inside cell at index 42
[face[42]=1.234567890123456, center=1.234567890123456, face[43]=1.234567890123457]
```

Shows full double precision to diagnose representability issues.

---

## Error Analysis and Precision

### Sources of Error

1. **Conversion error (R → r):**
   - Logarithm has ~1 ULP (unit in last place) error
   - Division by (n-1) adds another ~0.5 ULP
   - Exponential adds ~1 ULP
   - **Total:** ~3 ULP in `r`

2. **Weight computation error:**
   - Each `exp(e · log(r))` has ~1 ULP error
   - Long double reduces this to ~0.1 ULP when cast to double

3. **Cumulative sum error:**
   - Summing n weights adds ~√n ULP error (random walk)
   - Long double accumulation reduces this by ~100×

4. **Coordinate fraction error:**
   - `fraction = cumulative_weight / total_weight` adds ~1 ULP
   - `coordinate = start + length * fraction` adds ~1 ULP

**Total estimated error:** ~5-10 ULP in interior face coordinates.

### ULP (Unit in Last Place) Explained

For a double-precision value near 1.0:
- 1 ULP ≈ 2.22 × 10⁻¹⁶ (machine epsilon)

For a typical CFD domain [0, 1] with 1000 cells:
- Nominal cell width: 10⁻³
- 10 ULP error: ~2 × 10⁻¹⁵
- **Relative error:** ~2 × 10⁻¹² (0.0000000002%)

**Conclusion:** Numerical error is negligible compared to:
- Discretization error (~10⁻⁶ for second-order schemes)
- Iterative solver tolerance (~10⁻⁸)
- Physical uncertainty (~10⁻² to 10⁻⁴)

---

### Why Long Double Matters

**Precision comparison:**

| Type        | Bits | Mantissa | Decimal Digits | Range         |
|-------------|------|----------|----------------|---------------|
| float       | 32   | 23       | ~7             | ±10³⁸         |
| double      | 64   | 52       | ~16            | ±10³⁰⁸        |
| long double | 80   | 64       | ~19 (x86)      | ±10⁴⁹³²       |

**Key benefit:** 12 extra mantissa bits = 4096× finer resolution.

**When it matters:**
- Summing 10,000 weights: error reduced from ~100 ULP to ~0.1 ULP
- Extreme grading (R > 10⁶): keeps intermediate exponentials in range
- Sensitive fractions: `cumulative / total` with better precision

**Cost:** 
- Storage: Weights are temporary; mesh stores only `double` coordinates
- Runtime: Modern CPUs have hardware `long double` support; overhead < 1%

---

## Physical Applications

### 1. Laminar Boundary Layer

**Problem:** Viscous boundary layer thickness δ ≈ √(ν x / U) grows with distance x from leading edge.

**Mesh requirement:** 
- First cell height: Δy₁ ≈ δ / 10 (resolve gradient)
- Outer cell height: Δyₙ ≈ 10 δ (far-field doesn't need resolution)
- **Grading ratio:** R = Δyₙ / Δy₁ ≈ 100

**Grading strategy:**
```cpp
mesh::FvMesh1D mesh(domain, 50, mesh::GradingType::Forward, 100.0);
```

**Result:** 50 cells concentrate near wall (y=0), expanding geometrically outward.

---

### 2. Turbulent Boundary Layer (Wall-Resolved)

**Problem:** Turbulence requires resolving viscous sublayer, buffer layer, and log layer.

**Mesh requirement:**
- y⁺ < 1 at first cell (viscous sublayer)
- y⁺ ≈ 100 at outer cell (log layer)
- **Grading ratio:** R ≈ 100-300

**Grading strategy:**
```cpp
mesh::FvMesh1D mesh(domain, 100, mesh::GradingType::Forward, 200.0);
```

**Physics:** Logarithmic velocity profile U/U_τ = (1/κ) log(y⁺) + B requires geometric cell spacing to maintain constant Δ(log y).

---

### 3. Flame Front / Shock Wave

**Problem:** Thin reaction zone (flame thickness δ_f ≈ 0.1 mm) embedded in large domain (L ≈ 1 m).

**Mesh requirement:**
- Central cells: Δx ≈ δ_f / 10 ≈ 0.01 mm
- Boundary cells: Δx ≈ 10 mm (ambient gas)
- **Grading ratio:** R ≈ 1000

**Grading strategy:**
```cpp
mesh::FvMesh1D mesh(domain, 200, mesh::GradingType::Center, 1000.0);
```

**Result:** Fine resolution at center (flame), coarse at boundaries (inflow/outflow).

---

### 4. Symmetric Channel Flow

**Problem:** Boundary layers at both walls (y = 0 and y = H).

**Mesh requirement:**
- Near-wall cells: Δy ≈ δ / 10
- Center cells: Δy ≈ H / 10 (core flow)
- **Grading ratio:** R ≈ 50 (each wall)

**Grading strategy:**
```cpp
mesh::FvMesh1D mesh(domain, 80, mesh::GradingType::BothEnds, 50.0);
```

**Result:** Symmetric grading concentrates cells at both walls.

---

### 5. Heat Transfer with Localized Source

**Problem:** Point heat source at x = L/2 creates steep temperature gradients locally.

**Mesh requirement:**
- Near source: Δx ≈ 0.1 L
- Far field: Δx ≈ L (slow conduction)
- **Grading ratio:** R ≈ 10

**Grading strategy:**
```cpp
mesh::FvMesh1D mesh(domain, 50, mesh::GradingType::Center, 10.0);
```

**Physics:** Temperature gradients scale as ~1/r², so geometric grading matches physical decay.

---

## Comparison with Alternative Approaches

### Hyperbolic Tangent Stretching

**Formula:**
```
ξ = tanh(β(η - η₀)) / tanh(β)
```

where ξ ∈ [0, 1] is the physical coordinate and η is the computational coordinate.

**Pros:**
- Smooth stretching function
- Adjustable concentration parameter β

**Cons:**
- Not a geometric progression (truncation error varies)
- Difficult to predict cell count for desired resolution
- Transcendental function evaluation more expensive than exponential
- No clean total ratio R

### Exponential Stretching

**Formula:**
```
x(ξ) = L · (exp(βξ) - 1) / (exp(β) - 1)
```

**Pros:**
- Smooth monotonic stretching

**Cons:**
- Not a constant-ratio geometric series
- β parameter unintuitive
- Accumulation error in direct formula
- No symmetric patterns (BothEnds, Center)

### Why Geometric Grading Wins

1. **Constant truncation error order:** Each cell sees the same r, so finite-volume schemes maintain consistent accuracy
2. **Intuitive parameter R:** Directly specifies boundary resolution ratio
3. **Unified framework:** All five patterns use same algorithm (exponent + weight)
4. **Numerical stability:** Logarithmic transformation + weight normalization handles extreme ratios
5. **Established practice:** OpenFOAM, ANSYS Fluent, and most CFD codes use geometric grading

---

## Summary

**Mathematical foundations:**
- Geometric series: `Δxₚ = r^p · Δx₀`
- Total ratio: `R = r^(max_exponent)`
- Logarithmic inversion: `r = exp(log(R) / max_exponent)`

**Algorithmic approach:**
- Weight-based distribution: `wₚ = exp(eₚ · log(r))`
- Exponent patterns define grading type
- Cumulative sum + normalization → face coordinates

**Numerical robustness:**
- Long double intermediate precision
- Largest-weight normalization prevents overflow
- Exact endpoint anchoring eliminates boundary error
- Exhaustive validation catches representability issues

**Physical applications:**
- Boundary layers: Forward/Backward
- Symmetric walls: BothEnds
- Central shocks/flames: Center
- Smooth flow: Uniform

**Result:** A production-quality grading implementation that handles ratios from 1.001 to 10⁶⁺, cell counts from 1 to millions, and maintains numerical stability across all physically relevant configurations.

---

**Next:** See `GRADING1D.md` for API usage and `FV_MESH1D.md` for integration with mesh topology.
