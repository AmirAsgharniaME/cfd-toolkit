# Grading1D: Face Coordinate Generation Algorithms

> **C++ implementation References**
>   - `Grading Type enum class` — [grading_type.hpp](/include/cfd/mesh/grading_type.hpp)
>   - `Grading1D Function` — [grading1d.hpp](/include/cfd/mesh/mesh1d/grading1d.hpp) · [grading1d.cpp](/src/mesh/mesh1d/grading1d.cpp)

**Grading1D** is the pair of free functions that turns the grading pattern selected in [Grading_Type.md](/Documents/FVM1D/Mesh1D/Grading_Type.md) and the interval supplied by [Domain1D.md](/Documents/FVM1D/Domain1D/Domain1D.md) into the face coordinates of a one-dimensional mesh, under the constraint that the faces are finite, strictly increasing doubles that start and end exactly on the domain endpoints and enclose a representable centre in every cell. [Mesh1D.md](/Documents/FVM1D/Mesh1D/Mesh1D.md) consumes that face sequence to assemble the finite-volume mesh.

It implements the mathematical algorithms that convert a high-level grading strategy (Uniform, Forward, Backward, BothEnds, Center) into precise mesh face coordinates. It bridges the gap between user intent (expressed in `GradingType` and total cell-width ratio `R`) and the actual mesh geometry computed in `FvMesh1D` (the direct `FvMesh1D` constructor takes the per-step ratio, not `R`; see [Section 3.11](#311-relationships-to-other-components)).

The module handles two critical computational challenges:

1. **Ratio conversion**: converting the user-specified total ratio into a per-cell growth factor.
2. **Geometric progression**: distributing cell widths according to an exponential pattern while respecting exact domain boundaries.

## How to Read This Document

| Layer | Question it answers | Section |
|---|---|---|
| **1. Physics** | What does grading distribute, and why is it constrained this way? | [Section 1](#1-physics-the-distribution-of-resolution) |
| **2. Mathematics** | What sequences, invariants and arithmetic describe it? | [Section 2](#2-mathematics-geometric-progressions-on-an-interval) |
| **3. C++** | How is that description realised in code, and why is each detail there? | [Section 3](#3-c-implementation-physics-and-mathematics-in-code) |

The **map in [Section 3.2](#32-map)** links every C++ element to the paragraph that justifies it. The five pattern names are described in [Grading_Type.md](/Documents/FVM1D/Mesh1D/Grading_Type.md), and all grading mathematics needed by this document is contained in [Section 2](#2-mathematics-geometric-progressions-on-an-interval) below.

---

# 1. Physics: The Distribution of Resolution

## 1.1 What grading is

A finite-volume mesh cuts a segment into control volumes. **Grading** is the rule that decides how wide each control volume is, so that cells are small where the solution varies steeply (boundary layers, shear layers, flame fronts, source regions) and large where it is smooth. The result is the ordered set of face positions.

Two physical operations are involved:

- **Stating the resolution contrast.** The natural request is how many times wider the largest cell is than the smallest.
- **Placing the faces.** A geometric progression is built from the growth between neighbouring widths, so the faces follow from that step factor.

## 1.2 The five placements of fine cells

| Pattern | Fine cells | Typical driver |
|---|---|---|
| Uniform | nowhere in particular | no scale separation |
| Forward | at the start | inlet or wall at the start |
| Backward | at the end | outlet or wall at the end |
| Both ends | at both boundaries | two opposite walls |
| Center | in the interior | shear layer, mixing layer, flame front |

"Start" and "end" identify the boundaries at faces 0 and $N$; flow may run in either sense.

## 1.3 Why the faces are constrained

- **The end faces are the domain ends.** Boundary conditions act there; a drifted end face would move the boundary.
- **Faces advance strictly.** A zero or negative width is not a control volume and leads to division by zero.
- **Each centre lies strictly inside its cell.** Unknowns live at centres; a centre that coincides with a face gives a zero centre-to-face distance.
- **All positions are finite.** A non-finite position is not a location and contaminates every metric derived from it.

A single cell spans the entire domain regardless of grading pattern: without multiple cells there is no refinement.

## 1.4 Domain, grading and mesh

| Grading | Domain and mesh |
|---|---|
| Decides where the faces go | The domain says where the region begins and ends |
| Produces face positions only | The mesh adds centres, volumes, areas and connectivity |

## 1.5 What grading does not describe

Grading has no boundary conditions, discretisation, material data, time or units. It does not choose the pattern, the cell count or the ratio from the physics; those are the caller's decisions. It does not estimate solution error. The construction is coordinate-agnostic: the same rule applies along `x`, `r` or `θ`, and choosing the axis is the caller's job. It is one-dimensional; it does not compose multi-dimensional meshes.

---

# 2. Mathematics: Geometric Progressions on an Interval

## 2.1 Symbols and the result set

Let $\Omega = [x_0, x_1]$, $L = x_1 - x_0 > 0$, and $N$ the number of cells, indexed $p = 0,\dots,N-1$. The result is a face sequence

$$
x^{\mathrm{face}}_{0} = x_0 < x^{\mathrm{face}}_{1} < \dots < x^{\mathrm{face}}_{N} = x_1, \qquad Δx_p = x^{\mathrm{face}}_{p+1} - x^{\mathrm{face}}_{p} > 0 .
$$

$R$ is the **total** ratio (largest width over smallest), $r$ the **per-step** growth factor, $e_p$ the integer exponent of cell $p$, and $m = \max_p e_p$ the exponent span.

## 2.2 Geometric progression

A geometric series with $n$ terms and common ratio $r$ has the terms $1, r, r^2, \dots, r^{n-1}$ (term $n$ is $r^{n-1}$). Graded cell widths follow the same form: smallest cell $w_0$, next cell $w_0 r$, next $w_0 r^2$, and so on:

```
R = (largest width) / (smallest width) = r^(max_exponent)
r = R^(1 / max_exponent)
```

Here `max_exponent` is $m$:

$$
Δx_p = Δx_{\min}\, r^{e_p}, \qquad R = \frac{Δx_{\max}}{Δx_{\min}} = r^{m}, \qquad r = R^{1/m} \quad (m > 0).
$$

The widths sum to $L$. For the monotone patterns with $r > 1$ this is $L = Δx_{\min}(r^N - 1)/(r - 1)$, and for $r = 1$ it is $L = N Δx_{\min}$. All equalities between widths and ratios hold in exact arithmetic; represented widths carry rounding ([Section 2.7](#27-floating-point-facts)).

## 2.3 Exponent patterns and spans

| Pattern | $e_p$ | $m$ | Reasoning |
|---|---|---|---|
| Uniform | $0$ | $0$ | no progression; all cells identical |
| Forward | $p$ | $N-1$ | exponents $0, 1, 2, \dots, N-1$ |
| Backward | $N-1-p$ | $N-1$ | exponents $N-1, N-2, \dots, 1, 0$ (reversed) |
| BothEnds | $\min(p,\ N-1-p)$ | $\lfloor (N-1)/2 \rfloor$ | exponents peak at the centre; symmetric |
| Center | distance to the central cells (below) | $\lfloor (N-1)/2 \rfloor$ | central zeros; exponents rise away from the centre |

For Center, with $c_l = \lfloor (N-1)/2 \rfloor$ and $c_u = \lfloor N/2 \rfloor$: $e_p = c_l - p$ for $p < c_l$, $e_p = p - c_u$ for $p > c_u$, and $0$ otherwise. There are two central zeros when $N$ is even and one when $N$ is odd. For BothEnds the peak is one cell when $N$ is odd and two cells when $N$ is even.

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

## 2.4 Ratio conversion as a partial map

`Convert_R_To_r` realises

$$
(N, g, R) \longmapsto
\begin{cases}
1 & g = \text{Uniform and } R = 1, \text{ or } m = 0 \text{ and } R = 1 \\
\operatorname{fl}\big(\exp(\ln R / m)\big) & g \ne \text{Uniform},\ m > 0
\end{cases}
$$

where $g$ is the pattern and $\operatorname{fl}(\cdot)$ is rounding to `double`; $\ln$, $/$ and $\exp$ are evaluated in `long double`. The map is undefined elsewhere. For Uniform, $m = 0$, so $R^{1/m}$ is undefined: all cells identical requires $R = 1$ exactly.

| Small case | Exponents | $m$ | Consequence |
|---|---|---|---|
| $N = 1$, Forward or Backward | $[0]$ | $0$ | requires $R = 1$ |
| $N = 1$, BothEnds or Center | $[0]$ | $0$ | requires $R = 1$ |
| $N = 1$, Uniform | $[0]$ | $0$ | returns $r = 1$ (for $R = 1$) |
| $N = 2$, Forward | $[0, 1]$ | $1$ | $r = R$; widths $w_0$ and $w_0 R$ |
| $N = 2$, Backward | $[1, 0]$ | $1$ | $r = R$; widths $w_0 R$ and $w_0$ |
| $N = 2$, BothEnds or Center | $[0, 0]$ | $0$ | requires $R = 1$; uniform mesh |

The previous revision of this document summarised the two-cell monotone case as follows (Backward uses the reversed order):

```
exponents = [0, 1]
max_exponent = 1
r = R^1 = R
Widths: w₀ and w₀·R → ratio exactly R ✓
```

and the two-cell symmetric case as:

```
exponents = [0, 0]
max_exponent = 0
Requires R = 1.0, produces uniform mesh ✓
```

## 2.5 Face generation as a partial map

`Make_Faces` realises $(\Omega, N, g, r) \longmapsto (x^{\mathrm{face}}_{0}, \dots, x^{\mathrm{face}}_{N})$. With $M = \max_p (e_p \ln r)$:

$$
w_p = \exp(e_p \ln r - M), \qquad W = \sum_{p=0}^{N-1} w_p, \qquad
x^{\mathrm{face}}_{f} = \operatorname{fl}\!\Big(x_0 + L\, \frac{\sum_{p<f} w_p}{W}\Big), \quad 0<f<N,
$$

with $x^{\mathrm{face}}_{0} = x_0$ and $x^{\mathrm{face}}_{N} = x_1$ assigned exactly. Subtracting $M$ multiplies every weight by the same constant, so $w_p / W$ is unchanged; the largest weight is $1$, no weight overflows and $W \ge 1$. For Uniform every $e_p = 0$, so $r$ has no effect.

```
cumulative_weight[0] = 0
cumulative_weight[f] = sum of weights[0..f-1]

fraction[f] = cumulative_weight[f] / sum_of_all_weights

coordinate[f] = start + length * fraction[f]
```

The map is partial: it is defined only where the invariants of [Section 2.6](#26-invariants) hold. Both functions are pure; a failure returns nothing and modifies no argument.

## 2.6 Invariants

`Convert_R_To_r`, in the order of the checks:

| ID | Condition | Meaning of failure |
|---|---|---|
| **V1** | $N \ge 1$ | no control volume |
| **V2** | $R$ finite and $R \ge 1$ | not a largest-to-smallest ratio |
| **V3** | Uniform $\Rightarrow R = 1$ | equal cells cannot have contrast |
| **V4** | $g$ is a supported pattern | no exponent rule |
| **V5** | $m = 0 \Rightarrow R = 1$ | no progression can realise the contrast |
| **V6** | the `long double` $r$ is finite, positive and within `double` range | step factor not representable (finite precision) |
| **V7** | $\operatorname{fl}(r)$ is finite, positive and $\ge 1$ | rounded result unusable (finite precision) |

`Make_Faces`, in the order of the checks:

| ID | Condition | Meaning of failure |
|---|---|---|
| **V8** | $N \ge 1$ | no control volume |
| **V9** | $N$ within the vector size limits | $N+1$ faces or $N$ weights cannot be stored |
| **V10** | $r$ finite and $r > 0$ | not a growth factor |
| **V11** | $g \ne$ Uniform $\Rightarrow r \ge 1$ | the pattern would be inverted |
| **V12** | $g$ is a supported pattern | no exponent rule |
| **V13** | $x_0, x_1, L$ finite and $L > 0$ | no region |
| **V14** | every $e_p \ln r$ finite | weights undefined (finite precision) |
| **V15** | $W$ finite and $W > 0$ | widths cannot be normalised (finite precision) |
| **V16** | every $x^{\mathrm{face}}_{f}$, $f \ge 1$, finite and $> x^{\mathrm{face}}_{f-1}$ | collapsed cell (finite precision) |
| **V17** | $x^{\mathrm{face}}_{p} < \operatorname{midpoint}(x^{\mathrm{face}}_{p}, x^{\mathrm{face}}_{p+1}) < x^{\mathrm{face}}_{p+1}$, finite | no representable interior centre (finite precision) |

## 2.7 Floating-point facts

- **Spacing.** For a normal double $x$, $\operatorname{gap}(x) = 2^{\lfloor \log_2 |x| \rfloor - 52}$. It grows with $|x|$, so the smallest resolvable cell depends on where the cell sits, not only on $L$.
- **Two-ULP domain.** On $[1,\ 1 + 2^{-51}]$ with $N = 2$ the faces $1$, $1 + 2^{-52}$, $1 + 2^{-51}$ increase (V16 holds), but the first midpoint is a tie that rounds to $1$, so V17 fails.
- **Logarithmic form.** $r = \exp(\ln R / m)$ keeps the computation in `long double`; $m$ is an integer and is converted exactly for any practical cell count. Computing $R^{1/m}$ directly through a power function can amplify rounding errors, especially for small exponent spans, according to the previous revision; the code does not compare the two forms. A rounded result is still not exact: in general $\operatorname{fl}(r)^m \ne R$.
- **`long double`.** It is typically 80-bit or 128-bit, against 64 bits for `double`. The format is platform-dependent, and on some platforms it equals `double`.
- **Normalisation.** Without subtracting $M$, $\exp(e_p \ln r)$ overflows once the argument exceeds about $709.8$ in `double` (a larger limit applies to wider formats). With it, very small weights can underflow or be lost in the sum, which V16 detects.

## 2.8 Membership, equality, coordinates

The module defines no set type, membership predicate or equality operation. No tolerance enters any check: V16 and V17 are exact comparisons. The formulas are independent of the meaning of the coordinate, and no higher-dimensional form exists.

---

# 3. C++ Implementation: Physics and Mathematics in Code

## 3.1 Files and namespace

| Item | Value |
|---|---|
| Header | `include/cfd/mesh/mesh1d/grading1d.hpp` |
| Implementation | `src/mesh/mesh1d/grading1d.cpp` |
| Namespace | `cfd::mesh::grading` |

The header declares the two public functions and their contracts. The `.cpp` holds their definitions and the internal helper. `GradingType` is declared in `cfd::mesh` by `include/cfd/mesh/grading_type.hpp`.

## 3.2 Map

| C++ element | Physics ([Section 1](#1-physics-the-distribution-of-resolution)) | Mathematics ([Section 2](#2-mathematics-geometric-progressions-on-an-interval)) | Implementation role |
|---|---|---|---|
| `Convert_R_To_r` | stating the contrast ([Section 1.1](#11-what-grading-is)) | $r = R^{1/m}$, V1–V7 ([Section 2.4](#24-ratio-conversion-as-a-partial-map)) | public conversion of `R` to `r` |
| `Make_Faces` | placing the faces ([Section 1.1](#11-what-grading-is)) | weights and faces, V8–V12 ([Section 2.5](#25-face-generation-as-a-partial-map)) | public generator; builds `exponents` and `log_r` |
| `make_faces` (internal) | face constraints ([Section 1.3](#13-why-the-faces-are-constrained)) | V13–V17 ([Section 2.5](#25-face-generation-as-a-partial-map)–2.6) | normalise, accumulate, validate |
| `exponents` | pattern ([Section 1.2](#12-the-five-placements-of-fine-cells)) | $e_p$ ([Section 2.3](#23-exponent-patterns-and-spans)) | `std::vector<long double>` |
| `max_exponent` | contrast ([Section 1.1](#11-what-grading-is)) | $m$ ([Section 2.3](#23-exponent-patterns-and-spans)) | exponent span |
| `weights`, `weight_sum` | relative widths ([Section 1.1](#11-what-grading-is)) | $w_p$, $W$ ([Section 2.5](#25-face-generation-as-a-partial-map)) | temporary storage |

The two functions separate the user-visible parameter `R` from the internal parameter `r`.

## 3.3 `Convert_R_To_r`: declaration and contract

**Purpose:** transform the user-specified total cell-width ratio `R` into the per-step growth factor `r` used by `Make_Faces()`.

```cpp
double Convert_R_To_r(
    std::size_t n_cells,
    GradingType type,
    const double R)
```

The header declaration additionally carries `[[nodiscard]]`.

| Parameter | Meaning | Requirement |
|---|---|---|
| `n_cells` | number of cells | $\ge 1$ (V1) |
| `type` | grading strategy (determines the exponent span) | supported value (V4) |
| `R` | total cell-width ratio | finite, $\ge 1.0$ (V2) |

**Output:** the per-step growth factor `r` to pass to `Make_Faces()`. For the same inputs, Forward and Backward return the same value.

The steps are:

1. Validate inputs (`n_cells > 0`, `R >= 1.0`, `R` finite).
2. Handle the Uniform case: `R` must equal `1.0` (all cells identical); return `r = 1.0`.
3. Determine `max_exponent` from the grading type and cell count.
4. Compute `r = exp(log(R) / max_exponent)` using **logarithmic arithmetic** for numerical stability: `log_R = ln(R)` with `long double` precision, division by `max_exponent` (integer), then `exp()`.
5. Validate that the computed `r` is finite and representable as a `double`.
6. Return `r`.

If `max_exponent` is zero for a graded type, `R == 1.0` returns `1.0` before step 4 and any other value throws (V5).

### Definition

```cpp
double Convert_R_To_r(const std::size_t n_cells,
                              const GradingType type,
                              const double R)
{
    if (n_cells == 0U) {
        throw std::invalid_argument("1D grading requires at least one cell");
    }
    if (!std::isfinite(R) || R < 1.0) {
        throw std::invalid_argument(
            "1D total cell-width ratio must be finite and greater than or equal to 1");
    }

    if (type == GradingType::Uniform) {
        if (R != 1.0) {
            throw std::invalid_argument(
                "Uniform grading cannot produce a non-unity total cell-width ratio");
        }
        return 1.0;
    }

    std::size_t max_exponent = 0U;
    switch (type) {
    case GradingType::Forward:
    case GradingType::Backward:
        max_exponent = n_cells - 1U;
        break;
    case GradingType::BothEnds:
    case GradingType::Center:
        // Both patterns peak at floor((N - 1) / 2). For Center this differs
        // from floor(N / 2) when N is even, as confirmed by its two central
        // zero exponents.
        max_exponent = (n_cells - 1U) / 2U;
        break;
    case GradingType::Uniform:
        // Handled above; retain an exhaustive enum switch.
        break;
    default:
        throw std::invalid_argument("1D grading type is not a supported GradingType value");
    }
    if (max_exponent == 0U) {
        if (R != 1.0) {
            throw std::invalid_argument(
                "1D grading pattern has no exponent span and cannot produce a non-unity total ratio");
        }
        return 1.0;
    }

    const long double log_R =
        std::log(static_cast<long double>(R));
    const long double log_r =
        log_R / static_cast<long double>(max_exponent);
    const long double r = std::exp(log_r);
    if (!std::isfinite(r) || r <= 0.0L ||
        r > static_cast<long double>(std::numeric_limits<double>::max())) {
        throw std::invalid_argument(
            "computed 1D cell-width growth factor is not representable as a finite double");
    }

    const double result = static_cast<double>(r);
    if (!std::isfinite(result) || result <= 0.0 || result < 1.0) {
        throw std::invalid_argument(
            "computed 1D cell-width growth factor is not representable as a finite double");
    }
    return result;
}
```

| ID | Exception `std::invalid_argument`, message |
|---|---|
| V1 | `1D grading requires at least one cell` |
| V2 | `1D total cell-width ratio must be finite and greater than or equal to 1` |
| V3 | `Uniform grading cannot produce a non-unity total cell-width ratio` |
| V4 | `1D grading type is not a supported GradingType value` |
| V5 | `1D grading pattern has no exponent span and cannot produce a non-unity total ratio` |
| V6, V7 | `computed 1D cell-width growth factor is not representable as a finite double` |

The previous revision showed the Uniform rule (V3) in this condensed form. It is **not** the source text: the source nests the test and uses the longer message above.

```cpp
if (type == GradingType::Uniform && R != 1.0) {
    throw std::invalid_argument("Uniform grading cannot produce non-unity ratio");
}
```

V4 is reached only through a cast to an unnamed enumerator. V2 is checked first, so an unsupported type combined with an invalid `R` reports the ratio.

### Worked example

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

## 3.4 `Make_Faces`: declaration and contract

**Purpose:** generate the face coordinates for all cells using a geometric progression pattern.

```cpp
std::vector<double> Make_Faces(
    const geometry::Domain1D& domain,
    std::size_t n_cells,
    GradingType type,
    double r)
```

The header declaration additionally carries `[[nodiscard]]`.

| Parameter | Meaning |
|---|---|
| `domain` | `Domain1D` specifying [start, end] with finite positive length |
| `n_cells` | number of cells to create |
| `type` | grading strategy (determines the exponent pattern) |
| `r` | per-step growth factor (from `Convert_R_To_r()`); positive and finite, and $\ge 1$ for graded types |

**Output:**

- a vector of `n_cells + 1` strictly increasing face coordinates;
- first face = domain start, last face = domain end (exact);
- all interior faces strictly between the domain boundaries.

The algorithm has four phases:

| Phase | Work | Where |
|---|---|---|
| 1. Exponent generation | `exponents[p]` for cells `p = 0 … n_cells-1` ([Section 2.3](#23-exponent-patterns-and-spans)) | `Make_Faces` |
| 2. Weight normalization | raw exponents to scaled weights | `make_faces` |
| 3. Coordinate calculation | cumulative weights to fractions of the length | `make_faces` |
| 4. Validation | finite, strictly increasing faces; representable interior centres | `make_faces` |

## 3.5 `Make_Faces`: input checks and exponents

The definition is shown without its leading comment block on literal suffixes and `long double`, whose content is covered in [Section 3.7](#37-why-long-double).

```cpp
std::vector<double> Make_Faces(const geometry::Domain1D& domain,
                                  const std::size_t n_cells,
                                  const GradingType type,
                                  const double r)
{
    if (n_cells == 0U) {
        throw std::invalid_argument("1D grading requires at least one cell");
    }
    if (n_cells >= std::vector<double>{}.max_size() ||
        n_cells > std::vector<long double>{}.max_size()) {
        throw std::length_error("1D grading cell count exceeds maximum vector size");
    }
    if (!std::isfinite(r) || r <= 0.0) {
        throw std::invalid_argument("1D grading ratio must be positive and finite");
    }
    if (type != GradingType::Uniform && r < 1.0) {
        throw std::invalid_argument("graded 1D modes require a ratio greater than or equal to 1");
    }

    const std::size_t cell_count = n_cells;
    std::vector<long double> exponents(cell_count, 0.0L);
    switch (type) {
    case GradingType::Uniform:
        break;
    case GradingType::Forward:
        for (std::size_t p = 0; p < cell_count; ++p) {
            exponents[p] = static_cast<long double>(p);
        }
        break;
    case GradingType::Backward:
        for (std::size_t p = 0; p < cell_count; ++p) {
            exponents[p] = static_cast<long double>(cell_count - 1U - p);
        }
        break;
    case GradingType::BothEnds:
        for (std::size_t p = 0; p < cell_count; ++p) {
            exponents[p] = static_cast<long double>(std::min(p, cell_count - 1U - p));
        }
        break;
    case GradingType::Center: {
        const std::size_t center_lower = (cell_count - 1U) / 2U;
        const std::size_t center_upper = cell_count / 2U;
        for (std::size_t p = 0; p < cell_count; ++p) {
            const std::size_t distance = p < center_lower ? center_lower - p
                                      : p > center_upper ? p - center_upper
                                                         : 0U;
            exponents[p] = static_cast<long double>(distance);
        }
        break;
    }
    default:
        throw std::invalid_argument("1D grading type is not a supported GradingType value");
    }

    const long double log_r = std::log(static_cast<long double>(r));
    return make_faces(domain, cell_count, exponents, log_r);
}
```

| ID | Exception | Message |
|---|---|---|
| V8 | `std::invalid_argument` | `1D grading requires at least one cell` |
| V9 | `std::length_error` | `1D grading cell count exceeds maximum vector size` |
| V10 | `std::invalid_argument` | `1D grading ratio must be positive and finite` |
| V11 | `std::invalid_argument` | `graded 1D modes require a ratio greater than or equal to 1` |
| V12 | `std::invalid_argument` | `1D grading type is not a supported GradingType value` |

Uniform passes V11 with any positive finite `r`. V9 compares against `max_size()` only; an allocation within that limit can still throw `std::bad_alloc`.

## 3.6 `make_faces`: weights, coordinates, validation

The helper is in an anonymous namespace: it is an implementation detail with internal linkage, absent from the public API.

```cpp
[[nodiscard]] std::vector<double> make_faces(const geometry::Domain1D& domain,
                                             const std::size_t cell_count,
                                             const std::vector<long double>& exponents,
                                             const long double log_r)
{
    const double start = domain.Start_Coord();
    const double end = domain.End_Coord();
    const double length = domain.Length();
    if (!std::isfinite(start) || !std::isfinite(end) || !std::isfinite(length) ||
        length <= 0.0) {
        throw std::invalid_argument("1D grading requires a finite positive domain");
    }

    std::vector<double> faces(cell_count + 1U);
    faces.front() = start;
    faces.back() = end;

    long double largest_log_weight = 0.0L;
    for (const long double exponent : exponents) {
        const long double log_weight = exponent * log_r;
        if (!std::isfinite(log_weight)) {
            throw std::invalid_argument("1D grading ratio produces non-finite cell weights");
        }
        largest_log_weight = std::max(largest_log_weight, log_weight);
    }

    std::vector<long double> weights(cell_count);
    long double weight_sum = 0.0L;
    for (std::size_t p = 0; p < cell_count; ++p) {
        weights[p] = std::exp(exponents[p] * log_r - largest_log_weight);
        weight_sum += weights[p];
    }
    if (!std::isfinite(weight_sum) || weight_sum <= 0.0L) {
        throw std::invalid_argument("1D grading could not normalize cell widths");
    }

    // The exact endpoints are anchored by direct assignment above. Long
    // double stabilizes the intermediate weight sums and fraction evaluations.
    long double cumulative_weight = 0.0L;
    for (std::size_t f = 1U; f < cell_count; ++f) {
        cumulative_weight += weights[f - 1U];
        const long double fraction = cumulative_weight / weight_sum;
        const long double coordinate = static_cast<long double>(start) +
                                       static_cast<long double>(length) * fraction;
        faces[f] = static_cast<double>(coordinate);
    }


    for (std::size_t f = 1; f < faces.size(); ++f) {
        const std::size_t p = f - 1U;
        if (!std::isfinite(faces[f]) || !(faces[f] > faces[p])) {
            throw std::invalid_argument(
                "1D grading faces are not representable as increasing doubles");
        }
    }

    for (std::size_t f = 0; f < cell_count; ++f) {
        const double center = std::midpoint(faces[f], faces[f + 1U]);
        if (!std::isfinite(center) || !(faces[f] < center) ||
            !(center < faces[f + 1U])) {
            std::ostringstream message;
            message.imbue(std::locale::classic());
            message << std::setprecision(std::numeric_limits<double>::max_digits10)
                    << "1D grading cell center is not representable strictly inside cell at index "
                    << f << " [face[" << f << "]=" << faces[f] << ", center=" << center
                    << ", face[" << (f + 1U) << "]=" << faces[f + 1U] << ']';
            throw std::invalid_argument(message.str());
        }
    }
    return faces;
}
```

| Lines of logic | Invariant | Exception `std::invalid_argument`, message |
|---|---|---|
| domain check | V13 | `1D grading requires a finite positive domain` |
| `log_weight` check | V14 | `1D grading ratio produces non-finite cell weights` |
| `weight_sum` check | V15 | `1D grading could not normalize cell widths` |
| face loop | V16 | `1D grading faces are not representable as increasing doubles` |
| centre loop | V17 | `1D grading cell center is not representable strictly inside cell at index ` followed by the details |

V13–V15 are defensive: a valid `Domain1D` and the checked `r` already make them hold for practical cell counts. V16 and V17 are the checks that extreme inputs actually reach.

**Phase 2.** The previous revision summarised the weight as:

```cpp
weight[p] = exp(exponent[p] * log(r) - largest_log_weight)
```

The `-largest_log_weight` term prevents overflow of `exp()` for large exponents and large `r`, does not change the relative weights (they are divided by their sum), and maintains precision across the range ([Section 2.5](#25-face-generation-as-a-partial-map)).

**Phase 3.** Treating each cell as a weight handles all five patterns with one accumulation loop, including the symmetric ones, which are not a single geometric series. Only the interior faces use the formula.

**Phase 4.** It verifies that all faces are finite, that `faces[i] < faces[i+1]` (equality is rejected), and that every cell midpoint is representable strictly inside its cell. This protects the cell geometry computed in `FvMesh1D` from numerical pathologies.

**Diagnostics.** The V17 message is imbued with `std::locale::classic()`, so the decimal point does not depend on the user's locale, and uses `std::setprecision(max_digits10)` (17), so distinct doubles print distinctly. On the two-ULP domain of [Section 2.7](#27-floating-point-facts) the message is:

```
1D grading cell center is not representable strictly inside cell at index 0 [face[0]=1, center=1, face[1]=1.0000000000000002]
```

## 3.7 Why `long double`

Intermediate calculations use `long double` (typically 80- or 128-bit) instead of `double` (64-bit), for three reasons:

1. **Accumulation error:** summing cell weights iteratively can amplify rounding errors at lower precision.
2. **Fraction evaluation:** the division `cumulative_weight / weight_sum` benefits from extra precision.
3. **Exact endpoint anchoring:** `faces[0] = start` and `faces[n_cells] = end` are assigned directly, so rounding error is confined to the interior faces, where it is acceptable and controlled.

Each result is cast back to `double`; the extra intermediate precision reduces truncation error at the `double` level. The benefit depends on the platform format ([Section 2.7](#27-floating-point-facts)).

## 3.8 Qualifiers

| Qualifier | Meaning here |
|---|---|
| `[[nodiscard]]` | a discarded result is a mistake; the functions have no other effect |
| `const` on by-value parameters | the definition does not modify its copy; it does not change the signature |
| `const geometry::Domain1D&` | the domain is read, not stored or modified |
| no `noexcept` | invalid input and allocation failure are reported by exceptions |
| no `constexpr` | the functions are run-time only |

The mutation pattern is trivial: there is no object state. A failed call returns no vector and leaves the arguments unchanged ([Section 2.5](#25-face-generation-as-a-partial-map)).

## 3.9 Guarantees after success

After `Make_Faces()` succeeds:

| Guarantee | Statement |
|---|---|
| Exact endpoints | `faces[0] == domain.Start_Coord()`, `faces[n_cells] == domain.End_Coord()` |
| Strict increase | `faces[i] < faces[i+1]` for all `i` |
| Finite representation | all face coordinates are finite doubles |
| Valid cell geometry | each cell's centre is strictly inside the cell (checked with `std::midpoint()`) |

The previous revision states that these guarantees are essential because `FvMesh1D` queries cell centres and widths without re-checking validity. The queries do not re-check, but the `FvMesh1D` **constructor** does validate finiteness, widths and centres again while building the geometry.

## 3.10 Design decisions

| Decision | Alternative not taken | Why (see also) |
|---|---|---|
| Two-function interface | one function taking `R` | isolates the user-visible `R` from the internal `r`, allows caching or validation at a higher level, makes the transformation explicit ([Section 2.4](#24-ratio-conversion-as-a-partial-map)) |
| Private `make_faces()` in an anonymous namespace | public helper | hides the algorithm and keeps the public API small ([Section 3.6](#36-make_faces-weights-coordinates-validation)) |
| Exponent array plus one generator | one formula per pattern | a single weight algorithm serves all patterns ([Section 2.5](#25-face-generation-as-a-partial-map)) |
| `long double` intermediates | `double` only | less truncation error, notably for many cells, at a negligible runtime cost per the previous revision (most modern hardware supports fast `long double`) ([Section 3.7](#37-why-long-double)) |
| Largest-weight normalisation | raw powers | no overflow ([Section 2.7](#27-floating-point-facts)) |
| Exact endpoint assignment | accumulate to the end | error is bounded to interior faces and predictable ([Section 1.3](#13-why-the-faces-are-constrained)) |
| Logarithmic conversion | direct power | numerical stability ([Section 2.7](#27-floating-point-facts)) |
| Exhaustive validation | trust the progression | geometric progressions can yield non-finite or collapsed values for unlucky `R`, `n_cells`, `r`; early detection prevents cascading errors in cell geometry ([Section 2.6](#26-invariants)) |

## 3.11 Relationships to other components

- **`GradingType`** selects the exponent rule ([Section 2.3](#23-exponent-patterns-and-spans)).
- **`Domain1D`** supplies the endpoints and length.
- **`FvMesh1D`** graded constructor calls `Make_Faces` and passes its `grading_ratio` argument **unchanged as `r`**. It does not call `Convert_R_To_r`. Its header comment describes the argument as the ratio between end-cell and start-cell widths, which does not match this behaviour.
- A successful result is only a face vector; centres, volumes and areas are built by `FvMesh1D`.

The complete handoff is therefore:

1. [Domain1D.md](/Documents/FVM1D/Domain1D/Domain1D.md) supplies $[x_0,x_1]$ and $L$.
2. [Grading_Type.md](/Documents/FVM1D/Mesh1D/Grading_Type.md) selects the pattern $g$.
3. `Convert_R_To_r()` turns a requested total ratio $R$ into the per-step factor $r$.
4. `Make_Faces()` turns $(\Omega,N,g,r)$ into $x^{\mathrm{face}}_{0},\dots,x^{\mathrm{face}}_{N}$.
5. [Mesh1D.md](/Documents/FVM1D/Mesh1D/Mesh1D.md) turns that face sequence into cells, centres, volumes, areas, orientation and topology.

The previous revision presented the following as the usage pattern "from `FvMesh1D`". It is a caller-side sequence, not what the constructor does:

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

## 3.12 Common pitfalls and best practices

### Pitfall: passing a total ratio where `r` is expected

```cpp
FvMesh1D mesh(Domain1D(0.0, 1.0), 5, GradingType::Forward, 16.0);
// r = 16, so the largest/smallest width ratio is 16^4 = 65536, not 16
```

*Best practice:* pass `grading::Convert_R_To_r(5, GradingType::Forward, 16.0)`, which is `2` ([Section 2.4](#24-ratio-conversion-as-a-partial-map), [Section 3.11](#311-relationships-to-other-components)).

### Pitfall: a ratio that a symmetric pattern cannot express

```cpp
auto faces = grading::Make_Faces(Domain1D(0.0, 1.0), 2, GradingType::Center, 3.0);
// succeeds with {0, 0.5, 1}: both exponents are 0, so r has no effect
```

*Best practice:* use `Convert_R_To_r`, which rejects a non-unity `R` when `m = 0` ([Section 2.4](#24-ratio-conversion-as-a-partial-map)).

### Pitfall: assuming Uniform rejects a ratio in `Make_Faces`

```cpp
auto faces = grading::Make_Faces(Domain1D(0.0, 1.0), 2, GradingType::Uniform, 0.5);
// succeeds with {0, 0.5, 1}; only Convert_R_To_r requires R == 1
```

*Best practice:* do not rely on `Make_Faces` to detect an unintended ratio with Uniform ([Section 2.5](#25-face-generation-as-a-partial-map)).

### Pitfall: extreme ratios and many cells

```cpp
auto a = grading::Make_Faces(Domain1D(0.0, 1.0), 40, GradingType::Forward, 10.0);   // succeeds
auto b = grading::Make_Faces(Domain1D(0.0, 1.0), 40, GradingType::Backward, 10.0);  // throws (V16)
```

The fine cells of `a` lie near `0`, where doubles are dense; those of `b` lie near `1`, where the gap is about $10^{-16}$.

The previous revision describes this regime as follows: for very large `R` (e.g. `R > 10⁶`) with many cells, the step ratio becomes close to 1 (`r ≈ 1 + ε`), rounding errors accumulate, and the code detects non-finite or non-increasing faces and throws. Its recommendation is to avoid `R > 1000` or use fewer cells, and for extreme refinement to decompose the domain into sub-domains with moderate ratios. Two qualifications apply: `r = R^(1/m)` is close to 1 only when `m` is large compared with $\ln R$, and the code imposes no `R > 1000` limit; acceptance depends on the represented faces (V16, V17).

*Best practice:* check the pattern, cell count, ratio and domain position together and handle the exception ([Section 2.7](#27-floating-point-facts)).

### Pitfall: expecting exact ratios or symmetry

```cpp
auto faces = grading::Make_Faces(Domain1D(0.0, 1.0), 6, GradingType::Center, 2.0);
// mirrored widths and ratios are subject to rounding
```

*Best practice:* compare computed widths with a tolerance; only the endpoints are exact ([Section 2.7](#27-floating-point-facts)).

## 3.13 Worked example: BothEnds with 8 cells and R = 20

Domain `[0, 1]`, `n_cells = 8`, `type = BothEnds`, `R = 20`. Here `max_exponent = 3`, so `Convert_R_To_r()` returns $r = 20^{1/3} \approx 2.7144$.

| Cell | Exponent | Width (approximate) |
|---|---|---|
| 0, 7 | 0 | 0.016086 |
| 1, 6 | 1 | 0.043665 |
| 2, 5 | 2 | 0.118524 |
| 3, 4 | 3 | 0.321725 |

| Face | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|---|
| Coordinate | 0 | 0.016086 | 0.059751 | 0.178275 | 0.5 | 0.821725 | 0.940249 | 0.983914 | 1 |

### Values recorded in the previous revision (incorrect)

The previous revision gave `r ≈ 1.520` and the figures below. They do not follow from the source: `1.520^3 ≈ 3.51`, not 20; the listed widths sum to about 0.901, not 1.0; and face 4 of a symmetric mesh on `[0, 1]` is 0.5, not 0.4507. They are kept here as a record only.

```
exponents = [0, 1, 2, 3, 3, 2, 1, 0]
              ↑                     ↑
           refined                refined
           at start               at end
```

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

```
x^{\mathrm{face}}_{0} = 0.0000  (start)
x^{\mathrm{face}}_{1} = 0.0540
x^{\mathrm{face}}_{2} = 0.1361
x^{\mathrm{face}}_{3} = 0.2609
x^{\mathrm{face}}_{4} = 0.4507  (domain center, by symmetry)
x^{\mathrm{face}}_{5} = 0.6405
x^{\mathrm{face}}_{6} = 0.7653
x^{\mathrm{face}}_{7} = 0.8474
x^{\mathrm{face}}_{8} = 1.0000  (end)
```

## 3.14 Usage example

```cpp
#include "cfd/geometry/domain/domain1d.hpp"
#include "cfd/mesh/grading_type.hpp"
#include "cfd/mesh/mesh1d/fv_mesh1d.hpp"
#include "cfd/mesh/mesh1d/grading1d.hpp"

#include <iostream>
#include <stdexcept>
#include <vector>

int main()
{
    using cfd::geometry::Domain1D;
    using cfd::mesh::FvMesh1D;
    using cfd::mesh::GradingType;
    namespace grading = cfd::mesh::grading;

    try {
        const Domain1D domain(0.0, 10.0);
        const double r = grading::Convert_R_To_r(50, GradingType::Forward, 100.0);
        const std::vector<double> faces =
            grading::Make_Faces(domain, 50, GradingType::Forward, r);
        const FvMesh1D mesh(domain, 50, GradingType::Forward, r);

        std::cout << faces.size() << ' '
                  << mesh.Cell_Volume(49) / mesh.Cell_Volume(0) << '\n';
    } catch (const std::invalid_argument& error) {
        std::cerr << error.what() << '\n';
        return 1;
    } catch (const std::length_error& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
```

The module has no higher-dimensional form; a caller applies it to one coordinate direction at a time.

## Summary

- **Physics:** grading decides where a segment is resolved finely while keeping its ends and positive control volumes ([Section 1](#1-physics-the-distribution-of-resolution)).
- **Mathematics:** widths are $Δx_{\min} r^{e_p}$, with $R = r^{m}$ and invariants V1–V17 ([Section 2](#2-mathematics-geometric-progressions-on-an-interval)).
- **C++:** `Convert_R_To_r` converts `R` to `r`; `Make_Faces` builds exponents and delegates weights, faces and validation to `make_faces` ([Section 3](#3-c-implementation-physics-and-mathematics-in-code)).

**Key takeaways:**

- `R` is the total ratio and `r` the per-step factor; `FvMesh1D` takes `r`.
- The span is `n-1` for Forward and Backward, and `⌊(n-1)/2⌋` for BothEnds and Center.
- Endpoints are exact; interior faces are rounded.
- Extreme inputs are rejected by representability checks, not by a fixed ratio limit.

Continue with [Mesh1D.md](/Documents/FVM1D/Mesh1D/Mesh1D.md), which documents how the generated face sequence becomes the complete finite-volume mesh.
