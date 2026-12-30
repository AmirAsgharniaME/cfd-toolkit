# Grading1D: Face Coordinate Generation Algorithms

> **C++ implementation References**
>   - `Grading Type enum class` — [grading_type.hpp](../../../include/cfd/mesh/grading_type.hpp)
>   - `Grading1D Function` — [grading1d.hpp](../../../include/cfd/mesh/mesh1d/grading1d.hpp) · [grading1d.cpp](../../../src/mesh/mesh1d/grading1d.cpp)

**Grading1D** provides free functions that turns the grading pattern selected in [Grading_Type.md](Grading_Type.md) and the interval supplied by [Domain1D.md](../Domain1D/Domain1D.md) into the face coordinates of a one-dimensional mesh, under the constraint that the faces are finite, strictly increasing doubles that start and end exactly on the domain endpoints and enclose a representable centre in every cell. [Mesh1D.md](Mesh1D.md) consumes that face sequence to assemble the finite-volume mesh.

It implements the mathematical algorithms that convert a high-level grading strategy (Uniform, Forward, Backward, BothEnds, Center) into precise mesh face coordinates. It bridges the gap between user intent (expressed in `GradingType` and $R$) and the actual mesh geometry computed in `FvMesh1D` (the direct `FvMesh1D` constructor takes $r$; see [Section 3.14](#314-relationships-to-other-components)).

The five entry points accept two ratio inputs (local and total), two width inputs (minimum and maximum), and one anchored minimum-width input. The module handles two critical computational challenges:

1. **Ratio conversion**: converting the user-specified $R$ into $r$.
2. **Geometric progression**: distributing cell widths according to an exponential pattern while respecting exact domain boundaries.

## How to Read This Document

The layers answer different questions, and each public function is addressed across the three layers.

| Layer | Question it answers | Section |
|---|---|---|
| **1. Physics** | What does grading distribute, and why is it constrained this way? | [Section 1](#1-physics-the-distribution-of-resolution) |
| **2. Mathematics** | What sequences, invariants and arithmetic describe it? | [Section 2](#2-mathematics-geometric-progressions-on-an-interval) |
| **3. C++** | How is that description realised in code, and why is each detail there? | [Section 3](#3-c-implementation-physics-and-mathematics-in-code) |

The **map in [Section 3.2](#32-map)** links every C++ element to the paragraph that justifies it. The five pattern names are described in [Grading_Type.md](Grading_Type.md), and all grading mathematics needed by this document is contained in [Section 2](#2-mathematics-geometric-progressions-on-an-interval) below. Shared notation is in the [symbol registry](../../CFD_Symbol_Registry.md).

---

# 1. Physics: The Distribution of Resolution

## 1.1 What grading is

A finite-volume mesh cuts a segment into control volumes. **Grading** is the rule that decides how wide each control volume is, so that cells are small where the solution varies steeply (boundary layers, shear layers, flame fronts, source regions) and large where it is smooth. The result is the ordered set of face positions.

Two physical operations are involved:

- **Stating the resolution contrast.** The natural request is how many times wider the largest cell is than the smallest.
- **Placing the faces.** Cell weights use $r$ as the factor per exponent step; neighbouring widths may have equal exponents or lie on opposite sides of a pattern.

## 1.2 The five placements of fine cells

| Pattern | Fine cells | Typical driver |
|---|---|---|
| Uniform | nowhere in particular | no scale separation |
| Forward | at the start | inlet or wall at the start |
| Backward | at the end | outlet or wall at the end |
| Both ends | at both boundaries | two opposite walls |
| Center | in the interior | shear layer, mixing layer, flame front |

"Start" and "end" identify the boundaries at faces 0 and $N_c$; flow may run in either sense.

An index-range anchor identifies where the finest cells lie, independently of the coordinate lengths. Depending on the anchor, one cell or two adjacent cells share the minimum width; selecting that placement remains separate from the geometric extent ([Section 3.8](#38-make_faces_with_min_width_at-declaration-and-contract)).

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

Grading has no boundary conditions, discretisation, material data, time or units. It does not choose the pattern, $N_c$ or the ratio from the physics; those are the caller's decisions. It does not estimate solution error. The construction is coordinate-agnostic: the same rule applies along `x`, `r` or `θ`, and choosing the axis is the caller's job. It is one-dimensional; it does not compose multi-dimensional meshes.

---

# 2. Mathematics: Geometric Progressions on an Interval

## 2.1 Symbols and the result set

Let $N_c$ be the number of cells; see [mesh counts and indices](../../CFD_Symbol_Registry.md#mesh-counts-and-indices) and [domain notation](../../CFD_Symbol_Registry.md#domain-and-boundary). The domain, its length and the cell indices are:

$$
\Omega = [x_0, x_1], \qquad L = x_1 - x_0 > 0, \qquad c = 0,\dots,N_c-1.
$$

The result is a face sequence:

$$
x^{\mathrm{face}}_{0} = x_0 < x^{\mathrm{face}}_{1} < \dots < x^{\mathrm{face}}_{N_c} = x_1, \qquad Δx_c = x^{\mathrm{face}}_{c+1} - x^{\mathrm{face}}_{c} > 0 .
$$

The face count is $N_f=N_c+1$ in this 1D subdivision. The [grading ratios](../../CFD_Symbol_Registry.md#grading-ratios) are $r$ per exponent step and $R$ for the largest-to-smallest width contrast; $g$ selects the pattern. Here $e_c$ is the exponent of cell $c$, $S = \max_c e_c$ is the exponent span, $c_0$ is the anchor position in the index range, $Δx_c$ is a cell width, and $L$ is the domain length; see [grading indices and exponents](../../CFD_Symbol_Registry.md#grading-indices-and-exponents). The anchor position may lie between two integer cell indices. For symmetric or anchored patterns, $r$ applies to an exponent step; adjacent widths can be equal or change direction.

## 2.2 Geometric progression

A geometric series with $n$ terms and common ratio $r$ has the terms:

$$
1, r, r^2, \dots, r^{n-1}.
$$

Graded cell widths follow the same form, beginning with $w_0$:

$$
w_0,\quad w_0 r,\quad w_0 r^2,\quad \dots
$$

The local and total ratios are related by:

```
R = (largest width) / (smallest width) = r^(max_exponent)
r = R^(1 / max_exponent)
```

Here `max_exponent` is $S$:

$$
Δx_c = Δx_{\min}\, r^{e_c}, \qquad R = \frac{Δx_{\max}}{Δx_{\min}} = r^{S}, \qquad r = R^{1/S} \quad (S > 0).
$$

The widths sum to $L$. For the monotone patterns:

$$
L =
\begin{cases}
Δx_{\min}(r^{N_c} - 1)/(r - 1), & r > 1, \\
N_c Δx_{\min}, & r = 1.
\end{cases}
$$

All equalities between widths and ratios hold in exact arithmetic; represented widths carry rounding ([Section 2.7](#27-floating-point-facts)).

## 2.3 Exponent patterns and spans

| Pattern | $e_c$ | $S$ | Reasoning |
|---|---|---|---|
| Uniform | $0$ | $0$ | no progression; all cells identical |
| Forward | $c$ | $N_c-1$ | exponents $0, 1, 2, \dots, N_c-1$ |
| Backward | $N_c-1-c$ | $N_c-1$ | exponents $N_c-1, N_c-2, \dots, 1, 0$ (reversed) |
| BothEnds | $\min(c,\ N_c-1-c)$ | $\lfloor (N_c-1)/2 \rfloor$ | exponents peak at the centre; symmetric |
| Center | distance to the central cells (below) | $\lfloor (N_c-1)/2 \rfloor$ | central zeros; exponents rise away from the centre |

For Center, define the central indices and exponents as:

$$
c_l = \lfloor (N_c-1)/2 \rfloor, \qquad c_u = \lfloor N_c/2 \rfloor,
$$

$$
e_c = \begin{cases}
c_l - c, & c < c_l, \\
c - c_u, & c > c_u, \\
0, & \text{otherwise}.
\end{cases}
$$

There are two central zeros when $N_c$ is even and one when $N_c$ is odd. For BothEnds the peak is one cell when $N_c$ is odd and two cells when $N_c$ is even. In Forward grading, the source's `exponents[p] = p` maps to $e_c=c$, giving $0$ at $c=0$ and $N_c-1$ at $c=N_c-1$.

```
Uniform:
  exponents = [0, 0, 0, ..., 0]

Forward:
  exponents = [0, 1, 2, ..., N_c-1]
  Cells grow as: width, width·r, width·r², ..., width·r^(N_c-1)

Backward:
  exponents = [N_c-1, N_c-2, ..., 2, 1, 0]
  Refined at end; cells grow backward

BothEnds:
  exponents = [0, 1, 2, ..., k, ..., 2, 1, 0]  where k = ⌊(N_c-1)/2⌋
  Symmetric: refined at both ends, coarse in middle

Center:
  exponents = [..., 1, 0, 0, 1, ...]
  Two central cells have exponent 0 when N_c is even
  One central cell has exponent 0 when N_c is odd
  Exponents increase away from center
```

## 2.4 Ratio conversion as a partial map

The total-ratio entry point internally realises

$$
(N_c, g, R) \longmapsto
\begin{cases}
1 & g = \text{Uniform and } R = 1, \text{ or } S = 0 \text{ and } R = 1 \\
\operatorname{fl}\big(\exp(\ln R / S)\big) & g \ne \text{Uniform},\ S > 0
\end{cases}
$$

where $g$ is the pattern and $\operatorname{fl}(\cdot)$ is rounding to `double`; $\ln$, $/$ and $\exp$ are evaluated in `long double`. The map is undefined elsewhere. For Uniform, $S = 0$, so $R^{1/S}$ is undefined: all cells identical requires $R = 1$ exactly.

| Small case | Exponents | $S$ | Consequence |
|---|---|---|---|
| $N_c = 1$, Forward or Backward | $[0]$ | $0$ | requires $R = 1$ |
| $N_c = 1$, BothEnds or Center | $[0]$ | $0$ | requires $R = 1$ |
| $N_c = 1$, Uniform | $[0]$ | $0$ | uses $r = 1$ internally (for $R = 1$) |
| $N_c = 2$, Forward | $[0, 1]$ | $1$ | $r = R$; widths $w_0$ and $w_0 R$ |
| $N_c = 2$, Backward | $[1, 0]$ | $1$ | $r = R$; widths $w_0 R$ and $w_0$ |
| $N_c = 2$, BothEnds or Center | $[0, 0]$ | $0$ | requires $R = 1$; uniform mesh |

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

`Make_Faces_With_Local_Ratio` realises $(\Omega, N_c, g, r) \longmapsto (x^{\mathrm{face}}_{0}, \dots, x^{\mathrm{face}}_{N_c})$. With $M = \max_c (e_c \ln r)$:

$$
w_c = \exp(e_c \ln r - M), \qquad W = \sum_{c=0}^{N_c-1} w_c, \qquad
x^{\mathrm{face}}_{f} = \operatorname{fl}\!\Big(x_0 + L\, \frac{\sum_{c<f} w_c}{W}\Big), \quad 0<f<N_c,
$$

with $x^{\mathrm{face}}_{0} = x_0$ and $x^{\mathrm{face}}_{N_c} = x_1$ assigned exactly. Subtracting $M$ multiplies every weight by the same constant, so $w_c / W$ is unchanged; the largest weight is $1$, no weight overflows and $W \ge 1$. For Uniform every $e_c = 0$, so $r$ has no effect.

```
cumulative_weight[0] = 0
cumulative_weight[f] = sum of weights[0..f-1]

fraction[f] = cumulative_weight[f] / sum_of_all_weights

coordinate[f] = start + length * fraction[f]
```

The map is partial: it is defined only where the invariants of [Section 2.6](#26-invariants) hold. Both functions are pure; a failure returns nothing and modifies no argument.

A prescribed minimum width fixes the resolution of the refined cell or cells identified by the zero exponents in [Section 2.3](#23-exponent-patterns-and-spans). Define:

$$
w_{\min}=Δx_{\min}, \qquad s=\log r, \qquad \sum_q \exp(e_q s)=L/w_{\min}.
$$

If at least one exponent is positive, the derivative is positive:

$$
\sum_q e_q\exp(e_q s)>0.
$$

The sum is strictly increasing and a root, when admissible, is unique. The computed faces are rounded to `double`, so their represented widths can differ from the requested width ([Section 2.7](#27-floating-point-facts)).

For a requested maximum width $C=Δx_{\max}$, the largest exponent is $S$:

$$
C=\frac{Lr^S}{\sum_q r^{e_q}}, \qquad
\frac{L}{C}=\sum_q r^{e_q-S}=\sum_q\exp(-(S-e_q)s).
$$

For positive $S$ this sum strictly decreases with $s$, so the admissible root is unique. Its limiting value is the number of cells with exponent $S$; that count determines the pattern's mathematical limiting width ([Section 3.7](#37-make_faces_with_max_width-declaration-and-contract)).

For the anchored entry point, define:

$$
c_0=a(N_c-1), \quad a\in[0,1], \quad d_c=|c-c_0|, \quad e'_c=d_c-\min_q d_q.
$$

At least one cell has $e'_c=0$; in the exact-arithmetic model its minimum width $w_{\min}$ satisfies:

$$
L/w_{\min}=\sum_q r^{e'_q}.
$$

When some $e'_c>0$ this sum strictly increases with $\log r$; for zero span it is constant and only uniform widths are possible ([Section 3.8](#38-make_faces_with_min_width_at-declaration-and-contract)).

## 2.6 Invariants

`Make_Faces_With_Total_Ratio`, after the domain check (V13), in the order of the checks:

| ID | Condition | Meaning of failure |
|---|---|---|
| **V1** | $N_c \ge 1$ | no control volume |
| **V2** | $R$ finite and $R \ge 1$ | not a largest-to-smallest ratio |
| **V3** | $g$ is a supported pattern | no exponent rule |
| **V4** | Uniform $\Rightarrow R = 1$ | equal cells cannot have contrast |
| **V5** | $S = 0 \Rightarrow R = 1$ | no progression can realise the contrast |
| **V6** | the `long double` $r$ is finite, positive and within `double` range | $r$ not representable (finite precision) |
| **V7** | $\operatorname{fl}(r)$ is finite, positive and $\ge 1$, and exceeds 1 when $R > 1$ | rounded result unusable (finite precision) |

`Make_Faces_With_Local_Ratio`, in the order of the checks:

| ID | Condition | Meaning of failure |
|---|---|---|
| **V8** | $N_c \ge 1$ | no control volume |
| **V9** | $N_c$ within the vector size limits | $N_c+1$ faces or $N_c$ weights cannot be stored |
| **V10** | $r$ finite and $r > 0$ | not a growth factor |
| **V11** | $g \ne$ Uniform $\Rightarrow r \ge 1$ | the pattern would be inverted |
| **V12** | $g$ is a supported pattern | no exponent rule |
| **V13** | $x_0, x_1, L$ finite and $L > 0$ | no region |
| **V14** | every $e_c \ln r$ finite | weights undefined (finite precision) |
| **V15** | $W$ finite and $W > 0$ | widths cannot be normalised (finite precision) |
| **V16** | every $x^{\mathrm{face}}_{f}$, $f \ge 1$, finite and $> x^{\mathrm{face}}_{f-1}$ | collapsed cell (finite precision) |
| **V17** | $x^{\mathrm{face}}_{c} < \operatorname{midpoint}(x^{\mathrm{face}}_{c}, x^{\mathrm{face}}_{c+1}) < x^{\mathrm{face}}_{c+1}$, finite | no representable interior centre (finite precision) |

The width entry points also validate in a specific order before generating faces:

| Entry point | Checks in order |
|---|---|
| Minimum width | Domain, cell count, width bounds, vector capacity, pattern, uniform tolerance, exponent span, derived ratio, faces and centres. |
| Maximum width | Domain, cell count, vector capacity, pattern, width lower bound, exponent span, pattern cap, uniform tolerance, derived ratio, faces and centres. Zero-span patterns check the uniform tolerance before the cap. |
| Anchored minimum width | Domain, cell count, anchor, pattern and `BothEnds` exclusion, width bounds, vector capacity, uniform tolerance, exponent span, derived ratio, faces and centres. |

## 2.7 Floating-point facts

- **Spacing.** For a normal double $x$, $\operatorname{gap}(x) = 2^{\lfloor \log_2 |x| \rfloor - 52}$. It grows with $|x|$, so the smallest resolvable cell depends on where the cell sits, not only on $L$.
- **Two-ULP domain.** On $[1,\ 1 + 2^{-51}]$ with $N_c = 2$ the faces $1$, $1 + 2^{-52}$, $1 + 2^{-51}$ increase (V16 holds), but the first midpoint is a tie that rounds to $1$, so V17 fails.
- **Logarithmic form.** $r = \exp(\ln R / S)$ keeps the computation in `long double`; $S$ is an integer for the typed profiles and is converted exactly for any practical $N_c$. Computing $R^{1/S}$ directly through a power function can amplify rounding errors, especially for small exponent spans, according to the previous revision; the code does not compare the two forms. A rounded result is still not exact: in general $\operatorname{fl}(r)^S \ne R$.
- **`long double`.** It is typically 80-bit or 128-bit, against 64 bits for `double`. The format is platform-dependent, and on some platforms it equals `double`.
- **Normalisation.** Without subtracting $M$, $\exp(e_c \ln r)$ overflows once the argument exceeds about $709.8$ in `double` (a larger limit applies to wider formats). With it, very small weights can underflow or be lost in the sum, which V16 detects.

## 2.8 Membership, equality, coordinates

The module defines no set type, membership predicate or equality operation. The previous revision stated that no tolerance enters any check; that is incorrect for the width-based entry points, which use a relative uniform-width tolerance of $10^{-12}$. V16 and V17 remain exact comparisons. The formulas are independent of the meaning of the coordinate, and no higher-dimensional form exists.

---

# 3. C++ Implementation: Physics and Mathematics in Code

## 3.1 Files and namespace

| Item | Value |
|---|---|
| Header | `include/cfd/mesh/mesh1d/grading1d.hpp` |
| Implementation | `src/mesh/mesh1d/grading1d.cpp` |
| Namespace | `cfd::mesh::grading` |

The header declares five public functions and their contracts: two accept ratios, two accept widths, and one accepts an anchored minimum width. The `.cpp` holds their definitions and internal helpers. The module has no stored state; a failed call returns no result and changes no argument. `GradingType` is declared in `cfd::mesh` by `include/cfd/mesh/grading_type.hpp`.

## 3.2 Map

| C++ element | Physics ([Section 1](#1-physics-the-distribution-of-resolution)) | Mathematics ([Section 2](#2-mathematics-geometric-progressions-on-an-interval)) | Implementation role |
|---|---|---|---|
| `Make_Faces_With_Min_Width_At` | fixed indexed placement of fine cells ([Section 1.2](#12-the-five-placements-of-fine-cells)) | normalized anchor exponents and minimum-width root ([Section 2.5](#25-face-generation-as-a-partial-map)) | solve for `r` and pass the same exponents to `make_faces` ([Section 3.8](#38-make_faces_with_min_width_at-declaration-and-contract)) |
| `Make_Faces_With_Max_Width` | prescribed coarse-cell resolution ([Section 1.2](#12-the-five-placements-of-fine-cells)) | widest width and shifted exponent sum ([Section 2.5](#25-face-generation-as-a-partial-map)) | solve internally for `r`, then generate faces ([Section 3.7](#37-make_faces_with_max_width-declaration-and-contract)) |
| `Make_Faces_With_Min_Width` | prescribed fine-cell resolution ([Section 1.2](#12-the-five-placements-of-fine-cells)) | positive minimum width, normalised sum and unique root ([Section 2.5](#25-face-generation-as-a-partial-map)) | solve internally for `r`, then generate faces ([Section 3.6](#36-make_faces_with_min_width-declaration-and-contract)) |
| `Make_Faces_With_Total_Ratio` | stating the contrast ([Section 1.1](#11-what-grading-is)) | $r = R^{1/S}$, V1–V7 ([Section 2.4](#24-ratio-conversion-as-a-partial-map)) | internal conversion of `R` to `r` and face generation |
| `Make_Faces_With_Local_Ratio` | placing the faces ([Section 1.1](#11-what-grading-is)) | weights and faces, V8–V12 ([Section 2.5](#25-face-generation-as-a-partial-map)) | public generator; builds `exponents` and `log_r` |
| `make_exponents` (internal) | pattern ([Section 1.2](#12-the-five-placements-of-fine-cells)) | $e_c$ ([Section 2.3](#23-exponent-patterns-and-spans)) | shared exponent sequence for generation and root finding |
| `make_faces` (internal) | face constraints ([Section 1.3](#13-why-the-faces-are-constrained)) | V13–V17 ([Section 2.5](#25-face-generation-as-a-partial-map)–2.6) | normalise, accumulate, validate |
| `exponents` | pattern ([Section 1.2](#12-the-five-placements-of-fine-cells)) | $e_c$ ([Section 2.3](#23-exponent-patterns-and-spans)) | `std::vector<long double>` |
| `max_exponent` | contrast ([Section 1.1](#11-what-grading-is)) | $S$ ([Section 2.3](#23-exponent-patterns-and-spans)) | exponent span |
| `weights`, `weight_sum` | relative widths ([Section 1.1](#11-what-grading-is)) | $w_c$, $W$ ([Section 2.5](#25-face-generation-as-a-partial-map)) | temporary storage |

The entry points distinguish $R$, $r$, minimum and maximum cell widths, and an indexed anchor fraction for a minimum width. The $R$ and width entry points derive $r$ internally.

## 3.3 `Make_Faces_With_Local_Ratio`: declaration and contract

**Purpose:** generate the face coordinates for all cells using a geometric progression pattern.

```cpp
std::vector<double> Make_Faces_With_Local_Ratio(
    const geometry::Domain1D& domain,
    std::size_t n_cells,
    GradingType grading_type,
    double local_ratio);
```

The header declaration additionally carries `[[nodiscard]]`.

| Parameter | Meaning |
|---|---|
| `domain` | `Domain1D` specifying [start, end] with finite positive length |
| `n_cells` | $N_c$ to create |
| `grading_type` | grading strategy $g$ (determines the exponent pattern) |
| `local_ratio` | $r$ supplied directly by the caller; positive and finite, and $\ge 1$ for graded types |

**Output:**

- a vector of `n_cells + 1` strictly increasing face coordinates;
- first face = domain start, last face = domain end (exact);
- all interior faces strictly between the domain boundaries.

The algorithm has four phases:

| Phase | Work | Where |
|---|---|---|
| 1. Exponent generation | `exponents[p]` for cells `p = 0 … n_cells-1` ([Section 2.3](#23-exponent-patterns-and-spans)) | `make_exponents`, called by `Make_Faces_With_Local_Ratio` |
| 2. Weight normalization | raw exponents to scaled weights | `make_faces` |
| 3. Coordinate calculation | cumulative weights to fractions of the length | `make_faces` |
| 4. Validation | finite, strictly increasing faces; representable interior centres | `make_faces` |

## 3.4 `Make_Faces_With_Local_Ratio`: input checks and exponents

The current definition is shown after the historical snippet; the precision choices are covered in [Section 3.10](#310-why-long-double). The extracted `make_exponents` helper preserves the pattern calculations shown in [Section 2.3](#23-exponent-patterns-and-spans) and is also used by the width solver.

The following snippet was recorded in the previous revision and uses outdated implementation details; the current definition follows it.

```cpp
std::vector<double> Make_Faces_With_Local_Ratio(const geometry::Domain1D& domain,
                                  const std::size_t n_cells,
                                  const GradingType grading_type,
                                  const double local_ratio)
{
    const double& r = local_ratio;
    validate_grading_input(ValidationStage::CellCount, domain, n_cells, grading_type);
    if (n_cells >= std::vector<double>{}.max_size() ||
        n_cells > std::vector<long double>{}.max_size()) {
        throw std::length_error("1D grading cell count exceeds maximum vector size");
    }
    validate_grading_input(ValidationStage::LocalRatio, domain, n_cells, grading_type, r);

    const std::vector<long double> exponents = make_exponents(n_cells, grading_type);
    validate_grading_input(ValidationStage::Type, domain, n_cells, grading_type);

    const long double log_r = std::log(static_cast<long double>(r));
    validate_grading_input(ValidationStage::Domain, domain, n_cells, grading_type);
    return make_faces(domain, n_cells, exponents, log_r);
}
```

Current definition from `grading1d.cpp`:

```cpp
std::vector<double> Make_Faces_With_Local_Ratio(const geometry::Domain1D& domain,
                                  const std::size_t n_cells,
                                  const GradingType grading_type,
                                  const double local_ratio)
{
    const double& r = local_ratio;
    validate_cell_count(n_cells);
    validate_vector_capacity(n_cells);
    validate_local_ratio(grading_type, r);

    const std::vector<long double> exponents = make_exponents(n_cells, grading_type);
    validate_grading_type(grading_type);

    const long double log_r = std::log(static_cast<long double>(r));
    validate_domain(domain);
    return make_faces(domain, n_cells, exponents, log_r);
}
```


The shared exponent builder retains the pattern-specific calculations:

```cpp
[[nodiscard]] std::vector<long double> make_exponents(const std::size_t n_cells,
                                                       const GradingType grading_type)
{
    std::vector<long double> exponents(n_cells, 0.0L);
    switch (grading_type) {
    case GradingType::Uniform:
        break;
    case GradingType::Forward:
        for (std::size_t p = 0; p < n_cells; ++p) {
            exponents[p] = static_cast<long double>(p);
        }
        break;
    case GradingType::Backward:
        for (std::size_t p = 0; p < n_cells; ++p) {
            exponents[p] = static_cast<long double>(n_cells - 1U - p);
        }
        break;
    case GradingType::BothEnds:
        for (std::size_t p = 0; p < n_cells; ++p) {
            exponents[p] = static_cast<long double>(std::min(p, n_cells - 1U - p));
        }
        break;
    case GradingType::Center: {
        const std::size_t center_lower = (n_cells - 1U) / 2U;
        const std::size_t center_upper = n_cells / 2U;
        for (std::size_t p = 0; p < n_cells; ++p) {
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
    return exponents;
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

## 3.5 `Make_Faces_With_Total_Ratio`: declaration and contract

This entry point takes the largest cell width divided by the smallest as `total_ratio`, denoted $R$. For exact widths, $R = r^S$, where $S$ is the largest exponent: zero for Uniform, $N_c-1$ for Forward and Backward, and $\lfloor(N_c-1)/2\rfloor$ for BothEnds and Center ([Section 2.3](#23-exponent-patterns-and-spans)). The factor $r$ denotes one exponent-step growth, so it differs from the total contrast $R$.

For $S > 0$, the closed form is:

$$
\log r = \log R / S, \qquad r = \exp(\log r).
$$

The code evaluates `log1p(static_cast<long double>(R) - 1.0L)` in `long double` to preserve significant digits near one. It rejects a non-finite or unrepresentable factor and a factor that rounds to exactly `1.0` when $R > 1$, using the existing growth-factor diagnostic. It does not clamp or silently generate a uniform mesh.

Uniform and every zero-span case, including one cell and BothEnds or Center with fewer than three cells, require exactly $R = 1.0$; no tolerance is applied. The domain, $N_c$, ratio and pattern are validated before delegation. Conversion is internal; no separate conversion step is needed. The returned faces and geometric validation follow the local-ratio entry point ([Section 3.3](#33-make_faces_with_local_ratio-declaration-and-contract)).

```cpp
[[nodiscard]] std::vector<double> Make_Faces_With_Total_Ratio(
    const geometry::Domain1D& domain,
    std::size_t n_cells,
    GradingType grading_type,
    double total_ratio);
```

The following snippet was recorded in the previous revision and uses outdated implementation details; the current definition follows it.

```cpp
std::vector<double> Make_Faces_With_Total_Ratio(const geometry::Domain1D& domain,
                                               const std::size_t n_cells,
                                               const GradingType grading_type,
                                               const double total_ratio)
{
    const double& R = total_ratio;
    validate_grading_input(ValidationStage::Domain, domain, n_cells, grading_type);
    validate_grading_input(ValidationStage::CellCount, domain, n_cells, grading_type);
    if (!std::isfinite(R) || R < 1.0) {
        throw std::invalid_argument(
            "1D total cell-width ratio must be finite and greater than or equal to 1");
    }
    validate_grading_input(ValidationStage::Type, domain, n_cells, grading_type);

    if (grading_type == GradingType::Uniform) {
        if (R != 1.0) {
            throw std::invalid_argument(
                "Uniform grading cannot produce a non-unity total cell-width ratio");
        }
        return Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, 1.0);
    }

    std::size_t max_exponent = 0U;
    switch (grading_type) {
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
        return Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, 1.0);
    }

    const long double log_R =
        std::log1p(static_cast<long double>(R) - 1.0L);
    const long double log_r =
        log_R / static_cast<long double>(max_exponent);
    const long double r = std::exp(log_r);
    validate_grading_input(ValidationStage::DerivedRatio, domain, n_cells, grading_type, r, R > 1.0);
    const double result = static_cast<double>(r);
    return Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, result);
}
```

Current definition from `grading1d.cpp`:

```cpp
std::vector<double> Make_Faces_With_Total_Ratio(const geometry::Domain1D& domain,
                                               const std::size_t n_cells,
                                               const GradingType grading_type,
                                               const double total_ratio)
{
    const double& R = total_ratio;
    validate_domain(domain);
    validate_cell_count(n_cells);
    if (!std::isfinite(R) || R < 1.0) {
        throw std::invalid_argument(
            "1D total cell-width ratio must be finite and greater than or equal to 1");
    }
    validate_grading_type(grading_type);

    if (grading_type == GradingType::Uniform) {
        if (R != 1.0) {
            throw std::invalid_argument(
                "Uniform grading cannot produce a non-unity total cell-width ratio");
        }
        return Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, 1.0);
    }

    std::size_t max_exponent = 0U;
    switch (grading_type) {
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
        return Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, 1.0);
    }

    const long double log_R =
        std::log1p(static_cast<long double>(R) - 1.0L);
    const long double log_r =
        log_R / static_cast<long double>(max_exponent);
    const long double r = std::exp(log_r);
    validate_derived_ratio(r, R > 1.0);
    const double result = static_cast<double>(r);
    return Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, result);
}
```

| ID | Exception `std::invalid_argument`, message |
|---|---|
| V1 | `1D grading requires at least one cell` |
| V2 | `1D total cell-width ratio must be finite and greater than or equal to 1` |
| V3 | `1D grading type is not a supported GradingType value` |
| V4 | `Uniform grading cannot produce a non-unity total cell-width ratio` |
| V5 | `1D grading pattern has no exponent span and cannot produce a non-unity total ratio` |
| V6, V7 | `computed 1D cell-width growth factor is not representable as a finite double` |


The domain check reports `1D grading requires a finite positive domain` (V13). V3 is reached only through a cast to an unnamed enumerator. V2 is checked first, so an unsupported type combined with an invalid `R` reports the ratio. A previous revision used the shorter diagnostic `Uniform grading cannot produce non-unity ratio`; the current message is listed above.

The previous revision showed this condensed Uniform check; it is not the current source:

```cpp
if (grading_type == GradingType::Uniform && R != 1.0) {
    throw std::invalid_argument("Uniform grading cannot produce non-unity ratio");
}
```

### Worked example

```
N_c = 20, g = Forward, R = 100.0

max_exponent = 20 - 1 = 19
log_R = ln(100) ≈ 4.605
log_r = 4.605 / 19 ≈ 0.2424
r = exp(0.2424) ≈ 1.274

Verification:
  r^19 ≈ 1.274^19 ≈ 100 ✓
  Largest cell width ≈ 100 × smallest width
```

## 3.6 `Make_Faces_With_Min_Width`: declaration and contract

The input `min_width` is the requested narrowest cell width $w_{\min}=Δx_{\min}$. The exponent-zero cells are cell 0 for Forward, cell $N_c-1$ for Backward, both end cells for BothEnds, the central cell for Center with odd $N_c$, and the two central cells for Center with even $N_c$ ([Section 2.3](#23-exponent-patterns-and-spans)). Uniform has every cell at the same width. The admissible input is finite and satisfies $0 < w_{\min} \le L/N_c$, with $L$ evaluated in `long double` from the exact stored endpoints.

For $r=\exp(s)$, the length constraint gives

$$
w_{\min} = \frac{L}{\sum_q r^{e_q}}, \qquad
\sum_q r^{e_q} = \frac{L}{w_{\min}}, \qquad
\log r = s.
$$

When some exponent is positive, the sum is strictly increasing in $s \ge 0$, so the root is unique ([Section 2.5](#25-face-generation-as-a-partial-map)). The internal solver takes the exponent sequence and a residual, so later width-based entry points can reuse its bracketing and bisection without selecting a `GradingType` inside the solver.

To avoid overflow, each trial computes the left-hand expression and compares it with the right-hand expression:

$$
\log\sum_q \exp((e_q-e_{\max})s)+e_{\max}s, \qquad \log L-\log w_{\min}.
$$

Starting at $s=0$, the solver doubles an upper bound until the residual changes sign or reaches the largest logarithm of a finite `double` growth factor. Bisection has a 256-iteration bound and stops when the bracket can no longer be refined or both endpoints round to the same `double` ratio.

The function delegates with $r=1$ and returns a uniform mesh within this band:

$$
0\le \frac{L/N_c-w_{\min}}{L/N_c}\le 10^{-12}.
$$

The upper limit $w_{\min}\le L/N_c$ is checked first, even inside this band. Uniform and all zero-span patterns can only use this band; other requested widths are rejected. Values outside the band are never clamped or silently replaced by uniform widths.

Invalid domains, zero cells, non-finite or non-positive widths, widths above $L/N_c$, unsupported patterns, and non-uniform requests for zero-span patterns are rejected with `std::invalid_argument`. The same exception is raised if a sign change cannot be reached before the finite `double` limit, or if the derived factor is non-finite, outside the finite `double` range, or rounds to 1 for a non-uniform request. Those factor failures use `computed 1D cell-width growth factor is not representable as a finite double`. Oversized vectors produce `std::length_error`. The delegated local-ratio generator retains its checks and diagnostics for unrepresentable faces and cell centres ([Section 3.9](#39-make_faces-weights-coordinates-validation)).

For example, with $L=1$, $N_c=4$ and Forward grading, $r=2$ yields widths $1/15$, $2/15$, $4/15$ and $8/15$; requesting `min_width = 1.0 / 15.0` solves for that progression, subject to floating-point rounding.

```cpp
[[nodiscard]] std::vector<double> Make_Faces_With_Min_Width(
    const geometry::Domain1D& domain,
    std::size_t n_cells,
    GradingType grading_type,
    double min_width);
```

The following snippet was recorded in the previous revision and uses outdated implementation details; the current definition follows it.

```cpp
std::vector<double> Make_Faces_With_Min_Width(const geometry::Domain1D& domain,
                                              const std::size_t n_cells,
                                              const GradingType grading_type,
                                              const double min_width)
{
    validate_grading_input(ValidationStage::Domain, domain, n_cells, grading_type);
    validate_grading_input(ValidationStage::CellCount, domain, n_cells, grading_type);
    const long double length = static_cast<long double>(domain.End_Coord()) -
                               static_cast<long double>(domain.Start_Coord());
    const long double uniform_width = length / static_cast<long double>(n_cells);
    if (!std::isfinite(min_width) || min_width <= 0.0 ||
        static_cast<long double>(min_width) > uniform_width) {
        throw std::invalid_argument("1D minimum cell width must be finite, positive and no greater than the uniform width");
    }
    if (n_cells >= std::vector<double>{}.max_size() ||
        n_cells > std::vector<long double>{}.max_size()) {
        throw std::length_error("1D grading cell count exceeds maximum vector size");
    }
    const std::vector<long double> exponents = make_exponents(n_cells, grading_type);
    validate_grading_input(ValidationStage::Type, domain, n_cells, grading_type);
    if ((uniform_width - static_cast<long double>(min_width)) / uniform_width <= 1e-12L) {
        return Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, 1.0);
    }
    if (*std::max_element(exponents.begin(), exponents.end()) == 0.0L) {
        throw std::invalid_argument("1D grading pattern cannot produce the requested minimum cell width");
    }
    const double r = solve_growth_factor(exponents, length, min_width, domain, n_cells, grading_type);
    return Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, r);
}
```

Current definition from `grading1d.cpp`:

```cpp
std::vector<double> Make_Faces_With_Min_Width(const geometry::Domain1D& domain,
                                              const std::size_t n_cells,
                                              const GradingType grading_type,
                                              const double min_width)
{
    validate_domain(domain);
    validate_cell_count(n_cells);
    const auto [length, uniform_width] = width_geometry(domain, n_cells);
    if (!std::isfinite(min_width) || min_width <= 0.0 ||
        static_cast<long double>(min_width) > uniform_width) {
        throw std::invalid_argument("1D minimum cell width must be finite, positive and no greater than the uniform width");
    }
    validate_vector_capacity(n_cells);
    const std::vector<long double> exponents = make_exponents(n_cells, grading_type);
    validate_grading_type(grading_type);
    if ((uniform_width - static_cast<long double>(min_width)) / uniform_width <= uniform_tolerance) {
        return Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, 1.0);
    }
    if (*std::max_element(exponents.begin(), exponents.end()) == 0.0L) {
        throw std::invalid_argument("1D grading pattern cannot produce the requested minimum cell width");
    }
    const double r = solve_growth_factor(exponents, length, min_width);
    return Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, r);
}
```

## 3.7 `Make_Faces_With_Max_Width`: declaration and contract

The input `max_width` is the requested widest cell width $C=Δx_{\max}$. The exponent-$S$ cell is $N_c-1$ for Forward and 0 for Backward. In BothEnds it is the central cell for odd $N_c$ and the two central cells for even $N_c$; in Center it is both end cells when the span is positive ([Section 2.3](#23-exponent-patterns-and-spans)). Uniform and zero-span patterns have equal widths throughout.

For a positive exponent span the accepted ranges are:

$$
\begin{aligned}
L/N_c &\le C<L &&\text{for Forward and Backward}, \\
L/N_c &\le C<L/2 &&\text{for BothEnds and Center}.
\end{aligned}
$$

$L$ is calculated in `long double` from the exact stored endpoints. The upper bound is exclusive: the function never accepts a request equal to that bound.

The mathematical limiting width is determined by the number of cells with the largest exponent, not by the domain alone. Forward and Backward approach $L$, Center approaches $L/2$, and BothEnds approaches $L/2$ for even $N_c$ but $L$ for odd $N_c$. In odd-cell BothEnds, the specified $L/2$ is therefore a conservative API cap, not an unattainable asymptote: for $N_c=5$ and $r=1+\sqrt{3}$ the central width is $L/2$, but the function rejects that value.

The maximum-width equation and its transformation are

$$
C=\frac{Lr^S}{\sum_q r^{e_q}},\qquad
\frac{L}{C}=\sum_q r^{e_q-S}
           =\sum_q r^{-(S-e_q)}.
$$

The reversed differences $S-e_q$ are non-negative with minimum zero and maximum $S$. Their **negative** values form the exponent sequence passed to the same internal solver used for the minimum width. For $s=\log r$, $\sum_q\exp(-(S-e_q)s)$ strictly decreases when $S>0$, so a root is unique. The residual is negated to use the existing increasing-residual bisection. The logarithmic normalisation and finite-ratio bracketing are shared with the minimum-width path ([Section 3.6](#36-make_faces_with_min_width-declaration-and-contract)).

The function delegates with $r=1$ and returns the uniform mesh within this band:

$$
0\le\frac{C-L/N_c}{L/N_c}\le10^{-12}.
$$

The lower bound $C\ge L/N_c$ is checked first. Uniform and every zero-span pattern accept only this band, including the one-cell and two-cell zero-span cases where the uniform width equals the usual cap; other widths are rejected.

Invalid domains, zero cells, unsupported patterns, non-finite widths, widths below $L/N_c$, and positive-span widths at or above the configured cap produce `std::invalid_argument`. A non-uniform width for a zero-span pattern is also rejected. The shared solver reports a missing bracket, a non-finite or non-representable ratio, or a ratio that rounds to 1 outside the uniform band using `computed 1D cell-width growth factor is not representable as a finite double`. Oversized vector requests produce `std::length_error`. Face and cell-centre representability failures come from the local-ratio generator ([Section 3.9](#39-make_faces-weights-coordinates-validation)).

```cpp
[[nodiscard]] std::vector<double> Make_Faces_With_Max_Width(
    const geometry::Domain1D& domain,
    std::size_t n_cells,
    GradingType grading_type,
    double max_width);
```

The following snippet was recorded in the previous revision and uses outdated implementation details; the current definition follows it.

```cpp
std::vector<double> Make_Faces_With_Max_Width(const geometry::Domain1D& domain,
                                              const std::size_t n_cells,
                                              const GradingType grading_type,
                                              const double max_width)
{
    validate_grading_input(ValidationStage::Domain, domain, n_cells, grading_type);
    validate_grading_input(ValidationStage::CellCount, domain, n_cells, grading_type);
    if (n_cells >= std::vector<double>{}.max_size() ||
        n_cells > std::vector<long double>{}.max_size()) {
        throw std::length_error("1D grading cell count exceeds maximum vector size");
    }
    std::vector<long double> exponents = make_exponents(n_cells, grading_type);
    validate_grading_input(ValidationStage::Type, domain, n_cells, grading_type);
    const long double length = static_cast<long double>(domain.End_Coord()) -
                               static_cast<long double>(domain.Start_Coord());
    const long double uniform_width = length / static_cast<long double>(n_cells);
    const long double requested_width = static_cast<long double>(max_width);
    if (!std::isfinite(max_width) || requested_width < uniform_width) {
        throw std::invalid_argument("1D maximum cell width must be finite and no less than the uniform width");
    }
    const long double max_exponent = *std::max_element(exponents.begin(), exponents.end());
    if (max_exponent == 0.0L) {
        if ((requested_width - uniform_width) / uniform_width <= 1e-12L) {
            return Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, 1.0);
        }
        throw std::invalid_argument("1D grading pattern cannot produce the requested maximum cell width");
    }
    const long double width_limit = grading_type == GradingType::BothEnds || grading_type == GradingType::Center
                                        ? length / 2.0L : length;
    if (requested_width >= width_limit) {
        throw std::invalid_argument("1D maximum cell width must be below the limit for the grading pattern");
    }
    if ((requested_width - uniform_width) / uniform_width <= 1e-12L) {
        return Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, 1.0);
    }
    for (long double& exponent : exponents) {
        exponent -= max_exponent;
    }
    const double r = solve_growth_factor(exponents, length, max_width, domain, n_cells, grading_type, true);
    return Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, r);
}
```

Current definition from `grading1d.cpp`:

```cpp
std::vector<double> Make_Faces_With_Max_Width(const geometry::Domain1D& domain,
                                              const std::size_t n_cells,
                                              const GradingType grading_type,
                                              const double max_width)
{
    validate_domain(domain);
    validate_cell_count(n_cells);
    validate_vector_capacity(n_cells);
    std::vector<long double> exponents = make_exponents(n_cells, grading_type);
    validate_grading_type(grading_type);
    const auto [length, uniform_width] = width_geometry(domain, n_cells);
    const long double requested_width = static_cast<long double>(max_width);
    if (!std::isfinite(max_width) || requested_width < uniform_width) {
        throw std::invalid_argument("1D maximum cell width must be finite and no less than the uniform width");
    }
    const long double max_exponent = *std::max_element(exponents.begin(), exponents.end());
    if (max_exponent == 0.0L) {
        if ((requested_width - uniform_width) / uniform_width <= uniform_tolerance) {
            return Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, 1.0);
        }
        throw std::invalid_argument("1D grading pattern cannot produce the requested maximum cell width");
    }
    const long double width_limit = grading_type == GradingType::BothEnds || grading_type == GradingType::Center
                                        ? length / 2.0L : length;
    if (requested_width >= width_limit) {
        throw std::invalid_argument("1D maximum cell width must be below the limit for the grading pattern");
    }
    if ((requested_width - uniform_width) / uniform_width <= uniform_tolerance) {
        return Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, 1.0);
    }
    for (long double& exponent : exponents) {
        exponent -= max_exponent;
    }
    const double r = solve_growth_factor(exponents, length, max_width, true);
    return Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, r);
}
```

## 3.8 `Make_Faces_With_Min_Width_At`: declaration and contract

The anchor is the index-range fraction $a=\texttt{anchor_fraction}$, finite and in $[0,1]$. Its index, distances and normalised exponents are:

$$
c_0=a(N_c-1), \qquad d_c=|c-c_0|, \qquad
d_{\min}=\min_q d_q, \qquad e'_c=d_c-d_{\min}.
$$

This makes at least one exponent exactly zero, so the following scale is the minimum width in the exact-arithmetic model. The returned face coordinates and represented widths are rounded:

$$
w'_{\min}=L/\sum_q r^{e'_q}.
$$

For example, with four cells and $a=0.5$, the raw exponents are $\{1.5,0.5,0.5,1.5\}$. None is zero: with an unnormalised scale $w_*$, the smallest width is $w_*\,r^{0.5}$. Subtracting $0.5$ gives $\{1,0,0,1\}$, so the scale equals both central widths.

At $a=0$ the normalised sequence is Forward; at $a=1$ it is Backward; at $a=0.5$ it is Center for odd and even cell counts. The same normalised exponents are used for solving and face generation, and these cases reproduce the corresponding typed minimum-width calls exactly. Between those fractions, the fixed cell or pair of cells nearest $c_0$ is refined, and the normalized exponent span $S'=\max_c e'_c$ can be fractional. The span is not necessarily an integer; a width ratio $R=r^{S'}$ remains mathematically defined, but this entry point does not expose a total-ratio form.

Using an index fraction keeps the selected cell indices fixed as $r$ changes. For positive span, the sum $\sum_q r^{e'_q}$ strictly increases and the selected minimum width strictly decreases, giving one root. A fraction of the physical length can instead fall in different cells as the ratio changes; the containing cell's width need not vary monotonically, so uniqueness cannot be assumed. At fractions 0 and 1 the definitions identify the respective end cells; at 0.5 they identify the same central location for patterns symmetric about the centre.

The function validates the domain, $N_c$, anchor and type before the minimum width. The anchor must be finite and in $[0,1]$. `BothEnds` is rejected for this single-anchor form; the separate minimum- and maximum-width entry points still support `BothEnds`. Other supported types are accepted; the anchor determines the exponent pattern. `min_width` must be finite, positive and at most $L/N_c$, where $L$ is the `long double` difference of the exact stored endpoints. If $(L/N_c-\texttt{min_width})/(L/N_c)\le10^{-12}$, the result is uniform. A zero-span pattern, including a single cell or two cells with $a=0.5$, rejects non-uniform widths.

The shared internal root-finder receives $e'_c$ and the target $L/\texttt{min_width}$ ([Section 3.6](#36-make_faces_with_min_width-declaration-and-contract)). A non-finite or non-representable derived factor, a missing bracket, or a factor rounding to 1 outside the uniform band raises `std::invalid_argument` with `computed 1D cell-width growth factor is not representable as a finite double`. The function passes the same normalised sequence and $\log r$ directly to the internal `make_faces` generator, which preserves endpoint pinning and checks for representable faces and cell centres ([Section 3.9](#39-make_faces-weights-coordinates-validation)). Vector size violations raise `std::length_error`.

```cpp
[[nodiscard]] std::vector<double> Make_Faces_With_Min_Width_At(
    const geometry::Domain1D& domain,
    std::size_t n_cells,
    GradingType grading_type,
    double min_width,
    double anchor_fraction);
```

The following snippet was recorded in the previous revision and uses outdated implementation details; the current definition follows it.

```cpp
std::vector<double> Make_Faces_With_Min_Width_At(const geometry::Domain1D& domain,
                                                 const std::size_t n_cells,
                                                 const GradingType grading_type,
                                                 const double min_width,
                                                 const double anchor_fraction)
{
    validate_grading_input(ValidationStage::Domain, domain, n_cells, grading_type);
    validate_grading_input(ValidationStage::CellCount, domain, n_cells, grading_type);
    if (!std::isfinite(anchor_fraction) || anchor_fraction < 0.0 || anchor_fraction > 1.0) {
        throw std::invalid_argument("1D grading anchor fraction must be finite and between 0 and 1");
    }
    validate_grading_input(ValidationStage::Type, domain, n_cells, grading_type);
    if (grading_type == GradingType::BothEnds) {
        throw std::invalid_argument("1D anchored grading does not support BothEnds");
    }
    const long double length = static_cast<long double>(domain.End_Coord()) -
                               static_cast<long double>(domain.Start_Coord());
    const long double uniform_width = length / static_cast<long double>(n_cells);
    if (!std::isfinite(min_width) || min_width <= 0.0 ||
        static_cast<long double>(min_width) > uniform_width) {
        throw std::invalid_argument("1D minimum cell width must be finite, positive and no greater than the uniform width");
    }
    if (n_cells >= std::vector<double>{}.max_size() ||
        n_cells > std::vector<long double>{}.max_size()) {
        throw std::length_error("1D grading cell count exceeds maximum vector size");
    }
    const long double anchor = static_cast<long double>(anchor_fraction) *
                               static_cast<long double>(n_cells - 1U);
    std::vector<long double> exponents(n_cells);
    for (std::size_t cell = 0; cell < n_cells; ++cell) {
        exponents[cell] = std::fabs(static_cast<long double>(cell) - anchor);
    }
    const long double minimum_exponent = *std::min_element(exponents.begin(), exponents.end());
    for (long double& exponent : exponents) {
        exponent -= minimum_exponent;
    }
    if ((uniform_width - static_cast<long double>(min_width)) / uniform_width <= 1e-12L) {
        return make_faces(domain, n_cells, exponents, 0.0L);
    }
    if (*std::max_element(exponents.begin(), exponents.end()) == 0.0L) {
        throw std::invalid_argument("1D grading pattern cannot produce the requested minimum cell width");
    }
    const double r = solve_growth_factor(exponents, length, min_width, domain, n_cells, grading_type);
    return make_faces(domain, n_cells, exponents, std::log(static_cast<long double>(r)));
}
```

Current definition from `grading1d.cpp`:

```cpp
std::vector<double> Make_Faces_With_Min_Width_At(const geometry::Domain1D& domain,
                                                 const std::size_t n_cells,
                                                 const GradingType grading_type,
                                                 const double min_width,
                                                 const double anchor_fraction)
{
    validate_domain(domain);
    validate_cell_count(n_cells);
    if (!std::isfinite(anchor_fraction) || anchor_fraction < 0.0 || anchor_fraction > 1.0) {
        throw std::invalid_argument("1D grading anchor fraction must be finite and between 0 and 1");
    }
    validate_grading_type(grading_type);
    if (grading_type == GradingType::BothEnds) {
        throw std::invalid_argument("1D anchored grading does not support BothEnds");
    }
    const auto [length, uniform_width] = width_geometry(domain, n_cells);
    if (!std::isfinite(min_width) || min_width <= 0.0 ||
        static_cast<long double>(min_width) > uniform_width) {
        throw std::invalid_argument("1D minimum cell width must be finite, positive and no greater than the uniform width");
    }
    validate_vector_capacity(n_cells);
    // The anchor defines its own exponent profile, so the pattern-based
    // wrapper does not apply; this entry point calls make_faces directly.
    const long double anchor = static_cast<long double>(anchor_fraction) *
                               static_cast<long double>(n_cells - 1U);
    std::vector<long double> exponents(n_cells);
    for (std::size_t cell = 0; cell < n_cells; ++cell) {
        exponents[cell] = std::fabs(static_cast<long double>(cell) - anchor);
    }
    const long double minimum_exponent = *std::min_element(exponents.begin(), exponents.end());
    for (long double& exponent : exponents) {
        exponent -= minimum_exponent;
    }
    if ((uniform_width - static_cast<long double>(min_width)) / uniform_width <= uniform_tolerance) {
        return make_faces(domain, n_cells, exponents, 0.0L);
    }
    if (*std::max_element(exponents.begin(), exponents.end()) == 0.0L) {
        throw std::invalid_argument("1D grading pattern cannot produce the requested minimum cell width");
    }
    const double r = solve_growth_factor(exponents, length, min_width);
    return make_faces(domain, n_cells, exponents, std::log(static_cast<long double>(r)));
}
```

## 3.9 `make_faces`: weights, coordinates, validation

The helper is in an anonymous namespace: it is an implementation detail with internal linkage, absent from the public API.

The following snippet was recorded in the previous revision and uses outdated implementation details; the current definition follows it.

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

Current definition from `grading1d.cpp`:

```cpp
[[nodiscard]] std::vector<double> make_faces(const geometry::Domain1D& domain,
                                             const std::size_t n_cells,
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

    std::vector<double> faces(n_cells + 1U);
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

    std::vector<long double> weights(n_cells);
    long double weight_sum = 0.0L;
    for (std::size_t p = 0; p < n_cells; ++p) {
        weights[p] = std::exp(exponents[p] * log_r - largest_log_weight);
        weight_sum += weights[p];
    }
    if (!std::isfinite(weight_sum) || weight_sum <= 0.0L) {
        throw std::invalid_argument("1D grading could not normalize cell widths");
    }

    // The exact endpoints are anchored by direct assignment above. Long
    // double stabilizes the intermediate weight sums and fraction evaluations.
    long double cumulative_weight = 0.0L;
    for (std::size_t f = 1U; f < n_cells; ++f) {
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

    for (std::size_t f = 0; f < n_cells; ++f) {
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

## 3.10 Why `long double`

Intermediate calculations use `long double` (typically 80- or 128-bit) instead of `double` (64-bit), for three reasons:

1. **Accumulation error:** summing cell weights iteratively can amplify rounding errors at lower precision.
2. **Fraction evaluation:** the division `cumulative_weight / weight_sum` benefits from extra precision.
3. **Exact endpoint anchoring:** `faces[0] = start` and `faces[n_cells] = end` are assigned directly, so rounding error is confined to the interior faces, where it is acceptable and controlled.

Each result is cast back to `double`; the extra intermediate precision reduces truncation error at the `double` level. The benefit depends on the platform format ([Section 2.7](#27-floating-point-facts)).

## 3.11 Qualifiers

| Qualifier | Meaning here |
|---|---|
| `[[nodiscard]]` | a discarded result is a mistake; the functions have no other effect |
| `const` on by-value parameters | the definition does not modify its copy; it does not change the signature |
| `const geometry::Domain1D&` | the domain is read, not stored or modified |
| no `noexcept` | invalid input and allocation failure are reported by exceptions |
| no `constexpr` | the functions are run-time only |

The mutation pattern is trivial: there is no object state. A failed call returns no vector and leaves the arguments unchanged ([Section 2.5](#25-face-generation-as-a-partial-map)).

## 3.12 Guarantees after success

After `Make_Faces_With_Local_Ratio()` succeeds:

| Guarantee | Statement |
|---|---|
| Exact endpoints | `faces[0] == domain.Start_Coord()`, `faces[n_cells] == domain.End_Coord()` |
| Strict increase | `faces[i] < faces[i+1]` for all `i` |
| Finite representation | all face coordinates are finite doubles |
| Valid cell geometry | each cell's centre is strictly inside the cell (checked with `std::midpoint()`) |

The previous revision states that these guarantees are essential because `FvMesh1D` queries cell centres and widths without re-checking validity. The queries do not re-check, but the `FvMesh1D` **constructor** does validate finiteness, widths and centres again while building the geometry.

## 3.13 Design decisions

| Decision | Alternative not taken | Why (see also) |
|---|---|---|
| Index-fraction anchor | a fraction of physical length | keeps the selected cell indices fixed while the ratio changes; a length fraction can move between cells ([Section 3.8](#38-make_faces_with_min_width_at-declaration-and-contract)) |
| Normalize anchor exponents | use raw distances | ensures the scale is the actual smallest cell width, including fractional anchors ([Section 3.8](#38-make_faces_with_min_width_at-declaration-and-contract)) |
| Reject `BothEnds` for one anchor | use the two-ended pattern with one anchor | its two refined ends need more than one anchor; the other width entry points continue to support it ([Section 3.8](#38-make_faces_with_min_width_at-declaration-and-contract)) |
| Shared width root search | a separate solver per width | exponent differences transform both width constraints for one bracketing and bisection routine; negating the residual handles the decreasing maximum-width sum ([Section 3.7](#37-make_faces_with_max_width-declaration-and-contract)) |
| Pattern-dependent maximum width | a single domain-wide limit | the number of largest-exponent cells determines the mathematical limit; the API also enforces its configured cap ([Section 3.7](#37-make_faces_with_max_width-declaration-and-contract)) |
| Minimum-width root search | closed-form factor for every pattern | the prescribed scale fixes a pattern-dependent sum; bracketing and bisection solve it without requiring a general closed form ([Section 3.6](#36-make_faces_with_min_width-declaration-and-contract)) |
| Reject inadmissible minimum width | clamp to a feasible value | preserves the requested physical resolution and reports impossible inputs ([Section 3.6](#36-make_faces_with_min_width-declaration-and-contract)) |
| Internal total-ratio conversion | expose a separate conversion step | keeps the user-visible `R` distinct from the internal `r`, centralises validation and conversion ([Section 2.4](#24-ratio-conversion-as-a-partial-map)) |
| Private `make_faces()` in an anonymous namespace | public helper | hides the algorithm and keeps the public API small ([Section 3.9](#39-make_faces-weights-coordinates-validation)) |
| Exponent array plus one generator | one formula per pattern | a single weight algorithm serves all patterns ([Section 2.5](#25-face-generation-as-a-partial-map)) |
| `long double` intermediates | `double` only | less truncation error, notably for many cells, at a negligible runtime cost per the previous revision (most modern hardware supports fast `long double`) ([Section 3.10](#310-why-long-double)) |
| Largest-weight normalisation | raw powers | no overflow ([Section 2.7](#27-floating-point-facts)) |
| Exact endpoint assignment | accumulate to the end | error is bounded to interior faces and predictable ([Section 1.3](#13-why-the-faces-are-constrained)) |
| Logarithmic conversion | direct power | numerical stability ([Section 2.7](#27-floating-point-facts)) |
| Exhaustive validation | trust the progression | geometric progressions can yield non-finite or collapsed values for unlucky $R$, $N_c$, $r$; early detection prevents cascading errors in cell geometry ([Section 2.6](#26-invariants)) |

## 3.14 Relationships to other components

- **`GradingType`** selects the exponent rule ([Section 2.3](#23-exponent-patterns-and-spans)).
- **`Domain1D`** supplies the endpoints and length.
- **`FvMesh1D`** graded constructor calls `Make_Faces_With_Local_Ratio` and passes its `grading_ratio` argument **unchanged as `r`**. It does not perform total-ratio conversion. An earlier header comment described an end-to-start width ratio; the current comment identifies the local ratio.
- A successful result is only a face vector; centres, volumes and areas are built by `FvMesh1D`.

The complete handoff is therefore:

1. [Domain1D.md](../Domain1D/Domain1D.md) supplies $[x_0,x_1]$ and $L$.
2. [Grading_Type.md](Grading_Type.md) selects the pattern $g$.
3. `Make_Faces_With_Total_Ratio()` turns $(\Omega,N_c,g,R)$ into $x^{\mathrm{face}}_{0},\dots,x^{\mathrm{face}}_{N_c}$ using internal conversion; `Make_Faces_With_Local_Ratio()` accepts $r$ directly, `Make_Faces_With_Min_Width()` accepts the refined-cell width, and `Make_Faces_With_Max_Width()` accepts the widest-cell width, and `Make_Faces_With_Min_Width_At()` accepts a minimum width and an index anchor.
4. [Mesh1D.md](Mesh1D.md) turns that face sequence into cells, centres, volumes, areas, orientation and topology.

A caller can generate faces directly from $R$:

```cpp
Domain1D domain(0.0, 10.0);
std::size_t n_cells = 50;
GradingType grading_type = GradingType::Forward;
double R = 100.0;
std::vector<double> faces = grading::Make_Faces_With_Total_Ratio(domain, n_cells, grading_type, R);
```

The mesh constructor independently builds cell centres and widths from its local-ratio input.

## 3.15 Common pitfalls and best practices

### Pitfall: passing $R$ where `r` is expected

```cpp
FvMesh1D mesh(Domain1D(0.0, 1.0), 5, GradingType::Forward, 16.0);
// r = 16, so the largest/smallest width ratio is 16^4 = 65536, not 16
```

*Best practice:* use `Make_Faces_With_Total_Ratio` with `16.0`, or pass the corresponding $r$ `2` to the mesh constructor ([Section 2.4](#24-ratio-conversion-as-a-partial-map), [Section 3.14](#314-relationships-to-other-components)).

### Pitfall: a ratio that a symmetric pattern cannot express

```cpp
auto faces = grading::Make_Faces_With_Local_Ratio(Domain1D(0.0, 1.0), 2, GradingType::Center, 3.0);
// succeeds with {0, 0.5, 1}: both exponents are 0, so r has no effect
```

*Best practice:* use `Make_Faces_With_Total_Ratio`, which rejects a non-unity $R$ when $S = 0$ ([Section 2.4](#24-ratio-conversion-as-a-partial-map)).

### Pitfall: assuming Uniform rejects a ratio in `Make_Faces_With_Local_Ratio`

```cpp
auto faces = grading::Make_Faces_With_Local_Ratio(Domain1D(0.0, 1.0), 2, GradingType::Uniform, 0.5);
// succeeds with {0, 0.5, 1}; the total-ratio entry point requires R == 1
```

*Best practice:* do not rely on `Make_Faces_With_Local_Ratio` to detect an unintended ratio with Uniform ([Section 2.5](#25-face-generation-as-a-partial-map)).

### Pitfall: extreme ratios and many cells

```cpp
auto a = grading::Make_Faces_With_Local_Ratio(Domain1D(0.0, 1.0), 40, GradingType::Forward, 10.0);   // succeeds
auto b = grading::Make_Faces_With_Local_Ratio(Domain1D(0.0, 1.0), 40, GradingType::Backward, 10.0);  // throws (V16)
```

The fine cells of `a` lie near `0`, where doubles are dense; those of `b` lie near `1`, where the gap is about $10^{-16}$.

The previous revision describes this regime as follows: for very large `R` (e.g. `R > 10⁶`) with many cells, $r$ becomes close to 1 (`r ≈ 1 + ε`), rounding errors accumulate, and the code detects non-finite or non-increasing faces and throws. Its recommendation is to avoid `R > 1000` or use fewer cells, and for extreme refinement to decompose the domain into sub-domains with moderate ratios. Two qualifications apply: $r = R^{1/S}$ is close to 1 only when $S$ is large compared with $\ln R$, and the code imposes no `R > 1000` limit; acceptance depends on the represented faces (V16, V17).

*Best practice:* check the pattern, $N_c$, ratio and domain position together and handle the exception ([Section 2.7](#27-floating-point-facts)).

### Pitfall: expecting exact ratios or symmetry

```cpp
auto faces = grading::Make_Faces_With_Local_Ratio(Domain1D(0.0, 1.0), 6, GradingType::Center, 2.0);
// mirrored widths and ratios are subject to rounding
```

*Best practice:* compare computed widths with a tolerance; only the endpoints are exact ([Section 2.7](#27-floating-point-facts)).

## 3.16 Worked example: BothEnds with 8 cells and R = 20

For this example:

$$
\Omega=[0,1], \quad N_c=8, \quad g=\mathrm{BothEnds}, \quad R=20, \quad S=3.
$$

`Make_Faces_With_Total_Ratio()` derives the local ratio internally:

$$
r = 20^{1/3} \approx 2.7144.
$$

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

## 3.17 Usage example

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
        const std::vector<double> faces =
            grading::Make_Faces_With_Total_Ratio(domain, 50, GradingType::Forward, 100.0);

        std::cout << faces.size() << ' '
                  << (faces[50] - faces[49]) / (faces[1] - faces[0]) << '\n';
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
- **Mathematics:** widths are $Δx_{\min} r^{e_c}$, with $R = r^{S}$ and invariants V1–V17 ([Section 2](#2-mathematics-geometric-progressions-on-an-interval)).
- **C++:** `Make_Faces_With_Total_Ratio` internally converts `R` to `r`; `Make_Faces_With_Min_Width`, `Make_Faces_With_Max_Width` and `Make_Faces_With_Min_Width_At` solve for `r`; `Make_Faces_With_Local_Ratio` uses shared exponents and delegates weights, faces and validation to `make_faces` ([Section 3](#3-c-implementation-physics-and-mathematics-in-code)).

**Key takeaways:**

- $R$ is the largest-to-smallest width ratio and $r$ is the exponent-step growth factor; `FvMesh1D` takes $r$.
- The span is `n-1` for Forward and Backward, and `⌊(n-1)/2⌋` for BothEnds and Center.
- Endpoints are exact; interior faces are rounded.
- Extreme inputs are rejected by representability checks, not by a fixed ratio limit.

Continue with [Mesh1D.md](Mesh1D.md), which documents how the generated face sequence becomes the complete finite-volume mesh.
