# Computational domains

A computational domain records the coordinate bounds of the region a simulation works on. In this code, it is geometry metadata: it does not create cells, assign points to cells, or attach physical units. `Domain1D` represents one finite interval; `Domain2D` and `Domain3D` combine independent `Domain1D` values to represent an axis-aligned rectangle or cuboid. A mesh can use domain bounds as the starting geometry for discretization. In particular, a finite-volume mesh made from `Domain1D` keeps its own snapshot, so changing the domain later does not update that mesh.

The public types are declared in `include/cfd/geometry/domain/domain1d.hpp`, `domain2d.hpp`, and `domain3d.hpp`. Their implementations are in the matching files under `src/geometry/domain/`. Most behavior is inline in the headers; `Domain1D` validation and all out-of-line setters are implemented in the source files.

## One-dimensional interval: `Domain1D`

`Domain1D` stores two authoritative coordinates, `start_coord_` and `end_coord_`. Its invariant is that both are finite, the end is strictly greater than the start, and their represented difference is finite. The length is always calculated as `end_coord_ - start_coord_`; the class does not cache a separately requested length. This makes endpoint rounding visible and keeps containment, equality, and length consistent with the stored bounds.

### Construction and length

- `explicit Domain1D(double domain_length)` creates `[0, domain_length]`. The length must be finite and positive; invalid bounds throw `std::invalid_argument`.
- `Domain1D(double start_coord, double end_coord)` creates an interval from explicit endpoints and validates the bounds.
- `static Domain1D from_start_and_length(double start_coord, double domain_length)` is the named alternative when the caller has a start and a requested extent. It checks that the requested length is finite and positive, computes `start_coord + domain_length` using floating-point arithmetic, then validates the resulting bounds. At large coordinate magnitudes, rounding can make `Length()` differ from the requested value; if the end rounds back to the start, construction fails.

Choose the two-coordinate constructor when the endpoints are authoritative. Choose `from_start_and_length` when the input naturally consists of an origin and an extent. For example:

```cpp
cfd::geometry::Domain1D rod =
    cfd::geometry::Domain1D::from_start_and_length(2.0, 5.0);
double represented_length = rod.Length();
bool includes_end = rod.IsContain(7.0);
```

Here the represented interval is `[2, 7]`, and endpoint membership is included. The same API works for other coordinate conventions; no units or physical interpretation are imposed by the class.

### Reading, containment, and updates

`Start_Coord()` and `End_Coord()` return the stored endpoints, and `Length()` returns their difference. They are `constexpr` and `noexcept`. `IsContain(double coordinate)` checks exact closed-interval membership, including both endpoints. It applies no tolerance and returns false for NaN and infinities; it is not a point-to-cell lookup.

`Set_Bounds(start_coord, end_coord)` validates both proposed endpoints before changing either member. `Set_Start_Coord(start_coord)` preserves the current end, while `set_End_Coord(end_coord)` preserves the current start. `Set_Length(domain_length)` preserves the start and computes a new end as `start + length`, with the same finite-positive requested-length check and floating-point rounding behavior as `from_start_and_length`. All these updates leave the object unchanged if validation throws `std::invalid_argument`.

`operator==` and `operator!=` compare both endpoints exactly. No geometric tolerance is used, so these operators are appropriate for exact state/configuration comparisons rather than approximate numerical geometry comparisons.

## Axis-aligned regions: `Domain2D` and `Domain3D`

`Domain2D` stores one `Domain1D` for X and one for Y. `Domain3D` stores one for each of X, Y, and Z. Their responsibility is composition: they do not add a second bounds representation or a separate validation policy. Since every axis value must already be a valid `Domain1D`, the resulting region has finite, increasing bounds along each axis.

Each constructor takes its axis domains by value: `Domain2D(Domain1D x_domain, Domain1D y_domain) noexcept` and `Domain3D(Domain1D x_domain, Domain1D y_domain, Domain1D z_domain) noexcept`. Pass one valid interval per axis. The constructor stores those values; it does not retain references to caller-owned domains. As a result, later changes to the original `Domain1D` objects do not alter the 2D or 3D region.

`X_Domain()`, `Y_Domain()`, and, for `Domain3D`, `Z_Domain()` return `Domain1D` values. Each getter is `noexcept`, so the caller receives an independent snapshot and can update it without changing the containing region. `IsContain(x, y)` and `IsContain(x, y, z)` test closed-bound membership on every axis by combining the corresponding `Domain1D::IsContain` results. Boundary points are included; no tolerance is applied.

Use `Set_Domains(...)` to replace every axis together, or `Set_X_Domain(...)`, `Set_Y_Domain(...)`, and `Set_Z_Domain(...)` to replace one axis. These methods take already-constructed `Domain1D` values and are `noexcept`; an invalid interval cannot be supplied because its construction would have failed before the setter is entered. The multi-axis setter receives all replacement values before assigning them, so failed argument construction leaves the existing region untouched. The single-axis setters replace only their named axis.

The equality operators compare all axis intervals exactly by endpoint. They do not use a geometric tolerance.

## Validation and usage implications

The explicit runtime validation is in `Domain1D`: constructors, `from_start_and_length`, and mutating setters reject nonfinite coordinates, nonincreasing bounds, nonfinite extents, or nonfinite/nonpositive requested lengths with `std::invalid_argument`. The diagnostic formatting preserves enough decimal digits to distinguish `double` values. `Domain2D` and `Domain3D` rely on valid `Domain1D` values rather than rechecking coordinates.

All three classes have value semantics: their members are stored directly, getters return values where exposed, and equality compares the stored values. This is useful for configuration and geometry setup because these objects do not depend on another domain object's lifetime. A mesh constructed from `Domain1D` also takes an independent bounds snapshot; after changing a domain, construct a new mesh if the discretization should use the new bounds.
