# Domain1D

`Domain1D` represents a finite, strictly increasing, closed interval on a coordinate-agnostic one-dimensional axis. It supplies validated bounds for workflows such as constructing a finite-volume mesh, and provides operations to query or change those bounds. The endpoints are authoritative: length is their represented floating-point difference, not a separately stored value.

## Class map

```text
cfd::geometry::Domain1D
├── Public construction: two constructors and a start-and-length factory
├── Public queries: endpoints, length, containment, equality
├── Public updates: both bounds, either endpoint, or length
└── Private per-object state: start_coord_, end_coord_

domain1d.cpp unnamed namespace (non-member helpers)
├── Validate_Bounds and Validate_Length
└── Format_Coordinate, used in validation diagnostics
```

## Identity and relationships

The qualified name is `cfd::geometry::Domain1D`. Its declaration and inline definitions are in `include/cfd/geometry/domain/domain1d.hpp`; its remaining definitions and file-local helpers are in `src/geometry/domain/domain1d.cpp`. It has no base class or template parameters and owns its two `double` values. It borrows no objects.

Finite-volume meshes constructed from a domain take independent snapshots of its bounds. Changing the domain later does not update or invalidate those meshes; construct a new mesh to use the new bounds. The class does not prescribe a coordinate system or unit, so callers must use consistent units for coordinates and lengths.

## Construction and lifetime

```cpp
explicit Domain1D(double domain_length);
Domain1D(double start_coord, double end_coord);
[[nodiscard]] static Domain1D from_start_and_length(double start_coord,
                                                     double domain_length);
```

| Entry point | Result and validation |
| --- | --- |
| `Domain1D(domain_length)` | Delegates to the two-coordinate constructor with bounds `[0.0, domain_length]`. The bounds and their difference must be finite and strictly increasing, so the supplied length must be finite and positive. `explicit` prevents implicit conversion from a single `double`. |
| `Domain1D(start_coord, end_coord)` | Stores the given endpoints after checking that both are finite, `end_coord > start_coord`, and their difference is finite. |
| `from_start_and_length(start_coord, domain_length)` | Checks that the requested length is finite and positive, computes `start_coord + domain_length`, then constructs and validates the resulting bounds. Rounding can change the represented length or collapse the end onto the start; overflow can produce a nonfinite endpoint or extent. Invalid results throw `std::invalid_argument`. |

There are no default arguments and no default constructor is declared. The class declares no destructor or copy/move operations; these are implicitly declared by C++, rather than explicitly defaulted or deleted. Its state consists only of two `double` values, so copying or moving produces an independent domain value.

## Stored state

Both members are **private**, per-object values initialized by the two-coordinate constructor; the one-argument constructor delegates to it, and the factory returns an object built through it.

| Member | Type | Role |
| --- | --- | --- |
| `start_coord_` | `double` | Start coordinate of the interval. |
| `end_coord_` | `double` | End coordinate of the interval. |

After successful construction or mutation, both endpoints and their difference are finite, and the end is strictly greater than the start. There is no stored length, static data, nested type, alias, or class-level constant.

## Queries

These public functions do not modify the domain. All are `[[nodiscard]]`, `const`, and `noexcept`.

| Declaration | Behavior |
| --- | --- |
| `constexpr double Start_Coord() const noexcept` | Returns the start coordinate by value. |
| `constexpr double End_Coord() const noexcept` | Returns the end coordinate by value. |
| `constexpr double Length() const noexcept` | Returns `end_coord_ - start_coord_` by value. This represented difference can differ from a requested length because the endpoint is rounded. |
| `bool IsContain(double coordinate) const noexcept` | Tests exact membership in the closed interval, including both endpoints. It applies no tolerance; NaN and infinities return `false`. It does not assign a point to a mesh cell. |

## Updating bounds

Each public mutator returns `void`. Validation runs before either stored endpoint changes, so an update rejected with `std::invalid_argument` leaves the domain unchanged. A successful update changes only this domain; previously constructed meshes retain their snapshots.

| Declaration | Behavior |
| --- | --- |
| `void Set_Bounds(double start_coord, double end_coord)` | Validates and replaces both endpoints. |
| `void Set_Start_Coord(double start_coord)` | Replaces the start while retaining the current end; delegates to `Set_Bounds`. |
| `void set_End_Coord(double end_coord)` | Replaces the end while retaining the current start; delegates to `Set_Bounds`. The lowercase initial `s` is part of the declared name. |
| `void Set_Length(double domain_length)` | Checks for a finite, positive requested length, then retains the start and passes the rounded sum `start_coord_ + domain_length` to `Set_Bounds`. The resulting endpoint and extent must also pass bounds validation. |

For example, `Set_Length(length)` calls `Validate_Length`, computes the candidate end, and calls `Set_Bounds`, which calls `Validate_Bounds` before committing both endpoints. A positive length that rounds the end back to the start is therefore rejected. On success, a later `Length()` subtracts the stored endpoints; it does not return a cached copy of the input.

## Comparison operators

The following functions are public friend **non-member** operators defined inline in the class. Friendship lets them inspect the private endpoints; neither changes an operand.

| Declaration | Behavior |
| --- | --- |
| `friend bool operator==(const Domain1D& a, const Domain1D& b) noexcept` | Returns true when both corresponding endpoints compare exactly equal as `double` values. |
| `friend bool operator!=(const Domain1D& a, const Domain1D& b) noexcept` | Returns the negation of `a == b`. |

These comparisons are intended for tests and configuration comparisons; they do not apply a floating-point tolerance.

## Implementation-only helpers

The following non-member functions are in the unnamed namespace in `src/geometry/domain/domain1d.cpp`, giving them internal linkage. They are not private or static members of `Domain1D`.

| Helper | Inputs and effect | Class call paths |
| --- | --- | --- |
| `std::string Format_Coordinate(double coord_value)` | Formats a coordinate using the classic locale and `max_digits10` precision for validation diagnostics. | Reached on a validation failure through `Validate_Bounds` or `Validate_Length`. |
| `void Validate_Bounds(double start_coord, double end_coord)` | Checks finite endpoints, strict ordering, and a finite endpoint difference, in that order. Throws `std::invalid_argument` with formatted values on failure. | Called by the two-coordinate constructor and `Set_Bounds`; consequently also reached by the delegating constructor, factory, endpoint setters, and `Set_Length`. |
| `void Validate_Length(double domain_length)` | Checks that the requested length is finite and greater than zero; otherwise throws `std::invalid_argument` with the formatted value. | Called directly by `from_start_and_length` and `Set_Length`, before computing their candidate endpoints. |
