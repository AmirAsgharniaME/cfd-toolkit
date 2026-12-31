#pragma once

/**
 * A Field1D maps each cell or face of a 1D finite-volume mesh to a value.
 * Cell entries can represent volume-averaged unknowns; face entries can
 * represent reconstructed values or fluxes. FieldValueType selects scalar or 1D
 * vector values, while StorageTag selects the mesh entities they belong to.
 * Separate storage types prevent accidental cell/face mixing at compile time;
 * the tag is only a template argument and adds no per-field runtime storage.
 *
 * OpenFOAM-style aliases use Vol/Surface for cell/face storage and
 * Scalar/Vector for the value type. An internal face is shared by two cells:
 * a consistently oriented face flux contributes with opposite signs to their
 * balances, so internal contributions cancel in a global sum.
 */

#include <cstddef>
#include <span>
#include <string>
#include <type_traits>
#include <vector>

#include <cfd/math/vector/vector1d.hpp>

namespace cfd::mesh
{
class FvMesh1D;
}  // namespace cfd::mesh

namespace cfd::field
{

/// Empty compile-time cell-storage discriminator, like std::in_place_t; no tag is stored.
struct CellCenter {};
/// Empty compile-time face-storage discriminator, like std::in_place_t; no tag is stored.
struct FaceCenter {};

/// Owns field values while referring to a mesh that must outlive the field.
/// FieldValueType is the type of one stored entry per cell center or face, not
/// the Field1D object: double for scalars or cfd::vector::Vector1D for 1D vectors.
/// Future 2D and 3D vector classes could provide further instantiations.
/// StorageTag pairs with that type to select cell-center or face-center storage.
template<typename FieldValueType, typename StorageTag>
class Field1D
{
    /// Reject unsupported value types at compile time with a diagnostic.
    static_assert(std::is_same_v<FieldValueType, double> ||
                  std::is_same_v<FieldValueType, cfd::vector::Vector1D>, "Unsupported field type");
    /// Reject unsupported storage tags at compile time with a diagnostic.
    static_assert(std::is_same_v<StorageTag, CellCenter> ||
                  std::is_same_v<StorageTag, FaceCenter>, "Unsupported field storage tag");

public:
    /// Initialize one value per selected mesh entity; the mesh must outlive the field.
    /// initial_val is a default argument, not a member initializer. When omitted,
    /// FieldValueType{} is evaluated at the call site, creating a fresh temporary;
    /// the implementation determines the count and fills it with values_.assign(count, initial_val).
    /// Value-initialization with braces gives built-in double (which has no constructor)
    /// 0.0 and invokes Vector1D's defaulted constructor, whose member initializer gives x 0.0;
    /// no user-defined default constructor is needed. Braces also prevent narrowing and
    /// avoid the most vexing parse in declarations, while one expression covers both types.
    /// The const reference keeps a temporary alive throughout the call and avoids a
    /// parameter copy when an existing value is passed. The default appears only in
    /// this declaration, not the .cpp definition. This relies on {} zero-initializing
    /// the built-in case; a user-provided default constructor would determine its own value.
    explicit Field1D
    (
        std::string name,
        const cfd::mesh::FvMesh1D& mesh,
        const FieldValueType& initial_val = FieldValueType{}
    );
    /// Reject non-const mesh rvalues; the non-owning mesh reference must outlive the field.
    /// A const mesh rvalue can still bind to the const-reference constructor.
    /// The same default is symmetric; FvMesh1D&& cannot bind an lvalue, so it is not ambiguous.
    Field1D(std::string, cfd::mesh::FvMesh1D&&, const FieldValueType& = FieldValueType{}) = delete;

    /// Copy values and retain the same mesh reference.
    Field1D(const Field1D&) = default;
    /// Move values and retain the same mesh reference.
    Field1D(Field1D&&) noexcept = default;
    /// Copy on the identical mesh, or throw std::invalid_argument on address mismatch.
    Field1D& operator=(const Field1D& rhs);
    /// Move on the identical mesh, or throw std::invalid_argument on address mismatch.
    Field1D& operator=(Field1D&& rhs);
    /// Destroy owned values without destroying the referenced mesh.
    ~Field1D() = default;


    /// Return the field name.
    [[nodiscard]] const std::string& Name() const noexcept;
    /// Return the non-owning reference to the field's mesh.
    [[nodiscard]] const cfd::mesh::FvMesh1D& Mesh() const noexcept;
    /// Return the vector size, initially the mesh cell or face count; no separate count is stored.
    [[nodiscard]] std::size_t size() const noexcept;
    /// Return the stored face count; the constraint makes this available only for FaceCenter.
    [[nodiscard]] std::size_t N_Faces() const noexcept requires std::is_same_v<StorageTag, FaceCenter>;
    /// Return an unchecked mutable entry; index must be valid.
    [[nodiscard]] FieldValueType& operator[](std::size_t index) noexcept;
    /// Return an unchecked read-only entry; index must be valid.
    [[nodiscard]] const FieldValueType& operator[](std::size_t index) const noexcept;
    /// Return a mutable entry, throwing std::out_of_range for an invalid index.
    [[nodiscard]] FieldValueType& at(std::size_t index);
    /// Return a read-only entry, throwing std::out_of_range for an invalid index.
    [[nodiscard]] const FieldValueType& at(std::size_t index) const;
    /// Return a mutable non-owning view of the contiguous vector; equivalent to span() and Values().
    [[nodiscard]] std::span<FieldValueType> values() noexcept;
    /// Return a read-only non-owning view of the contiguous vector.
    [[nodiscard]] std::span<const FieldValueType> values() const noexcept;
    /// Return the mutable view under the equivalent span() name.
    [[nodiscard]] std::span<FieldValueType> span() noexcept;
    /// Return the read-only view under the equivalent span() name.
    [[nodiscard]] std::span<const FieldValueType> span() const noexcept;
    /// Return the mutable view under the equivalent Values() name.
    [[nodiscard]] std::span<FieldValueType> Values() noexcept;
    /// Return the read-only view under the equivalent Values() name.
    [[nodiscard]] std::span<const FieldValueType> Values() const noexcept;

    /// Set every entry to value.
    void Fill(const FieldValueType& value);
    /// Add entries element-wise; both fields must have the same mesh and size.
    Field1D& operator+=(const Field1D& rhs);
    /// Subtract entries element-wise; both fields must have the same mesh and size.
    Field1D& operator-=(const Field1D& rhs);
    /// Multiply matching entries on the same mesh; only scalar fields support this operation.
    Field1D& operator*=(const Field1D& rhs) requires std::is_same_v<FieldValueType, double>;
    /// Divide matching scalar entries on the same mesh; reject zero divisors before modifying values.
    Field1D& operator/=(const Field1D& rhs) requires std::is_same_v<FieldValueType, double>;
    /// Scale all entries by a scalar.
    Field1D& operator*=(double scalar);
    /// Divide all entries by a scalar; throw std::invalid_argument when it is zero.
    Field1D& operator/=(double scalar);

private:
    std::string name_;
    const cfd::mesh::FvMesh1D& mesh_;
    std::vector<FieldValueType> values_;
};

/// Suppress repeated implicit instantiation; the .cpp defines the four scalar/vector
/// and cell/face combinations once, reducing compilation and duplicate code.
extern template class Field1D<double, CellCenter>;
extern template class Field1D<double, FaceCenter>;
extern template class Field1D<cfd::vector::Vector1D, CellCenter>;
extern template class Field1D<cfd::vector::Vector1D, FaceCenter>;

/// Scalar cell field, such as cell-averaged temperature or pressure.
using VolScalarField1D = Field1D<double, CellCenter>;
/// Scalar face field, such as a face value or oriented flux.
using SurfaceScalarField1D = Field1D<double, FaceCenter>;
/// One-dimensional vector field stored at cell centers.
using VolVectorField1D = Field1D<cfd::vector::Vector1D, CellCenter>;
/// One-dimensional vector field stored at faces.
using SurfaceVectorField1D = Field1D<cfd::vector::Vector1D, FaceCenter>;

}  // namespace cfd::field
