#pragma once

#include <cfd/field/field1d/field1d.hpp>

#include <type_traits>
#include <utility>

namespace cfd::field
{

/// Add two fields with matching mesh and location.
template<typename FieldValueType, typename StorageTag>
[[nodiscard]] Field1D<FieldValueType, StorageTag> operator+
(
    Field1D<FieldValueType, StorageTag> lhs,
    const Field1D<FieldValueType, StorageTag>& rhs
)
{
    lhs += rhs;
    return lhs;
}

/// Subtract one field from another with matching mesh and location.
template<typename FieldValueType, typename StorageTag>
[[nodiscard]] Field1D<FieldValueType, StorageTag> operator-
(
    Field1D<FieldValueType, StorageTag> lhs,
    const Field1D<FieldValueType, StorageTag>& rhs
)
{
    lhs -= rhs;
    return lhs;
}

/// Negate every value in a field.
template<typename FieldValueType, typename StorageTag>
[[nodiscard]] Field1D<FieldValueType, StorageTag> operator-(Field1D<FieldValueType, StorageTag> field)
{
    field *= -1.0;
    return field;
}

/// Multiply a field by a scalar.
template<typename FieldValueType, typename StorageTag>
[[nodiscard]] Field1D<FieldValueType, StorageTag> operator*(Field1D<FieldValueType, StorageTag> lhs, double scalar)
{
    lhs *= scalar;
    return lhs;
}

/// Multiply a field by a scalar.
template<typename FieldValueType, typename StorageTag>
[[nodiscard]] Field1D<FieldValueType, StorageTag> operator*(double scalar, Field1D<FieldValueType, StorageTag> rhs)
{
    rhs *= scalar;
    return std::move(rhs);
}

/// Divide a field by a scalar.
template<typename FieldValueType, typename StorageTag>
[[nodiscard]] Field1D<FieldValueType, StorageTag> operator/(Field1D<FieldValueType, StorageTag> lhs, double scalar)
{
    lhs /= scalar;
    return lhs;
}

/// Multiply two scalar fields with matching mesh and location.
template<typename FieldValueType, typename StorageTag>
    requires std::is_same_v<FieldValueType, double>
[[nodiscard]] Field1D<FieldValueType, StorageTag> operator*
(
    Field1D<FieldValueType, StorageTag> lhs,
    const Field1D<FieldValueType, StorageTag>& rhs
)
{
    lhs *= rhs;
    return lhs;
}

/// Divide one scalar field by another with matching mesh and location.
template<typename FieldValueType, typename StorageTag>
    requires std::is_same_v<FieldValueType, double>
[[nodiscard]] Field1D<FieldValueType, StorageTag> operator/
(
    Field1D<FieldValueType, StorageTag> lhs,
    const Field1D<FieldValueType, StorageTag>& rhs
)
{
    lhs /= rhs;
    return lhs;
}

}  // namespace cfd::field
