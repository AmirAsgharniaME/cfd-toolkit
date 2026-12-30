#include <cfd/field/field1d/field1d.hpp>

#include <algorithm>
#include <stdexcept>
#include <utility>

#include <cfd/mesh/mesh1d/fv_mesh1d.hpp>

namespace cfd::field
{

template<typename FieldValueType, typename StorageTag>
Field1D<FieldValueType, StorageTag>::Field1D(std::string name, const cfd::mesh::FvMesh1D& mesh,
                                   const FieldValueType& initial_val)
    : name_(std::move(name)), mesh_(mesh)
{
    // Compile only the branch for the chosen entity type and size from its mesh count.
    // initial_val is resolved at the call site, from the caller or a FieldValueType{} temporary;
    // assign fills every cell for CellCenter or every face for FaceCenter.
    if constexpr (std::is_same_v<StorageTag, CellCenter>)
        values_.assign(mesh.N_Cells(), initial_val);
    else
        values_.assign(mesh.N_Faces(), initial_val);
}



template<typename FieldValueType, typename StorageTag>
const std::string& Field1D<FieldValueType, StorageTag>::Name() const noexcept
{ return name_; }

template<typename FieldValueType, typename StorageTag>
const cfd::mesh::FvMesh1D& Field1D<FieldValueType, StorageTag>::Mesh() const noexcept
{ return mesh_; }

template<typename FieldValueType, typename StorageTag>
std::size_t Field1D<FieldValueType, StorageTag>::size() const noexcept
{ return values_.size(); }

template<typename FieldValueType, typename StorageTag>
std::size_t Field1D<FieldValueType, StorageTag>::N_Faces() const noexcept requires std::is_same_v<StorageTag, FaceCenter>
{ return values_.size(); }

template<typename FieldValueType, typename StorageTag>
FieldValueType& Field1D<FieldValueType, StorageTag>::operator[](std::size_t index) noexcept
{ return values_[index]; }

template<typename FieldValueType, typename StorageTag>
const FieldValueType& Field1D<FieldValueType, StorageTag>::operator[](std::size_t index) const noexcept
{ return values_[index]; }

template<typename FieldValueType, typename StorageTag>
std::span<FieldValueType> Field1D<FieldValueType, StorageTag>::values() noexcept
{ return values_; }

template<typename FieldValueType, typename StorageTag>
std::span<const FieldValueType> Field1D<FieldValueType, StorageTag>::values() const noexcept
{ return values_; }

template<typename FieldValueType, typename StorageTag>
std::span<FieldValueType> Field1D<FieldValueType, StorageTag>::span() noexcept
{ return values_; }

template<typename FieldValueType, typename StorageTag>
std::span<const FieldValueType> Field1D<FieldValueType, StorageTag>::span() const noexcept
{ return values_; }

template<typename FieldValueType, typename StorageTag>
std::span<FieldValueType> Field1D<FieldValueType, StorageTag>::Values() noexcept
{ return values_; }

template<typename FieldValueType, typename StorageTag>
std::span<const FieldValueType> Field1D<FieldValueType, StorageTag>::Values() const noexcept
{ return values_; }

template<typename FieldValueType, typename StorageTag>
Field1D<FieldValueType, StorageTag>& Field1D<FieldValueType, StorageTag>::operator=(const Field1D<FieldValueType, StorageTag>& rhs)
{
    // A reference cannot be rebound; reject assignment from a different mesh object.
    if (&mesh_ != &rhs.mesh_)
    {
        throw std::invalid_argument("Field1D<Type, StorageTag>::operator=: mesh mismatch");
    }
    name_ = rhs.name_;
    values_ = rhs.values_;
    return *this;
}

template<typename FieldValueType, typename StorageTag>
Field1D<FieldValueType, StorageTag>& Field1D<FieldValueType, StorageTag>::operator=(Field1D<FieldValueType, StorageTag>&& rhs)
{
    if (this == &rhs) return *this;
    // Moving values cannot rebind the mesh reference, so require the same mesh object.
    if (&mesh_ != &rhs.mesh_)
    {
        throw std::invalid_argument("Field1D<Type, StorageTag>::operator=: mesh mismatch");
    }
    name_ = std::move(rhs.name_);
    values_ = std::move(rhs.values_);
    return *this;
}

template<typename FieldValueType, typename StorageTag>
FieldValueType& Field1D<FieldValueType, StorageTag>::at(std::size_t index)
{
    // Reject invalid indices before accessing the vector.
    if (index >= values_.size()) throw std::out_of_range("Field1D<Type, StorageTag>::at: index out of range");
    return values_[index];
}

template<typename FieldValueType, typename StorageTag>
const FieldValueType& Field1D<FieldValueType, StorageTag>::at(std::size_t index) const
{
    // Apply the same bounds guarantee to read-only access.
    if (index >= values_.size()) throw std::out_of_range("Field1D<Type, StorageTag>::at: index out of range");
    return values_[index];
}

template<typename FieldValueType, typename StorageTag>
void Field1D<FieldValueType, StorageTag>::Fill(const FieldValueType& value) { std::fill(values_.begin(), values_.end(), value); }

template<typename FieldValueType, typename StorageTag>
Field1D<FieldValueType, StorageTag>& Field1D<FieldValueType, StorageTag>::operator+=(const Field1D<FieldValueType, StorageTag>& rhs)
{
    if (&mesh_ != &rhs.mesh_) throw std::invalid_argument("Field1D<Type, StorageTag>::operator+=: mesh mismatch");
    if (values_.size() != rhs.values_.size()) throw std::invalid_argument("Field1D<Type, StorageTag>::operator+=: size mismatch");
    for (std::size_t i = 0; i < values_.size(); ++i) values_[i] += rhs.values_[i];
    return *this;
}

template<typename FieldValueType, typename StorageTag>
Field1D<FieldValueType, StorageTag>& Field1D<FieldValueType, StorageTag>::operator-=(const Field1D<FieldValueType, StorageTag>& rhs)
{
    if (&mesh_ != &rhs.mesh_) throw std::invalid_argument("Field1D<Type, StorageTag>::operator-=: mesh mismatch");
    if (values_.size() != rhs.values_.size()) throw std::invalid_argument("Field1D<Type, StorageTag>::operator-=: size mismatch");
    for (std::size_t i = 0; i < values_.size(); ++i) values_[i] -= rhs.values_[i];
    return *this;
}

template<typename FieldValueType, typename StorageTag>
Field1D<FieldValueType, StorageTag>& Field1D<FieldValueType, StorageTag>::operator*=(const Field1D<FieldValueType, StorageTag>& rhs) requires std::is_same_v<FieldValueType, double>
{
    if (&mesh_ != &rhs.mesh_) throw std::invalid_argument("Field1D<Type, StorageTag>::operator*=: mesh mismatch");
    if (values_.size() != rhs.values_.size()) throw std::invalid_argument("Field1D<Type, StorageTag>::operator*=: size mismatch");
    for (std::size_t i = 0; i < values_.size(); ++i) values_[i] *= rhs.values_[i];
    return *this;
}

template<typename FieldValueType, typename StorageTag>
Field1D<FieldValueType, StorageTag>& Field1D<FieldValueType, StorageTag>::operator/=(const Field1D<FieldValueType, StorageTag>& rhs) requires std::is_same_v<FieldValueType, double>
{
    if (&mesh_ != &rhs.mesh_) throw std::invalid_argument("Field1D<Type, StorageTag>::operator/=: mesh mismatch");
    if (values_.size() != rhs.values_.size()) throw std::invalid_argument("Field1D<Type, StorageTag>::operator/=: size mismatch");
    // Check every divisor first so an exception leaves the left-hand field unchanged.
    if (std::find(rhs.values_.begin(), rhs.values_.end(), 0.0) != rhs.values_.end())
    {
        throw std::invalid_argument("Field1D<Type, StorageTag>::operator/=: division by zero");
    }
    for (std::size_t i = 0; i < values_.size(); ++i)
    {
        values_[i] /= rhs.values_[i];
    }
    return *this;
}

template<typename FieldValueType, typename StorageTag>
Field1D<FieldValueType, StorageTag>& Field1D<FieldValueType, StorageTag>::operator*=(double scalar)
{
    for (FieldValueType& value : values_) value *= scalar;
    return *this;
}

template<typename FieldValueType, typename StorageTag>
Field1D<FieldValueType, StorageTag>& Field1D<FieldValueType, StorageTag>::operator/=(double scalar)
{
    // Reject zero before changing any entry.
    if (scalar == 0.0) throw std::invalid_argument("Field1D<Type, StorageTag>::operator/=: division by zero");
    for (FieldValueType& value : values_) value /= scalar;
    return *this;
}


// Provide the instantiations declared extern in the header in one translation unit.
template class Field1D<double, CellCenter>;
template class Field1D<double, FaceCenter>;
template class Field1D<cfd::vector::Vector1D, CellCenter>;
template class Field1D<cfd::vector::Vector1D, FaceCenter>;

}  // namespace cfd::field
