#pragma once

#include "cfd/mesh/grading_type.hpp"

#include <array>
#include <cstddef>
#include <iosfwd>
#include <optional>
#include <span>
#include <stdexcept>
#include <vector>

namespace cfd::geometry
{
class Domain1D;
}

namespace cfd::mesh
{

using CellId = std::size_t;
using FaceId = std::size_t;

/// \brief Concrete 1D finite-volume mesh.
///
/// In 1D finite-volume formulations, cell volumes represent cell lengths (dx),
/// assuming a unit cross-sectional area.
class FvMesh1D
{
public:
    /// \brief Constructs a uniform 1D finite-volume mesh.
    /// \param domain Spatial domain interval [x_start, x_end].
    /// \param n_cells Number of cells (control volumes).
    FvMesh1D(const geometry::Domain1D& domain, std::size_t n_cells);

    /// \brief Constructs a graded (non-uniform) 1D finite-volume mesh.
    /// \param domain Spatial domain interval [x_start, x_end].
    /// \param n_cells Number of cells (control volumes).
    /// \param grading_type Expansion/contraction grading profile.
    /// \param grading_ratio Growth factor per exponent step (local ratio).
    ///
    /// Face generation is delegated to `grading::Make_Faces_With_Local_Ratio`. `n_cells == 1`
    /// is accepted for every grading type and yields the same single cell as
    /// the uniform constructor.
    FvMesh1D(
        const geometry::Domain1D& domain,
        std::size_t n_cells,
        GradingType grading_type,
        double grading_ratio
    );

    // Copy/move construction only: fields bind to a mesh by reference, so a
    // constructed mesh is never reassigned. A moved-from mesh has zero counts
    // and its extent queries throw. The destination preserves the face count
    // and all face areas; source face-area storage is not guaranteed.
    FvMesh1D(const FvMesh1D&) = default;
    FvMesh1D(FvMesh1D&& other) noexcept;
    FvMesh1D& operator=(const FvMesh1D&) = delete;
    FvMesh1D& operator=(FvMesh1D&&) = delete;
    ~FvMesh1D() = default;

    // --- Mesh extents and sizes ---
    [[nodiscard]] std::size_t N_Cells() const noexcept
    {
        return cell_center_coords_.size();
    }

    [[nodiscard]] std::size_t N_Faces() const noexcept
    {
        return face_coords_.size();
    }

    /// \throws std::logic_error If the mesh is moved-from (empty).
    [[nodiscard]] double Start_Coord() const;

    /// \throws std::logic_error If the mesh is moved-from (empty).
    [[nodiscard]] double End_Coord() const;

    /// \throws std::logic_error If the mesh is moved-from (empty).
    [[nodiscard]] double Length() const;

    /// Returns the owner cell index in this mesh for face index f, including
    /// boundary faces. In this 1D numbering, face 0 has owner 0; every
    /// other valid face f has owner f - 1.
    /// Throws std::out_of_range for an invalid face.
    [[nodiscard]] CellId Owner_Index(FaceId f) const
    {
        if (f >= N_Faces())
        {
            throw std::out_of_range("Invalid face index");
        }

        return (f == 0) ? 0 : f - 1;
    }

    /// Returns the other cell index in this mesh for an internal face index f,
    /// or nullopt at either boundary. In this 1D numbering, that index is f.
    /// Throws std::out_of_range for an invalid face.
    [[nodiscard]] std::optional<CellId> Neighbour_Index(FaceId f) const
    {
        if (f >= N_Faces())
        {
            throw std::out_of_range("Invalid face index");
        }

        if (f == 0 || f == N_Cells())
        {
            return std::nullopt;
        }

        return CellId{f};
    }


    /// Returns the coordinate component of the unit vector from owner cell
    /// to neighbour cell for internal face f.
    ///
    /// Convention: e_ON points from owner centre to neighbour centre; it
    /// does not determine the direction of a gradient or physical flux.
    ///
    /// In 1D Cartesian:
    ///   e_ON = (x_neighbour - x_owner) / |x_neighbour - x_owner|
    ///
    /// Since x_neighbour > x_owner (enforced by mesh ordering), this is +1.0.
    ///
    /// In unstructured meshes (2D/3D):
    ///   e_ON = (r_neighbour - r_owner) / |r_neighbour - r_owner|
    ///   becomes a unit direction vector computed from cell center coordinates.
    ///
    /// This method computes e_ON from coordinates. In more dimensions a
    /// centre-to-centre direction is not generally a geometric face normal.
    ///
    /// Throws std::out_of_range for boundary or invalid faces.
    [[nodiscard]] double e_ON(FaceId f) const
    {
        if (f == 0 || f >= N_Cells())
        {
            throw std::out_of_range("FvMesh1D::e_ON: face is not internal.");
        }

        // Owner is the lower-indexed cell, neighbour is the higher-indexed cell
        CellId owner = f - 1;
        CellId neighbour = f;

        // Get cell center coordinates
        double x_owner = cell_center_coords_[owner];
        double x_neighbour = cell_center_coords_[neighbour];

        // Compute direction vector from owner to neighbour
        double dx = x_neighbour - x_owner;

        // Mesh validation: neighbour must be strictly greater than owner
        if (dx <= 0.0)
        {
            throw std::logic_error(
                "FvMesh1D::e_ON: invalid mesh ordering—neighbour cell center must be "
                "strictly greater than owner cell center");
        }

        // Unit vector in 1D: e_ON = dx / |dx|
        // Since dx > 0, |dx| = dx, so e_ON = dx / dx = +1.0
        double distance = dx;  // In 1D, |dx| = dx when dx > 0
        return dx / distance;  // Always +1.0 in valid 1D mesh
    }



    // --- Modern span views ---
    [[nodiscard]] std::span<const double> Face_Coords() const noexcept
    {
        return face_coords_;
    }

    [[nodiscard]] std::span<const double> Cell_Center_Coords() const noexcept
    {
        return cell_center_coords_;
    }

    [[nodiscard]] std::span<const double> Cell_Volumes() const noexcept
    {
        return cell_volumes_;
    }

    // --- Indexed geometry queries ---
    // c: cell index; f: face index.
    /// \brief Returns the cross-sectional area of face f.
    /// \param f Face index identifier.
    /// \return Cross-sectional area (1.0 for a unit cross-section).
    /// \throws std::out_of_range If f >= N_Faces().
    [[nodiscard]] double Face_Area(FaceId f) const;

    [[nodiscard]] double Face_Coord(FaceId f) const
    {
        return face_coords_.at(f);
    }

    [[nodiscard]] double Cell_Center_Coord(CellId c) const
    {
        return cell_center_coords_.at(c);
    }

    [[nodiscard]] double Cell_Volume(CellId c) const
    {
        return cell_volumes_.at(c);
    }

    /// Returns the indices of the two faces bounding cell c in increasing coordinate order.
    /// Throws std::out_of_range for an invalid cell index.
    [[nodiscard]] std::array<FaceId, 2> Cell_Face_Indices(CellId c) const;

    /// Returns the scalar distance from the center of cell c to the center of incident face f.
    /// Throws std::out_of_range for an invalid index or a face not incident on cell c.
    [[nodiscard]] double d_CF(CellId c, FaceId f) const;

    // --- FVM stencil distance metrics ---

    /// Distance from the owner cell center to the center of face f.
    /// Valid for internal and boundary faces.
    /// Throws std::out_of_range for an invalid face.
    [[nodiscard]] double d_OF(FaceId f) const;

    /// Distance from the neighbour cell center to the center of face f.
    /// Valid for internal faces only.
    /// Throws std::out_of_range for a boundary or invalid face.
    [[nodiscard]] double d_NF(FaceId f) const;

    /// Distance between the owner and neighbour cell centers for an internal face.
    /// Throws std::out_of_range for boundary or invalid faces.
    [[nodiscard]] double d_ON(FaceId f) const;

    /// \brief Returns the directed face-area component for face f.
    ///
    /// Internally the orientation points from owner to neighbour. At either
    /// boundary it points outward. The unit normal and area have distinct
    /// meanings even though the area is one in this mesh.
    /// Internal centre ordering is checked before selecting the positive sign.
    ///
    /// \param f Face index identifier.
    /// \return -1 at the start boundary, +1 elsewhere on a valid mesh.
    /// \throws std::out_of_range If f is invalid.
    /// \throws std::logic_error If mesh ordering is invalid (x_neighbour <= x_owner).
    [[nodiscard]] double Sf(FaceId f) const;

    /// \brief Returns the surface vector from the owner cell perspective.
    ///
    /// This is the owner-outward area component. Multiplying a coordinate flux
    /// density component by it gives the signed owner-outward transfer.
    ///
    /// In 1D this equals -1 at the start boundary and +1 at other faces.
    ///
    /// \param f Face index identifier.
    /// \return Outward directed face area for the owner.
    /// \throws std::out_of_range If f is invalid.
    /// \throws std::logic_error If mesh ordering is invalid.
    [[nodiscard]] double Sf_Owner(FaceId f) const;

    /// \brief Returns the surface vector from the neighbour cell perspective.
    ///
    /// This is the neighbour-outward area component on an internal face.
    /// Do not multiply an already oriented integrated transfer by it.
    ///
    /// In 1D: Sf_Neighbour(f) = -1.0 (always negative for internal faces).
    ///
    /// A shared oriented flux has opposite contributions to the two cells.
    /// At a boundary this returns -Sf(f), but no neighbour exists there.
    ///
    /// \param f Face index identifier.
    /// \return Negated owner surface component: -1.0 on internal faces, and
    ///         -Sf(f) on boundaries, where no neighbour exists.
    /// \throws std::out_of_range If f is invalid.
    /// \throws std::logic_error If mesh ordering is invalid.
    [[nodiscard]] double Sf_Neighbour(FaceId f) const;

    /// \brief Prints a human-readable table of face and cell-center coordinates.
    void Print_Details(std::ostream& output) const;

private:
    std::vector<double> face_coords_;
    std::vector<double> cell_center_coords_;
    std::vector<double> cell_volumes_;
    std::vector<double> face_areas_;
};

}  // namespace cfd::mesh
