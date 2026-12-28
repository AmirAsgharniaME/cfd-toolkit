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
    /// \param grading_ratio Ratio between end-cell and start-cell widths.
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
    // constructed mesh is never reassigned. A moved-from mesh is empty and
    // its counts are zero and its extent queries throw std::logic_error.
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

    /// Returns the owner cell for face f. The owner is defined as the
    /// lower-indexed cell adjacent to the face. For face 0 (boundary), the
    /// owner is cell 0. For all other faces f, the owner is cell (f-1).
    /// Throws std::out_of_range for an invalid face.
    [[nodiscard]] CellId Owner(FaceId f) const
    {
        if (f >= N_Faces())
        {
            throw std::out_of_range("Invalid face index");
        }

        return (f == 0) ? 0 : f - 1;
    }

    /// Returns the cell across an internal face, or nullopt at a boundary.
    /// Throws std::out_of_range for an invalid face.
    [[nodiscard]] std::optional<CellId> Neighbour(FaceId f) const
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
    /// Convention: e_ON points from owner → neighbour (gradient direction).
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
    /// This method computes e_ON from coordinates rather than hardcoding,
    /// ensuring consistency with Sf and enabling extensibility.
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
    // f: face index; p: cell index.
    /// \brief Returns the cross-sectional area of face f.
    /// \param f Face index identifier.
    /// \return Cross-sectional area (1.0 for a unit cross-section).
    /// \throws std::out_of_range If f >= N_Faces().
    [[nodiscard]] double Face_Area(FaceId f) const;

    [[nodiscard]] double Face_Coord(FaceId f) const
    {
        return face_coords_.at(f);
    }

    [[nodiscard]] double Cell_Center_Coord(CellId p) const
    {
        return cell_center_coords_.at(p);
    }

    [[nodiscard]] double Cell_Volume(CellId p) const
    {
        return cell_volumes_.at(p);
    }

    /// Returns the two bounding faces in increasing coordinate order.
    /// Throws std::out_of_range for an invalid cell.
    [[nodiscard]] std::array<FaceId, 2> Cell_Faces(CellId p) const;

    /// Distance from a cell center to an incident face.
    /// Throws std::out_of_range for invalid or non-incident indices.
    [[nodiscard]] double Cell_Face_Distance(CellId p, FaceId f) const;

    // --- FVM stencil distance metrics ---

    /// Distance between the owner cell center and face f, including boundaries.
    /// Throws std::out_of_range for an invalid face.
    [[nodiscard]] double Distance_Owner_face(FaceId f) const;

    /// Distance between face f and the neighbour cell center.
    /// Throws std::out_of_range for boundary or invalid faces.
    [[nodiscard]] double Distance_Neighbour_face(FaceId f) const;

    /// Distance between the owner and neighbour cell centers for an internal face.
    /// Throws std::out_of_range for boundary or invalid faces.
    [[nodiscard]] double d_ON(FaceId f) const;

    /// \brief Returns the surface vector component for internal face f.
    ///
    /// The surface vector Sf represents the directed area of a face:
    ///   Sf = unit_normal × face_area
    ///
    /// where unit_normal points from owner cell to neighbour cell.
    /// In 1D Cartesian, unit_normal = +1.0 and face_area = 1.0, so Sf = +1.0.
    ///
    /// This method computes Sf from cell center coordinates, enabling
    /// generalization to unstructured meshes (2D/3D) where the normal is a
    /// vector. The underlying logic remains identical: Sf = direction × area.
    ///
    /// Verification: ensures x_neighbour > x_owner to confirm proper mesh
    /// ordering and that the normal direction is well-defined.
    ///
    /// \param f Face index identifier.
    /// \return Surface vector component (1.0 for unit cross-section in 1D).
    /// \throws std::out_of_range If f is a boundary face or invalid.
    /// \throws std::logic_error If mesh ordering is invalid (x_neighbour <= x_owner).
    [[nodiscard]] double Sf(FaceId f) const;

    /// \brief Returns the surface vector from the owner cell perspective.
    ///
    /// For flux contributions to the owner cell's FVM equation, use Sf_Owner.
    /// This returns the surface vector with the sign convention appropriate
    /// for the owner cell: flux leaving the owner through face f is positive.
    ///
    /// In 1D: Sf_Owner(f) = +1.0 (always positive for internal faces).
    ///
    /// \param f Face index identifier.
    /// \return Surface vector component for owner (+1.0 in 1D).
    /// \throws std::out_of_range If f is a boundary face or invalid.
    /// \throws std::logic_error If mesh ordering is invalid.
    [[nodiscard]] double Sf_Owner(FaceId f) const;

    /// \brief Returns the surface vector from the neighbour cell perspective.
    ///
    /// For flux contributions to the neighbour cell's FVM equation, use Sf_Neighbour.
    /// This returns the surface vector with the sign convention appropriate
    /// for the neighbour cell: flux entering the neighbour from owner is negative.
    ///
    /// In 1D: Sf_Neighbour(f) = -1.0 (always negative for internal faces).
    ///
    /// Conservation is automatic: flux_out_owner = -flux_in_neighbour.
    ///
    /// \param f Face index identifier.
    /// \return Surface vector component for neighbour (-1.0 in 1D).
    /// \throws std::out_of_range If f is a boundary face or invalid.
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
