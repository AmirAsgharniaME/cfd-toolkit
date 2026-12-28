#include "cfd/mesh/mesh1d/fv_mesh1d.hpp"

#include "cfd/geometry/domain/domain1d.hpp"
#include "cfd/mesh/grading_type.hpp"
#include "cfd/mesh/mesh1d/grading1d.hpp"

#include <cmath>
#include <cstddef>
#include <iomanip>
#include <numeric>
#include <ostream>
#include <stdexcept>
#include <utility>

namespace cfd::mesh
{

namespace
{

std::vector<double> make_uniform_faces(
    const geometry::Domain1D& domain,
    std::size_t n_cells)
{
    if (n_cells == 0UL)
        throw std::invalid_argument(
            "FvMesh1D: cell count must be at least one.");

    std::vector<double> faces;
    if (n_cells >= faces.max_size())
        throw std::length_error(
            "FvMesh1D: requested face count is too large.");

    faces.resize(n_cells + 1UL);

    const long double first = domain.Start_Coord();
    const long double extent = domain.Length();
    const long double count = static_cast<long double>(n_cells);

    faces.front() = domain.Start_Coord();
    faces.back() = domain.End_Coord();

    for (FaceId f = 1; f < n_cells; ++f)
    {
        faces[f] = static_cast<double>(
            first + extent * static_cast<long double>(f) / count);
    }

    return faces;
}

void build_cell_geometry(
    const std::vector<double>& face_coords,
    std::vector<double>& cell_center_coords,
    std::vector<double>& cell_volumes,
    std::vector<double>& face_areas)
{
    if (face_coords.size() < 2UL)
        throw std::invalid_argument(
            "FvMesh1D: requires at least two faces (>= 1 cell).");

    const std::size_t n_cells = face_coords.size() - 1UL;
    const std::size_t n_faces = face_coords.size();

    cell_center_coords.resize(n_cells);
    cell_volumes.resize(n_cells);
    face_areas.resize(n_faces, 1.0);

    for (CellId p = 0; p < n_cells; ++p)
    {
        const double face_p = face_coords[p];           // Lower-indexed face of cell p
        const double face_p_plus_1 = face_coords[p + 1]; // Higher-indexed face of cell p

        if (!std::isfinite(face_p) || !std::isfinite(face_p_plus_1))
            throw std::invalid_argument(
                "FvMesh1D: face coordinates must be finite.");

        const double cell_width = face_p_plus_1 - face_p;

        if (cell_width <= 0.0 || !std::isfinite(cell_width))
            throw std::invalid_argument(
                "FvMesh1D: faces must increase strictly with finite cell widths.");

        const double cell_center_coord =
            std::midpoint(face_p, face_p_plus_1);

        if (!std::isfinite(cell_center_coord) ||
            cell_center_coord <= face_p ||
            cell_center_coord >= face_p_plus_1)
            throw std::invalid_argument(
                "FvMesh1D: cell has no distinct representable interior center.");

        if (p > 0 && cell_center_coord <= cell_center_coords[p - 1])
            throw std::invalid_argument(
                "FvMesh1D: cell centers must be strictly increasing.");

        cell_center_coords[p] = cell_center_coord;
        cell_volumes[p] = cell_width;
    }
}

}  // namespace

FvMesh1D::FvMesh1D(const geometry::Domain1D& domain, std::size_t n_cells)
    : face_coords_(make_uniform_faces(domain, n_cells))
{
    build_cell_geometry(face_coords_, cell_center_coords_, cell_volumes_, face_areas_);
}

FvMesh1D::FvMesh1D(
    const geometry::Domain1D& domain,
    std::size_t n_cells,
    GradingType grading_type,
    double grading_ratio)
    : face_coords_(cfd::mesh::grading::Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, grading_ratio))
{
    build_cell_geometry(face_coords_, cell_center_coords_, cell_volumes_, face_areas_);
}

FvMesh1D::FvMesh1D(FvMesh1D&& other) noexcept
{
    face_coords_.swap(other.face_coords_);
    cell_center_coords_.swap(other.cell_center_coords_);
    cell_volumes_.swap(other.cell_volumes_);
}

double FvMesh1D::Start_Coord() const
{
    if (face_coords_.empty())
        throw std::logic_error("FvMesh1D: mesh is empty (moved-from).");

    return face_coords_.front();
}

double FvMesh1D::End_Coord() const
{
    if (face_coords_.empty())
        throw std::logic_error("FvMesh1D: mesh is empty (moved-from).");

    return face_coords_.back();
}

double FvMesh1D::Length() const
{
    return End_Coord() - Start_Coord();
}

double FvMesh1D::Face_Area(FaceId f) const
{
    if (f >= N_Faces())
    {
        throw std::out_of_range("Invalid face index in Face_Area query");
    }
    return face_areas_.at(f);
}

std::array<FaceId, 2> FvMesh1D::Cell_Faces(CellId p) const
{
    if (p >= N_Cells())
        throw std::out_of_range("FvMesh1D: cell index out of range.");

    return {p, p + 1};
}

double FvMesh1D::Cell_Face_Distance(CellId p, FaceId f) const
{
    const auto faces = Cell_Faces(p);
    if (f != faces[0] && f != faces[1])
        throw std::out_of_range("FvMesh1D: face is not incident to cell.");

    return f == faces[0] ? Cell_Center_Coord(p) - Face_Coord(f)
                         : Face_Coord(f) - Cell_Center_Coord(p);
}

[[nodiscard]] double FvMesh1D::Distance_Owner_face(FaceId f) const
{
    return Cell_Face_Distance(Owner(f), f);
}
[[nodiscard]] double FvMesh1D::Distance_Neighbour_face(FaceId f) const
{
    if (f == 0 || f >= N_Cells())
        throw std::out_of_range("FvMesh1D: face is not internal.");

    return Cell_Face_Distance(*Neighbour(f), f);
}

[[nodiscard]] double FvMesh1D::d_ON(FaceId f) const
{
    return Distance_Owner_face(f) + Distance_Neighbour_face(f);
}

[[nodiscard]] double FvMesh1D::Sf(FaceId f) const
{
    // ========================================================================
    // Purpose: Compute the surface vector component for face f.
    //
    // Surface vector Sf represents the directed area of a face:
    //   Sf = unit_normal × face_area
    //
    // Convention:
    //   - For internal faces: normal points from owner → neighbour
    //   - For boundary faces: normal points outward from domain
    //
    // In 1D Cartesian:
    //   - Face 0 (start boundary): normal = -1.0 (outward = toward -x)
    //   - Face N (end boundary):   normal = +1.0 (outward = toward +x)
    //   - Internal faces: unit_normal = +1.0 (x_neighbour > x_owner)
    //   - Sf = normal × face_area
    //
    // In unstructured meshes (2D/3D):
    //   - Boundary faces: normal computed from face geometry, pointing outward
    //   - Internal faces: normal points owner → neighbour
    //   - Sf becomes the full surface vector (n̂ × area)
    //
    // This method handles both internal and boundary faces, computing Sf
    // from mesh coordinates to ensure consistency and extensibility.
    // ========================================================================

    // Boundary face: start (f == 0)
    if (f == 0)
    {
        // Normal points outward from domain (toward -x direction)
        double area = Face_Area(f);
        return -1.0 * area;  // Outward = negative direction
    }

    // Boundary face: end (f == N_Cells())
    if (f >= N_Cells())
    {
        // Validate face index
        if (f != N_Cells())
        {
            throw std::out_of_range(
                "FvMesh1D::Sf: face index out of range");
        }
        
        // Normal points outward from domain (toward +x direction)
        double area = Face_Area(f);
        return +1.0 * area;  // Outward = positive direction
    }

    // Internal face: owner → neighbour convention
    // Owner is always the lower-indexed cell adjacent to face f
    // Neighbour is always the higher-indexed cell
    CellId owner = f - 1;
    CellId neighbour = f;

    // Get cell center coordinates
    double x_owner = cell_center_coords_[owner];
    double x_neighbour = cell_center_coords_[neighbour];

    // Compute direction vector from owner to neighbour
    double dx = x_neighbour - x_owner;

    // Mesh validation: neighbour coordinate must be strictly greater than owner
    // If this fails, the mesh is invalid or mis-ordered, and face normal is undefined
    if (dx <= 0.0)
    {
        throw std::logic_error(
            "FvMesh1D::Sf: invalid mesh ordering—neighbour cell center must be "
            "strictly greater than owner cell center");
    }

    // In 1D, the unit normal from owner to neighbour is:
    //   n̂ = dx / |dx| = dx / dx = +1.0  (since dx > 0)
    //
    // Surface vector is:
    //   Sf = n̂ × face_area = 1.0 × face_area
    //
    // For a unit cross-section in 1D, face_area = 1.0, so Sf = +1.0.

    double area = Face_Area(f);
    return 1.0 * area;  // Always +1.0 for internal face in 1D unit mesh
}


[[nodiscard]] double FvMesh1D::Sf_Owner(FaceId f) const
{
    // Owner cell perspective: flux leaving owner through face f is positive.
    // This delegates to Sf(f), which returns the surface vector pointing
    // from owner to neighbour (positive direction).
    return Sf(f);
}

[[nodiscard]] double FvMesh1D::Sf_Neighbour(FaceId f) const
{
    // Neighbour cell perspective: flux entering neighbour from owner is negative.
    // The surface vector points into the neighbour (from owner), so we negate
    // to get the outward-facing convention for the neighbour cell.
    //
    // Conservation automatic: flux_out_owner = -flux_in_neighbour
    return -Sf(f);
}


void FvMesh1D::Print_Details(std::ostream& output) const
{
    const auto flags = output.flags();
    const auto precision = output.precision();

    if (face_coords_.empty())
        throw std::logic_error("FvMesh1D: mesh is empty (moved-from).");

    output << std::fixed << std::setprecision(6)
           << "FvMesh1D Geometry Details\n"
           << "=========================\n"
           << "Domain bounds: [" << Start_Coord() << ", " << End_Coord() << "]\n"
           << "Cells (N):     " << N_Cells() << '\n'
           << "Faces (N+1):   " << N_Faces() << "\n\n"
           << "Cell    Face[p]          Center[p]        Face[p+1]        Volume (dx)\n";

    for (std::size_t i = 0; i < N_Cells(); ++i)
    {
        output << std::fixed << std::setprecision(6)
               << std::setw(4) << i << "    "
               << std::setw(14) << face_coords_[i] << "    "
               << std::setw(14) << cell_center_coords_[i] << "    "
               << std::setw(14) << face_coords_[i + 1] << "    "
               << std::scientific << std::setprecision(6)
               << std::setw(14) << cell_volumes_[i] << '\n';
    }

    output.flags(flags);
    output.precision(precision);
}

}  // namespace cfd::mesh
