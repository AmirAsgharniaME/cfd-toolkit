#include "cfd/finite_volume/fvm/fvm1d/laplacian1d.hpp"

#include "cfd/fv_matrix/fv_matrix1d.hpp"
#include "cfd/mesh/mesh1d/fv_mesh1d.hpp"
#include "cfd/schemes/interpolation/harmonic_mean.hpp"

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <cassert>

namespace cfd::fvm
{

namespace {

void validate_inputs(const field::VolScalarField1D& gamma,
                     const fv_matrix::FvMatrix1D& matrix)
{
    const mesh::FvMesh1D& mesh = matrix.Mesh();

    if (&gamma.Mesh() != &mesh) {
        throw std::invalid_argument(
            "Laplacian coefficient field and matrix must use the same mesh object");
    }

    if (gamma.size() != mesh.N_Cells() || matrix.size() != mesh.N_Cells()) 
    {
        throw std::invalid_argument(
            "Laplacian field and matrix sizes must match the mesh");
    }

    for (std::size_t cell = 0; cell < gamma.size(); ++cell)
    {
        const double value = gamma[cell];

        if (!std::isfinite(value) || value < 0.0) {
            throw std::invalid_argument(
                "Laplacian diffusion coefficients must be finite and nonnegative");
        }
    }
}

} // namespace

void Laplacian(const field::VolScalarField1D& gamma,
               fv_matrix::FvMatrix1D& matrix)
{
    validate_inputs(gamma, matrix);

    const mesh::FvMesh1D& mesh = matrix.Mesh();
    const std::size_t n_face = mesh.N_Faces();

    // Assemble internal faces only. Boundary-condition APIs add applicable
    // diagonal and source contributions to the boundary cell row separately.
// Each internal face is visited once, excluding both boundary faces.
for (mesh::FaceId f = 1; f < n_face - 1; ++f)
{
    const mesh::CellId owner     = mesh.Owner(f);
    const mesh::CellId neighbour = *mesh.Neighbour(f);

    // Face geometry: independent of the direction from which we look at it.
    const double d_owner     = mesh.Distance_Owner_face(f);
    const double d_neighbour = mesh.Distance_Neighbour_face(f);
    const double face_area   = mesh.Face_Area(f);

    // Face diffusivity by harmonic (distance-weighted) interpolation
    const double gamma_face =
        (gamma[owner] == 0.0 || gamma[neighbour] == 0.0)
            ? 0.0
            : schemes::interpolation::harmonic_mean(
                  gamma[owner], gamma[neighbour], d_owner, d_neighbour);

    // Sf_Owner contains area; with the current unit area this product is +1.
    // The expression below also multiplies by face_area, so it relies on unit area.
    const double geom_factor = mesh.Sf_Owner(f) * mesh.e_ON(f);

    // Face conductance: D_f = (Gamma_f * A_f) / d_ON
    const double D_f = geom_factor * gamma_face * face_area / mesh.d_ON(f);

    if (!std::isfinite(D_f))
    {
        throw std::overflow_error(
            "Laplacian internal-face conductance is not finite");
    }

    // Contribution of this face to the owner row:
    matrix.Add_a_P(owner, D_f);
    matrix.Add_OffDiagonal(owner, neighbour, -D_f);

    // Contribution of the same face to the neighbour row:
    matrix.Add_a_P(neighbour, D_f);
    matrix.Add_OffDiagonal(neighbour, owner, -D_f);
}


}

} // namespace cfd::fvm
