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
    const mesh::CellId owner     = mesh.Owner_Index(f);
    const mesh::CellId neighbour = *mesh.Neighbour_Index(f);

    // Positive distances from each incident cell centre to this face.
    const double d_owner     = mesh.d_OF(f);
    const double d_neighbour = mesh.d_NF(f);

    // Face diffusivity by harmonic (distance-weighted) interpolation
    const double gamma_face =
        (gamma[owner] == 0.0 || gamma[neighbour] == 0.0)
            ? 0.0
            : schemes::interpolation::harmonic_mean(
                  gamma[owner], gamma[neighbour], d_owner, d_neighbour);

    // -gamma_face * mesh.Sf_Owner(f) * mesh.e_ON(f) * (phi_neighbour - phi_owner)/ mesh.d_ON(f) = D_f * (phi_neighbour - phi_owner) 
    // = (Df_Neighbour * phi_neighbour) + (Df_Owner *phi_owner)

    const double Df = -1.0 * gamma_face * mesh.Sf_Owner(f) * mesh.e_ON(f) / mesh.d_ON(f);
    const double Df_Neighbour = Df;
    const double Df_Owner = -1* Df;


    if (!std::isfinite(Df_Owner))
    {
        throw std::overflow_error(
            "Laplacian internal-face conductance is not finite");
    }

    // Contribution of this face to the owner row:
    matrix.Add_a_P(owner, Df_Owner);
    matrix.Add_OffDiagonal(owner, neighbour, Df_Neighbour);

    // Contribution of the same face to the neighbour row:
    matrix.Add_a_P(neighbour, -Df_Neighbour);
    matrix.Add_OffDiagonal(neighbour, owner, -Df_Owner);
}


}

} // namespace cfd::fvm
