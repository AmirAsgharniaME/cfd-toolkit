#include "cfd/finite_volume/fvm/fvm1d/diffusion1d.hpp"

#include "cfd/fv_matrix/fv_matrix1d.hpp"
#include "cfd/mesh/mesh1d/fv_mesh1d.hpp"
#include "cfd/schemes/interpolation/harmonic_mean.hpp"

#include <cmath>
#include <cstddef>
#include <stdexcept>

namespace cfd::fvm
{

namespace {

void validate_inputs(const field::VolScalarField1D& gamma,
                     const fv_matrix::FvMatrix1D& matrix)
{
    const mesh::FvMesh1D& mesh = matrix.Mesh();

    if (&gamma.Mesh() != &mesh) {
        throw std::invalid_argument(
            "Diffusion coefficient field and matrix must use the same mesh object");
    }

    if (gamma.size() != mesh.N_Cells() || matrix.size() != mesh.N_Cells()) 
    {
        throw std::invalid_argument(
            "Diffusion field and matrix sizes must match the mesh");
    }

    for (std::size_t cell = 0; cell < gamma.size(); ++cell)
    {
        const double value = gamma[cell];

        if (!std::isfinite(value) || value < 0.0) {
            throw std::invalid_argument(
                "Diffusion diffusion coefficients must be finite and nonnegative");
        }
    }
}

} // namespace

void Diffusion(const field::VolScalarField1D& gamma,
               fv_matrix::FvMatrix1D& matrix)
{
    validate_inputs(gamma, matrix);

    const mesh::FvMesh1D& mesh = matrix.Mesh();
    for (mesh::FaceId f = 0; f < mesh.N_Faces(); ++f)
    {
        const auto neighbour_index = mesh.Neighbour_Index(f);
        if (!neighbour_index)
            continue;

        const mesh::CellId owner = mesh.Owner_Index(f);
        const mesh::CellId neighbour = *neighbour_index;

        const double d_owner = mesh.d_OF(f);
        const double d_neighbour = mesh.d_NF(f);

        const double gamma_face =
            (gamma[owner] == 0.0 || gamma[neighbour] == 0.0)
                ? 0.0
                : schemes::interpolation::harmonic_mean(
                      gamma[owner], gamma[neighbour], d_owner, d_neighbour);

        // Fick's law gives Q_f = -gamma_face * (Sf_Owner * e_ON) /
        // d_ON * (phi_neighbour - phi_owner), with factor equal to -D_f.
        const double diffusive_flux_factor =
            -gamma_face * (mesh.Sf_Owner(f) * mesh.e_ON(f)) / mesh.d_ON(f);
        if (!std::isfinite(diffusive_flux_factor))
            throw std::overflow_error("Diffusion internal-face conductance is not finite");

        const double coeff_neighbour = diffusive_flux_factor;
        const double coeff_owner = -diffusive_flux_factor;

        // Owner contribution: +Q_f
        matrix.Add_a_P(owner, coeff_owner);
        matrix.Add_OffDiagonal(owner, neighbour, coeff_neighbour);

        // Neighbour contribution: -Q_f
        matrix.Add_a_P(neighbour, -coeff_neighbour);
        matrix.Add_OffDiagonal(neighbour, owner, -coeff_owner);
    }
}

} // namespace cfd::fvm
