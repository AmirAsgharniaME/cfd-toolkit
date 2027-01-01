#pragma once

#include "cfd/field/field1d/field1d.hpp"

namespace cfd::fv_matrix
{
class FvMatrix1D;
}

namespace cfd::fvm
{

/// Assemble the internal-face contribution of div(-gamma grad(phi)) into
/// the supplied finite-volume matrix using face-based Fick's law.
/// The physical negative sign is included; no external negative sign is needed.
/// Each shared internal-face transfer enters owner and neighbour balances
/// with opposite signs. This function does not solve the system.
///
/// The owner-outward integrated transfer is
/// -gamma_face * (Sf_Owner * e_ON) / d_ON * (phi_neighbour - phi_owner).
/// Its signed factor is -D_f, where D_f = gamma_face * (Sf_Owner * e_ON) / d_ON.
/// The product contracts the signed 1D area component with the centre-line
/// unit direction.
///
/// No boundary-face contributions or boundary conditions are applied.
/// The diffusion coefficient must be finite and nonnegative in every cell.
/// The field and matrix must refer to the same mesh object.
/// Contributions are accumulated into existing matrix entries.
void Diffusion(
    const field::VolScalarField1D& gamma,
    cfd::fv_matrix::FvMatrix1D& matrix
);

} // namespace cfd::fvm
