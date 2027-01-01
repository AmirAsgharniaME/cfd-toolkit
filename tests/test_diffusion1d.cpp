#include <cfd/boundary/boundary1d/dirichlet_boundary1d.hpp>
#include <cfd/boundary/boundary1d/neumann_boundary1d.hpp>
#include <cfd/boundary/boundary1d/robin_boundary1d.hpp>
#include <cfd/finite_volume/fvm/fvm1d/diffusion1d.hpp>
#include <cfd/fv_matrix/fv_matrix1d.hpp>
#include <cfd/geometry/domain/domain1d.hpp>
#include <cfd/linear_algebra/solvers/tdma_solver.hpp>
#include <cfd/mesh/mesh1d/fv_mesh1d.hpp>
#include <cfd/schemes/interpolation/harmonic_mean.hpp>

#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace
{
void check(double actual, double expected)
{
    if (!std::isfinite(actual) || std::abs(actual - expected) > 1e-12 * (1.0 + std::abs(expected)))
        throw std::runtime_error("Diffusion regression failed");
}
}

int main()
{
    const double gamma = cfd::schemes::interpolation::harmonic_mean(2.0, 6.0, 0.25, 0.75);
    check(gamma, 4.0);
    const double reversed_gamma = cfd::schemes::interpolation::harmonic_mean(6.0, 2.0, 0.75, 0.25);
    check(reversed_gamma, gamma);

    const cfd::mesh::FvMesh1D mesh(cfd::geometry::Domain1D(0.0, 1.0), 2,
                                   cfd::mesh::GradingType::Forward, 3.0);
    cfd::field::VolScalarField1D properties("gamma", mesh, 2.0);
    properties[1] = 6.0;
    cfd::fv_matrix::FvMatrix1D matrix(mesh);
    cfd::fvm::Diffusion(properties, matrix);
    const double expected = 1.0 / (mesh.d_OF(1) / 2.0 +
                                    mesh.d_NF(1) / 6.0);
    check(matrix.a_P(0), expected);
    check(matrix.a_E(0), -expected);
    check(matrix.a_W(1), -expected);
    check(matrix.a_P(1), expected);
    check(matrix.a_P(0) + matrix.a_E(0), 0.0);
    check(matrix.a_W(1) + matrix.a_P(1), 0.0);

    properties[0] *= 2.0;
    properties[1] *= 2.0;
    cfd::fv_matrix::FvMatrix1D scaled_matrix(mesh);
    cfd::fvm::Diffusion(properties, scaled_matrix);
    check(scaled_matrix.a_P(0), 2.0 * expected);
    check(scaled_matrix.a_E(0), -2.0 * expected);
    check(scaled_matrix.a_W(1), -2.0 * expected);
    check(scaled_matrix.a_P(1), 2.0 * expected);

    properties[0] = 0.0;
    cfd::fv_matrix::FvMatrix1D zero_matrix(mesh);
    cfd::fvm::Diffusion(properties, zero_matrix);
    check(zero_matrix.a_P(0), 0.0);
    check(zero_matrix.a_E(0), 0.0);
    check(zero_matrix.a_W(1), 0.0);
    check(zero_matrix.a_P(1), 0.0);

    const cfd::mesh::FvMesh1D small_mesh(cfd::geometry::Domain1D(0.0, 2e-200), 2);
    cfd::field::VolScalarField1D small_gamma("gamma", small_mesh, 1e-300);
    cfd::fv_matrix::FvMatrix1D small_matrix(small_mesh);
    cfd::fvm::Diffusion(small_gamma, small_matrix);
    check(small_matrix.a_P(0) / 1e-100, 1.0);
    check(small_matrix.a_E(0) / 1e-100, -1.0);
    check(small_matrix.a_W(1) / 1e-100, -1.0);
    check(small_matrix.a_P(1) / 1e-100, 1.0);

    const cfd::mesh::FvMesh1D large_mesh(cfd::geometry::Domain1D(0.0, 2e20), 2);
    cfd::field::VolScalarField1D tiny_gamma("gamma", large_mesh, 1e-300);
    cfd::fv_matrix::FvMatrix1D tiny_matrix(large_mesh);
    cfd::fvm::Diffusion(tiny_gamma, tiny_matrix);
    if (tiny_matrix.a_P(0) == 0.0 || tiny_matrix.a_E(0) != -tiny_matrix.a_P(0) ||
        tiny_matrix.a_W(1) != -tiny_matrix.a_P(0) || tiny_matrix.a_P(1) != tiny_matrix.a_P(0))
        throw std::runtime_error("Diffusion subnormal conductance regression failed");

    cfd::field::VolScalarField1D overflow_gamma("gamma", mesh, std::numeric_limits<double>::max());
    cfd::fv_matrix::FvMatrix1D overflow_matrix(mesh);
    bool overflow_rejected = false;
    try
    {
        cfd::fvm::Diffusion(overflow_gamma, overflow_matrix);
    }
    catch (const std::overflow_error&)
    {
        overflow_rejected = true;
    }
    if (!overflow_rejected)
        throw std::runtime_error("Diffusion must reject an overflowing conductance");

    cfd::field::VolScalarField1D invalid_gamma("gamma", mesh, 1.0);
    invalid_gamma[1] = std::numeric_limits<double>::quiet_NaN();
    cfd::fv_matrix::FvMatrix1D invalid_matrix(mesh);
    bool invalid_rejected = false;
    try
    {
        cfd::fvm::Diffusion(invalid_gamma, invalid_matrix);
    }
    catch (const std::invalid_argument&)
    {
        invalid_rejected = true;
    }
    if (!invalid_rejected)
        throw std::runtime_error("Diffusion must reject invalid diffusivity");
    check(invalid_matrix.a_P(0), 0.0);
    check(invalid_matrix.a_P(1), 0.0);

    properties[0] = 2.0;
    properties[1] = 2.0;
    cfd::fv_matrix::FvMatrix1D rod(mesh);
    cfd::fvm::Diffusion(properties, rod);
    cfd::boundary::DirichletBoundary1D("start", cfd::boundary::BoundarySide1D::Start, 1.0).Apply(properties, rod);
    cfd::boundary::DirichletBoundary1D("end", cfd::boundary::BoundarySide1D::End, 4.0).Apply(properties, rod);
    const auto solution = cfd::linear_algebra::TDMASolver::solve(rod.Matrix());
    for (std::size_t cell = 0; cell < mesh.N_Cells(); ++cell)
        check(solution[cell], 1.0 + 3.0 * mesh.Cell_Center_Coord(cell));
    check(2.0 * (solution[0] - solution[1]) / mesh.d_ON(1), -6.0);

    const cfd::mesh::FvMesh1D one(cfd::geometry::Domain1D(0.0, 1.0), 1);
    cfd::field::VolScalarField1D one_gamma("gamma", one, 2.0);
    cfd::fv_matrix::FvMatrix1D one_diffusion(one);
    cfd::fvm::Diffusion(one_gamma, one_diffusion);
    check(one_diffusion.a_P(0), 0.0);
    cfd::fv_matrix::FvMatrix1D normal_boundaries(one);
    cfd::boundary::NeumannBoundary1D("start", cfd::boundary::BoundarySide1D::Start, 3.0).Apply(one_gamma, normal_boundaries);
    check(normal_boundaries.b(0), 6.0);
    cfd::boundary::NeumannBoundary1D("end", cfd::boundary::BoundarySide1D::End, -2.0).Apply(one_gamma, normal_boundaries);
    check(normal_boundaries.b(0), 2.0);
    check(normal_boundaries.a_P(0), 0.0);
    cfd::fv_matrix::FvMatrix1D mixed_boundaries(one);
    cfd::boundary::RobinBoundary1D("start", cfd::boundary::BoundarySide1D::Start, 2.0, 3.0).Apply(one_gamma, mixed_boundaries);
    check(mixed_boundaries.a_P(0), 2.0);
    check(mixed_boundaries.b(0), 6.0);
    cfd::boundary::RobinBoundary1D("end", cfd::boundary::BoundarySide1D::End, 2.0, 3.0).Apply(one_gamma, mixed_boundaries);
    check(mixed_boundaries.a_P(0), 4.0);
    check(mixed_boundaries.b(0), 12.0);
    std::cout << "Diffusion regression checks passed\n";
}
