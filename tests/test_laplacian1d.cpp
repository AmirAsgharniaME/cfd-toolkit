#include "../src/finite_volume/fvm/fvm1d/internal_conductance1d.hpp"
#include <cfd/boundary/boundary1d/dirichlet_boundary1d.hpp>
#include <cfd/boundary/boundary1d/neumann_boundary1d.hpp>
#include <cfd/boundary/boundary1d/robin_boundary1d.hpp>
#include <cfd/finite_volume/fvm/fvm1d/laplacian1d.hpp>
#include <cfd/fv_matrix/fv_matrix1d.hpp>
#include <cfd/geometry/domain/domain1d.hpp>
#include <cfd/linear_algebra/solvers/tdma_solver.hpp>
#include <cfd/mesh/mesh1d/fv_mesh1d.hpp>
#include <cfd/schemes/interpolation/harmonic_mean.hpp>

#include <cmath>
#include <iostream>
#include <stdexcept>

namespace
{
void check(double actual, double expected)
{
    if (!std::isfinite(actual) || std::abs(actual - expected) > 1e-12 * (1.0 + std::abs(expected)))
        throw std::runtime_error("Laplacian regression failed");
}
}

int main()
{
    using cfd::fvm::detail::internal_conductance;
    const double gamma = cfd::schemes::interpolation::harmonic_mean(2.0, 6.0, 0.25, 0.75);
    check(gamma, 4.0);
    check(internal_conductance(1.0, 1.0, gamma, 1.0), 4.0);
    check(internal_conductance(2.0, 1.0, gamma, 1.0), 8.0);
    const double conductance = internal_conductance(3.0, 1.0, gamma, 1.0);
    check(conductance, 12.0);
    check(2.0 * conductance, 24.0);
    check(-2.0 * conductance, -24.0);
    check(internal_conductance(-3.0, -1.0, gamma, 1.0), 12.0);
    const double reversed_gamma = cfd::schemes::interpolation::harmonic_mean(6.0, 2.0, 0.75, 0.25);
    check(internal_conductance(-3.0, -1.0, reversed_gamma, 1.0) * -2.0, -24.0);
    check(internal_conductance(3.0, 1.0, gamma, 2.0), 6.0);
    check(internal_conductance(3.0, 1.0, gamma * 2.0, 1.0), 24.0);

    const cfd::mesh::FvMesh1D mesh(cfd::geometry::Domain1D(0.0, 1.0), 2,
                                   cfd::mesh::GradingType::Forward, 3.0);
    cfd::field::VolScalarField1D properties("gamma", mesh, 2.0);
    properties[1] = 6.0;
    cfd::fv_matrix::FvMatrix1D matrix(mesh);
    cfd::fvm::Laplacian(properties, matrix);
    const double expected = 1.0 / (mesh.Distance_Owner_face(1) / 2.0 +
                                    mesh.Distance_Neighbour_face(1) / 6.0);
    check(matrix.a_P(0), expected);
    check(matrix.a_E(0), -expected);
    check(matrix.a_W(1), -expected);
    check(matrix.a_P(1), expected);
    check(matrix.a_P(0) + matrix.a_E(0), 0.0);
    check(matrix.a_W(1) + matrix.a_P(1), 0.0);

    properties[1] = 2.0;
    cfd::fv_matrix::FvMatrix1D rod(mesh);
    cfd::fvm::Laplacian(properties, rod);
    cfd::boundary::DirichletBoundary1D("start", cfd::boundary::BoundarySide1D::Start, 1.0).Apply(properties, rod);
    cfd::boundary::DirichletBoundary1D("end", cfd::boundary::BoundarySide1D::End, 4.0).Apply(properties, rod);
    const auto solution = cfd::linear_algebra::TDMASolver::solve(rod.Matrix());
    for (std::size_t cell = 0; cell < mesh.N_Cells(); ++cell)
        check(solution[cell], 1.0 + 3.0 * mesh.Cell_Center_Coord(cell));
    check(2.0 * (solution[0] - solution[1]) / mesh.d_ON(1), -6.0);

    const cfd::mesh::FvMesh1D one(cfd::geometry::Domain1D(0.0, 1.0), 1);
    cfd::field::VolScalarField1D one_gamma("gamma", one, 2.0);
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
    std::cout << "Laplacian regression checks passed\n";
}
