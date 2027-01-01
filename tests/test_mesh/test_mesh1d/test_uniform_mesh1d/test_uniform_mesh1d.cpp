#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <cfd/boundary/boundary1d/boundary_condition1d.hpp>
#include <cfd/boundary/boundary1d/dirichlet_boundary1d.hpp>
#include <cfd/boundary/boundary1d/neumann_boundary1d.hpp>
#include <cfd/boundary/boundary1d/robin_boundary1d.hpp>
#include <cfd/finite_volume/fvm/fvm1d/diffusion1d.hpp>
#include <cfd/fv_matrix/fv_matrix1d.hpp>
#include <cfd/linear_algebra/solvers/tdma_solver.hpp>
#include <cfd/geometry/domain/domain1d.hpp>
#include <cfd/mesh/mesh1d/fv_mesh1d.hpp>

namespace
{

void require(bool condition, const char* message)
{
    if (!condition)
    {
        throw std::runtime_error(message);
    }
}

template<class Exception, class Operation>
void require_exception(Operation operation)
{
    try
    {
        operation();
    }
    catch (const Exception&)
    {
        return;
    }
    throw std::runtime_error("Expected mesh operation exception");
}

void check_contracts()
{
    using cfd::geometry::Domain1D;
    using cfd::mesh::FvMesh1D;

    static_assert(std::is_base_of_v<cfd::boundary::BoundaryCondition1D,
                                    cfd::boundary::DirichletBoundary1D>);
    static_assert(std::is_base_of_v<cfd::boundary::BoundaryCondition1D,
                                    cfd::boundary::NeumannBoundary1D>);
    static_assert(std::is_base_of_v<cfd::boundary::BoundaryCondition1D,
                                    cfd::boundary::RobinBoundary1D>);
    static_assert(std::has_virtual_destructor_v<cfd::boundary::BoundaryCondition1D>);
    static_assert(!std::is_copy_assignable_v<FvMesh1D>);
    static_assert(!std::is_move_assignable_v<FvMesh1D>);
    static_assert(std::is_copy_constructible_v<FvMesh1D>);
    static_assert(std::is_move_constructible_v<FvMesh1D>);

    Domain1D domain(-2.0, 2.0);
    const FvMesh1D mesh(domain, 4);
    require(mesh.Start_Coord() == domain.Start_Coord() &&
            mesh.End_Coord() == domain.End_Coord() &&
            mesh.Length() == domain.Length(), "Mesh bounds do not match Domain1D interface");
    require(mesh.N_Cells() == 4 && mesh.N_Faces() == 5, "Incorrect mesh counts");
    require(mesh.Face_Coords().size() == mesh.N_Faces() &&
            mesh.Cell_Center_Coords().size() == mesh.N_Cells() &&
            mesh.Cell_Volumes().size() == mesh.N_Cells(),
            "Geometry storage sizes do not match mesh counts");
    for (std::size_t f = 0; f < mesh.N_Faces(); ++f)
    {
        require(mesh.Face_Coord(f) == -2.0 + static_cast<double>(f),
                "Incorrect uniform face geometry");
        require(mesh.Face_Area(f) == 1.0, "Incorrect face area");
    }
    for (std::size_t c = 0; c < mesh.N_Cells(); ++c)
    {
        const auto faces = mesh.Cell_Face_Indices(c);
        require(mesh.Cell_Center_Coord(c) == -1.5 + static_cast<double>(c) &&
                mesh.Cell_Volume(c) == 1.0 &&
                faces[0] == c && faces[1] == c + 1 &&
                mesh.d_CF(c, faces[0]) == 0.5 &&
                mesh.d_CF(c, faces[1]) == 0.5,
                "Incorrect cell geometry");
    }
    for (std::size_t f = 0; f < mesh.N_Faces(); ++f)
    {
        const auto owner = mesh.Owner_Index(f);
        const auto neighbour = mesh.Neighbour_Index(f);
        require(owner == (f == 0 ? 0 : f - 1), "Incorrect face owner");
        require(mesh.Sf_Owner(f) == (f == 0 ? -1.0 : 1.0) &&
                mesh.d_OF(f) == mesh.d_CF(owner, f),
                "Incorrect owner orientation");
        if (f > 0 && f < mesh.N_Cells())
        {
            require(neighbour && *neighbour == f &&
                    mesh.Sf_Neighbour(f) == -mesh.Sf_Owner(f) &&
                    mesh.e_ON(f) == 1.0 &&
                    mesh.d_NF(f) == mesh.d_CF(*neighbour, f) &&
                    mesh.d_ON(f) == mesh.d_OF(f) + mesh.d_NF(f),
                    "Incorrect neighbour orientation");
        }
        else require(!neighbour, "Boundary face has a neighbour");
    }
    require_exception<std::out_of_range>([&] { (void)mesh.Owner_Index(5); });
    require_exception<std::out_of_range>([&] { (void)mesh.Face_Area(mesh.N_Faces()); });
    require_exception<std::out_of_range>([&] { (void)mesh.Neighbour_Index(5); });
    require_exception<std::out_of_range>([&] { (void)mesh.Sf(5); });
    require_exception<std::out_of_range>([&] { (void)mesh.e_ON(0); });
    require_exception<std::out_of_range>([&] { (void)mesh.e_ON(4); });
    require_exception<std::out_of_range>([&] { (void)mesh.e_ON(5); });
    require_exception<std::out_of_range>([&] { (void)mesh.d_OF(5); });
    require_exception<std::out_of_range>([&] { (void)mesh.d_NF(0); });
    require_exception<std::out_of_range>([&] { (void)mesh.d_NF(4); });
    require_exception<std::out_of_range>([&] { (void)mesh.d_NF(5); });

    const FvMesh1D one(Domain1D(0.0, 1.0), 1);
    require(one.Owner_Index(0) == 0 && one.Owner_Index(1) == 0 &&
            !one.Neighbour_Index(0) && !one.Neighbour_Index(1) &&
            one.Cell_Face_Indices(0)[0] == 0 && one.Cell_Face_Indices(0)[1] == 1 &&
            one.d_CF(0, 0) == 0.5 && one.d_CF(0, 1) == 0.5 &&
            one.Sf_Owner(0) == -1.0 && one.Sf_Owner(1) == 1.0 &&
            one.d_OF(0) == 0.5 && one.d_OF(1) == 0.5,
            "Single cell topology is incorrect");
    require_exception<std::out_of_range>([&] { (void)one.e_ON(0); });
    require_exception<std::out_of_range>([&] { (void)one.d_NF(1); });
    const cfd::boundary::NeumannBoundary1D left_gradient(
        "left", cfd::boundary::BoundarySide1D::Start, 2.0);
    const cfd::boundary::NeumannBoundary1D right_gradient(
        "right", cfd::boundary::BoundarySide1D::End, 2.0);
    require(left_gradient.coordinate_gradient() == -2.0 &&
            right_gradient.coordinate_gradient() == 2.0, "Neumann orientation is incorrect");

    cfd::field::VolScalarField1D gamma("gamma", mesh, 1.0);
    cfd::field::VolScalarField1D neumann_gamma("neumann gamma", mesh, 1.0);
    neumann_gamma[0] = 2.0;
    neumann_gamma[3] = 5.0;

    {
        using cfd::boundary::BoundaryCondition1D;
        using cfd::boundary::BoundarySide1D;

        cfd::fv_matrix::FvMatrix1D dirichlet_system(mesh);
        const cfd::boundary::DirichletBoundary1D dirichlet(
            "dispatch dirichlet", BoundarySide1D::Start, 4.0);
        const BoundaryCondition1D& dirichlet_condition = dirichlet;
        dirichlet_condition.Apply(gamma, dirichlet_system);
        require(dirichlet_system.a_P(0) == 2.0 && dirichlet_system.b(0) == 8.0 &&
                    dirichlet_system.a_E(0) == 0.0,
                "Dirichlet base-reference dispatch assembled the wrong row");

        cfd::fv_matrix::FvMatrix1D neumann_system(mesh);
        const cfd::boundary::NeumannBoundary1D neumann(
            "dispatch neumann", BoundarySide1D::Start, 3.0);
        const BoundaryCondition1D& neumann_condition = neumann;
        neumann_condition.Apply(neumann_gamma, neumann_system);
        require(neumann_system.b(0) == 6.0 && neumann_system.a_P(0) == 0.0 &&
                    neumann_system.a_E(0) == 0.0,
                "Neumann base-reference dispatch must update only the source");

        cfd::fv_matrix::FvMatrix1D robin_system(mesh);
        const cfd::boundary::RobinBoundary1D robin(
            "dispatch robin", BoundarySide1D::Start, 2.0, 3.0);
        const BoundaryCondition1D& robin_condition = robin;
        robin_condition.Apply(neumann_gamma, robin_system);
        require(robin_system.a_P(0) == 2.0 && robin_system.b(0) == 6.0 &&
                    robin_system.a_E(0) == 0.0,
                "Robin base-reference dispatch assembled the wrong row");
    }

    cfd::fv_matrix::FvMatrix1D neumann_system(mesh);
    neumann_system.Set_a_P(0, 7.0);
    neumann_system.Set_a_P(3, 9.0);
    cfd::boundary::NeumannBoundary1D start_neumann(
        "start", cfd::boundary::BoundarySide1D::Start, 3.0);
    start_neumann.Apply(neumann_gamma, neumann_system);
    require(neumann_system.b(0) == 6.0 && neumann_system.a_P(0) == 7.0 &&
                neumann_system.a_P(3) == 9.0,
            "Start Neumann assembly must add gamma_owner * outward gradient * area without changing coefficients");
    cfd::boundary::NeumannBoundary1D end_neumann(
        "end", cfd::boundary::BoundarySide1D::End, -2.0);
    end_neumann.Apply(neumann_gamma, neumann_system);
    require(neumann_system.b(3) == -10.0 && neumann_system.a_P(3) == 9.0,
            "End Neumann assembly selected the wrong owner or changed a coefficient");
    cfd::boundary::NeumannBoundary1D zero_neumann(
        "zero", cfd::boundary::BoundarySide1D::Start, 0.0);
    zero_neumann.Apply(neumann_gamma, neumann_system);
    require(neumann_system.b(0) == 6.0,
            "Zero Neumann gradient must not change the source");
    require(start_neumann.coordinate_gradient() == -3.0 &&
                neumann_system.b(0) > 0.0,
            "Neumann assembly must not apply the start outward-normal sign twice");

    {
        using cfd::boundary::BoundarySide1D;
        using cfd::boundary::GradientType;
        cfd::fv_matrix::FvMatrix1D typed_system(mesh);
        typed_system.Set_a_P(0, 7.0);
        typed_system.Set_a_P(3, 9.0);
        const double b0 = typed_system.b(0);
        const double b3 = typed_system.b(3);
        cfd::boundary::NeumannBoundary1D("s_coord", BoundarySide1D::Start, 2.0,
                                         GradientType::Coordinate)
            .Apply(neumann_gamma, typed_system);
        require(typed_system.b(0) - b0 == -4.0 && typed_system.a_P(0) == 7.0,
                "Start coordinate gradient +2 must give g_n = -2 and b change -2*Gamma*A");
        cfd::boundary::NeumannBoundary1D("e_coord", BoundarySide1D::End, 2.0,
                                         GradientType::Coordinate)
            .Apply(neumann_gamma, typed_system);
        require(typed_system.b(3) - b3 == 10.0 && typed_system.a_P(3) == 9.0,
                "End coordinate gradient +2 must give g_n = +2 and b change +2*Gamma*A");
        const cfd::boundary::NeumannBoundary1D s_normal("s_normal", BoundarySide1D::Start,
                                                        2.0, GradientType::Normal);
        const cfd::boundary::NeumannBoundary1D e_normal("e_normal", BoundarySide1D::End,
                                                        2.0, GradientType::Normal);
        require(s_normal.normal_gradient() == 2.0 && e_normal.normal_gradient() == 2.0,
                "Normal gradient input must be used directly");
        s_normal.Apply(neumann_gamma, typed_system);
        e_normal.Apply(neumann_gamma, typed_system);
        require(typed_system.b(0) - b0 == -4.0 + 4.0 && typed_system.b(3) - b3 == 20.0 &&
                    typed_system.a_P(0) == 7.0 && typed_system.a_P(3) == 9.0,
                "Normal gradient assembly must add Gamma*A*g_n and keep the diagonal");
        require_exception<std::invalid_argument>([&] {
            cfd::boundary::NeumannBoundary1D("bad", BoundarySide1D::Start, 1.0,
                                             static_cast<GradientType>(99));
        });
    }

    const FvMesh1D other_mesh(Domain1D(0.0, 1.0), 4);
    cfd::field::VolScalarField1D other_gamma("other gamma", other_mesh, 1.0);
    require_exception<std::invalid_argument>([&] {
        start_neumann.Apply(other_gamma, neumann_system);
    });
    cfd::field::VolScalarField1D invalid_neumann_gamma("invalid", mesh, 1.0);
    invalid_neumann_gamma[0] = std::numeric_limits<double>::quiet_NaN();
    require_exception<std::invalid_argument>([&] {
        start_neumann.Apply(invalid_neumann_gamma, neumann_system);
    });
    invalid_neumann_gamma[0] = -1.0;
    require_exception<std::invalid_argument>([&] {
        start_neumann.Apply(invalid_neumann_gamma, neumann_system);
    });
    cfd::boundary::NeumannBoundary1D invalid_gradient(
        "invalid gradient", cfd::boundary::BoundarySide1D::Start, 0.0);
    invalid_gradient.set_normal_gradient(std::numeric_limits<double>::infinity());
    require_exception<std::invalid_argument>([&] {
        invalid_gradient.Apply(neumann_gamma, neumann_system);
    });
    require_exception<std::invalid_argument>([&] {
        cfd::boundary::NeumannBoundary1D("invalid side",
            static_cast<cfd::boundary::BoundarySide1D>(99), 0.0);
    });
    cfd::boundary::NeumannBoundary1D overflowing_gradient(
        "overflow", cfd::boundary::BoundarySide1D::Start,
        std::numeric_limits<double>::max());
    const double source_before_overflow = neumann_system.b(0);
    require_exception<std::overflow_error>([&] {
        overflowing_gradient.Apply(neumann_gamma, neumann_system);
    });
    require(neumann_system.b(0) == source_before_overflow &&
                neumann_system.a_P(0) == 7.0,
            "Rejected Neumann assembly modified the matrix");

    {
        using cfd::boundary::BoundarySide1D;
        using cfd::boundary::RobinBoundary1D;
        cfd::fv_matrix::FvMatrix1D robin_system(mesh);
        robin_system.Set_a_P(0, 7.0);
        robin_system.Set_a_P(3, 9.0);
        robin_system.Set_b(0, 1.0);
        robin_system.Set_b(3, 2.0);
        robin_system.Set_a_E(0, -3.0);
        robin_system.Set_a_W(3, -4.0);
        RobinBoundary1D start("start", BoundarySide1D::Start, 2.0, 3.0);
        RobinBoundary1D end("end", BoundarySide1D::End, 2.0, 3.0);
        require(start.name() == "start" && start.side() == BoundarySide1D::Start &&
                    start.type() == cfd::boundary::BoundaryType::Robin &&
                    start.transfer_coefficient() == 2.0 && start.ambient_value() == 3.0,
                "Robin accessors are incorrect");
        start.Apply(neumann_gamma, robin_system);
        end.Apply(neumann_gamma, robin_system);
        require(robin_system.a_P(0) == 9.0 && robin_system.a_P(3) == 11.0 &&
                    robin_system.b(0) == 7.0 && robin_system.b(3) == 8.0 &&
                    robin_system.a_E(0) == -3.0 && robin_system.a_W(3) == -4.0,
                "Robin assembly must add the same positive contribution at both ends");
        require_exception<std::invalid_argument>([&] {
            RobinBoundary1D("invalid", static_cast<BoundarySide1D>(99), 1.0, 1.0);
        });
        require_exception<std::invalid_argument>([&] { start.Apply(other_gamma, robin_system); });
        require_exception<std::invalid_argument>([&] { start.Apply(invalid_neumann_gamma, robin_system); });
        start.set_transfer_coefficient(std::numeric_limits<double>::infinity());
        require_exception<std::invalid_argument>([&] { start.Apply(neumann_gamma, robin_system); });
        start.set_transfer_coefficient(-1.0);
        require_exception<std::invalid_argument>([&] { start.Apply(neumann_gamma, robin_system); });
        start.set_transfer_coefficient(2.0);
        start.set_ambient_value(std::numeric_limits<double>::quiet_NaN());
        require_exception<std::invalid_argument>([&] { start.Apply(neumann_gamma, robin_system); });
        start.set_ambient_value(std::numeric_limits<double>::max());
        require_exception<std::overflow_error>([&] { start.Apply(neumann_gamma, robin_system); });
        require(robin_system.a_P(0) == 9.0 && robin_system.b(0) == 7.0,
                "Rejected Robin assembly modified the matrix");
        start.set_transfer_coefficient(0.0);
        start.set_ambient_value(3.0);
        start.Apply(neumann_gamma, robin_system);
        require(robin_system.a_P(0) == 9.0 && robin_system.b(0) == 7.0,
                "Zero Robin transfer coefficient must not change the row");
    }

    cfd::fv_matrix::FvMatrix1D system(mesh);
    cfd::fvm::Diffusion(gamma, system);
    require(system.a_P(0) == 1.0 && system.a_E(0) == -1.0 &&
            system.a_W(1) == -1.0 && system.a_P(1) == 2.0,
            "Internal diffusion stencil is incorrect");
    cfd::boundary::DirichletBoundary1D("left", cfd::boundary::BoundarySide1D::Start, 0.0).Apply(gamma, system);
    cfd::boundary::DirichletBoundary1D("right", cfd::boundary::BoundarySide1D::End, 4.0).Apply(gamma, system);
    require(system.a_P(0) == 3.0 && system.a_P(3) == 3.0 && system.b(3) == 8.0,
            "Dirichlet boundary stencil is incorrect");
    const auto solution = cfd::linear_algebra::TDMASolver::solve(system.Matrix());
    for (std::size_t c = 0; c < mesh.N_Cells(); ++c)
        require(std::abs(solution[c] - (static_cast<double>(c) + 0.5)) < 1e-12,
                "Diffusion solution is not linear");
    cfd::field::VolScalarField1D one_gamma("gamma", one, 1.0);
    cfd::fv_matrix::FvMatrix1D one_system(one);
    cfd::fvm::Diffusion(one_gamma, one_system);
    require(one.Owner_Index(0) == 0 && one.Owner_Index(one.N_Cells()) == 0 &&
                one.d_OF(0) == 0.5 &&
                one.d_OF(one.N_Cells()) == 0.5 &&
                one.Face_Area(0) == 1.0 && one.Face_Area(one.N_Cells()) == 1.0,
            "Boundary geometry accessors must be valid on both faces of a single-cell mesh");
    cfd::boundary::DirichletBoundary1D left_one(
        "left", cfd::boundary::BoundarySide1D::Start, 1.0);
    cfd::boundary::DirichletBoundary1D right_one(
        "right", cfd::boundary::BoundarySide1D::End, 3.0);
    left_one.Apply(one_gamma, one_system);
    require(one_system.a_P(0) == 2.0 && one_system.b(0) == 2.0,
            "Start Dirichlet condition must add its conductance and source to the only cell");
    right_one.Apply(one_gamma, one_system);
    require(one_system.a_P(0) == 4.0 && one_system.b(0) == 8.0,
            "End Dirichlet condition must accumulate its conductance and source in the only cell");

    cfd::field::VolScalarField1D negative_gamma("negative gamma", one, -1.0);
    cfd::fv_matrix::FvMatrix1D invalid_system(one);
    require_exception<std::invalid_argument>([&] { left_one.Apply(negative_gamma, invalid_system); });
    require(invalid_system.a_P(0) == 0.0 && invalid_system.a_W(0) == 0.0 &&
                invalid_system.a_E(0) == 0.0 && invalid_system.b(0) == 0.0,
            "Rejected Dirichlet assembly modified the matrix");

    // The public mesh constructor guarantees finite, positive cell-face distances,
    // and the 1D unit-area convention makes every valid face area exactly 1.0.
    // Therefore invalid distances or zero/negative areas cannot be injected into
    // DirichletBoundary1D through its supported mesh API.

    const FvMesh1D non_uniform(Domain1D(0.0, 1.0), 3,
                               cfd::mesh::GradingType::Forward, 2.0);
    cfd::field::VolScalarField1D non_uniform_gamma("gamma", non_uniform, 2.0);
    cfd::fv_matrix::FvMatrix1D non_uniform_system(non_uniform);
    cfd::fvm::Diffusion(non_uniform_gamma, non_uniform_system);
    constexpr double analytic_slope = 3.0;
    constexpr double analytic_intercept = 2.0;
    const double analytic_boundary_value = analytic_intercept;
    const double analytic_owner_value =
        analytic_intercept + analytic_slope * non_uniform.Cell_Center_Coord(0);
    const double analytic_neighbour_value =
        analytic_intercept + analytic_slope * non_uniform.Cell_Center_Coord(1);
    const double boundary_distance = non_uniform.d_OF(0);
    const double boundary_conductance =
        non_uniform_gamma[0] * non_uniform.Face_Area(0) / boundary_distance;
    const double internal_conductance =
        non_uniform_gamma[0] * non_uniform.Face_Area(1) / non_uniform.d_ON(1);
    cfd::boundary::DirichletBoundary1D(
        "non-uniform start", cfd::boundary::BoundarySide1D::Start,
        analytic_boundary_value).Apply(non_uniform_gamma, non_uniform_system);
    require(std::abs(non_uniform_system.a_P(0) -
                     (boundary_conductance + internal_conductance)) < 1e-12 &&
                std::abs(non_uniform_system.a_E(0) + internal_conductance) < 1e-12 &&
                std::abs(non_uniform_system.b(0) -
                         boundary_conductance * analytic_boundary_value) < 1e-12,
            "Non-uniform boundary row must combine internal diffusion with the analytical Dirichlet contribution");
    require(std::abs(non_uniform_system.a_P(0) * analytic_owner_value +
                     non_uniform_system.a_E(0) * analytic_neighbour_value -
                     non_uniform_system.b(0)) < 1e-12,
            "Non-uniform boundary row must reproduce the analytical linear field");
    require(mesh.d_ON(1) == 1.0 && mesh.d_ON(3) == 1.0, "Incorrect cell distance");
    require_exception<std::out_of_range>([&] { (void)mesh.d_ON(0); });
    require_exception<std::out_of_range>([&] { (void)mesh.d_ON(4); });
    require_exception<std::out_of_range>([&] { (void)mesh.Cell_Face_Indices(4); });
    require_exception<std::out_of_range>([&] { (void)mesh.d_CF(0, 2); });
    require_exception<std::out_of_range>([&] { (void)mesh.d_CF(3, 5); });
    require_exception<std::out_of_range>([&] { (void)mesh.d_CF(4, 4); });
    require_exception<std::out_of_range>([&] { (void)mesh.Face_Coord(5); });
    require_exception<std::out_of_range>([&] { (void)mesh.Cell_Volume(4); });

    const auto check_domain_update = [&] {
        require(mesh.Start_Coord() == -2.0 && mesh.End_Coord() == 2.0 && mesh.Length() == 4.0,
                "Domain mutation changed the mesh snapshot");
        const FvMesh1D updated(domain, 4);
        require(updated.Start_Coord() == domain.Start_Coord() &&
                updated.End_Coord() == domain.End_Coord() &&
                updated.Length() == domain.Length() &&
                updated.Cell_Volume(0) == domain.Length() / 4.0 &&
                updated.Face_Coord(0) == domain.Start_Coord() &&
                updated.Face_Coord(4) == domain.End_Coord(),
                "New mesh did not use updated domain interval");
    };
    domain.Set_Start_Coord(-3.0);
    check_domain_update();
    domain.Set_End_Coord(5.0);
    check_domain_update();
    domain.Set_Length(4.0);
    check_domain_update();
    domain.Set_Bounds(10.0, 14.0);
    check_domain_update();

    auto rounded = Domain1D::From_Start_And_Length(1e16, 3.0);
    const FvMesh1D rounded_mesh(rounded, 1);
    require(rounded_mesh.Length() == rounded.Length() && rounded_mesh.Length() != 3.0 &&
            rounded_mesh.Face_Coord(1) == rounded.End_Coord(),
            "Mesh lost represented domain length");

    const FvMesh1D fractional(Domain1D(1.0), 11);
    require(fractional.Face_Coord(0) == 0.0 && fractional.Face_Coord(11) == 1.0,
            "Boundary coordinates were not preserved exactly");
    for (std::size_t c = 0; c < fractional.N_Cells(); ++c)
    {
        require(fractional.Cell_Volume(c) ==
                    fractional.Face_Coord(c + 1) - fractional.Face_Coord(c) &&
                fractional.Face_Coord(c) < fractional.Cell_Center_Coord(c) &&
                fractional.Cell_Center_Coord(c) < fractional.Face_Coord(c + 1),
                "Rounded geometry does not match represented faces");
    }

    const FvMesh1D graded(Domain1D(0.0, 1.0), 4, cfd::mesh::GradingType::Forward, 2.0);
    for (std::size_t f = 1; f < graded.N_Cells(); ++f)
    {
        const auto owner = graded.Owner_Index(f);
        const auto neighbour = *graded.Neighbour_Index(f);
        require(graded.d_OF(f) == graded.d_CF(owner, f) &&
                graded.d_NF(f) == graded.d_CF(neighbour, f) &&
                graded.d_ON(f) == graded.d_OF(f) + graded.d_NF(f) &&
                graded.Sf_Owner(f) == 1.0 && graded.Sf_Neighbour(f) == -1.0 &&
                graded.e_ON(f) == 1.0,
                "Graded mesh face geometry is inconsistent");
    }

    const double inf = std::numeric_limits<double>::infinity();
    const double max = std::numeric_limits<double>::max();
    const double tiny = std::numeric_limits<double>::denorm_min();
    const Domain1D unit(0.0, 1.0);
    require_exception<std::invalid_argument>([&] { (void)FvMesh1D(unit, 0); });
    require_exception<std::length_error>([&] {
        (void)FvMesh1D(unit, std::numeric_limits<std::size_t>::max());
    });
    require_exception<std::length_error>([&] {
        (void)FvMesh1D(unit, std::vector<double>().max_size());
    });
    require_exception<std::invalid_argument>([&] { (void)FvMesh1D(Domain1D(tiny), 2); });
    require_exception<std::invalid_argument>([&] {
        (void)FvMesh1D(Domain1D(1.0, std::nextafter(1.0, inf)), 1);
    });
    require_exception<std::invalid_argument>([] {
        (void)FvMesh1D(Domain1D(1e16, 1e16 + 4.0), 4);
    });

    const FvMesh1D extreme(Domain1D(0.0, max), 1);
    require(extreme.Cell_Volume(0) == max && extreme.Cell_Center_Coord(0) == max * 0.5,
            "Finite extreme domain geometry failed");

    FvMesh1D source(unit, 3);
    const FvMesh1D copy(source);
    require(copy.N_Cells() == 3 && source.N_Cells() == 3, "Copy changed the source mesh");
    const std::size_t face_count = source.N_Faces();
    std::vector<double> face_areas;
    for (std::size_t face = 0; face < face_count; ++face)
    {
        const double area = source.Face_Area(face);
        require(std::isfinite(area), "Source face area is not finite");
        face_areas.push_back(area);
    }
    const FvMesh1D moved(std::move(source));
    require(moved.N_Cells() == 3, "Move construction lost geometry");
    require(moved.N_Faces() == face_count, "Move construction lost faces");
    for (std::size_t face = 0; face < face_count; ++face)
    {
        double area;
        try
        {
            area = moved.Face_Area(face);
        }
        catch (const std::exception& error)
        {
            throw std::runtime_error(std::string("Moved destination Face_Area failed: ") + error.what());
        }
        require(area == face_areas[face], "Move construction changed a face area");
    }
    // NOLINTNEXTLINE(bugprone-use-after-move): the moved-from contract is under test.
    require(source.N_Cells() == 0 && source.N_Faces() == 0, "Moved-from mesh is not empty");
    require_exception<std::out_of_range>([&] { (void)source.Owner_Index(0); });
    require_exception<std::out_of_range>([&] { (void)source.Sf(0); });
    require_exception<std::logic_error>([&] { (void)source.Start_Coord(); });
    require_exception<std::logic_error>([&] { (void)source.End_Coord(); });
    require_exception<std::logic_error>([&] { (void)source.Length(); });

    std::ostringstream details;
    FvMesh1D tiny_cells(Domain1D(0.0, 1.0), 4, cfd::mesh::GradingType::Forward, 1.0);
    tiny_cells.Print_Details(details);
    require(details.str().find("FvMesh1D Geometry Details") != std::string::npos,
            "Print_Details produced no header");
    std::cout << "FvMesh1D contract checks passed\n";
}

} // namespace

int main()
{
    try
    {
        check_contracts();
    }
    catch (const std::exception& error)
    {
        std::cerr << "Uniform mesh contract check failed: " << error.what() << '\n';
        return 1;
    }
    const cfd::geometry::Domain1D domain(0.0, 1.0);
    const cfd::mesh::FvMesh1D mesh(domain, 11);

    mesh.Print_Details(std::cout);
    std::cin.get();
    return 0;
}
