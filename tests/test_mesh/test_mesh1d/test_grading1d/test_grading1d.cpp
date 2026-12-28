#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <cfd/geometry/domain/domain1d.hpp>
#include <cfd/mesh/grading_type.hpp>
#include <cfd/mesh/mesh1d/grading1d.hpp>
#include <cfd/mesh/mesh1d/fv_mesh1d.hpp>

namespace
{

using cfd::geometry::Domain1D;
using cfd::mesh::GradingType;
using cfd::mesh::FvMesh1D;

constexpr std::array<GradingType, 5> grading_types{
    GradingType::Uniform,
    GradingType::Forward,
    GradingType::Backward,
    GradingType::BothEnds,
    GradingType::Center};

void require(bool condition, const std::string& message)
{
    if (!condition) {
        throw std::runtime_error(message);
    }
}

template<class Exception, class Operation>
void require_exception(Operation operation, const char* message)
{
    try {
        operation();
    }
    catch (const Exception&) {
        return;
    }
    throw std::runtime_error(message);
}

template<class Operation>
void require_invalid_message(Operation operation, const char* expected)
{
    try {
        operation();
    } catch (const std::invalid_argument& error) {
        require(std::string(error.what()) == expected, "unexpected validation message");
        return;
    }
    throw std::runtime_error("expected invalid argument");
}

[[nodiscard]] std::string type_name(const GradingType grading_type)
{
    switch (grading_type) {
    case GradingType::Uniform:
        return "Uniform";
    case GradingType::Forward:
        return "Forward";
    case GradingType::Backward:
        return "Backward";
    case GradingType::BothEnds:
        return "BothEnds";
    case GradingType::Center:
        return "Center";
    }
    return "Unknown";
}

void check_generated_geometry(const Domain1D& domain,
                              const GradingType grading_type,
                              const std::size_t n_cells,
                              const double r,
                              double& maximum_symmetry_error)
{
    const auto faces = cfd::mesh::grading::Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, r);
    const std::string context = type_name(grading_type) + " with N=" + std::to_string(n_cells);

    require(faces.size() == n_cells + 1U, context + ": incorrect face count");
    require(faces.front() == domain.Start_Coord(), context + ": start face is not exact");
    require(faces.back() == domain.End_Coord(), context + ": end face is not exact");
    for (std::size_t cell = 0; cell < n_cells; ++cell) {
        const double center = std::midpoint(faces[cell], faces[cell + 1U]);
        require(std::isfinite(faces[cell]) && faces[cell] < faces[cell + 1U],
                context + ": faces are not finite and strictly increasing");
        require(std::isfinite(center) && faces[cell] < center &&
                    center < faces[cell + 1U],
                context + ": cell center is not representable inside its faces");
    }

    if (grading_type == GradingType::BothEnds || grading_type == GradingType::Center) {
        const double tolerance = 1e-12 * domain.Length();
        for (std::size_t face = 0; face <= n_cells; ++face) {
            const double left_distance = faces[face] - domain.Start_Coord();
            const double right_distance = domain.End_Coord() - faces[n_cells - face];
            const double symmetry_error = std::fabs(left_distance - right_distance);
            maximum_symmetry_error = std::max(maximum_symmetry_error, symmetry_error);
            require(symmetry_error <= tolerance,
                    context + ": symmetric grading drift exceeds tolerance");
        }
    }

    const FvMesh1D mesh(domain, n_cells, grading_type, r);
    require(mesh.N_Cells() == n_cells && mesh.N_Faces() == faces.size(),
            context + ": FvMesh1D differs in size from generated faces");
    for (std::size_t face = 0; face < faces.size(); ++face) {
        require(mesh.Face_Coord(face) == faces[face],
                context + ": FvMesh1D changed a generated face");
    }
}

void check_unit_ratio(const Domain1D& domain,
                      const GradingType grading_type,
                      const std::size_t n_cells)
{
    if (grading_type == GradingType::Uniform) {
        return;
    }

    const auto faces = cfd::mesh::grading::Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, 1.0);
    const double expected_width = domain.Length() / static_cast<double>(n_cells);
    const double tolerance = 1e-12 * domain.Length();
    for (std::size_t cell = 0; cell < n_cells; ++cell) {
        const double width = faces[cell + 1U] - faces[cell];
        require(std::fabs(width - expected_width) <= tolerance,
                type_name(grading_type) + " ratio 1.0 did not produce uniform spacing");
    }
}

void check_uniform_ratio_is_ignored(const Domain1D& domain,
                                    const std::size_t n_cells)
{
    const auto unit_ratio_faces = cfd::mesh::grading::Make_Faces_With_Local_Ratio(
        domain, n_cells, GradingType::Uniform, 1.0);
    for (const double r : {0.5, 2.0, 17.0}) {
        const auto faces = cfd::mesh::grading::Make_Faces_With_Local_Ratio(
            domain, n_cells, GradingType::Uniform, r);
        require(faces == unit_ratio_faces,
                "Uniform grading must ignore every positive finite ratio");
    }
}

void check_invalid_inputs()
{
    const Domain1D domain(-2.5, 5.5);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    const auto generate = [&domain](const std::size_t n_cells,
                                    const GradingType grading_type,
                                    const double r) {
        return cfd::mesh::grading::Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, r);
    };

    require_exception<std::invalid_argument>(
        [&] { (void)generate(0, GradingType::Uniform, 1.0); },
        "Expected n_cells=0 to throw std::invalid_argument");
    for (const GradingType grading_type : grading_types) {
        const auto single = generate(1, grading_type, 1.0);
        require(single.size() == 2U && single.front() == domain.Start_Coord() &&
                    single.back() == domain.End_Coord(),
                "Expected a single cell to span the whole domain");
    }
    for (const double r : {0.0, -1.0, nan, inf, -inf}) {
        require_exception<std::invalid_argument>(
            [&] { (void)generate(4, GradingType::Forward, r); },
            "Expected invalid ratio to throw std::invalid_argument");
    }
    require_exception<std::invalid_argument>(
        [&] { (void)generate(4, GradingType::Forward, 0.5); },
        "Expected graded ratio below one to throw std::invalid_argument");
    require_exception<std::invalid_argument>(
        [&] {
            (void)generate(4, static_cast<GradingType>(255U), 1.0);
        },
        "Expected invalid grading type to throw std::invalid_argument");

    const double next = std::nextafter(1.0, inf);
    const Domain1D two_ulp_domain(1.0, std::nextafter(next, inf));
    require_exception<std::invalid_argument>(
        [&] {
            (void)cfd::mesh::grading::Make_Faces_With_Local_Ratio(
                two_ulp_domain, 2, GradingType::Uniform, 1.0);
        },
        "Expected unrepresentable cell centers to throw std::invalid_argument");
}

void check_total_ratio_conversion(double& maximum_R_error)
{
    const Domain1D domain(-1.0, 1.0);
    using cfd::mesh::grading::Make_Faces_With_Local_Ratio;
    using cfd::mesh::grading::Make_Faces_With_Total_Ratio;
    const auto require_message = [&](std::size_t n_cells, GradingType grading_type,
                                     double R, const std::string& expected) {
        try {
            (void)Make_Faces_With_Total_Ratio(domain, n_cells, grading_type, R);
        } catch (const std::invalid_argument& error) {
            require(error.what() == expected, "unexpected total ratio diagnostic");
            return;
        }
        throw std::runtime_error("expected total ratio diagnostic");
    };

    for (const GradingType grading_type : grading_types) {
        require(Make_Faces_With_Total_Ratio(domain, 5U, grading_type, 1.0) ==
                    Make_Faces_With_Local_Ratio(domain, 5U, grading_type, 1.0),
                type_name(grading_type) + " unity ratio should generate uniform faces");
        require(Make_Faces_With_Total_Ratio(domain, 1U, grading_type, 1.0) ==
                    Make_Faces_With_Local_Ratio(domain, 1U, grading_type, 1.0),
                type_name(grading_type) + " single cell should accept unity ratio");
    }
    for (const std::size_t n_cells : {5U, 6U, 7U}) {
        for (const GradingType grading_type : {GradingType::Forward, GradingType::Backward,
                                       GradingType::BothEnds, GradingType::Center}) {
            constexpr double R = 16.0;
            const auto faces = Make_Faces_With_Total_Ratio(domain, n_cells, grading_type, R);
            double minimum_width = std::numeric_limits<double>::infinity();
            double maximum_width = 0.0;
            for (std::size_t cell = 0; cell < n_cells; ++cell) {
                const double width = faces[cell + 1U] - faces[cell];
                minimum_width = std::min(minimum_width, width);
                maximum_width = std::max(maximum_width, width);
            }
            const double error = std::fabs(maximum_width / minimum_width - R);
            maximum_R_error = std::max(maximum_R_error, error);
            require(error <= 1e-11 * R,
                    type_name(grading_type) + " generated width ratio differs from requested total ratio");
        }
    }
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    require_exception<std::invalid_argument>(
        [&] { (void)Make_Faces_With_Total_Ratio(domain, 0U, GradingType::Forward, 1.0); },
        "total ratio should reject zero cells");
    for (const double R : {nan, inf, 0.5}) {
        require_exception<std::invalid_argument>(
            [&] { (void)Make_Faces_With_Total_Ratio(domain, 5U, GradingType::Forward, R); },
            "total ratio should reject invalid ratios");
    }
    require_exception<std::invalid_argument>(
        [&] { (void)Make_Faces_With_Total_Ratio(domain, 5U, static_cast<GradingType>(255U), 1.0); },
        "total ratio should reject unsupported grading types");
    require_exception<std::invalid_argument>(
        [&] { (void)Make_Faces_With_Total_Ratio(domain, 5U, GradingType::Uniform, 2.0); },
        "Uniform should reject a non-unity total ratio");
    for (const GradingType grading_type : {GradingType::BothEnds, GradingType::Center}) {
        require_exception<std::invalid_argument>(
            [&] { (void)Make_Faces_With_Total_Ratio(domain, 2U, grading_type, 2.0); },
            "two-cell symmetric grading has no positive exponent span");
        require(Make_Faces_With_Total_Ratio(domain, 2U, grading_type, 1.0) ==
                    Make_Faces_With_Local_Ratio(domain, 2U, grading_type, 1.0),
                "two-cell symmetric grading should accept unity ratio");
    }
    require_exception<std::invalid_argument>(
        [&] { (void)Make_Faces_With_Total_Ratio(domain, 1U, GradingType::Forward, 2.0); },
        "single-cell grading cannot realize a non-unity total ratio");
    const double adjacent_R = std::nextafter(1.0, 2.0);
    require_message(0U, GradingType::Forward, 0.5,
                    "1D grading requires at least one cell");
    require_message(5U, static_cast<GradingType>(255U), 0.5,
                    "1D total cell-width ratio must be finite and greater than or equal to 1");
    require_message(5U, GradingType::Uniform, adjacent_R,
                    "Uniform grading cannot produce a non-unity total cell-width ratio");
    require_message(2U, GradingType::BothEnds, adjacent_R,
                    "1D grading pattern has no exponent span and cannot produce a non-unity total ratio");
    require_message(3U, GradingType::Forward, adjacent_R,
                    "computed 1D cell-width growth factor is not representable as a finite double");
    require(Make_Faces_With_Total_Ratio(domain, 2U, GradingType::Forward, adjacent_R) ==
                Make_Faces_With_Local_Ratio(domain, 2U, GradingType::Forward, adjacent_R),
            "single-step adjacent ratio should remain representable");
    require_exception<std::invalid_argument>(
        [&] { (void)Make_Faces_With_Total_Ratio(domain, 3U, GradingType::Forward, adjacent_R); },
        "derived growth factor rounding to one should be rejected");
}
void check_minimum_width()
{
    const Domain1D domain(0.0, 1.0);
    using cfd::mesh::grading::Make_Faces_With_Local_Ratio;
    using cfd::mesh::grading::Make_Faces_With_Min_Width;
    for (const std::size_t n_cells : {5U, 6U}) {
        for (const GradingType grading_type : {GradingType::Forward, GradingType::Backward,
                                       GradingType::BothEnds, GradingType::Center}) {
            const auto expected = Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, 2.0);
            double min_width = 1.0;
            for (std::size_t cell = 0; cell < n_cells; ++cell) {
                min_width = std::min(min_width, expected[cell + 1U] - expected[cell]);
            }
            const auto actual = Make_Faces_With_Min_Width(domain, n_cells, grading_type, min_width);
            for (std::size_t face = 0; face <= n_cells; ++face) {
                require(std::fabs(actual[face] - expected[face]) < 1e-13,
                        type_name(grading_type) + " minimum-width faces differ from known progression");
            }
            double actual_min = 1.0;
            for (std::size_t cell = 0; cell < n_cells; ++cell) {
                actual_min = std::min(actual_min, actual[cell + 1U] - actual[cell]);
            }
            require(std::fabs(actual_min - min_width) < 1e-13,
                    type_name(grading_type) + " minimum width differs from request");
        }
    }
    for (const GradingType grading_type : grading_types) {
        const auto uniform = Make_Faces_With_Local_Ratio(domain, 4U, grading_type, 1.0);
        require(Make_Faces_With_Min_Width(domain, 4U, grading_type, 0.25) == uniform,
                "uniform minimum width should yield uniform faces");
        require(Make_Faces_With_Min_Width(domain, 4U, grading_type, 0.25 * (1.0 - 5e-13)) == uniform,
                "minimum width inside the uniform band should yield uniform faces");
    }
    for (const GradingType grading_type : {GradingType::Uniform, GradingType::BothEnds, GradingType::Center}) {
        const std::size_t n_cells = grading_type == GradingType::Uniform ? 4U : 2U;
        require_exception<std::invalid_argument>(
            [&] { (void)Make_Faces_With_Min_Width(domain, n_cells, grading_type, 0.1); },
            "zero-span pattern should reject a non-uniform minimum width");
    }
    for (const double width : {0.0, -1.0, 0.25000000000000006,
                               std::numeric_limits<double>::infinity(),
                               std::numeric_limits<double>::quiet_NaN()}) {
        require_exception<std::invalid_argument>(
            [&] { (void)Make_Faces_With_Min_Width(domain, 4U, GradingType::Forward, width); },
            "invalid minimum width should throw");
    }
    require_exception<std::invalid_argument>(
        [&] { (void)Make_Faces_With_Min_Width(domain, 0U, GradingType::Forward, 0.1); },
        "zero cells should throw");
    require_exception<std::invalid_argument>(
        [&] { (void)Make_Faces_With_Min_Width(domain, 4U, static_cast<GradingType>(255U), 0.25); },
        "unsupported pattern should throw even in the uniform band");
    require_exception<std::invalid_argument>(
        [&] { (void)Make_Faces_With_Min_Width(domain, 2U, GradingType::Forward,
                                             std::numeric_limits<double>::denorm_min()); },
        "unrepresentable growth factor should throw");
    require_exception<std::invalid_argument>(
        [&] { (void)Make_Faces_With_Min_Width(domain, 100000U, GradingType::Forward,
                                             1e-5 * (1.0 - 2e-12)); },
        "non-uniform growth factor rounding to one should throw");
    for (const double length : {1e-100, 1e100}) {
        const Domain1D scaled_domain(0.0, length);
        const auto expected = Make_Faces_With_Local_Ratio(scaled_domain, 4U, GradingType::Forward, 2.0);
        const auto actual = Make_Faces_With_Min_Width(scaled_domain, 4U, GradingType::Forward,
                                                     length / 15.0);
        for (std::size_t face = 0; face < actual.size(); ++face) {
            require(std::fabs(actual[face] - expected[face]) / length < 1e-13,
                    "scaled minimum-width faces differ from known progression");
        }
    }
    const auto graded = Make_Faces_With_Min_Width(domain, 4U, GradingType::Forward,
                                                 0.25 * (1.0 - 2e-12));
    require(graded != Make_Faces_With_Local_Ratio(domain, 4U, GradingType::Forward, 1.0),
            "minimum width outside the uniform band should not be treated as uniform");
}

void check_maximum_width()
{
    const Domain1D domain(0.0, 1.0);
    using cfd::mesh::grading::Make_Faces_With_Local_Ratio;
    using cfd::mesh::grading::Make_Faces_With_Max_Width;
    for (const std::size_t n_cells : {5U, 6U}) {
        for (const GradingType grading_type : {GradingType::Forward, GradingType::Backward,
                                       GradingType::BothEnds, GradingType::Center}) {
            const auto expected = Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, 2.0);
            double max_width = 0.0;
            for (std::size_t cell = 0; cell < n_cells; ++cell) {
                max_width = std::max(max_width, expected[cell + 1U] - expected[cell]);
            }
            const auto actual = Make_Faces_With_Max_Width(domain, n_cells, grading_type, max_width);
            for (std::size_t face = 0; face <= n_cells; ++face) {
                require(std::fabs(actual[face] - expected[face]) < 1e-13,
                        type_name(grading_type) + " maximum-width faces differ from known progression");
            }
        }
    }
    for (const GradingType grading_type : grading_types) {
        const auto uniform = Make_Faces_With_Local_Ratio(domain, 4U, grading_type, 1.0);
        require(Make_Faces_With_Max_Width(domain, 4U, grading_type, 0.25) == uniform,
                "uniform maximum width should yield uniform faces");
        require(Make_Faces_With_Max_Width(domain, 4U, grading_type, 0.25 * (1.0 + 5e-13)) == uniform,
                "maximum width inside the uniform band should yield uniform faces");
        require(Make_Faces_With_Max_Width(domain, 1U, grading_type, 1.0) ==
                    Make_Faces_With_Local_Ratio(domain, 1U, grading_type, 1.0),
                "single-cell width should be accepted");
    }
    for (const GradingType grading_type : {GradingType::BothEnds, GradingType::Center}) {
        require(Make_Faces_With_Max_Width(domain, 2U, grading_type, 0.5) ==
                    Make_Faces_With_Local_Ratio(domain, 2U, grading_type, 1.0),
                "two-cell zero-span pattern should accept its uniform width");
        require(Make_Faces_With_Max_Width(domain, 2U, grading_type, 0.5 * (1.0 + 5e-13)) ==
                    Make_Faces_With_Local_Ratio(domain, 2U, grading_type, 1.0),
                "two-cell zero-span pattern should accept its uniform band");
        for (const std::size_t n_cells : {5U, 6U}) {
            require_exception<std::invalid_argument>(
                [&] { (void)Make_Faces_With_Max_Width(domain, n_cells, grading_type, 0.5); },
                "symmetric pattern should reject its configured upper limit");
        }
    }
    require_exception<std::invalid_argument>(
        [&] { (void)Make_Faces_With_Max_Width(domain, 4U, GradingType::Uniform, 0.3); },
        "uniform pattern should reject non-uniform maximum width");
    const auto odd_both_ends = Make_Faces_With_Local_Ratio(domain, 5U, GradingType::BothEnds,
                                                           1.0 + std::sqrt(3.0));
    require(std::fabs(odd_both_ends[3] - odd_both_ends[2] - 0.5) < 1e-15,
            "odd BothEnds reaches the configured cap at finite ratio");
    const double near_limit = std::nextafter(1.0, 0.0);
    const auto near_limit_faces = Make_Faces_With_Max_Width(domain, 2U, GradingType::Forward,
                                                            near_limit);
    require(near_limit_faces[2] - near_limit_faces[1] == near_limit,
            "maximum width near the forward limit should be represented");
    for (const double width : {0.0, -1.0, 0.2, std::numeric_limits<double>::infinity(),
                               std::numeric_limits<double>::quiet_NaN(), 1.0}) {
        require_exception<std::invalid_argument>(
            [&] { (void)Make_Faces_With_Max_Width(domain, 4U, GradingType::Forward, width); },
            "invalid maximum width should throw");
    }
    require_exception<std::invalid_argument>(
        [&] { (void)Make_Faces_With_Max_Width(domain, 0U, GradingType::Forward, 0.5); },
        "zero cells should throw");
    require_exception<std::invalid_argument>(
        [&] { (void)Make_Faces_With_Max_Width(domain, 4U, static_cast<GradingType>(255U), 0.25); },
        "unsupported pattern should throw even in the uniform band");
    require_exception<std::invalid_argument>(
        [&] { (void)Make_Faces_With_Max_Width(domain, 100000U, GradingType::Forward,
                                             1e-5 * (1.0 + 2e-12)); },
        "non-uniform growth factor rounding to one should throw");
    for (const double length : {1e-100, 1e100}) {
        const Domain1D scaled_domain(0.0, length);
        const auto expected = Make_Faces_With_Local_Ratio(scaled_domain, 4U, GradingType::Forward, 2.0);
        const auto actual = Make_Faces_With_Max_Width(scaled_domain, 4U, GradingType::Forward,
                                                     length * 8.0 / 15.0);
        for (std::size_t face = 0; face < actual.size(); ++face) {
            require(std::fabs(actual[face] - expected[face]) / length < 1e-13,
                    "scaled maximum-width faces differ from known progression");
        }
    }
}

void check_anchored_minimum_width()
{
    const Domain1D domain(0.0, 1.0);
    using cfd::mesh::grading::Make_Faces_With_Local_Ratio;
    using cfd::mesh::grading::Make_Faces_With_Min_Width;
    using cfd::mesh::grading::Make_Faces_With_Min_Width_At;
    using cfd::mesh::grading::Make_Faces_With_Max_Width;
    using cfd::mesh::grading::Make_Faces_With_Total_Ratio;
    const GradingType unsupported = static_cast<GradingType>(255U);
    require_invalid_message(
        [&] { (void)Make_Faces_With_Local_Ratio(domain, 4U, unsupported, 0.5); },
        "graded 1D modes require a ratio greater than or equal to 1");
    require_invalid_message(
        [&] { (void)Make_Faces_With_Total_Ratio(domain, 4U, unsupported, 0.5); },
        "1D total cell-width ratio must be finite and greater than or equal to 1");
    require_invalid_message(
        [&] { (void)Make_Faces_With_Min_Width(domain, 4U, unsupported, 0.5); },
        "1D minimum cell width must be finite, positive and no greater than the uniform width");
    require_invalid_message(
        [&] { (void)Make_Faces_With_Max_Width(domain, 4U, unsupported, 0.1); },
        "1D grading type is not a supported GradingType value");
    require_invalid_message(
        [&] { (void)Make_Faces_With_Min_Width_At(domain, 4U, unsupported, 0.1, 0.5); },
        "1D grading type is not a supported GradingType value");
    for (const std::size_t n_cells : {4U, 5U, 6U}) {
        for (const auto& [fraction, grading_type] : {
                 std::pair{0.0, GradingType::Forward},
                 std::pair{1.0, GradingType::Backward},
                 std::pair{0.5, GradingType::Center}}) {
            const auto expected = Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, 2.0);
            double width = 1.0;
            for (std::size_t cell = 0; cell < n_cells; ++cell) {
                width = std::min(width, expected[cell + 1U] - expected[cell]);
            }
            const auto typed = Make_Faces_With_Min_Width(domain, n_cells, grading_type, width);
            const auto anchored = Make_Faces_With_Min_Width_At(domain, n_cells, grading_type, width, fraction);
            require(anchored == typed, "endpoint and centre anchors must match typed grading exactly");
        }
    }
    const std::array<double, 5> expected{0.0, 2.0 / 23.0, 3.0 / 23.0, 7.0 / 23.0, 1.0};
    for (const GradingType grading_type : {GradingType::Uniform, GradingType::Forward,
                                   GradingType::Backward, GradingType::Center}) {
        const auto faces = Make_Faces_With_Min_Width_At(domain, 4U, grading_type, 1.0 / 23.0, 0.25);
        for (std::size_t face = 0; face < expected.size(); ++face) {
            require(std::fabs(faces[face] - expected[face]) < 1e-14,
                    "fractional anchor differs from analytical progression");
        }
        require(std::fabs(faces[2] - faces[1] - 1.0 / 23.0) < 1e-14,
                "fractional anchor minimum width differs from request");
    }
    const auto left = Make_Faces_With_Min_Width_At(domain, 4U, GradingType::Forward, 1.0 / 23.0, 0.25);
    const auto right = Make_Faces_With_Min_Width_At(domain, 4U, GradingType::Forward, 1.0 / 23.0, 0.75);
    for (std::size_t face = 0; face < left.size(); ++face) {
        require(std::fabs(left[face] + right[left.size() - 1U - face] - 1.0) < 1e-14,
                "mirrored fractional anchors should produce mirrored faces");
    }
    for (const double length : {1e-100, 1e100}) {
        const Domain1D scaled_domain(0.0, length);
        const auto faces = Make_Faces_With_Min_Width_At(scaled_domain, 4U, GradingType::Forward,
                                                        length / 23.0, 0.25);
        for (std::size_t face = 0; face < expected.size(); ++face) {
            require(std::fabs(faces[face] / length - expected[face]) < 1e-13,
                    "scaled fractional anchor differs from analytical progression");
        }
    }
    require(Make_Faces_With_Min_Width_At(domain, 1U, GradingType::Forward, 1.0, 0.25) ==
                Make_Faces_With_Local_Ratio(domain, 1U, GradingType::Uniform, 1.0),
            "single-cell anchor should accept its uniform width");
    require(Make_Faces_With_Min_Width_At(domain, 4U, GradingType::Center, 0.25, 0.25) ==
                Make_Faces_With_Local_Ratio(domain, 4U, GradingType::Uniform, 1.0),
            "unity width should generate uniform faces");
    require(Make_Faces_With_Min_Width_At(domain, 4U, GradingType::Center,
                                         0.25 * (1.0 - 5e-13), 0.25) ==
                Make_Faces_With_Local_Ratio(domain, 4U, GradingType::Uniform, 1.0),
            "uniform band should generate uniform faces");
    require_exception<std::invalid_argument>(
        [&] { (void)Make_Faces_With_Min_Width_At(domain, 2U, GradingType::Center, 0.1, 0.5); },
        "two central cells cannot express non-uniform grading");
    require_exception<std::invalid_argument>(
        [&] { (void)Make_Faces_With_Min_Width_At(domain, 1U, GradingType::Center, 0.5, 0.25); },
        "one cell cannot express non-uniform grading");
    for (const double fraction : {-0.01, 1.01, std::numeric_limits<double>::infinity(),
                                  std::numeric_limits<double>::quiet_NaN()}) {
        require_exception<std::invalid_argument>(
            [&] { (void)Make_Faces_With_Min_Width_At(domain, 4U, GradingType::Forward, 0.1, fraction); },
            "invalid anchor should throw");
    }
    for (const double width : {0.0, -1.0, 0.3, std::numeric_limits<double>::infinity(),
                               std::numeric_limits<double>::quiet_NaN()}) {
        require_exception<std::invalid_argument>(
            [&] { (void)Make_Faces_With_Min_Width_At(domain, 4U, GradingType::Forward, width, 0.25); },
            "invalid anchored minimum width should throw");
    }
    require_exception<std::invalid_argument>(
        [&] { (void)Make_Faces_With_Min_Width_At(domain, 4U, GradingType::BothEnds, 0.25, 0.5); },
        "BothEnds should be rejected even in the uniform band");
    require_exception<std::invalid_argument>(
        [&] { (void)Make_Faces_With_Min_Width_At(domain, 4U, static_cast<GradingType>(255U), 0.25, 0.5); },
        "unsupported anchored type should throw");
    require_exception<std::invalid_argument>(
        [&] { (void)Make_Faces_With_Min_Width_At(domain, 0U, GradingType::Forward, 0.1, 0.0); },
        "zero cells should throw");
    require_exception<std::invalid_argument>(
        [&] { (void)Make_Faces_With_Min_Width_At(domain, 2U, GradingType::Forward,
                                                std::numeric_limits<double>::denorm_min(), 0.0); },
        "unrepresentable anchored growth factor should throw");
    require_exception<std::invalid_argument>(
        [&] { (void)Make_Faces_With_Min_Width_At(domain, 100000U, GradingType::Forward,
                                                1e-5 * (1.0 - 2e-12), 0.0); },
        "anchored growth factor rounding to one should throw");
}

void check_contracts()
{
    const Domain1D domain(-2.5, 5.5);
    double maximum_symmetry_error = 0.0;
    double maximum_R_error = 0.0;
    for (const std::size_t n_cells : {10U, 11U}) {
        for (const GradingType grading_type : grading_types) {
            check_generated_geometry(domain, grading_type, n_cells, 1.8,
                                     maximum_symmetry_error);
            check_unit_ratio(domain, grading_type, n_cells);
        }
        check_uniform_ratio_is_ignored(domain, n_cells);
    }
    check_invalid_inputs();
    check_total_ratio_conversion(maximum_R_error);
    check_minimum_width();
    check_maximum_width();
    check_anchored_minimum_width();
    std::cout << "Maximum symmetric-face distance error: " << std::scientific
              << std::setprecision(3) << maximum_symmetry_error
              << " (tolerance " << 1e-12 * domain.Length() << ")\n";
    std::cout << "Maximum generated total-ratio error: " << std::scientific
              << std::setprecision(3) << maximum_R_error
              << " (tolerance " << 1e-11 * 16.0 << ")\n";
}

}  // namespace

int main()
{
    try {
        check_contracts();
    }
    catch (const std::exception& error) {
        std::cerr << "1D grading contract check failed: " << error.what() << '\n';
        return 1;
    }

    std::cout << "1D grading contract checks passed\n";
    return 0;
}
