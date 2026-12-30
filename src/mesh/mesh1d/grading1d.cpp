#include "cfd/mesh/mesh1d/grading1d.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <limits>
#include <locale>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace cfd::mesh::grading
{
namespace
{

constexpr long double uniform_tolerance = 1e-12L;

void validate_domain(const geometry::Domain1D& domain)
{
    if (!std::isfinite(domain.Start_Coord()) || !std::isfinite(domain.End_Coord()) ||
        !std::isfinite(domain.Length()) || domain.Length() <= 0.0) {
        throw std::invalid_argument("1D grading requires a finite positive domain");
    }
}

void validate_cell_count(const std::size_t n_cells)
{
    if (n_cells == 0U) {
        throw std::invalid_argument("1D grading requires at least one cell");
    }
}

void validate_grading_type(const GradingType grading_type)
{
    switch (grading_type) {
    case GradingType::Uniform:
    case GradingType::Forward:
    case GradingType::Backward:
    case GradingType::BothEnds:
    case GradingType::Center:
        break;
    default:
        throw std::invalid_argument("1D grading type is not a supported GradingType value");
    }
}

void validate_local_ratio(const GradingType grading_type, const long double r)
{
    if (!std::isfinite(r) || r <= 0.0L) {
        throw std::invalid_argument("1D grading ratio must be positive and finite");
    }
    if (grading_type != GradingType::Uniform && r < 1.0L) {
        throw std::invalid_argument("graded 1D modes require a ratio greater than or equal to 1");
    }
}

void validate_derived_ratio(const long double r, const bool require_nonunity)
{
    if (!std::isfinite(r) || r <= 0.0L ||
        r > static_cast<long double>(std::numeric_limits<double>::max()) ||
        !std::isfinite(static_cast<double>(r)) || static_cast<double>(r) <= 0.0 ||
        static_cast<double>(r) < 1.0 ||
        (require_nonunity && static_cast<double>(r) == 1.0)) {
        throw std::invalid_argument(
            "computed 1D cell-width growth factor is not representable as a finite double");
    }
}

void validate_vector_capacity(const std::size_t n_cells)
{
    if (n_cells >= std::vector<double>{}.max_size() ||
        n_cells > std::vector<long double>{}.max_size()) {
        throw std::length_error("1D grading cell count exceeds maximum vector size");
    }
}

struct WidthGeometry {
    long double length;
    long double uniform_width;
};

[[nodiscard]] WidthGeometry width_geometry(const geometry::Domain1D& domain,
                                           const std::size_t n_cells)
{
    const long double length = static_cast<long double>(domain.End_Coord()) -
                               static_cast<long double>(domain.Start_Coord());
    return {length, length / static_cast<long double>(n_cells)};
}

[[nodiscard]] std::vector<long double> make_exponents(const std::size_t n_cells,
                                                       const GradingType grading_type)
{
    std::vector<long double> exponents(n_cells, 0.0L);
    switch (grading_type) {
    case GradingType::Uniform:
        break;
    case GradingType::Forward:
        for (std::size_t c = 0; c < n_cells; ++c) {
            exponents[c] = static_cast<long double>(c);
        }
        break;
    case GradingType::Backward:
        for (std::size_t c = 0; c < n_cells; ++c) {
            exponents[c] = static_cast<long double>(n_cells - 1U - c);
        }
        break;
    case GradingType::BothEnds:
        for (std::size_t c = 0; c < n_cells; ++c) {
            exponents[c] = static_cast<long double>(std::min(c, n_cells - 1U - c));
        }
        break;
    case GradingType::Center: {
        const std::size_t center_lower = (n_cells - 1U) / 2U;
        const std::size_t center_upper = n_cells / 2U;
        for (std::size_t c = 0; c < n_cells; ++c) {
            const std::size_t distance = c < center_lower ? center_lower - c
                                      : c > center_upper ? c - center_upper
                                                         : 0U;
            exponents[c] = static_cast<long double>(distance);
        }
        break;
    }
    default:
        throw std::invalid_argument("1D grading type is not a supported GradingType value");
    }
    return exponents;
}

template<typename Residual>
[[nodiscard]] long double bisect_log_ratio(const std::vector<long double>& exponents,
                                           const Residual& residual)
{
    const long double maximum = std::log(static_cast<long double>(std::numeric_limits<double>::max()));
    long double lower = 0.0L;
    long double upper = std::min(1.0L, maximum);
    while (residual(exponents, upper) < 0.0L) {
        if (upper >= maximum) {
            throw std::invalid_argument(
                "computed 1D cell-width growth factor is not representable as a finite double");
        }
        upper = std::min(upper * 2.0L, maximum);
    }
    for (std::size_t iteration = 0; iteration < 256U; ++iteration) {
        const long double middle = std::midpoint(lower, upper);
        if (middle == lower || middle == upper) {
            break;
        }
        if (residual(exponents, middle) < 0.0L) {
            lower = middle;
        } else {
            upper = middle;
        }
        const long double lower_r = std::exp(lower);
        const long double upper_r = std::exp(upper);
        if (upper_r <= static_cast<long double>(std::numeric_limits<double>::max()) &&
            static_cast<double>(upper_r) == static_cast<double>(lower_r)) {
            break;
        }
    }
    return std::midpoint(lower, upper);
}

[[nodiscard]] long double log_normalized_sum(const std::vector<long double>& exponents,
                                              const long double log_r)
{
    const long double maximum_exponent = *std::max_element(exponents.begin(), exponents.end());
    long double sum = 0.0L;
    for (const long double exponent : exponents) {
        sum += std::exp((exponent - maximum_exponent) * log_r);
    }
    return maximum_exponent * log_r + std::log(sum);
}

[[nodiscard]] double solve_growth_factor(const std::vector<long double>& exponents,
                                         const long double length,
                                         const double width,
                                         const bool decreasing = false)
{
    const long double width_value = static_cast<long double>(width);
    const long double log_target = decreasing
                                       ? std::log1p((length - width_value) / width_value)
                                       : std::log(length) - std::log(width_value);
    const auto residual = [log_target, decreasing](const std::vector<long double>& values,
                                       const long double log_r) {
        const long double difference = log_normalized_sum(values, log_r) - log_target;
        return decreasing ? -difference : difference;
    };
    const long double log_r = bisect_log_ratio(exponents, residual);
    const long double r = std::exp(log_r);
    validate_derived_ratio(r, true);
    return static_cast<double>(r);
}

[[nodiscard]] std::vector<double> make_faces(const geometry::Domain1D& domain,
                                             const std::size_t n_cells,
                                             const std::vector<long double>& exponents,
                                             const long double log_r)
{
    const double start = domain.Start_Coord();
    const double end = domain.End_Coord();
    const double length = domain.Length();
    if (!std::isfinite(start) || !std::isfinite(end) || !std::isfinite(length) ||
        length <= 0.0) {
        throw std::invalid_argument("1D grading requires a finite positive domain");
    }

    std::vector<double> faces(n_cells + 1U);
    faces.front() = start;
    faces.back() = end;

    long double largest_log_weight = 0.0L;
    for (const long double exponent : exponents) {
        const long double log_weight = exponent * log_r;
        if (!std::isfinite(log_weight)) {
            throw std::invalid_argument("1D grading ratio produces non-finite cell weights");
        }
        largest_log_weight = std::max(largest_log_weight, log_weight);
    }

    std::vector<long double> weights(n_cells);
    long double weight_sum = 0.0L;
    for (std::size_t c = 0; c < n_cells; ++c) {
        weights[c] = std::exp(exponents[c] * log_r - largest_log_weight);
        weight_sum += weights[c];
    }
    if (!std::isfinite(weight_sum) || weight_sum <= 0.0L) {
        throw std::invalid_argument("1D grading could not normalize cell widths");
    }

    // The exact endpoints are anchored by direct assignment above. Long
    // double stabilizes the intermediate weight sums and fraction evaluations.
    long double cumulative_weight = 0.0L;
    for (std::size_t f = 1U; f < n_cells; ++f) {
        cumulative_weight += weights[f - 1U];
        const long double fraction = cumulative_weight / weight_sum;
        const long double coordinate = static_cast<long double>(start) +
                                       static_cast<long double>(length) * fraction;
        faces[f] = static_cast<double>(coordinate);
    }

    for (std::size_t f = 1; f < faces.size(); ++f) {
        const std::size_t p = f - 1U;
        if (!std::isfinite(faces[f]) || !(faces[f] > faces[p])) {
            throw std::invalid_argument(
                "1D grading faces are not representable as increasing doubles");
        }
    }

    for (std::size_t f = 0; f < n_cells; ++f) {
        const double center = std::midpoint(faces[f], faces[f + 1U]);
        if (!std::isfinite(center) || !(faces[f] < center) ||
            !(center < faces[f + 1U])) {
            std::ostringstream message;
            message.imbue(std::locale::classic());
            message << std::setprecision(std::numeric_limits<double>::max_digits10)
                    << "1D grading cell center is not representable strictly inside cell at index "
                    << f << " [face[" << f << "]=" << faces[f] << ", center=" << center
                    << ", face[" << (f + 1U) << "]=" << faces[f + 1U] << ']';
            throw std::invalid_argument(message.str());
        }
    }
    return faces;
}

}  // namespace

std::vector<double> Make_Faces_With_Local_Ratio(const geometry::Domain1D& domain,
                                  const std::size_t n_cells,
                                  const GradingType grading_type,
                                  const double local_ratio)
{
    const double& r = local_ratio;
    validate_cell_count(n_cells);
    validate_vector_capacity(n_cells);
    validate_local_ratio(grading_type, r);

    const std::vector<long double> exponents = make_exponents(n_cells, grading_type);
    validate_grading_type(grading_type);

    const long double log_r = std::log(static_cast<long double>(r));
    validate_domain(domain);
    return make_faces(domain, n_cells, exponents, log_r);
}

std::vector<double> Make_Faces_With_Total_Ratio(const geometry::Domain1D& domain,
                                               const std::size_t n_cells,
                                               const GradingType grading_type,
                                               const double total_ratio)
{
    const double& R = total_ratio;
    validate_domain(domain);
    validate_cell_count(n_cells);
    if (!std::isfinite(R) || R < 1.0) {
        throw std::invalid_argument(
            "1D total cell-width ratio must be finite and greater than or equal to 1");
    }
    validate_grading_type(grading_type);

    if (grading_type == GradingType::Uniform) {
        if (R != 1.0) {
            throw std::invalid_argument(
                "Uniform grading cannot produce a non-unity total cell-width ratio");
        }
        return Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, 1.0);
    }

    std::size_t max_exponent = 0U;
    switch (grading_type) {
    case GradingType::Forward:
    case GradingType::Backward:
        max_exponent = n_cells - 1U;
        break;
    case GradingType::BothEnds:
    case GradingType::Center:
        // Both patterns peak at floor((N_c - 1) / 2). For Center this differs
        // from floor(N_c / 2) when N_c is even, as confirmed by its two central
        // zero exponents.
        max_exponent = (n_cells - 1U) / 2U;
        break;
    case GradingType::Uniform:
        // Handled above; retain an exhaustive enum switch.
        break;
    default:
        throw std::invalid_argument("1D grading type is not a supported GradingType value");
    }
    if (max_exponent == 0U) {
        if (R != 1.0) {
            throw std::invalid_argument(
                "1D grading pattern has no exponent span and cannot produce a non-unity total ratio");
        }
        return Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, 1.0);
    }

    const long double log_R =
        std::log1p(static_cast<long double>(R) - 1.0L);
    const long double log_r =
        log_R / static_cast<long double>(max_exponent);
    const long double r = std::exp(log_r);
    validate_derived_ratio(r, R > 1.0);
    const double result = static_cast<double>(r);
    return Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, result);
}

std::vector<double> Make_Faces_With_Min_Width(const geometry::Domain1D& domain,
                                              const std::size_t n_cells,
                                              const GradingType grading_type,
                                              const double min_width)
{
    validate_domain(domain);
    validate_cell_count(n_cells);
    const auto [length, uniform_width] = width_geometry(domain, n_cells);
    if (!std::isfinite(min_width) || min_width <= 0.0 ||
        static_cast<long double>(min_width) > uniform_width) {
        throw std::invalid_argument("1D minimum cell width must be finite, positive and no greater than the uniform width");
    }
    validate_vector_capacity(n_cells);
    const std::vector<long double> exponents = make_exponents(n_cells, grading_type);
    validate_grading_type(grading_type);
    if ((uniform_width - static_cast<long double>(min_width)) / uniform_width <= uniform_tolerance) {
        return Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, 1.0);
    }
    if (*std::max_element(exponents.begin(), exponents.end()) == 0.0L) {
        throw std::invalid_argument("1D grading pattern cannot produce the requested minimum cell width");
    }
    const double r = solve_growth_factor(exponents, length, min_width);
    return Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, r);
}

std::vector<double> Make_Faces_With_Max_Width(const geometry::Domain1D& domain,
                                              const std::size_t n_cells,
                                              const GradingType grading_type,
                                              const double max_width)
{
    validate_domain(domain);
    validate_cell_count(n_cells);
    validate_vector_capacity(n_cells);
    std::vector<long double> exponents = make_exponents(n_cells, grading_type);
    validate_grading_type(grading_type);
    const auto [length, uniform_width] = width_geometry(domain, n_cells);
    const long double requested_width = static_cast<long double>(max_width);
    if (!std::isfinite(max_width) || requested_width < uniform_width) {
        throw std::invalid_argument("1D maximum cell width must be finite and no less than the uniform width");
    }
    const long double max_exponent = *std::max_element(exponents.begin(), exponents.end());
    if (max_exponent == 0.0L) {
        if ((requested_width - uniform_width) / uniform_width <= uniform_tolerance) {
            return Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, 1.0);
        }
        throw std::invalid_argument("1D grading pattern cannot produce the requested maximum cell width");
    }
    const long double width_limit = grading_type == GradingType::BothEnds || grading_type == GradingType::Center
                                        ? length / 2.0L : length;
    if (requested_width >= width_limit) {
        throw std::invalid_argument("1D maximum cell width must be below the limit for the grading pattern");
    }
    if ((requested_width - uniform_width) / uniform_width <= uniform_tolerance) {
        return Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, 1.0);
    }
    for (long double& exponent : exponents) {
        exponent -= max_exponent;
    }
    const double r = solve_growth_factor(exponents, length, max_width, true);
    return Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, r);
}

std::vector<double> Make_Faces_With_Min_Width_At(const geometry::Domain1D& domain,
                                                 const std::size_t n_cells,
                                                 const GradingType grading_type,
                                                 const double min_width,
                                                 const double anchor_fraction)
{
    validate_domain(domain);
    validate_cell_count(n_cells);
    if (!std::isfinite(anchor_fraction) || anchor_fraction < 0.0 || anchor_fraction > 1.0) {
        throw std::invalid_argument("1D grading anchor fraction must be finite and between 0 and 1");
    }
    validate_grading_type(grading_type);
    if (grading_type == GradingType::BothEnds) {
        throw std::invalid_argument("1D anchored grading does not support BothEnds");
    }
    const auto [length, uniform_width] = width_geometry(domain, n_cells);
    if (!std::isfinite(min_width) || min_width <= 0.0 ||
        static_cast<long double>(min_width) > uniform_width) {
        throw std::invalid_argument("1D minimum cell width must be finite, positive and no greater than the uniform width");
    }
    validate_vector_capacity(n_cells);
    // The anchor defines its own exponent profile, so the pattern-based
    // wrapper does not apply; this entry point calls make_faces directly.
    const long double anchor = static_cast<long double>(anchor_fraction) *
                               static_cast<long double>(n_cells - 1U);
    std::vector<long double> exponents(n_cells);
    for (std::size_t cell = 0; cell < n_cells; ++cell) {
        exponents[cell] = std::fabs(static_cast<long double>(cell) - anchor);
    }
    const long double minimum_exponent = *std::min_element(exponents.begin(), exponents.end());
    for (long double& exponent : exponents) {
        exponent -= minimum_exponent;
    }
    if ((uniform_width - static_cast<long double>(min_width)) / uniform_width <= uniform_tolerance) {
        return make_faces(domain, n_cells, exponents, 0.0L);
    }
    if (*std::max_element(exponents.begin(), exponents.end()) == 0.0L) {
        throw std::invalid_argument("1D grading pattern cannot produce the requested minimum cell width");
    }
    const double r = solve_growth_factor(exponents, length, min_width);
    return make_faces(domain, n_cells, exponents, std::log(static_cast<long double>(r)));
}

}  // namespace cfd::mesh::grading
