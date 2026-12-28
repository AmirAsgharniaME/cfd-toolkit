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

enum class ValidationStage { Domain, CellCount, Type, LocalRatio, DerivedRatio };

void validate_grading_input(const ValidationStage stage,
                            const geometry::Domain1D& domain,
                            const std::size_t n_cells,
                            const GradingType grading_type,
                            const long double r = 1.0L,
                            const bool require_nonunity = false)
{
    switch (stage) {
    case ValidationStage::Domain:
        if (!std::isfinite(domain.Start_Coord()) || !std::isfinite(domain.End_Coord()) ||
            !std::isfinite(domain.Length()) || domain.Length() <= 0.0) {
            throw std::invalid_argument("1D grading requires a finite positive domain");
        }
        break;
    case ValidationStage::CellCount:
        if (n_cells == 0U) {
            throw std::invalid_argument("1D grading requires at least one cell");
        }
        break;
    case ValidationStage::Type:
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
        break;
    case ValidationStage::LocalRatio:
        if (!std::isfinite(r) || r <= 0.0L) {
            throw std::invalid_argument("1D grading ratio must be positive and finite");
        }
        if (grading_type != GradingType::Uniform && r < 1.0L) {
            throw std::invalid_argument("graded 1D modes require a ratio greater than or equal to 1");
        }
        break;
    case ValidationStage::DerivedRatio:
        if (!std::isfinite(r) || r <= 0.0L ||
            r > static_cast<long double>(std::numeric_limits<double>::max())) {
            throw std::invalid_argument(
                "computed 1D cell-width growth factor is not representable as a finite double");
        }
        if (const double result = static_cast<double>(r);
            !std::isfinite(result) || result <= 0.0 || result < 1.0 ||
            (require_nonunity && result == 1.0)) {
            throw std::invalid_argument(
                "computed 1D cell-width growth factor is not representable as a finite double");
        }
        break;
    }
}

[[nodiscard]] std::vector<long double> make_exponents(const std::size_t n_cells,
                                                       const GradingType grading_type)
{
    std::vector<long double> exponents(n_cells, 0.0L);
    switch (grading_type) {
    case GradingType::Uniform:
        break;
    case GradingType::Forward:
        for (std::size_t p = 0; p < n_cells; ++p) {
            exponents[p] = static_cast<long double>(p);
        }
        break;
    case GradingType::Backward:
        for (std::size_t p = 0; p < n_cells; ++p) {
            exponents[p] = static_cast<long double>(n_cells - 1U - p);
        }
        break;
    case GradingType::BothEnds:
        for (std::size_t p = 0; p < n_cells; ++p) {
            exponents[p] = static_cast<long double>(std::min(p, n_cells - 1U - p));
        }
        break;
    case GradingType::Center: {
        const std::size_t center_lower = (n_cells - 1U) / 2U;
        const std::size_t center_upper = n_cells / 2U;
        for (std::size_t p = 0; p < n_cells; ++p) {
            const std::size_t distance = p < center_lower ? center_lower - p
                                      : p > center_upper ? p - center_upper
                                                         : 0U;
            exponents[p] = static_cast<long double>(distance);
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
                                         const geometry::Domain1D& domain,
                                         const std::size_t n_cells,
                                         const GradingType grading_type,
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
    validate_grading_input(ValidationStage::DerivedRatio, domain, n_cells, grading_type, r, true);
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
    for (std::size_t p = 0; p < n_cells; ++p) {
        weights[p] = std::exp(exponents[p] * log_r - largest_log_weight);
        weight_sum += weights[p];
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
    // =========================================================================
    // ENGINEERING NOTE: C++ LITERAL SUFFIXES & PRECISION CHOICE
    // =========================================================================
    // 1. Unsigned Literal ('U'):
    //    Used on integer constants (e.g., 2U) to match 'std::size_t' type.
    //    This prevents strict compiler warnings/errors under -Wsign-compare
    //    and -Wconversion flags.
    //
    // 2. Long Double Literal ('L'):
    //    Used on floating-point constants (e.g., 0.0L) to initialize containers
    //    of type 'long double' directly, avoiding implicit type-casting from 'double'.
    //
    // 3. Why 'long double' here instead of standard 'double'?
    //    Although 99% of CFD uses 'double', geometric grading formulas (like 
    //    geometric progression sums) accumulate round-off errors over many cells.
    //    Long double supports intermediate weight and fraction calculations;
    //    exact endpoint anchoring comes from direct assignment in make_faces.
    // =========================================================================
    validate_grading_input(ValidationStage::CellCount, domain, n_cells, grading_type);
    if (n_cells >= std::vector<double>{}.max_size() ||
        n_cells > std::vector<long double>{}.max_size()) {
        throw std::length_error("1D grading cell count exceeds maximum vector size");
    }
    validate_grading_input(ValidationStage::LocalRatio, domain, n_cells, grading_type, r);

    const std::vector<long double> exponents = make_exponents(n_cells, grading_type);
    validate_grading_input(ValidationStage::Type, domain, n_cells, grading_type);

    const long double log_r = std::log(static_cast<long double>(r));
    validate_grading_input(ValidationStage::Domain, domain, n_cells, grading_type);
    return make_faces(domain, n_cells, exponents, log_r);
}

std::vector<double> Make_Faces_With_Total_Ratio(const geometry::Domain1D& domain,
                                               const std::size_t n_cells,
                                               const GradingType grading_type,
                                               const double total_ratio)
{
    const double& R = total_ratio;
    validate_grading_input(ValidationStage::Domain, domain, n_cells, grading_type);
    validate_grading_input(ValidationStage::CellCount, domain, n_cells, grading_type);
    if (!std::isfinite(R) || R < 1.0) {
        throw std::invalid_argument(
            "1D total cell-width ratio must be finite and greater than or equal to 1");
    }
    validate_grading_input(ValidationStage::Type, domain, n_cells, grading_type);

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
        // Both patterns peak at floor((N - 1) / 2). For Center this differs
        // from floor(N / 2) when N is even, as confirmed by its two central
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
    validate_grading_input(ValidationStage::DerivedRatio, domain, n_cells, grading_type, r, R > 1.0);
    const double result = static_cast<double>(r);
    return Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, result);
}

std::vector<double> Make_Faces_With_Min_Width(const geometry::Domain1D& domain,
                                              const std::size_t n_cells,
                                              const GradingType grading_type,
                                              const double min_width)
{
    validate_grading_input(ValidationStage::Domain, domain, n_cells, grading_type);
    validate_grading_input(ValidationStage::CellCount, domain, n_cells, grading_type);
    const long double length = static_cast<long double>(domain.End_Coord()) -
                               static_cast<long double>(domain.Start_Coord());
    const long double uniform_width = length / static_cast<long double>(n_cells);
    if (!std::isfinite(min_width) || min_width <= 0.0 ||
        static_cast<long double>(min_width) > uniform_width) {
        throw std::invalid_argument("1D minimum cell width must be finite, positive and no greater than the uniform width");
    }
    if (n_cells >= std::vector<double>{}.max_size() ||
        n_cells > std::vector<long double>{}.max_size()) {
        throw std::length_error("1D grading cell count exceeds maximum vector size");
    }
    const std::vector<long double> exponents = make_exponents(n_cells, grading_type);
    validate_grading_input(ValidationStage::Type, domain, n_cells, grading_type);
    if ((uniform_width - static_cast<long double>(min_width)) / uniform_width <= 1e-12L) {
        return Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, 1.0);
    }
    if (*std::max_element(exponents.begin(), exponents.end()) == 0.0L) {
        throw std::invalid_argument("1D grading pattern cannot produce the requested minimum cell width");
    }
    const double r = solve_growth_factor(exponents, length, min_width, domain, n_cells, grading_type);
    return Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, r);
}

std::vector<double> Make_Faces_With_Max_Width(const geometry::Domain1D& domain,
                                              const std::size_t n_cells,
                                              const GradingType grading_type,
                                              const double max_width)
{
    validate_grading_input(ValidationStage::Domain, domain, n_cells, grading_type);
    validate_grading_input(ValidationStage::CellCount, domain, n_cells, grading_type);
    if (n_cells >= std::vector<double>{}.max_size() ||
        n_cells > std::vector<long double>{}.max_size()) {
        throw std::length_error("1D grading cell count exceeds maximum vector size");
    }
    std::vector<long double> exponents = make_exponents(n_cells, grading_type);
    validate_grading_input(ValidationStage::Type, domain, n_cells, grading_type);
    const long double length = static_cast<long double>(domain.End_Coord()) -
                               static_cast<long double>(domain.Start_Coord());
    const long double uniform_width = length / static_cast<long double>(n_cells);
    const long double requested_width = static_cast<long double>(max_width);
    if (!std::isfinite(max_width) || requested_width < uniform_width) {
        throw std::invalid_argument("1D maximum cell width must be finite and no less than the uniform width");
    }
    const long double max_exponent = *std::max_element(exponents.begin(), exponents.end());
    if (max_exponent == 0.0L) {
        if ((requested_width - uniform_width) / uniform_width <= 1e-12L) {
            return Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, 1.0);
        }
        throw std::invalid_argument("1D grading pattern cannot produce the requested maximum cell width");
    }
    const long double width_limit = grading_type == GradingType::BothEnds || grading_type == GradingType::Center
                                        ? length / 2.0L : length;
    if (requested_width >= width_limit) {
        throw std::invalid_argument("1D maximum cell width must be below the limit for the grading pattern");
    }
    if ((requested_width - uniform_width) / uniform_width <= 1e-12L) {
        return Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, 1.0);
    }
    for (long double& exponent : exponents) {
        exponent -= max_exponent;
    }
    const double r = solve_growth_factor(exponents, length, max_width, domain, n_cells, grading_type, true);
    return Make_Faces_With_Local_Ratio(domain, n_cells, grading_type, r);
}

std::vector<double> Make_Faces_With_Min_Width_At(const geometry::Domain1D& domain,
                                                 const std::size_t n_cells,
                                                 const GradingType grading_type,
                                                 const double min_width,
                                                 const double anchor_fraction)
{
    validate_grading_input(ValidationStage::Domain, domain, n_cells, grading_type);
    validate_grading_input(ValidationStage::CellCount, domain, n_cells, grading_type);
    if (!std::isfinite(anchor_fraction) || anchor_fraction < 0.0 || anchor_fraction > 1.0) {
        throw std::invalid_argument("1D grading anchor fraction must be finite and between 0 and 1");
    }
    validate_grading_input(ValidationStage::Type, domain, n_cells, grading_type);
    if (grading_type == GradingType::BothEnds) {
        throw std::invalid_argument("1D anchored grading does not support BothEnds");
    }
    const long double length = static_cast<long double>(domain.End_Coord()) -
                               static_cast<long double>(domain.Start_Coord());
    const long double uniform_width = length / static_cast<long double>(n_cells);
    if (!std::isfinite(min_width) || min_width <= 0.0 ||
        static_cast<long double>(min_width) > uniform_width) {
        throw std::invalid_argument("1D minimum cell width must be finite, positive and no greater than the uniform width");
    }
    if (n_cells >= std::vector<double>{}.max_size() ||
        n_cells > std::vector<long double>{}.max_size()) {
        throw std::length_error("1D grading cell count exceeds maximum vector size");
    }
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
    if ((uniform_width - static_cast<long double>(min_width)) / uniform_width <= 1e-12L) {
        return make_faces(domain, n_cells, exponents, 0.0L);
    }
    if (*std::max_element(exponents.begin(), exponents.end()) == 0.0L) {
        throw std::invalid_argument("1D grading pattern cannot produce the requested minimum cell width");
    }
    const double r = solve_growth_factor(exponents, length, min_width, domain, n_cells, grading_type);
    return make_faces(domain, n_cells, exponents, std::log(static_cast<long double>(r)));
}

}  // namespace cfd::mesh::grading


/* =========================================================================
 * C++ LITERAL SUFFIXES QUICK REFERENCE GUIDE
 * =========================================================================
 * Code Notation    | Data Type          | Suffix Name          | Main Use Case
 * -------------------------------------------------------------------------
 * 2                | int                | (Default)            | Simple counters & standard integers
 * 2U / 2u          | unsigned int       | Unsigned             | Comparing with vector size/indices w/o warnings
 * 2L / 2l          | long int           | Long                 | Very large integers (64-bit)
 * 2ULL             | unsigned long long | Unsigned Long Long   | Maximum possible unsigned integer
 * 2.0              | double             | (Default)            | 99% of floating-point math & CFD
 * 2.0f / 2.0F      | float              | Float                | Graphics & CUDA programming (32-bit precision)
 * 2.0L             | long double        | Long Double          | Extended precision (80/128-bit) for sensitive math
 * ========================================================================= */

/*
 * ====================================================================================
 *  APEX-FVM INTEGERS REFERENCE GUIDE (Integer Types, Modifiers & Size Aliases)
 * ====================================================================================
 *  Format: [Type / Modifier] -> Bytes | Approximate Range | CFD Use Case
 * ------------------------------------------------------------------------------------
 *  1. short               -> 2 Bytes | -32,768 to 32,767                 | Tiny local counters
 *  2. unsigned short      -> 2 Bytes | 0 to 65,535                       | Small positive IDs
 *  3. int                 -> 4 Bytes | -2B to +2B (~ -2.1e9 to +2.1e9)     | Standard loops, general vars
 *  4. unsigned int        -> 4 Bytes | 0 to 4.2B (~ 4.29e9)              | Standard cell/face IDs (> 0)
 *  5. long                -> 8 Bytes | -9E18 to +9E18 (on Linux 64-bit)  | Large scale counters
 *  6. unsigned long       -> 8 Bytes | 0 to 1.8E19 (on Linux 64-bit)     | Massive mesh indices
 *  7. long long           -> 8 Bytes | -9E18 to +9E18 (Guaranteed)       | Astronomical / Global IDs
 *  8. unsigned long long  -> 8 Bytes | 0 to 1.8E19 (Guaranteed)          | Ultimate non-negative scale
 * ------------------------------------------------------------------------------------
 *  SPECIAL SYSTEM ALIAS:
 *  9. std::size_t         -> 8 Bytes (on Linux 64-bit) | 0 to 1.8E19     | Container sizes & Loop indices (.size())
 * ====================================================================================
 */
