#pragma once

#include "cfd/geometry/domain/domain1d.hpp"
#include "cfd/mesh/grading_type.hpp"

#include <cstddef>
#include <vector>

namespace cfd::mesh::grading
{

/// Generate face coordinates for a one-dimensional mesh using `grading_type`.
///
/// For graded modes, `local_ratio` is the width factor per exponent step when
/// moving away from the refined region; adjacent equal exponents give equal widths.
/// Thus Forward refines the start,
/// Backward refines the end, BothEnds refines both boundaries, and Center
/// refines the domain center. A ratio of 1.0 produces uniform widths for all
/// modes. Uniform ignores the ratio after checking that it is positive and
/// finite.
///
/// @param domain Valid, finite domain whose exact endpoints bound the mesh.
/// @param n_cells Number of cells, N_c; must be at least one. A single cell spans
///                the whole domain for every grading type.
/// @param grading_type Cell-width distribution to generate, denoted g.
/// @param local_ratio Per-step width-growth factor r; positive and finite;
///                    graded modes require a value greater than or equal to 1.0.
/// @return N_f = N_c + 1 strictly increasing face coordinates, where N_f is the
///         face count (`n_faces`), including the exact domain endpoints. A
///         successful return also guarantees that every cell center is
///         representable strictly inside its faces using the arithmetic used by
///         `FvMesh1D`.
/// @throws std::invalid_argument If an input is invalid or the faces cannot be
///         represented as a strictly increasing sequence of finite doubles
///         with distinct interior cell centers.
/// @throws std::length_error If the requested cell count exceeds the maximum
///         size supported by the face or weight vectors.
[[nodiscard]] std::vector<double> Make_Faces_With_Local_Ratio(
    const geometry::Domain1D& domain,
    std::size_t n_cells,
    GradingType grading_type,
    double local_ratio);

/// Generate faces from the largest-to-smallest cell-width ratio.
/// The internal per-step factor is derived from the pattern's exponent span.
///
/// @param domain Valid, finite domain whose exact endpoints bound the mesh.
/// @param n_cells Number of cells, N_c; must be at least one. A single cell spans
///                the whole domain for every grading type.
/// @param grading_type Cell-width distribution to generate, denoted g.
/// @param total_ratio Largest-to-smallest cell-width ratio R; finite and at
///                    least 1; zero-span patterns require 1.
/// @return N_f = N_c + 1 strictly increasing face coordinates, where N_f is the
///         face count (`n_faces`), including the exact domain endpoints. A
///         successful return also guarantees that every cell center is
///         representable strictly inside its faces using the arithmetic used by
///         `FvMesh1D`.
/// @throws std::invalid_argument If an input is invalid or the faces cannot be
///         represented as a strictly increasing sequence of finite doubles
///         with distinct interior cell centers.
/// @throws std::length_error If the requested cell count exceeds the maximum
///         size supported by the face or weight vectors.
[[nodiscard]] std::vector<double> Make_Faces_With_Total_Ratio(
    const geometry::Domain1D& domain,
    std::size_t n_cells,
    GradingType grading_type,
    double total_ratio);

/// Generate faces from the requested width of the smallest cell or cells.
///
/// @param domain Valid, finite domain whose exact endpoints bound the mesh.
/// @param n_cells Number of cells, N_c; must be at least one. A single cell spans
///                the whole domain for every grading type.
/// @param grading_type Cell-width distribution to generate, denoted g.
/// @param min_width Positive finite width at most the uniform cell width.
/// @return N_f = N_c + 1 strictly increasing face coordinates, where N_f is the
///         face count (`n_faces`), including the exact domain endpoints. A
///         successful return also guarantees that every cell center is
///         representable strictly inside its faces using the arithmetic used by
///         `FvMesh1D`.
/// @throws std::invalid_argument If an input is invalid or the faces cannot be
///         represented as a strictly increasing sequence of finite doubles
///         with distinct interior cell centers.
/// @throws std::length_error If the requested cell count exceeds the maximum
///         size supported by the face or weight vectors.
[[nodiscard]] std::vector<double> Make_Faces_With_Min_Width(
    const geometry::Domain1D& domain,
    std::size_t n_cells,
    GradingType grading_type,
    double min_width);

/// Generate faces from the requested width of the largest cell or cells.
///
/// @param domain Valid, finite domain whose exact endpoints bound the mesh.
/// @param n_cells Number of cells, N_c; must be at least one. A single cell spans
///                the whole domain for every grading type.
/// @param grading_type Cell-width distribution to generate, denoted g.
/// @param max_width Finite width at least the uniform cell width; for a
///                  positive-span pattern, strictly below the domain length
///                  for Forward/Backward, or half the length for BothEnds/Center.
/// @return N_f = N_c + 1 strictly increasing face coordinates, where N_f is the
///         face count (`n_faces`), including the exact domain endpoints. A
///         successful return also guarantees that every cell center is
///         representable strictly inside its faces using the arithmetic used by
///         `FvMesh1D`.
/// @throws std::invalid_argument If an input is invalid or the faces cannot be
///         represented as a strictly increasing sequence of finite doubles
///         with distinct interior cell centers.
/// @throws std::length_error If the requested cell count exceeds the maximum
///         size supported by the face or weight vectors.
[[nodiscard]] std::vector<double> Make_Faces_With_Max_Width(
    const geometry::Domain1D& domain,
    std::size_t n_cells,
    GradingType grading_type,
    double max_width);

/// Generate faces with a prescribed minimum width at an index-range anchor.
///
/// @param domain Valid, finite domain whose exact endpoints bound the mesh.
/// @param n_cells Number of cells, N_c; must be at least one. A single cell spans
///                the whole domain for each supported grading type.
/// @param grading_type Cell-width distribution g; BothEnds is not supported
///                     by this form.
/// @param min_width Positive finite width at most the uniform cell width.
/// @param anchor_fraction Finite fraction of the cell-index range in [0, 1].
/// @return N_f = N_c + 1 strictly increasing face coordinates, where N_f is the
///         face count (`n_faces`), including the exact domain endpoints. A
///         successful return also guarantees that every cell center is
///         representable strictly inside its faces using the arithmetic used by
///         `FvMesh1D`.
/// @throws std::invalid_argument If an input is invalid or the faces cannot be
///         represented as a strictly increasing sequence of finite doubles
///         with distinct interior cell centers.
/// @throws std::length_error If the requested cell count exceeds the maximum
///         size supported by the face or weight vectors.
[[nodiscard]] std::vector<double> Make_Faces_With_Min_Width_At(
    const geometry::Domain1D& domain,
    std::size_t n_cells,
    GradingType grading_type,
    double min_width,
    double anchor_fraction);

}  // namespace cfd::mesh::grading
