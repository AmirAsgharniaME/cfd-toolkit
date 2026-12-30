#pragma once

namespace cfd::fvm::detail
{

inline double internal_conductance(double owner_area, double owner_to_neighbour,
                                   double gamma_face, double distance)
{
    const double projected_area = owner_area * owner_to_neighbour;
    return gamma_face * projected_area / distance;
}

}
