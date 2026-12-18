#ifndef MAKENN_BVK_HPP
#define MAKENN_BVK_HPP

#include <string>
#include <vector>
#include <cstddef>

#include "makenn_neighbours.hpp"
#include "par.hpp"

namespace makenn
{

struct SpringConstant
{
    std::string atom1;
    std::string atom2;

    double bondLength;
    double longitudinal;
    double transverse;
};

std::vector<SpringConstant> readBvkSpringFile(
    const std::string &filename);

std::vector<std::size_t> findMatchingBvkSprings(
    const par &parameters,
    int centralAtom,
    const Neighbour &neighbour,
    const std::vector<SpringConstant> &springs);

void calculateBvk(
    par &parameters,
    const NeighbourGenerator &neighbours,
    const std::vector<SpringConstant> &springs);

void validateBvkModules(par &parameters);

} // namespace makenn

#endif