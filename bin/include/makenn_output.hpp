#ifndef MAKENN_OUTPUT_HPP
#define MAKENN_OUTPUT_HPP

#include <string>

#include "par.hpp"
#include "makenn_neighbours.hpp"
#include "makenn_options.hpp"

namespace makenn
{

void writePointChargeFiles(
    par &parameters,
    const NeighbourGenerator &generator,
    const std::string &outputDirectory = "results");

void writeExchangeFile(
    par &parameters,
    const NeighbourGenerator &generator,
    const Options &options,
    const std::string &outputFilename = "results/makenn.j");

}

#endif