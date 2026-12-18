#ifndef MAKENN_OUTPUT_HPP
#define MAKENN_OUTPUT_HPP

#include <string>

#include "par.hpp"
#include "makenn_neighbours.hpp"
#include "makenn_options.hpp"
#include "makenn_cfph_sites.hpp"
#include "makenn_pointc.hpp"

namespace makenn
{

void writePointChargeFiles(
    par &parameters,
    const NeighbourGenerator &generator,
    const Options &options,
    const std::string &outputDirectory = "results");

void writeExchangeFile(
    par &parameters,
    const NeighbourGenerator &generator,
    const Options &options,
    int n1min, int n2min, int n3min,
    int n1max, int n2max, int n3max,
    const std::string &outputFilename = "results/makenn.j");

void writeCfphInteractionFile(
    par &parameters,
    const NeighbourGenerator &generator,
    const CfphSiteMap &siteMap,
    const std::string &outputFilename = "results/makenn.j",
    const CfphScreening *screening = NULL,
    bool distances = false);

}

#endif