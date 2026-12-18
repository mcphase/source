
#ifndef MAKENN_POINTC_HPP
#define MAKENN_POINTC_HPP

#include "pointc_lib.hpp"
#include "makenn_neighbours.hpp"
#include "makenn_cfph_sites.hpp"
#include "par.hpp"
#include <vector>
#include <string>

struct PointChargeDerivatives
{
    Vector dBlmDx, dBlmDy, dBlmDz;
    Vector dLlmDx, dLlmDy, dLlmDz;

    PointChargeDerivatives()
        : dBlmDx(0,45), dBlmDy(0,45), dBlmDz(0,45),
          dLlmDx(0,45), dLlmDy(0,45), dLlmDz(0,45)
    {
        dBlmDx = 0.0;
        dBlmDy = 0.0;
        dBlmDz = 0.0;
        dLlmDx = 0.0;
        dLlmDy = 0.0;
        dLlmDz = 0.0;
    }
};

struct CfphScreeningFactors
{
    double B2;
    double B4;
    double B6;
};

struct CfphScreeningPoint
{
    double distance;
    CfphScreeningFactors factors;
};

struct CfphScreening
{
    std::vector<CfphScreeningPoint> points;

    CfphScreeningFactors factorsAt(double distance) const;
};

CfphScreening readCfphScreening(const std::string &filename);

// Derivatives for one point charge.
// Coordinates are in Angstrom.
// The returned derivatives follow pointc -d:
// negative derivative with respect to u = position / a0.
PointChargeDerivatives calculatePointChargeDerivatives(
    double q0, double q2, double q4, double q6,
    double x, double y, double z,
    ionpars *iops);

// Negative sum of the point-charge derivatives for one central site.
// Only atoms 1..originalAtomCount are included as charge sources.
PointChargeDerivatives accumulatePointChargeDerivatives(
    const par &parameters,
    const makenn::NeighbourGenerator &neighbourGenerator,
    int centralAtom,
    int originalAtomCount,
    ionpars *iops,
    const CfphScreening *screening = NULL);

std::vector<PointChargeDerivatives> calculateCfphSiteDerivatives(
    const par &parameters,
    const makenn::NeighbourGenerator &neighbourGenerator,
    const makenn::CfphSiteMap &siteMap,
    const CfphScreening *screening = NULL);

struct PointChargeFields
{
    Vector Blm;
    Vector Llm;

    PointChargeFields()
        : Blm(0,45), Llm(0,45)
    {
        Blm = 0.0;
        Llm = 0.0;
    }
};

// Sum of static point-charge crystal-field parameters for one site.
PointChargeFields accumulatePointChargeFields(
    const par &parameters,
    const makenn::NeighbourGenerator &neighbourGenerator,
    int centralAtom,
    int originalAtomCount,
    ionpars *iops,
    const CfphScreening *screening = NULL);

std::vector<PointChargeFields> calculateCfphSiteFields(
    const par &parameters,
    const makenn::NeighbourGenerator &neighbourGenerator,
    const makenn::CfphSiteMap &siteMap,
    const CfphScreening *screening = NULL);



#endif
