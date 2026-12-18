
#include "makenn_pointc.hpp"

#include <cmath>
#include <stdexcept>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <cmath>

namespace
{
    const double SMALL_DISPLACEMENT = 0.0001;
    const double A0_ANGSTROM = 0.5292;

    void calculateCEF(
        double q0, double q2, double q4, double q6,
        double x, double y, double z,
        ionpars *iops,
        Vector &Blm, Vector &Llm)
    {
        double r = std::sqrt(x*x + y*y + z*z);

        // calcCEFpar takes non-const references.
        double xx = x;
        double yy = y;
        double zz = z;
        double rr = r;

        calcCEFpar(q0, q2, q4, q6,
                   xx, yy, zz, rr, Blm, Llm, iops);
    }
}

PointChargeDerivatives calculatePointChargeDerivatives(
    double q0, double q2, double q4, double q6,
    double x, double y, double z,
    ionpars *iops)
{
    if (iops == nullptr)
        throw std::invalid_argument(
            "calculatePointChargeDerivatives: null ionpars pointer");

    PointChargeDerivatives result;

    const double halfStep = 0.5 * SMALL_DISPLACEMENT;
    const double factor = A0_ANGSTROM / SMALL_DISPLACEMENT;

    Vector BlmPlus(0,45), LlmPlus(0,45);
    Vector BlmMinus(0,45), LlmMinus(0,45);

    // Derivative with respect to x.
    calculateCEF(q0, q2, q4, q6,
                 x + halfStep, y, z, iops, BlmPlus, LlmPlus);
    calculateCEF(q0, q2, q4, q6,
                 x - halfStep, y, z, iops, BlmMinus, LlmMinus);

    result.dBlmDx = BlmPlus - BlmMinus;
    result.dLlmDx = LlmPlus - LlmMinus;
    result.dBlmDx *= factor;
    result.dLlmDx *= factor;

    // Derivative with respect to y.
    calculateCEF(q0, q2, q4, q6,
                 x, y + halfStep, z, iops, BlmPlus, LlmPlus);
    calculateCEF(q0, q2, q4, q6,
                 x, y - halfStep, z, iops, BlmMinus, LlmMinus);

    result.dBlmDy = BlmPlus - BlmMinus;
    result.dLlmDy = LlmPlus - LlmMinus;
    result.dBlmDy *= factor;
    result.dLlmDy *= factor;

    // Derivative with respect to z.
    calculateCEF(q0, q2, q4, q6,
                 x, y, z + halfStep, iops, BlmPlus, LlmPlus);
    calculateCEF(q0, q2, q4, q6,
                 x, y, z - halfStep, iops, BlmMinus, LlmMinus);

    result.dBlmDz = BlmPlus - BlmMinus;
    result.dLlmDz = LlmPlus - LlmMinus;
    result.dBlmDz *= factor;
    result.dLlmDz *= factor;

    return result;
}

PointChargeDerivatives accumulatePointChargeDerivatives(
    const par &parameters,
    const makenn::NeighbourGenerator &neighbourGenerator,
    int centralAtom,
    int originalAtomCount,
    ionpars *iops,
    const CfphScreening *screening)
{
    if (centralAtom < 1 || centralAtom > originalAtomCount)
        throw std::invalid_argument(
            "CFPh: invalid central atom in derivative accumulation");

    if (originalAtomCount > parameters.cs.nofatoms)
        throw std::invalid_argument(
            "CFPh: invalid original atom count");

    PointChargeDerivatives total;

    const std::vector<makenn::Neighbour> &neighbours =
        neighbourGenerator.neighbours(centralAtom);

    for (std::size_t n = 0; n < neighbours.size(); ++n)
    {
        const makenn::Neighbour &neighbour = neighbours[n];

        // Clones are not electrostatic charge sources.
        if (neighbour.atom < 1 ||
            neighbour.atom > originalAtomCount)
            continue;

        const jjjpar *sourceIon = parameters.jjj[neighbour.atom];

        if (sourceIon == NULL)
            throw std::runtime_error(
                "CFPh: missing ion parameters for charge source");

        const double q = sourceIon->charge;

        if (q == 0.0)
            continue;

        double q2 = q;
double q4 = q;
double q6 = q;

if (screening != NULL)
{
    const CfphScreeningFactors factors =
        screening->factorsAt(neighbour.distance);

    q2 *= factors.B2;
    q4 *= factors.B4;
    q6 *= factors.B6;
}

const PointChargeDerivatives contribution =
    calculatePointChargeDerivatives(
        q, q2, q4, q6,
        neighbour.dx,
        neighbour.dy,
        neighbour.dz,
        iops);

        // pointc accumulates the negative of the individual
        // point-charge derivatives.
        for (int i = 0; i <= 45; ++i)
        {
            total.dBlmDx(i) -= contribution.dBlmDx(i);
            total.dBlmDy(i) -= contribution.dBlmDy(i);
            total.dBlmDz(i) -= contribution.dBlmDz(i);

            total.dLlmDx(i) -= contribution.dLlmDx(i);
            total.dLlmDy(i) -= contribution.dLlmDy(i);
            total.dLlmDz(i) -= contribution.dLlmDz(i);
        }
    }

    return total;
}

std::vector<PointChargeDerivatives> calculateCfphSiteDerivatives(
    const par &parameters,
    const makenn::NeighbourGenerator &neighbourGenerator,
    const makenn::CfphSiteMap &siteMap,
    const CfphScreening *screening
    )
{
    if (siteMap.originalAtomCount < 0 ||
        siteMap.originalAtomCount > parameters.cs.nofatoms)
    {
        throw std::invalid_argument(
            "CFPh: invalid original atom count in site map");
    }

    if (siteMap.totalAtomCount != parameters.cs.nofatoms)
    {
        throw std::invalid_argument(
            "CFPh: site map and parameter atom counts do not agree");
    }

    std::vector<PointChargeDerivatives> results;
    results.reserve(siteMap.sites.size());

    for (std::size_t n = 0; n < siteMap.sites.size(); ++n)
    {
        const makenn::CfphSite &site = siteMap.sites[n];

        const int atom = site.originalAtom;
        const int clone = site.magneticAtom;

        if (atom < 1 || atom > siteMap.originalAtomCount)
            throw std::invalid_argument(
                "CFPh: invalid original atom index in site map");

        if (clone <= siteMap.originalAtomCount ||
            clone > siteMap.totalAtomCount)
            throw std::invalid_argument(
                "CFPh: invalid magnetic clone index in site map");

        const jjjpar *ion = parameters.jjj[atom];

        if (ion == NULL || ion->magnetic == 0)
            throw std::runtime_error(
                "CFPh: site map refers to a non-magnetic original atom");

        if (ion->iops == NULL)
            throw std::runtime_error(
                "CFPh: missing ion parameters for magnetic atom");

        results.push_back(
            accumulatePointChargeDerivatives(
                parameters,
                neighbourGenerator,
                atom,
                siteMap.originalAtomCount,
                ion->iops,
                screening));
    }

    return results;
}

PointChargeFields accumulatePointChargeFields(
    const par &parameters,
    const makenn::NeighbourGenerator &neighbourGenerator,
    int centralAtom,
    int originalAtomCount,
    ionpars *iops,
    const CfphScreening *screening)
{
    if (centralAtom < 1 || centralAtom > originalAtomCount)
        throw std::invalid_argument(
            "CFPh: invalid central atom in field accumulation");

    if (originalAtomCount > parameters.cs.nofatoms)
        throw std::invalid_argument(
            "CFPh: invalid original atom count");

    if (iops == NULL)
        throw std::invalid_argument(
            "CFPh: missing ion parameters in field accumulation");

    PointChargeFields total;

    const std::vector<makenn::Neighbour> &neighbours =
        neighbourGenerator.neighbours(centralAtom);

    for (std::size_t n = 0; n < neighbours.size(); ++n)
    {
        const makenn::Neighbour &neighbour = neighbours[n];

        // Only original atoms are electrostatic charge sources.
        if (neighbour.atom < 1 ||
            neighbour.atom > originalAtomCount)
            continue;

        const jjjpar *sourceIon = parameters.jjj[neighbour.atom];

        if (sourceIon == NULL)
            throw std::runtime_error(
                "CFPh: missing ion parameters for charge source");

        const double q = sourceIon->charge;

        if (q == 0.0)
            continue;

        Vector Blm(0,45), Llm(0,45);
        Blm = 0.0;
        Llm = 0.0;

        double q2 = q;
double q4 = q;
double q6 = q;

if (screening != NULL)
{
    const CfphScreeningFactors factors =
        screening->factorsAt(neighbour.distance);

    q2 *= factors.B2;
    q4 *= factors.B4;
    q6 *= factors.B6;
}

calculateCEF(
    q, q2, q4, q6,
    neighbour.dx,
    neighbour.dy,
    neighbour.dz,
    iops,
    Blm,
    Llm);

        for (int i = 0; i <= 45; ++i)
        {
            total.Blm(i) += Blm(i);
            total.Llm(i) += Llm(i);
        }
    }

    return total;
}

std::vector<PointChargeFields> calculateCfphSiteFields(
    const par &parameters,
    const makenn::NeighbourGenerator &neighbourGenerator,
    const makenn::CfphSiteMap &siteMap,
    const CfphScreening *screening)
{
    if (siteMap.originalAtomCount < 0 ||
        siteMap.originalAtomCount > parameters.cs.nofatoms)
    {
        throw std::invalid_argument(
            "CFPh: invalid original atom count in site map");
    }

    if (siteMap.totalAtomCount != parameters.cs.nofatoms)
    {
        throw std::invalid_argument(
            "CFPh: site map and parameter atom counts do not agree");
    }

    std::vector<PointChargeFields> results;
    results.reserve(siteMap.sites.size());

    for (std::size_t n = 0; n < siteMap.sites.size(); ++n)
    {
        const makenn::CfphSite &site = siteMap.sites[n];

        const int atom = site.originalAtom;

        if (atom < 1 || atom > siteMap.originalAtomCount)
            throw std::invalid_argument(
                "CFPh: invalid original atom index in site map");

        const jjjpar *ion = parameters.jjj[atom];

        if (ion == NULL || ion->magnetic == 0 || ion->iops == NULL)
            throw std::runtime_error(
                "CFPh: invalid magnetic ion parameters");

        results.push_back(
    accumulatePointChargeFields(
        parameters,
        neighbourGenerator,
        atom,
        siteMap.originalAtomCount,
        ion->iops,
        screening));
    }

    return results;
}

CfphScreening readCfphScreening(const std::string &filename)
{
    std::ifstream input(filename.c_str());

    if (!input)
        throw std::runtime_error(
            "Cannot open CFPh screening file: " + filename);

    CfphScreening screening;
    std::string line;
    int lineNumber = 0;

    while (std::getline(input, line))
    {
        ++lineNumber;

        const std::size_t comment = line.find('#');
        if (comment != std::string::npos)
            line.erase(comment);

        std::istringstream row(line);

        CfphScreeningPoint point;

        if (!(row >> point.distance))
            continue;

        if (!(row >> point.factors.B2
                  >> point.factors.B4
                  >> point.factors.B6))
        {
            throw std::runtime_error(
                "Invalid CFPh screening row at line " +
                std::to_string(lineNumber));
        }

        std::string extra;
        if (row >> extra)
        {
            throw std::runtime_error(
                "Unexpected data in CFPh screening file at line " +
                std::to_string(lineNumber));
        }

        if (!std::isfinite(point.distance) ||
            !std::isfinite(point.factors.B2) ||
            !std::isfinite(point.factors.B4) ||
            !std::isfinite(point.factors.B6))
        {
            throw std::runtime_error(
                "Non-finite value in CFPh screening file at line " +
                std::to_string(lineNumber));
        }

        if (point.distance < 0.0)
            throw std::runtime_error(
                "Negative distance in CFPh screening file");

        if (!screening.points.empty() &&
            point.distance <= screening.points.back().distance)
        {
            throw std::runtime_error(
                "Distances in CFPh screening file must be "
                "strictly increasing");
        }

        screening.points.push_back(point);
    }

    if (screening.points.size() < 2)
        throw std::runtime_error(
            "CFPh screening file must contain at least two data rows");

    return screening;
}


CfphScreeningFactors CfphScreening::factorsAt(double distance) const
{
    if (points.size() < 2)
        throw std::runtime_error(
            "CFPh screening table is not initialized");

    if (distance < points.front().distance ||
        distance > points.back().distance)
    {
        throw std::runtime_error(
            "Distance outside CFPh screening table range");
    }

    for (std::size_t i = 1; i < points.size(); ++i)
    {
        const CfphScreeningPoint &p1 = points[i - 1];
        const CfphScreeningPoint &p2 = points[i];

        if (distance <= p2.distance)
        {
            const double t =
                (distance - p1.distance) /
                (p2.distance - p1.distance);

            CfphScreeningFactors result;

            result.B2 = p1.factors.B2 +
                t * (p2.factors.B2 - p1.factors.B2);

            result.B4 = p1.factors.B4 +
                t * (p2.factors.B4 - p1.factors.B4);

            result.B6 = p1.factors.B6 +
                t * (p2.factors.B6 - p1.factors.B6);

            return result;
        }
    }

    return points.back().factors;
}