#include "makenn_bvk.hpp"

#include <fstream>
#include <sstream>
#include <stdexcept>
#include <cstdlib>
#include <cmath>

namespace makenn
{

namespace
{

double parseNumber(
    const std::string &value,
    const std::string &filename,
    std::size_t lineNumber)
{
    char *end = 0;
    double result = std::strtod(value.c_str(), &end);

    if (end == value.c_str() || *end != '\0' ||
        !std::isfinite(result))
    {
        std::ostringstream message;
        message << "Invalid numeric value '" << value
                << "' in BvK file " << filename
                << " at line " << lineNumber;

        throw std::runtime_error(message.str());
    }

    return result;
}

} // anonymous namespace


std::vector<SpringConstant> readBvkSpringFile(
    const std::string &filename)
{
    std::ifstream input(filename.c_str());

    if (!input)
        throw std::runtime_error(
            "Cannot open BvK spring file: " + filename);

    std::vector<SpringConstant> springs;

    std::string line;
    std::size_t lineNumber = 0;

    while (std::getline(input, line))
    {
        ++lineNumber;

        std::istringstream stream(line);

        std::string atom1;
        std::string atom2;
        std::string length;
        std::string longitudinal;
        std::string transverse;

        if (!(stream >> atom1))
            continue;

        // Perl ignores lines whose first non-whitespace
        // character is '#'.
        if (!atom1.empty() && atom1[0] == '#')
            continue;

        if (!(stream >> atom2 >> length
                     >> longitudinal >> transverse))
        {
            // Perl ignores lines containing fewer than
            // five whitespace-separated fields.
            continue;
        }

        SpringConstant spring;

        spring.atom1 = atom1;
        spring.atom2 = atom2;

        spring.bondLength =
            parseNumber(length, filename, lineNumber);

        spring.longitudinal =
            parseNumber(longitudinal, filename, lineNumber);

        spring.transverse =
            parseNumber(transverse, filename, lineNumber);

        if (spring.bondLength < 0.0)
        {
            throw std::runtime_error(
                "Negative bond length in BvK file " +
                filename);
        }

        springs.push_back(spring);
    }

    if (input.bad())
        throw std::runtime_error(
            "Error reading BvK spring file: " + filename);

    return springs;
}

std::vector<std::size_t> findMatchingBvkSprings(
    const par &parameters,
    int centralAtom,
    const Neighbour &neighbour,
    const std::vector<SpringConstant> &springs)
{
    const int neighbourAtom = neighbour.atom;

    if (centralAtom < 1 ||
        centralAtom > parameters.cs.nofatoms ||
        neighbourAtom < 1 ||
        neighbourAtom > parameters.cs.nofatoms)
    {
        throw std::runtime_error(
            "Invalid atom index in BvK spring matching");
    }

    const char *centralFilename =
        parameters.jjj[centralAtom]->sipffilename;

    const char *neighbourFilename =
        parameters.jjj[neighbourAtom]->sipffilename;

    if (!centralFilename || !neighbourFilename)
    {
        throw std::runtime_error(
            "Missing SIPF filename in BvK spring matching");
    }

    const std::string central(centralFilename);
    const std::string neighbourName(neighbourFilename);

    const double tolerance = 1e-5;

    std::vector<std::size_t> matches;

    for (std::size_t i = 0; i < springs.size(); ++i)
    {
        const SpringConstant &spring = springs[i];

        const bool correctDistance =
            std::fabs(neighbour.distance - spring.bondLength)
            < tolerance;

        if (!correctDistance)
            continue;

        // Perl accepts either ordering of the two SIPF names.
        // Its regular expressions search within the filename,
        // so use substring matching here.

        const bool forward =
            central.find(spring.atom1) != std::string::npos &&
            neighbourName.find(spring.atom2) != std::string::npos;

        const bool reverse =
            central.find(spring.atom2) != std::string::npos &&
            neighbourName.find(spring.atom1) != std::string::npos;

        if (forward || reverse)
            matches.push_back(i);
    }

    return matches;
}



void calculateBvk(
    par &parameters,
    const NeighbourGenerator &neighbours,
    const std::vector<SpringConstant> &springs)
{
    if (parameters.cs.nofcomponents != 3)
        throw std::runtime_error(
            "BvK phonon calculation requires nofcomponents = 3");

    // Conversion constants from makenn.pl.
    const double a0A = 0.529177210903;
    const double J2meV = 1.0 / 1.6021766339999e-22;
    const double NpmtomeVpA = 1e-20 * J2meV;

    // Initialize global and per-atom accumulators.
    for (int i = 1; i <= 6; ++i)
{
    for (int j = 1; j <= 6; ++j)
        parameters.Cel(i,j) = 0.0;
}

for (int atom = 1; atom <= parameters.cs.nofatoms; ++atom)
{
    jjjpar &ion = *parameters.jjj[atom];

    while (ion.paranz > 0)
        ion.delpar(ion.paranz);

    ion.diagonalexchange = 0;
}

for (int atom = 1; atom <= parameters.cs.nofatoms; ++atom)
{
    Matrix &G = *parameters.jjj[atom]->G;

    for (int i = 1; i <= 6; ++i)
    {
        for (int j = 1; j <= 3; ++j)
            G(i,j) = 0.0;
    }
}

for (int atom = 1; atom <= parameters.cs.nofatoms; ++atom)
{
    Vector &modpars = parameters.jjj[atom]->MODPARS;

    for (int i = 2; i <= 7; ++i)
        modpars(i) = 0.0;
}
    // Add one contribution to G(strain, phonon component).
    // Perl's Gmix is stored in the opposite orientation.
    const auto addG = [](Matrix &G, int strain, int component,
                         double value)
    {
        G(strain, component) += value;
    };

    for (int atom = 1; atom <= parameters.cs.nofatoms; ++atom)
    {
        Matrix &G = *parameters.jjj[atom]->G;

        const std::vector<Neighbour> &list =
            neighbours.neighbours(atom);

        for (std::size_t n = 0; n < list.size(); ++n)
        {
            const Neighbour &neighbour = list[n];

            const double x = neighbour.dx;
            const double y = neighbour.dy;
            const double z = neighbour.dz;
            const double r = neighbour.distance;

            if (r <= 0.0)
                continue;

            const double x2 = x * x;
            const double y2 = y * y;
            const double z2 = z * z;
            const double r2 = r * r;

            const std::vector<std::size_t> matches =
                findMatchingBvkSprings(
                    parameters, atom, neighbour, springs);
Matrix tensor(1, 3, 1, 3);
tensor = 0.0;
            for (std::size_t m = 0; m < matches.size(); ++m)
            {
                const SpringConstant &spring =
                    springs[matches[m]];
// -------------------------------------------------
// Einstein oscillator parameters in the SIPF files.
// MODPAR2..7 correspond to Kxx, Kyy, Kzz,
// Kxy, Kxz, Kyz.
//
// Perl uses a0^2 * J2meV to convert N/m to meV.
// Each bond contributes half to each atom.
// -------------------------------------------------
const double a0m = 0.529177210903e-10;

const double kL =
    spring.longitudinal * a0m * a0m * J2meV;
const double kT =
    spring.transverse * a0m * a0m * J2meV;
const double kLmT = kL - kT;

const double Kxx =
    -(kLmT * x2 + kT * r2) / r2;
const double Kyy =
    -(kLmT * y2 + kT * r2) / r2;
const double Kzz =
    -(kLmT * z2 + kT * r2) / r2;

const double Kxy = -kLmT * x * y / r2;
const double Kxz = -kLmT * x * z / r2;
const double Kyz = -kLmT * y * z / r2;

Vector &centralModpars =
    parameters.jjj[atom]->MODPARS;
Vector &neighbourModpars =
    parameters.jjj[neighbour.atom]->MODPARS;

for (int i = 0; i < 2; ++i)
{
    Vector &modpars =
        (i == 0) ? centralModpars : neighbourModpars;

    modpars(2) += 0.5 * Kxx;
    modpars(3) += 0.5 * Kyy;
    modpars(4) += 0.5 * Kzz;
    modpars(5) += 0.5 * Kxy;
    modpars(6) += 0.5 * Kxz;
    modpars(7) += 0.5 * Kyz;
}
                // Elastic constants: N/m -> meV/A^2.
                const double cL =
                    spring.longitudinal * NpmtomeVpA;
                const double cT =
                    spring.transverse * NpmtomeVpA;
                // Phonon interaction tensor.
// Cartesian coordinates: x, y, z.
// Sum contributions from all matching spring records.

const double cLmC = cL - cT;

// Phonon interaction tensor.
// Use the a0^2 * J2meV conversion, as in Perl getinteraction().

tensor(1,1) += kT + kLmT*x2/r2;
tensor(2,2) += kT + kLmT*y2/r2;
tensor(3,3) += kT + kLmT*z2/r2;

tensor(1,2) += kLmT*x*y/r2;
tensor(2,1) += kLmT*x*y/r2;

tensor(1,3) += kLmT*x*z/r2;
tensor(3,1) += kLmT*x*z/r2;

tensor(2,3) += kLmT*y*z/r2;
tensor(3,2) += kLmT*y*z/r2;

                // Factor 0.5: each physical bond occurs twice.
                const double half = 0.5;

                // -------------------------------------------------
                // Elastic constants Cel, Voigt order:
                // xx, yy, zz, yz, xz, xy
                // -------------------------------------------------

                Matrix &Cel = parameters.Cel;

                Cel(1,1) += half *
                    (cLmC*x2*x2/r2 + cT*x2);
                Cel(2,2) += half *
                    (cLmC*y2*y2/r2 + cT*y2);
                Cel(3,3) += half *
                    (cLmC*z2*z2/r2 + cT*z2);

                Cel(4,4) += half *
                    (cLmC*y2*z2/r2 + 0.25*cT*(y2+z2));
                Cel(5,5) += half *
                    (cLmC*x2*z2/r2 + 0.25*cT*(x2+z2));
                Cel(6,6) += half *
                    (cLmC*x2*y2/r2 + 0.25*cT*(x2+y2));

                Cel(1,2) += half*cLmC*x2*y2/r2;
                Cel(1,3) += half*cLmC*x2*z2/r2;
                Cel(2,3) += half*cLmC*y2*z2/r2;

                Cel(1,4) += half*cLmC*x2*y*z/r2;
                Cel(2,5) += half*cLmC*y2*x*z/r2;
                Cel(3,6) += half*cLmC*z2*x*y/r2;

                Cel(1,5) += half *
                    (cLmC*x2*x*z/r2 + 0.5*cT*x*z);
                Cel(1,6) += half *
                    (cLmC*x2*x*y/r2 + 0.5*cT*x*y);
                Cel(2,4) += half *
                    (cLmC*y2*y*z/r2 + 0.5*cT*y*z);
                Cel(2,6) += half *
                    (cLmC*y2*x*y/r2 + 0.5*cT*y*x);

                Cel(3,4) += half *
                    (cLmC*z2*y*z/r2 + 0.5*cT*z*y);
                Cel(3,5) += half *
                    (cLmC*z2*x*z/r2 + 0.5*cT*z*x);

                Cel(4,5) += half *
                    (cLmC*y*x*z2/r2 + 0.25*cT*x*y);
                Cel(4,6) += half *
                    (cLmC*z*x*y2/r2 + 0.25*cT*x*z);
                Cel(5,6) += half *
                    (cLmC*z*x2*y/r2 + 0.25*cT*z*y);

                // -------------------------------------------------
                // Phonon-strain coupling Gmix.
                // N/m -> meV/A^2, then multiply by a0 in A.
                //
                // Perl Gmix: phonon component x strain.
                // C++ G:     strain x phonon component.
                // -------------------------------------------------

                const double gL =
                    spring.longitudinal * a0A * NpmtomeVpA;
                const double gT =
                    spring.transverse * a0A * NpmtomeVpA;
                const double gLmT = gL - gT;

                // Strain xx (Voigt 1)
                addG(G, 1, 1, half*(-2*gLmT*x2*x/r2 - 2*gT*x));
                addG(G, 1, 2, half*(-2*gLmT*x2*y/r2));
                addG(G, 1, 3, half*(-2*gLmT*x2*z/r2));

                // Strain yy (Voigt 2)
                addG(G, 2, 1, half*(-2*gLmT*y2*x/r2));
                addG(G, 2, 2, half*(-2*gLmT*y2*y/r2 - 2*gT*y));
                addG(G, 2, 3, half*(-2*gLmT*y2*z/r2));

                // Strain zz (Voigt 3)
                addG(G, 3, 1, half*(-2*gLmT*z2*x/r2));
                addG(G, 3, 2, half*(-2*gLmT*z2*y/r2));
                addG(G, 3, 3, half*(-2*gLmT*z2*z/r2 - 2*gT*z));

                // Strain yz (Voigt 4)
                addG(G, 4, 1, half*(-2*gLmT*y*z*x/r2));
                addG(G, 4, 2, half*(-2*gLmT*y*z*y/r2 - gT*z));
                addG(G, 4, 3, half*(-2*gLmT*y*z2/r2 - gT*y));

                // Strain xz (Voigt 5)
                addG(G, 5, 1, half*(-2*gLmT*x*z*x/r2 - gT*z));
                addG(G, 5, 2, half*(-2*gLmT*x*z*y/r2));
                addG(G, 5, 3, half*(-2*gLmT*x*z2/r2 - gT*x));

                // Strain xy (Voigt 6)
                addG(G, 6, 1, half*(-2*gLmT*x*y*x/r2 - gT*y));
                addG(G, 6, 2, half*(-2*gLmT*x*y2/r2 - gT*x));
                addG(G, 6, 3, half*(-2*gLmT*x*y*z/r2));
            }
if (!matches.empty())
{
    Vector dabc(1,3), drijk(1,3);

    dabc(1) = neighbour.da;
    dabc(2) = neighbour.db;
    dabc(3) = neighbour.dc;

    drijk(1) = neighbour.dx;
    drijk(2) = neighbour.dy;
    drijk(3) = neighbour.dz;

    jjjpar &central = *parameters.jjj[atom];

    int neighbourAtomIndex = neighbour.atom;

const int index =
    central.addpar(dabc, drijk, neighbourAtomIndex);

central.jij[index] = tensor;
}
        }
    }
}


void validateBvkModules(par &parameters)
{
    double T = 0.0;

    Vector p(1, 3);
    Vector h(1, parameters.cs.nofcomponents);
    Vector Hext(1, 3);

    p = 0.0;
    h = 0.0;
    Hext = 0.0;

    for (int atom = 1; atom <= parameters.cs.nofatoms; ++atom)
    {
        jjjpar &ion = *parameters.jjj[atom];

        if (true != ion.pcalc(p, T, h, Hext, ion.Icalc_parstorage))
        {
            throw std::runtime_error(
                std::string("Error makenn in ") +
                ion.sipffilename +
                ": option -bvk makes only sense for phonon module");
        }
    }
}

} // namespace makenn
