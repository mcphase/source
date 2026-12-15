
#include "makenn_options.hpp"
#include "makenn_neighbours.hpp"
#include "makenn_output.hpp"
#include <iostream>
#include <iomanip>
#include <vector>
#include <algorithm>
#include <exception>
#include <stdexcept>
#include "martin.h"
#include "par.hpp"
#include "cryststruct.hpp"

using namespace makenn;

// ------------------------------------------------------------
// Print crystal geometry in the same convention as makenn.pl
// ------------------------------------------------------------

static void printCrystalDiagnostics(cryststruct &cs,
                                    double rmax)
{
    std::cout << std::setprecision(10);

    std::cout << "\nrmax=" << rmax << " A\n";

    std::cout << "\na=" << cs.a()
              << " b=" << cs.b()
              << " c=" << cs.c()
              << " alpha=" << cs.alpha()
              << " beta=" << cs.beta()
              << " gamma=" << cs.gamma()
              << '\n';

    // Primitive lattice vectors in abc coordinates.
    // These are stored as columns in the McPhase Matrix.

    std::cout << "\nPrimitive Lattice Vectors "
              << "(rows) in units of lattice vectors [abc]:\n";

    std::cout << "[\n";

    for (int j = 1; j <= 3; ++j)
    {
        std::cout << " [";

        for (int i = 1; i <= 3; ++i)
        {
            if (i > 1) std::cout << " ";
            std::cout << cs.r(i,j);
        }

        std::cout << "]\n";
    }

    std::cout << "]\n";

    // Primitive lattice vectors in Cartesian coordinates.

    Matrix prim = cs.prim_unitcell_ijk();

    std::cout << "\nPrimitive Lattice Vectors "
              << "(rows) in Euclidean Coordinates [A]:\n";

    std::cout << "[\n";

    for (int j = 1; j <= 3; ++j)
    {
        std::cout << " [";

        for (int i = 1; i <= 3; ++i)
        {
            if (i > 1) std::cout << " ";
            std::cout << prim(i,j);
        }

        std::cout << "]\n";
    }

    std::cout << "]\n";

    std::cout << "\nPrimitive Unit Cell Volume [A^3]: "
              << cs.pVol() << '\n';

    std::cout << "\n# number of atoms = "
              << cs.nofatoms << '\n';

    std::cout << "# number of components = "
              << cs.nofcomponents << '\n';


}

// ------------------------------------------------------------
// Main
// ------------------------------------------------------------

int main(int argc, char **argv)
{
    try
    {
        Options options = CommandLine::parse(argc, argv);

        par parameters("./mcphas.j",
                       options.interaction.verbose);

        cryststruct &cs = parameters.cs;

        if (cs.nofatoms <= 0)
        {
            throw std::runtime_error(
                "Crystal structure contains no atoms");
        }

        if (options.interaction.verbose)
        {
            printCrystalDiagnostics(cs, options.rmax);
        }

        // ------------------------------------------------
        // Calculate translation limits using McPhase
        // ------------------------------------------------

        Matrix prim = cs.prim_unitcell_ijk();

        Vector nmin(1, 3);
        Vector nmax(1, 3);

        nlimits_calc(nmin, nmax, options.rmax, prim);

        std::cout << "# Translation limits from nlimits_calc():\n";

        for (int i = 1; i <= 3; ++i)
        {
            std::cout << "# n" << i << " = "
                      << nmin(i) << " to " << nmax(i)
                      << '\n';
        }

        // Next: NeighbourGenerator


// ------------------------------------------------
// Normalize positions and generate neighbours
// ------------------------------------------------
makenn::NeighbourGenerator neighbourGenerator(
    parameters, options.rmax);

if (options.geometry == makenn::Geometry::Cylinder) {
    neighbourGenerator.setCylinder(
        options.cylinderDiameter,
        options.cylinderLength);
}

neighbourGenerator.normalizeAtomicPositions();

if (options.interaction.verbose) {
    neighbourGenerator.printNormalizedPositions(std::cout);
}

neighbourGenerator.generate();
neighbourGenerator.printNeighbourCounts(std::cout);

if (!options.interaction.npc)
{
    makenn::writePointChargeFiles(
        parameters, neighbourGenerator, "results");
}

makenn::writeExchangeFile(
    parameters,
    neighbourGenerator,
    options,
    "results/makenn.j");
    }
    catch (const std::exception &e)
    {
        std::cerr << "makenn: error: "
                  << e.what() << '\n';

        return 1;
    }

    return 0;
}