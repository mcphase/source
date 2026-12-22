
#include "makenn_options.hpp"
#include "makenn_neighbours.hpp"
#include "makenn_output.hpp"
#include "makenn_bvk.hpp"
#include "makenn_pointc.hpp"
#include "makenn_cfph_sites.hpp"

#include <iostream>
#include <iomanip>
#include <vector>
#include <algorithm>
#include <exception>
#include <stdexcept>
#include "martin.h"
#include "par.hpp"
#include "cryststruct.hpp"
#include <map>
#include <sstream>
#include <stdexcept>
#include <cstdio>

#if defined(__linux__) || defined(__APPLE__)
#include <glob.h>
#else
#include <io.h>
#include <sys/types.h>
#endif


using namespace makenn;

void validateUniqueSipfFilenames(const par &parameters)
{
    std::map<std::string, int> firstAtom;

    for (int atom = 1; atom <= parameters.cs.nofatoms; ++atom)
    {
        const char *filename =
            parameters.jjj[atom]->sipffilename;

        if (filename == NULL || filename[0] == '\0')
        {
            throw std::runtime_error(
                "Missing SIPF filename for atom " +
                std::to_string(atom));
        }

        const std::string name(filename);

        std::map<std::string, int>::const_iterator it =
            firstAtom.find(name);

        if (it != firstAtom.end())
        {
            std::ostringstream message;
            message << "Error makenn: SIPF filename '"
                    << name << "' is assigned to both atom "
                    << it->second << " and atom " << atom
                    << ". Each atom must have a unique SIPF filename.";

            throw std::runtime_error(message.str());
        }

        firstAtom[name] = atom;
    }
}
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

static void printInteractionDescription(
    const makenn::InteractionOptions &o)
{
    if (!o.rkky.empty())
        std::cout << "# calculating RKKY interaction, parameters: "
                  << o.rkky[0] << " " << o.rkky[1] << '\n';

    else if (!o.rkky3d.empty())
        std::cout << "# calculating RKKY3D interaction, parameters: "
                  << o.rkky3d[0] << " " << o.rkky3d[1] << " "
                  << o.rkky3d[2] << " " << o.rkky3d[3] << '\n';

    else if (!o.rkkz.empty())
        std::cout << "# calculating RKKZ interaction, parameters: "
                  << o.rkkz[0] << " " << o.rkkz[1] << '\n';

    else if (!o.rkkz3d.empty())
        std::cout << "# calculating RKKZ3D interaction, parameters: "
                  << o.rkkz3d[0] << " " << o.rkkz3d[1] << " "
                  << o.rkkz3d[2] << " " << o.rkkz3d[3] << '\n';

    else if (!o.rkkynest.empty())
        std::cout << "# calculating RKKYNEST interaction\n";

    else if (!o.kaneyoshi.empty())
        std::cout << "# calculating Kaneyoshi interaction, parameters: "
                  << o.kaneyoshi[0] << " " << o.kaneyoshi[1]
                  << " " << o.kaneyoshi[2] << '\n';

    else if (!o.kaneyoshi3d.empty())
        std::cout << "# calculating Kaneyoshi3D interaction\n";

    else if (o.bvkEnabled)
        std::cout << "# calculating Born-von Karman interactions\n";

    else if (o.cfphEnabled)
        std::cout << "# calculating crystal-field phonon interactions\n";

    else if (o.eEnabled)
        std::cout << "# calculating isotropic exchange from table\n";

    else if (o.jpEnabled)
        std::cout << "# calculating Jp exchange from table\n";

    else if (o.fEnabled)
        std::cout << "# calculating position-dependent exchange from table\n";

    else if (o.dmEnabled)
        std::cout << "# calculating Dzyaloshinskii-Moriya interactions from table\n";

    else if (o.quadrupolar)
        std::cout << "# calculating quadrupolar interactions\n";

    else
        std::cout << "# calculating classical dipole interactions\n";
}
namespace
{
void removePointChargeFiles()
{
    const std::string pattern = "results/makenn.a*.pc";

#if defined(__linux__) || defined(__APPLE__)
    glob_t matches;
    const int result = glob(pattern.c_str(), 0, NULL, &matches);

    if (result == 0)
    {
        for (std::size_t i = 0; i < matches.gl_pathc; ++i)
            std::remove(matches.gl_pathv[i]);
    }

    globfree(&matches);
#else
    struct _finddata_t entry;
    const intptr_t handle = _findfirst(pattern.c_str(), &entry);

    if (handle != -1)
    {
        do
        {
            if (!(entry.attrib & _A_SUBDIR))
            {
                const std::string filename = std::string("results/") + entry.name;
                std::remove(filename.c_str());
            }
        }
        while (_findnext(handle, &entry) == 0);

        _findclose(handle);
    }
#endif
}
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

if (options.interaction.bvkEnabled)
{
    validateBvkModules(parameters);
}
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

        if (options.interaction.verbose)
{
    std::cout << "# "
              << nmin(1) << " to " << nmax(1) << ", "
              << nmin(2) << " to " << nmax(2) << ", "
              << nmin(3) << " to " << nmax(3) << '\n';

    printInteractionDescription(options.interaction);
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
if (options.interaction.verbose)
{
    std::cout << "# number of atoms = "
              << cs.nofatoms << '\n';
    std::cout << " calculating ...\n";
}

neighbourGenerator.generate();
neighbourGenerator.generate();
CfphScreening screening;
const CfphScreening *screeningPtr = NULL;

if (options.interaction.cfphEnabled &&
    !options.interaction.cfph.empty())
{
    screening = readCfphScreening(options.interaction.cfph);
    screeningPtr = &screening;

    std::cout << "Using CFPh screening file: "
              << options.interaction.cfph << '\n';
}
if (options.interaction.cfphEnabled)
{
 if (!options.interaction.npc)
    {
        makenn::writePointChargeFiles(
            parameters,
            neighbourGenerator,
            options,
            "results");
    }

    makenn::CfphSiteMap siteMap =
        makenn::createCfphSites(parameters);

    if (!siteMap.hasMagneticAtoms)
        throw std::runtime_error(
            "CFPh: no magnetic atoms found in the structure");

    const std::vector<PointChargeFields> fields =
    calculateCfphSiteFields(
        parameters,
        neighbourGenerator,
        siteMap,
        screeningPtr);

    
    for (std::size_t n = 0; n < siteMap.sites.size(); ++n)
    {
        const makenn::CfphSite &site = siteMap.sites[n];

        jjjpar *clone = parameters.jjj[site.magneticAtom];

        if (clone == NULL || clone->iops == NULL)
            throw std::runtime_error(
                "CFPh: magnetic clone has no ion parameters");

        // The clone is neutral and must not contribute to neutron
        // scattering from the original nucleus.
        clone->charge = 0.0;
        clone->SLR = 0.0;
        clone->SLI = 0.0;
        clone->DWF = 0.0;

        // Store the calculated static crystal-field parameters.
        clone->iops->Blm = 0.0;
        clone->iops->Llm = 0.0;

        for (int i = 0; i <= 45; ++i)
        {
            clone->iops->Blm(i) = fields[n].Blm(i);
            clone->iops->Llm(i) = fields[n].Llm(i);
        }

        // The internal so1ion writer serializes both Blm and Llm.
        // External modules need a different SIPF-writing path.
        if (site.module != "so1ion")
            throw std::runtime_error(
                "CFPh: generated SIPF writing is currently implemented "
                "only for so1ion; external module '" +
                site.module + "' needs its own writer");

        // Save only this clone. Do not call parameters.save_sipfs(),
        // which would also rewrite the original SIPFs.
       
const std::string sipfFilename = clone->sipffilename;
const std::string sipfBasename =
    sipfFilename.substr(sipfFilename.find_last_of("/\\") + 1);

// Temporarily use the basename for writing the file.
char *originalSipfFilename = clone->sipffilename;
clone->sipffilename = new char[sipfBasename.size() + 1];
std::strcpy(clone->sipffilename, sipfBasename.c_str());

clone->save_sipf("./results/");

// Restore the original filename for the makenn.j reference.
delete[] clone->sipffilename;
clone->sipffilename = originalSipfFilename;
    }
if (options.interaction.cfphr)
{
    makenn::replaceOriginalMagneticSipfsWithPhonon(
        parameters, siteMap);
}
makenn::writeCfphInteractionFile(
    parameters,
    neighbourGenerator,
    siteMap,
    "results/makenn.j",
    screeningPtr,options.interaction.distances);

std::cout << "Wrote results/makenn.j\n";

    std::cout << "\nCFPh magnetic sites: "
              << siteMap.sites.size() << "\n";

    for (std::size_t n = 0; n < siteMap.sites.size(); ++n)
    {
        const makenn::CfphSite &site = siteMap.sites[n];

        std::cout << "Original atom " << site.originalAtom
                  << ", magnetic clone " << site.magneticAtom
                  << ": wrote "
                  << parameters.jjj[site.magneticAtom]->sipffilename
                  << "\n";
    }

    // Temporary stop: interaction tables and final structure
    // are the next CFPh implementation step.
    return 0;
}

if (options.interaction.verbose)
{
    neighbourGenerator.printNeighbourCounts(std::cout);
}
// ------------------------------------------------
// Read BvK spring constants (temporary test)
// ------------------------------------------------

if (options.interaction.bvkEnabled &&
    !options.interaction.bvk.empty())
{
   

    std::vector<SpringConstant> springs =
        readBvkSpringFile(options.interaction.bvk);

    if (options.interaction.verbose){std::cout << "\nBvK spring constants read: "
              << springs.size() << '\n';}

    

calculateBvk(parameters, neighbourGenerator, springs);

if (options.interaction.verbose){
for (int atom = 1; atom <= parameters.cs.nofatoms; ++atom)
{
    const Vector &mp = parameters.jjj[atom]->MODPARS;

    std::cout << "#! atom_" << atom << "=";
    for (int i = 2; i <= 7; ++i)
        std::cout << mp(i) << (i == 7 ? '\n' : ' ');
}

// Print upper triangle of Cel.
std::cout << "\n# BvK Cel:\n";

for (int i = 1; i <= 6; ++i)
{
    for (int j = i; j <= 6; ++j)
        std::cout << i << " " << j << " "
                  << parameters.Cel(i,j) << "\n";
}

// Print G for the first atom.
/*std::cout << "\nBvK G, atom 1:\n";

for (int i = 1; i <= 6; ++i)
{
    for (int j = 1; j <= 3; ++j)
       std::cout << (*parameters.jjj[1]->G)(i,j) << " ";
    std::cout << "\n";
}
*/
}



validateUniqueSipfFilenames(parameters);
parameters.save_sipfs("./");

    
}






if (!options.interaction.npc)
{
    makenn::writePointChargeFiles(
        parameters, neighbourGenerator,options, "results");
}

makenn::writeExchangeFile(
    parameters,
    neighbourGenerator,
    options,
static_cast<int>(nmin(1)),
static_cast<int>(nmin(2)),
static_cast<int>(nmin(3)),
static_cast<int>(nmax(1)),
static_cast<int>(nmax(2)),
static_cast<int>(nmax(3)),
    "results/makenn.j");

if (options.interaction.npc)
    removePointChargeFiles();
if (options.interaction.verbose)
{
    std::cout << "created files:\n";
    std::cout << " results/makenn.j (interaction parameters)\n";

    if (!options.interaction.npc)
        std::cout << " results/makenn.a*.pc (pointcharge environment files)\n";

    if (options.interaction.rfunc)
        std::cout << " results/makenn.func.r (interaction as function of r)\n";

    if (options.interaction.bvkEnabled)
        std::cout << " results/makenn.Cel (elastic constants)\n";
}

const InteractionOptions &interaction = options.interaction;

const bool tableTemplate =
    (interaction.eEnabled  && interaction.e.empty())  ||
    (interaction.fEnabled  && interaction.f.empty())  ||
    (interaction.jpEnabled && interaction.jp.empty()) ||
    (interaction.dmEnabled && interaction.dm.empty()) ||
    (interaction.bvkEnabled && interaction.bvk.empty());

if (!tableTemplate)
    std::cout << " ************** end of program makenn **************\n";
    }
    catch (const std::exception &e)
    {
        std::cerr << "makenn: error: "
                  << e.what() << '\n';

        return 1;
    }

    return 0;
}

