#include "makenn_cfph_sites.hpp"

#include <cctype>
#include <cstring>
#include <fstream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <map>
#include <regex>
#include <algorithm>

namespace makenn
{

namespace
{

std::string trim(const std::string &value)
{
    std::string::size_type first = 0;
    while (first < value.size() &&
           std::isspace(static_cast<unsigned char>(value[first])))
        ++first;

    std::string::size_type last = value.size();
    while (last > first &&
           std::isspace(static_cast<unsigned char>(value[last - 1])))
        --last;

    return value.substr(first, last - first);
}

std::string readSipfModule(const std::string &filename, int atom)
{
    std::ifstream input(filename.c_str());
    if (!input)
    {
        std::ostringstream message;
        message << "CFPh: cannot open SIPF '" << filename
                << "' for atom " << atom;
        throw std::runtime_error(message.str());
    }

    std::string line;
    while (std::getline(input, line))
    {
        line = trim(line);
        if (line.compare(0, 2, "#!") != 0)
            continue;

        const std::string assignment = trim(line.substr(2));
        const std::string key = "MODULE";
        if (assignment.compare(0, key.size(), key) != 0)
            continue;

        if (assignment.size() == key.size() || assignment[key.size()] != '=')
            continue;

        const std::string module = trim(assignment.substr(key.size() + 1));
        if (module.empty())
            break;
        return module;
    }

    std::ostringstream message;
    message << "CFPh: no valid #!MODULE= entry in SIPF '" << filename
            << "' for atom " << atom;
    throw std::runtime_error(message.str());
}

std::string cfphSipfFilename(int atom)
{
    std::ostringstream name;
    name << "results/makenn.a" << atom << ".sipf";
    return name.str();
}

void replaceSipfFilename(jjjpar &ion, const std::string &filename)
{
    char *replacement = new char[filename.size() + 1];
    std::memcpy(replacement, filename.c_str(), filename.size() + 1);

    delete [] ion.sipffilename;
    ion.sipffilename = replacement;
}

std::string readSipfValue(const std::string &filename,
                          const std::string &key,
                          int atom)
{
    std::ifstream input(filename.c_str());
    if (!input)
        throw std::runtime_error(
            "CFPh: cannot open SIPF '" + filename + "'");

    std::string line;
    while (std::getline(input, line))
    {
        line = trim(line);
        if (line.empty() || line[0] == '#')
            continue;

        const std::string::size_type equal = line.find('=');
        if (equal == std::string::npos)
            continue;

        if (trim(line.substr(0, equal)) == key)
        {
            std::string value = trim(line.substr(equal + 1));
const std::string::size_type comment = value.find('#');
if (comment != std::string::npos)
    value = trim(value.substr(0, comment));
            if (!value.empty())
                return value;
        }
    }

    std::ostringstream message;
    message << "CFPh: missing " << key << " in SIPF '"
            << filename << "' for atom " << atom;
    throw std::runtime_error(message.str());
}

std::string elementSymbolFromIonType(const std::string &ionType)
{
    // Reproduce the cleanup performed by Perl store_phonon_file().
    std::string element = ionType;
    element.erase(
        std::remove(element.begin(), element.end(), '_'),
        element.end());

    element = std::regex_replace(
        element, std::regex("[0-9]+[A-Z]+"), "");
    element = std::regex_replace(
        element, std::regex("[0-9]+"), "");
    element = std::regex_replace(
        element, std::regex("['\"()*?+\\-~^,.%\\\\>=/|\\[\\]{}$]"), "");

    for (std::string::size_type i = 0; i < element.size(); ++i)
        element[i] = static_cast<char>(
            std::tolower(static_cast<unsigned char>(element[i])));

    if (!element.empty())
        element[0] = static_cast<char>(
            std::toupper(static_cast<unsigned char>(element[0])));

    return element;
}

double elementMass(const std::string &symbol)
{
    // Atomic masses copied from McPhase 6.1 bin/elements.pl.
    static const std::map<std::string, double> masses = {
        {"E", 0.001},
        {"H", 1.007}, {"He", 4.002},
        {"Li", 6.941}, {"Be", 9.012}, {"B", 10.811},
        {"C", 12.011}, {"N", 14.007}, {"O", 15.999},
        {"F", 18.998}, {"Ne", 20.18}, {"Na", 22.99},
        {"Mg", 24.305}, {"Al", 26.982}, {"Si", 28.086},
        {"P", 30.974}, {"S", 32.065}, {"Cl", 35.453},
        {"Ar", 39.948}, {"K", 39.098}, {"Ca", 40.078},
        {"Sc", 44.956}, {"Ti", 47.867}, {"V", 50.942},
        {"Cr", 51.996}, {"Mn", 54.938}, {"Fe", 55.845},
        {"Co", 58.933}, {"Ni", 58.693}, {"Cu", 63.546},
        {"Zn", 65.38}, {"Ga", 69.723}, {"Ge", 72.64},
        {"As", 74.922}, {"Se", 78.96}, {"Br", 79.904},
        {"Kr", 83.798}, {"Rb", 85.468}, {"Sr", 87.62},
        {"Y", 88.906}, {"Zr", 91.224}, {"Nb", 92.906},
        {"Mo", 95.96}, {"Tc", 98.0}, {"Ru", 101.07},
        {"Rh", 102.906}, {"Pd", 106.42}, {"Ag", 107.868},
        {"Cd", 112.411}, {"In", 114.818}, {"Sn", 118.71},
        {"Sb", 121.76}, {"Te", 127.6}, {"I", 126.904},
        {"Xe", 131.293}, {"Cs", 132.905}, {"Ba", 137.327},
        {"La", 138.905}, {"Ce", 140.116}, {"Pr", 140.908},
        {"Nd", 144.242}, {"Pm", 145.0}, {"Sm", 150.36},
        {"Eu", 151.964}, {"Gd", 157.25}, {"Tb", 158.925},
        {"Dy", 162.5}, {"Ho", 164.93}, {"Er", 167.259},
        {"Tm", 168.934}, {"Yb", 173.054}, {"Lu", 174.967},
        {"Hf", 178.49}, {"Ta", 180.948}, {"W", 183.84},
        {"Re", 186.207}, {"Os", 190.23}, {"Ir", 192.217},
        {"Pt", 195.084}, {"Au", 196.967}, {"Hg", 200.59},
        {"Tl", 204.383}, {"Pb", 207.2}, {"Bi", 208.98},
        {"Po", 210.0}, {"At", 210.0}, {"Rn", 222.0},
        {"Fr", 223.0}, {"Ra", 226.0}, {"Ac", 227.0},
        {"Th", 232.038}, {"Pa", 231.036}, {"U", 238.029},
        {"Np", 237.0}, {"Pu", 244.0}, {"Am", 243.0},
        {"Cm", 247.0}, {"Bk", 247.0}, {"Cf", 251.0},
        {"Es", 271.0}, {"Fm", 257.0}, {"Md", 258.0},
        {"No", 259.0}, {"Lr", 262.0}, {"Rf", 261.0},
        {"Eb", 262.0}, {"Sg", 266.0}, {"Bh", 264.0},
        {"Hs", 267.0}, {"Mt", 268.0}, {"Rg", 272.0},
        {"Cn", 285.0}, {"Nh", 284.0}, {"Fl", 289.0},
        {"Mc", 288.0}, {"Lv", 292.0}, {"Ts", 295.0},
        {"Og", 294.0}
    };

    const std::map<std::string, double>::const_iterator it =
        masses.find(symbol);

    if (it == masses.end())
        throw std::runtime_error(
            "CFPh: no McPhase atomic mass available for element '" +
            symbol + "'");

    return it->second;
}

void writePhononSipf(const std::string &filename, int atom)
{
    const std::string ionType =
        readSipfValue(filename, "IONTYPE", atom);
    const std::string charge =
        readSipfValue(filename, "CHARGE", atom);
    const std::string magnetic =
        readSipfValue(filename, "MAGNETIC", atom);
    const std::string scatteringReal =
        readSipfValue(filename, "SCATTERINGLENGTHREAL", atom);
    const std::string scatteringImag =
        readSipfValue(filename, "SCATTERINGLENGTHIMAG", atom);

    const std::string element = elementSymbolFromIonType(ionType);
    if (element.empty())
        throw std::runtime_error(
            "CFPh: cannot determine element from IONTYPE '" +
            ionType + "' in SIPF '" + filename + "'");

    const double mass = elementMass(element);
std::cout << "Recreating " << filename
          << " and making it a sipf file with phonon module with mass "
          << element << " " << mass << std::endl;
    std::ofstream output(filename.c_str());
    if (!output)
        throw std::runtime_error(
            "CFPh: cannot write phonon SIPF '" + filename + "'");

    output << "#!MODULE=phonon\n";
    output << "IONTYPE=" << ionType << "\n";
    output << "CHARGE=" << charge << "\n";
    output << "MAGNETIC=" << magnetic << "\n\n";

    output << "MODPAR1=" << mass
           << "  #mass in(m0)\n";
    output << "MODPAR2=0   # Kxx\n";
    output << "MODPAR3=0   # Kyy\n";
    output << "MODPAR4=0   # Kzz\n";
    output << "MODPAR5=0   # Kxy  in (meV)\n";
    output << "MODPAR6=0   # Kxz\n";
    output << "MODPAR7=0   # Kyz\n";
    output << "MODPAR8=0.4 # umax maximum displacement [a0]\n";
    output << "MODPAR9=0   # umax restriction\n";

    output << "#-------------------------------------------------------\n";
    output << "# Debye-Waller Factor\n";
    output << "#-------------------------------------------------------\n";
    output << "DWF=0\n\n";

    output << "#-------------------------------------------------------\n";
    output << "# Neutron Scattering Length (10^-12 cm)\n";
    output << "#-------------------------------------------------------\n";
    output << "SCATTERINGLENGTHREAL=" << scatteringReal << "\n";
    output << "SCATTERINGLENGTHIMAG=" << scatteringImag << "\n";

    if (!output)
        throw std::runtime_error(
            "CFPh: error writing phonon SIPF '" + filename + "'");
}
}

CfphConvention detectCfphConvention(const par &parameters,
                                    int originalAtomCount)
{
    bool foundSo1ion = false;
    bool foundIntermediate = false;

    if (originalAtomCount < 0 || originalAtomCount > parameters.cs.nofatoms)
        throw std::runtime_error("CFPh: invalid original atom count");

    for (int atom = 1; atom <= originalAtomCount; ++atom)
    {
        const jjjpar *ion = parameters.jjj[atom];
        if (ion == NULL || ion->magnetic == 0)
            continue;

        if (ion->sipffilename == NULL)
        {
            std::ostringstream message;
            message << "CFPh: missing SIPF filename for magnetic atom " << atom;
            throw std::runtime_error(message.str());
        }

        const std::string module = readSipfModule(ion->sipffilename, atom);
        if (module == "so1ion")
            foundSo1ion = true;
        else if (module == "ic1ion" || module == "icf1ion")
            foundIntermediate = true;
        else
        {
            std::ostringstream message;
            message << "CFPh: unsupported magnetic module '" << module
                    << "' in SIPF '" << ion->sipffilename << "' for atom " << atom
                    << "; supported modules are so1ion, ic1ion and icf1ion";
            throw std::runtime_error(message.str());
        }
    }

    if (foundSo1ion && foundIntermediate)
        throw std::runtime_error(
            "CFPh: mixing so1ion and ic1ion/icf1ion modules is not possible");

    return foundSo1ion ? CfphConvention::Blm : CfphConvention::Llm;
}

CfphSiteMap createCfphSites(par &parameters)
{
    CfphSiteMap result;
    result.originalAtomCount = parameters.cs.nofatoms;
    result.totalAtomCount = result.originalAtomCount;
    result.hasMagneticAtoms = false;
    result.convention = detectCfphConvention(parameters, result.originalAtomCount);

    if (result.originalAtomCount < 0)
        throw std::runtime_error("CFPh: invalid original atom count");

    std::set<std::string> usedFilenames;
    for (int atom = 1; atom <= result.originalAtomCount; ++atom)
    {
        if (parameters.jjj[atom] == NULL ||
            parameters.jjj[atom]->sipffilename == NULL)
        {
            std::ostringstream message;
            message << "CFPh: missing SIPF filename for atom " << atom;
            throw std::runtime_error(message.str());
        }
        usedFilenames.insert(parameters.jjj[atom]->sipffilename);
    }

    int nextCloneAtom = result.originalAtomCount;
    for (int atom = 1; atom <= result.originalAtomCount; ++atom)
    {
        if (parameters.jjj[atom]->magnetic != 0)
        {
            ++nextCloneAtom;
            const std::string filename = cfphSipfFilename(nextCloneAtom);
            if (!usedFilenames.insert(filename).second)
                throw std::runtime_error(
                    "CFPh: generated SIPF filename already in use: " + filename);
        }
    }

    for (int atom = 1; atom <= result.originalAtomCount; ++atom)
    {
        jjjpar *originalIon = parameters.jjj[atom];
        if (originalIon->magnetic == 0)
            continue;

        const std::string module = readSipfModule(originalIon->sipffilename, atom);
        const double originalCharge = originalIon->charge;
        const int cloneAtom = parameters.newatom(originalIon);

        jjjpar &cloneIon = *parameters.jjj[cloneAtom];
        cloneIon.charge = 0.0;
        parameters.totalcharge -= originalCharge;

        const std::string filename = cfphSipfFilename(cloneAtom);
        replaceSipfFilename(cloneIon, filename);
        parameters.cs.sipffilenames[cloneAtom] = cloneIon.sipffilename;

        result.sites.push_back(CfphSite{atom, cloneAtom, module});
        result.hasMagneticAtoms = true;
    }

    result.totalAtomCount = parameters.cs.nofatoms;
    return result;
}
void replaceOriginalMagneticSipfsWithPhonon(
    const par &parameters,
    const CfphSiteMap &siteMap)
{
    for (std::size_t i = 0; i < siteMap.sites.size(); ++i)
    {
        const int atom = siteMap.sites[i].originalAtom;
        const jjjpar *ion = parameters.jjj[atom];

        if (ion == NULL || ion->sipffilename == NULL)
        {
            std::ostringstream message;
            message << "CFPh: missing original SIPF filename for atom "
                    << atom;
            throw std::runtime_error(message.str());
        }

        writePhononSipf(ion->sipffilename, atom);
    }
}
}
