#ifndef MAKENN_CFPH_SITES_HPP
#define MAKENN_CFPH_SITES_HPP

#include <string>
#include <vector>

#include "par.hpp"

namespace makenn
{

enum class CfphConvention
{
    Llm, // ic1ion / icf1ion
    Blm  // so1ion
};

struct CfphSite
{
    int originalAtom;
    int magneticAtom;
    std::string module;
};

struct CfphSiteMap
{
    int originalAtomCount;
    int totalAtomCount;
    CfphConvention convention;
    bool hasMagneticAtoms;
    std::vector<CfphSite> sites;
};

// Read MODULE= from the original magnetic-ion SIPFs, validate the modules,
// and determine the common CFPh coefficient convention.
CfphConvention detectCfphConvention(const par &parameters,
                                    int originalAtomCount);

// Append one unshifted magnetic clone for each magnetic atom in the
// original structure. The clone has zero charge and a unique generated
// SIPF filename under results/. The original atoms retain their indices.
CfphSiteMap createCfphSites(par &parameters);



// Replace the original magnetic-ion SIPFs with phonon SIPFs.
// The generated magnetic clone SIPFs are not modified.
void replaceOriginalMagneticSipfsWithPhonon(
    const par &parameters,
    const CfphSiteMap &siteMap);
}
#endif
