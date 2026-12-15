
#ifndef MAKENN_OPTIONS_HPP
#define MAKENN_OPTIONS_HPP

#include <string>
#include <vector>

namespace makenn
{

enum class Geometry
{
    Sphere,
    Cylinder
};

struct InteractionOptions
{
    // RKKY parameters
    std::vector<std::string> rkky;
    std::vector<std::string> rkky3d;
    std::vector<std::string> rkkz;
    std::vector<std::string> rkkz3d;
    std::vector<std::string> rkkynest;

    // Kaneyoshi parameters
    std::vector<std::string> kaneyoshi;
    std::vector<std::string> kaneyoshi3d;

    // Optional filenames
    std::string bvk;
    std::string cfph;
    std::string e;
    std::string f;
    std::string jp;
    std::string dm;

    bool bvkEnabled = false;
    bool cfphEnabled = false;
    bool eEnabled = false;
    bool fEnabled = false;
    bool jpEnabled = false;
    bool dmEnabled = false;

    // Boolean options
    bool distances = false;  // -d
    bool verbose = false;    // -v
    bool npc = false;        // -npc
    bool nm = false;         // -nm
    bool cfphr = false;      // -r
    bool quadrupolar = false;// -q
    bool rfunc = false;      // -rfunc

    // Derivatives
    bool djdx = false;
    bool djdy = false;
    bool djdz = false;

    bool djdeps1 = false;
    bool djdeps2 = false;
    bool djdeps3 = false;
    bool djdeps4 = false;
    bool djdeps5 = false;
    bool djdeps6 = false;
};

struct Options
{
    Geometry geometry = Geometry::Sphere;

    double cylinderDiameter = 0.0;
    double cylinderLength = 0.0;

    // Preserve the original expression for diagnostics
    // and future numerical-expression evaluation.
    std::string rmaxExpression;

    double rmax = 0.0;

    InteractionOptions interaction;

    std::string outputExtension = ".j";
};

class CommandLine
{
public:
    static Options parse(int argc, char **argv);
    static void printUsage(const char *program);

    static double evaluateExpression(
        const std::string &expression);

private:
    static void validate(Options &options);
};

} // namespace makenn

#endif

