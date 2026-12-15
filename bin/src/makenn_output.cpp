#include "makenn_output.hpp"
#include <stdexcept>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <cmath>

#include "martin.h"
#include "cryststruct.hpp"

namespace makenn
{

namespace
{

void getConventionalCartesianVectors(
    cryststruct &cs,
    Vector &a,
    Vector &b,
    Vector &c)
{
    Vector dabc(1, 3);

    dabc = 0.0;
    dabc(1) = 1.0;
    dadbdc2ijk(a, dabc, cs.abc);

    dabc = 0.0;
    dabc(2) = 1.0;
    dadbdc2ijk(b, dabc, cs.abc);

    dabc = 0.0;
    dabc(3) = 1.0;
    dadbdc2ijk(c, dabc, cs.abc);
}

bool isOrthogonal(cryststruct &cs)
{
    const double tolerance = 1e-8;

    return std::fabs(cs.alpha() - 90.0) < tolerance &&
           std::fabs(cs.beta()  - 90.0) < tolerance &&
           std::fabs(cs.gamma() - 90.0) < tolerance;
}

}

void writePointChargeFiles(
    par &parameters,
    const NeighbourGenerator &generator,
    const std::string &outputDirectory)
{
    cryststruct &cs = parameters.cs;

    if (cs.nofatoms <= 0) {
        throw std::runtime_error(
            "Cannot write point-charge files: no atoms");
    }

    Vector a(1, 3), b(1, 3), c(1, 3);
    getConventionalCartesianVectors(cs, a, b, c);

    const bool orthogonal = isOrthogonal(cs);

    for (int centralAtom = 1;
         centralAtom <= cs.nofatoms;
         ++centralAtom)
    {
        std::ostringstream filename;
        filename << outputDirectory
                 << "/makenn.a"
                 << centralAtom
                 << ".pc";

        std::ofstream out(filename.str().c_str());

        if (!out) {
            throw std::runtime_error(
                "Cannot open output file: " + filename.str() +
                " (does the results directory exist?)");
        }

        double x, y, z;
        generator.normalizedPosition(centralAtom, x, y, z);

        const char *sipf = cs.sipffilenames[centralAtom];

        if (sipf == NULL) {
            throw std::runtime_error(
                "Missing SIPF filename for atom " +
                std::to_string(centralAtom));
        }

        out << std::fixed << std::setprecision(6);

        out << "#-------------------------------------------------------------------------------------\n";

        out << "#!  table with neighbors and charges for atom n="
            << centralAtom
            << " at da=" << x
            << " db=" << y
            << " dc=" << z
            << " sipffilename=" << sipf << '\n';

        out << "# output of program makenn:, Reference: "
            << "M. Rotter et al. PRB 68 (2003) 144418\n";

        out << "# lattice [A]:\n";

        out << "#! ax= " << std::showpos << std::setw(10)
            << a(1)
            << "  ay=" << std::setw(10) << a(2)
            << " az=" << std::setw(10) << a(3) << '\n';

        out << "#! bx= " << std::setw(10) << b(1)
            << "  by=" << std::setw(10) << b(2)
            << " bz=" << std::setw(10) << b(3) << '\n';

        out << "#! cx= " << std::setw(10) << c(1)
            << "  cy=" << std::setw(10) << c(2)
            << " cz=" << std::setw(10) << c(3) << '\n';

        out << "#------------------------------------------------------------------------------------\n";

        if (!orthogonal) {
            out << "#orthonormal coordinate system xyz is defined "
                << "with respect to abc as y||b, z||(a x b) "
                << "and x perpendicular to z and y\n";

            out << "#charge[|e|]  dx[A]   dy[A]   dz[A]"
                << "        da[a]    db[b]    dc[c]"
                << "   distance[A] atomnr\n";
        } else {
            out << "#1            2         3         4"
                << "              5          6          7"
                << "         8             9\n";

            out << "#charge[|e|]  da[A]     db[A]     dc[A]"
                << "          da[a]      db[b]      dc[c]"
                << "     distance[A]   atomnr\n";
        }

        const std::vector<Neighbour> &list =
            generator.neighbours(centralAtom);

        for (std::size_t i = 0; i < list.size(); ++i) {
            const Neighbour &n = list[i];

            if (n.atom < 1 || n.atom > cs.nofatoms) {
                throw std::runtime_error(
                    "Invalid neighbour atom index while writing " +
                    filename.str());
            }

            if (parameters.jjj[n.atom] == NULL) {
                throw std::runtime_error(
                    "Missing jjjpar data for neighbour atom " +
                    std::to_string(n.atom));
            }

            const double charge =
                parameters.jjj[n.atom]->charge;

            out << std::showpos
                << std::setw(8) << std::setprecision(4)
                << charge
                << "   "
                << std::fixed << std::setprecision(6)
                << std::setw(10) << n.dx << " "
                << std::setw(10) << n.dy << " "
                << std::setw(10) << n.dz
                << "     "
                << std::setw(10) << n.da << " "
                << std::setw(10) << n.db << " "
                << std::setw(10) << n.dc
                << " "
                << std::setw(10) << n.distance
                << "     "
                << std::noshowpos << n.atom
                << '\n';
        }

        if (!out) {
            throw std::runtime_error(
                "Error writing point-charge file: " +
                filename.str());
        }
    }
}

namespace
{

void calculateClassicalDipole(
    double gJ1,
    double gJ2,
    double dx,
    double dy,
    double dz,
    Matrix &J)
{
    const double r2 = dx*dx + dy*dy + dz*dz;

    if (r2 <= 0.0) {
        throw std::runtime_error(
            "Classical dipole interaction: zero distance");
    }

    const double r = std::sqrt(r2);
    const double r5 = r2*r2*r;

    // Classical dipole interaction in meV.
    const double c =
        gJ1 * gJ2 * 0.927405 * 0.927405 / 16.02183;

    J = 0.0;

    J(1,1) = c*(3.0*dx*dx-r2)/r5;
    J(2,2) = c*(3.0*dy*dy-r2)/r5;
    J(3,3) = c*(3.0*dz*dz-r2)/r5;

    J(1,2) = c*3.0*dx*dy/r5;
    J(2,1) = J(1,2);

    J(1,3) = c*3.0*dx*dz/r5;
    J(3,1) = J(1,3);

    J(2,3) = c*3.0*dy*dz/r5;
    J(3,2) = J(2,3);
}

}

enum class ExchangeModel
{
    Dipole,
    Rkky,
    Rkky3d,
    Rkkz,
    Rkkz3d,
    Rkkynest,
    Kaneyoshi,
    Kaneyoshi3d
};

ExchangeModel selectExchangeModel(const InteractionOptions &o)
{
    if (!o.rkky.empty())        return ExchangeModel::Rkky;
    if (!o.rkky3d.empty())      return ExchangeModel::Rkky3d;
    if (!o.rkkz.empty())        return ExchangeModel::Rkkz;
    if (!o.rkkz3d.empty())      return ExchangeModel::Rkkz3d;
    if (!o.rkkynest.empty())    return ExchangeModel::Rkkynest;
    if (!o.kaneyoshi.empty())   return ExchangeModel::Kaneyoshi;
    if (!o.kaneyoshi3d.empty()) return ExchangeModel::Kaneyoshi3d;

    return ExchangeModel::Dipole;
}

std::vector<double> evaluateParameters(
    const std::vector<std::string> &expressions)
{
    std::vector<double> values;
    values.reserve(expressions.size());

    for (std::size_t i = 0; i < expressions.size(); ++i)
    {
        const double value =
            CommandLine::evaluateExpression(expressions[i]);

        if (!std::isfinite(value))
        {
            throw std::runtime_error(
                "Non-finite exchange-model parameter");
        }

        values.push_back(value);
    }

    return values;
}
void reciprocalVector(
    cryststruct &cs,
    double h, double k, double l,
    double &qx, double &qy, double &qz);

void calculateAnalyticExchange(
    ExchangeModel model,
    const std::vector<double> &p,
    const Neighbour &n,
    cryststruct &cs,
    Matrix &J)
{
    const double dx = n.dx;
    const double dy = n.dy;
    const double dz = n.dz;
    const double r = n.distance;

    double value = 0.0;

    switch (model)
    {
        case ExchangeModel::Rkky:
        {
            const double A = p.at(0);
            const double kf = p.at(1);

            if (kf == 0.0 || r == 0.0)
                throw std::runtime_error("Invalid parameters for -rkky");

            value = A * std::cos(2.0 * kf * r) /
                    (8.0 * std::pow(kf, 3) * std::pow(r, 3));
            break;
        }

        case ExchangeModel::Rkky3d:
        {
            const double A = p.at(0);
            const double kx = p.at(1);
            const double ky = p.at(2);
            const double kz = p.at(3);

            const double kfr = std::sqrt(
                kx*kx*dx*dx + ky*ky*dy*dy + kz*kz*dz*dz);

            if (kfr == 0.0)
                throw std::runtime_error("Invalid parameters for -rkky3d");

            value = A * std::cos(2.0 * kfr) /
                    (8.0 * std::pow(kfr, 3));
            break;
        }

        case ExchangeModel::Rkkz:
        {
            const double A = p.at(0);
            const double kf = p.at(1);

            if (kf == 0.0 || r == 0.0)
                throw std::runtime_error("Invalid parameters for -rkkz");

            const double kr = kf * r;

            value = A * (std::sin(2.0 * kr) -
                         2.0 * kr * std::cos(2.0 * kr)) /
                    (16.0 * std::pow(kf, 4) * std::pow(r, 4));
            break;
        }

        case ExchangeModel::Rkkz3d:
        {
            const double A = p.at(0);
            const double kx = p.at(1);
            const double ky = p.at(2);
            const double kz = p.at(3);

            const double kfr = std::sqrt(
                kx*kx*dx*dx + ky*ky*dy*dy + kz*kz*dz*dz);

            if (kfr == 0.0)
                throw std::runtime_error("Invalid parameters for -rkkz3d");

            value = A * (std::sin(2.0 * kfr) -
                         2.0 * kfr * std::cos(2.0 * kfr)) /
                    (16.0 * std::pow(kfr, 4));
            break;
        }

        case ExchangeModel::Rkkynest:
{
    const double A = p.at(0);

    if (r == 0.0)
        throw std::runtime_error(
            "Invalid distance for -rkkynest");

    double sum = 0.0;

    for (std::size_t i = 1; i + 2 < p.size(); i += 3)
    {
        // Parameters are reciprocal-lattice coordinates (h,k,l).
        const double h = p[i];
        const double k = p[i + 1];
        const double l = p[i + 2];

        double qx, qy, qz;

        reciprocalVector(cs, h, k, l, qx, qy, qz);

        const double q =
            std::sqrt(qx*qx + qy*qy + qz*qz);

        if (q == 0.0)
            throw std::runtime_error(
                "Zero Q vector in -rkkynest");

        sum += std::cos(qx*dx + qy*dy + qz*dz) /
               std::pow(q, 3);
    }

    value = A * sum / std::pow(r, 3);
    break;
}

        case ExchangeModel::Kaneyoshi:
        {
            const double A = p.at(0);
            const double D = p.at(1);
            const double alpha = p.at(2);

            if (D == 0.0)
                throw std::runtime_error("D must be nonzero for -kaneyoshi");

            const double t = (r / D) * (r / D);
            value = A * (-t + t*t) * std::exp(-alpha*t);
            break;
        }

        case ExchangeModel::Kaneyoshi3d:
        {
            const double A = p.at(0);
            const double Dx = p.at(1);
            const double Dy = p.at(2);
            const double Dz = p.at(3);
            const double alpha = p.at(4);

            if (Dx == 0.0 || Dy == 0.0 || Dz == 0.0)
                throw std::runtime_error(
                    "Dx, Dy and Dz must be nonzero for -kaneyoshi3d");

            const double t =
                dx*dx/(Dx*Dx) +
                dy*dy/(Dy*Dy) +
                dz*dz/(Dz*Dz);

            value = A * (-t + t*t) * std::exp(-alpha*t);
            break;
        }

        case ExchangeModel::Dipole:
            throw std::runtime_error(
                "Internal error: dipole model passed to analytic exchange");
    }

    if (!std::isfinite(value))
        throw std::runtime_error("Non-finite analytical exchange value");

    J = 0.0;
    J(1,1) = value;
    J(2,2) = value;
    J(3,3) = value;
}
void writeExchangeFile(
    par &parameters,
    const NeighbourGenerator &generator,
    const Options &options,
    const std::string &outputFilename)
{
    const int nofatoms = parameters.cs.nofatoms;
    const int nofcomponents = parameters.cs.nofcomponents;

    if (nofatoms <= 0)
    {
        throw std::runtime_error(
            "Cannot write exchange file: no atoms");
    }

    if (nofcomponents < 3)
    {
        throw std::runtime_error(
            "Exchange interaction output requires at least "
            "three components");
    }

    const InteractionOptions &o = options.interaction;

    // Do not silently substitute dipole interactions for
    // interaction types that have not yet been implemented.
    if (o.bvkEnabled || o.cfphEnabled ||
        o.eEnabled || o.fEnabled ||
        o.jpEnabled || o.dmEnabled ||
        o.quadrupolar || o.rfunc ||
        o.djdx || o.djdy || o.djdz ||
        o.djdeps1 || o.djdeps2 || o.djdeps3 ||
        o.djdeps4 || o.djdeps5 || o.djdeps6)
    {
        throw std::runtime_error(
            "The selected interaction option is not implemented "
            "in this stage of the C++ port");
    }

    const ExchangeModel model = selectExchangeModel(o);

    std::vector<double> modelParameters;

    switch (model)
    {
        case ExchangeModel::Rkky:
            modelParameters = evaluateParameters(o.rkky);
            break;

        case ExchangeModel::Rkky3d:
            modelParameters = evaluateParameters(o.rkky3d);
            break;

        case ExchangeModel::Rkkz:
            modelParameters = evaluateParameters(o.rkkz);
            break;

        case ExchangeModel::Rkkz3d:
            modelParameters = evaluateParameters(o.rkkz3d);
            break;

        case ExchangeModel::Rkkynest:
            modelParameters = evaluateParameters(o.rkkynest);
            break;

        case ExchangeModel::Kaneyoshi:
            modelParameters = evaluateParameters(o.kaneyoshi);
            break;

        case ExchangeModel::Kaneyoshi3d:
            modelParameters = evaluateParameters(o.kaneyoshi3d);
            break;

        case ExchangeModel::Dipole:
            break;
    }

    // Work on a copy: do not modify the original parameters.
    par output(parameters);

    for (int centralAtom = 1;
         centralAtom <= nofatoms;
         ++centralAtom)
    {
        jjjpar &atom = *output.jjj[centralAtom];

        double x, y, z;
        generator.normalizedPosition(centralAtom, x, y, z);

        atom.xyz(1) = x;
        atom.xyz(2) = y;
        atom.xyz(3) = z;

        output.cs.x[centralAtom] = x;
        output.cs.y[centralAtom] = y;
        output.cs.z[centralAtom] = z;

        // Remove the original interaction list.
        while (atom.paranz > 0)
        {
            int last = atom.paranz;
            atom.delpar(last);
        }

        // Scalar exchange models use diagonal exchange.
        // Classical dipole exchange is a full tensor.
        atom.diagonalexchange =
            (model == ExchangeModel::Dipole) ? 0 : 1;

        const double gJ1 =
            (atom.gJ == 0.0) ? 1.0 : atom.gJ;

        const std::vector<Neighbour> &list =
            generator.neighbours(centralAtom);

        for (std::size_t i = 0; i < list.size(); ++i)
        {
            const Neighbour &n = list[i];

            if (n.atom < 1 || n.atom > nofatoms)
            {
                throw std::runtime_error(
                    "Invalid neighbour atom index");
            }

            jjjpar &neighbourAtom = *output.jjj[n.atom];

            const double gJ2 =
                (neighbourAtom.gJ == 0.0)
                ? 1.0
                : neighbourAtom.gJ;

            Vector dabc(1,3);
            Vector drijk(1,3);

            dabc(1) = n.da;
            dabc(2) = n.db;
            dabc(3) = n.dc;

            drijk(1) = n.dx;
            drijk(2) = n.dy;
            drijk(3) = n.dz;

            int neighbourAtomIndex = n.atom;
const int index = atom.addpar(dabc, drijk, neighbourAtomIndex);

            if (model == ExchangeModel::Dipole)
{
    calculateClassicalDipole(
        gJ1, gJ2,
        n.dx, n.dy, n.dz,
        atom.jij[index]);
}
else
{
   calculateAnalyticExchange(
    model,
    modelParameters,
    n,
    parameters.cs,
    atom.jij[index]);
}
        }
    }

    // Keep the existing McPhase output serialization.
    output.save(outputFilename.c_str(), 1);
}



void requireNonZero(double value, const std::string &name)
{
    if (value == 0.0)
    {
        throw std::runtime_error(
            "Zero " + name +
            " would make the exchange interaction undefined");
    }
}
void reciprocalVector(
    cryststruct &cs,
    double h, double k, double l,
    double &qx, double &qy, double &qz)
{
    const double pi = 3.14159265358979323846;
    const double deg = pi / 180.0;

    const double a = cs.a();
    const double b = cs.b();
    const double c = cs.c();

    const double alpha = cs.alpha() * deg;
    const double beta  = cs.beta()  * deg;
    const double gamma = cs.gamma() * deg;

    const double ca = std::cos(alpha);
    const double cb = std::cos(beta);
    const double cg = std::cos(gamma);
    const double sg = std::sin(gamma);

    if (std::fabs(sg) < 1e-14)
        throw std::runtime_error(
            "Invalid lattice geometry for reciprocal vectors");

    // Direct lattice vectors in Cartesian coordinates.

// Direct lattice vectors in McPhase's Euclidean ijk system.
// j || b, k || (a x b).

const double ax = a * sg;
const double ay = a * cg;
const double az = 0.0;

const double bx = 0.0;
const double by = b;
const double bz = 0.0;

const double cx = c * (cb - ca * cg) / sg;
const double cy = c * ca;

const double cz2 = c*c - cx*cx - cy*cy;

if (cz2 <= 0.0)
    throw std::runtime_error(
        "Invalid lattice geometry for reciprocal vectors");

const double cz = std::sqrt(cz2);

// b cross c
const double bcx = by * cz - bz * cy;
const double bcy = bz * cx - bx * cz;
const double bcz = bx * cy - by * cx;

// c cross a
const double cax = cy * az - cz * ay;
const double cay = cz * ax - cx * az;
const double caz = cx * ay - cy * ax;

// a cross b
const double abx = ay * bz - az * by;
const double aby = az * bx - ax * bz;
const double abz = ax * by - ay * bx;

const double volume = ax * bcx + ay * bcy + az * bcz;

qx = 2.0*pi*(h*bcx + k*cax + l*abx)/volume;
qy = 2.0*pi*(h*bcy + k*cay + l*aby)/volume;
qz = 2.0*pi*(h*bcz + k*caz + l*abz)/volume;
}


}
