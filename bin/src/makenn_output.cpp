#include "makenn_output.hpp"
#include <stdexcept>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <cmath>
#include <memory>


#include "martin.h"
#include "cryststruct.hpp"
#include "makenn_pointc.hpp"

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


namespace
{
void calculateQuadrupolarInteraction(
    double r2,
    double alpha,
    double dx,
    double dy,
    double dz,
    Matrix &J)
{
    const double pi = std::acos(-1.0);
    const double bohrA = 0.529177210903;
    const double coulombMeVA = 14399.6454784255;

    const double R2 = dx*dx + dy*dy + dz*dz;
    if (R2 <= 0.0)
        throw std::runtime_error(
            "Quadrupolar interaction: zero-distance neighbour");

    const double R = std::sqrt(R2);
    const double n[3] = {dx/R, dy/R, dz/R};

    const double c20 = 0.25 * std::sqrt(5.0/pi);
    const double c21 = 0.50 * std::sqrt(15.0/pi);
    const double c22 = 0.25 * std::sqrt(15.0/pi);

    const double pAbs[5] = {
        c22, c21, c20, c21, c22
    };

    double T[5][3][3] = {};

    T[0][0][1] = T[0][1][0] = c22;
    T[1][1][2] = T[1][2][1] = c21/2.0;

    T[2][0][0] = -c20;
    T[2][1][1] = -c20;
    T[2][2][2] =  2.0*c20;

    T[3][0][2] = T[3][2][0] = c21/2.0;

    T[4][0][0] =  c22;
    T[4][1][1] = -c22;

    const double r2A2 = r2 * bohrA * bohrA;

    const double prefactor =
        coulombMeVA * std::fabs(alpha) * std::fabs(alpha)
        * r2A2 * r2A2 / (R*R*R*R*R)
        * (8.0*pi*pi/75.0);

    J = 0.0;

    for (int m = 0; m < 5; ++m)
    {
        for (int mp = 0; mp < 5; ++mp)
        {
            double contract = 0.0;
            double v = 0.0;
            double vp = 0.0;

            for (int a = 0; a < 3; ++a)
            {
                for (int b = 0; b < 3; ++b)
                {
                    for (int c = 0; c < 3; ++c)
                    {
                        const double tp = T[mp][a][b];
                        if (tp == 0.0)
                            continue;

                        contract += 2.0 * tp * T[m][a][b];
                        contract -= 20.0 * tp * T[m][a][c]
                                  * n[b] * n[c];
                    }
                }
            }

            for (int a = 0; a < 3; ++a)
            {
                for (int b = 0; b < 3; ++b)
                {
                    vp += n[a] * T[mp][a][b] * n[b];
                    v  += n[a] * T[m][a][b] * n[b];
                }
            }

            contract += 35.0 * vp * v;

            // Perl places the 5x5 matrix in components 4 through 8.
            J(m+4, mp+4) =
                prefactor * pAbs[m] * pAbs[mp] * contract;
        }
    }
}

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

static std::string analyticInteractionMetadata(
    ExchangeModel model,
    const std::vector<double> &pars)
{
    std::ostringstream metadata;
    metadata << std::setprecision(17);

    switch (model)
    {
    case ExchangeModel::Dipole:
        metadata << "# interaction=dipole\n"
                 << "# formula:classical_dipole_dipole\n";
        break;

    case ExchangeModel::Rkky:
        metadata << "# interaction=rkky\n"
                 << "# formula:J(R)=A*cos(2*kf*R)/(2*kf*R)^3\n"
                 << "#! A=" << pars.at(0) << " A_unit=meV\n"
                 << "#! kf=" << pars.at(1) << " kf_unit=1/A\n";
        break;

    case ExchangeModel::Rkky3d:
        metadata << "# interaction=rkky3d\n"
                 << "# formula:J(R)=A*cos(2*u)/(2*u)^3,"
                    " u=sqrt(kx^2*dx^2+ky^2*dy^2+kz^2*dz^2)\n"
                 << "#! A=" << pars.at(0) << " A_unit=meV\n"
                 << "#! kx=" << pars.at(1) << " kx_unit=1/A\n"
                 << "#! ky=" << pars.at(2) << " ky_unit=1/A\n"
                 << "#! kz=" << pars.at(3) << " kz_unit=1/A\n";
        break;

    case ExchangeModel::Rkkz:
        metadata << "# interaction=rkkz\n"
                 << "# formula:J(R)=A*[sin(2*u)-2*u*cos(2*u)]/(2*u)^4,"
                    " u=kf*R\n"
                 << "#! A=" << pars.at(0) << " A_unit=meV\n"
                 << "#! kf=" << pars.at(1) << " kf_unit=1/A\n";
        break;

    case ExchangeModel::Rkkz3d:
        metadata << "# interaction=rkkz3d\n"
                 << "# formula:J(R)=A*[sin(2*u)-2*u*cos(2*u)]/(2*u)^4,"
                    " u=sqrt(kx^2*dx^2+ky^2*dy^2+kz^2*dz^2)\n"
                 << "#! A=" << pars.at(0) << " A_unit=meV\n"
                 << "#! kx=" << pars.at(1) << " kx_unit=1/A\n"
                 << "#! ky=" << pars.at(2) << " ky_unit=1/A\n"
                 << "#! kz=" << pars.at(3) << " kz_unit=1/A\n";
        break;

    case ExchangeModel::Rkkynest:
        metadata << "# interaction=rkkynest\n"
                 << "# formula:J(R)=A/R^3*sum_n[cos(Q_n.R)/|Q_n|^3]\n"
                 << "#! A=" << pars.at(0) << " A_unit=meV\n";
        for (std::size_t i = 1; i + 2 < pars.size(); i += 3)
        {
            const std::size_t n = (i - 1) / 3 + 1;
            metadata << "#! q" << n << "_h=" << pars.at(i) << '\n'
                     << "#! q" << n << "_k=" << pars.at(i + 1) << '\n'
                     << "#! q" << n << "_l=" << pars.at(i + 2) << '\n';
        }
        break;

    case ExchangeModel::Kaneyoshi:
        metadata << "# interaction=kaneyoshi\n"
                 << "# formula:J(R)=A[-(R/D)^2+(R/D)^4]*exp[-alpha*(R/D)^2]\n"
                 << "#! A=" << pars.at(0) << " A_unit=meV\n"
                 << "#! D=" << pars.at(1) << " D_unit=A\n"
                 << "#! alpha=" << pars.at(2) << '\n';
        break;

    case ExchangeModel::Kaneyoshi3d:
        metadata << "# interaction=kaneyoshi3d\n"
                 << "# formula:J=A*(-t+t^2)*exp(-alpha*t),"
                    " t=dx^2/Dx^2+dy^2/Dy^2+dz^2/Dz^2\n"
                 << "#! A=" << pars.at(0) << " A_unit=meV\n"
                 << "#! Dx=" << pars.at(1) << " Dx_unit=A\n"
                 << "#! Dy=" << pars.at(2) << " Dy_unit=A\n"
                 << "#! Dz=" << pars.at(3) << " Dz_unit=A\n"
                 << "#! alpha=" << pars.at(4) << '\n';
        break;
    }

    return metadata.str();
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

void writeRadialFunctionFile(
    const NeighbourGenerator &generator,
    int nofatoms,
    ExchangeModel model,
    const std::vector<double> &pars,
    cryststruct &cs,
    double rmax)
{
    const bool threeDimensional =
        model == ExchangeModel::Rkky3d ||
        model == ExchangeModel::Rkkz3d ||
        model == ExchangeModel::Kaneyoshi3d;

    std::ofstream out("results/makenn.func.r");
    if (!out)
        throw std::runtime_error(
            "Cannot create results/makenn.func.r");

    out << "# Interaction function generated by makenn\n";
    out << "# Parameters:";
    for (std::size_t i = 0; i < pars.size(); ++i)
        out << " " << pars[i];
    out << "\n";

    out << std::setprecision(10);

    if (threeDimensional)
        out << "#rx[A] ry[A] rz[A] J(meV) interaction-present\n";
    else
        out << "#r[A] J(meV) interaction-present\n";

    // Generate the interaction function on a 0.1 A grid.
    if (threeDimensional)
    {
        for (double x = 0.1; x < rmax; x += 0.1)
        for (double y = 0.1; y < rmax; y += 0.1)
        for (double z = 0.1; z < rmax; z += 0.1)
        {
            Neighbour n = {};
            n.dx = x;
            n.dy = y;
            n.dz = z;
            n.distance = std::sqrt(x*x + y*y + z*z);

            Matrix J(1, 3, 1, 3);
            calculateAnalyticExchange(model, pars, n, cs, J);

            out << x << " " << y << " " << z
                << " " << J(1,1) << " 0.1\n";
        }
    }
    else
    {
        for (double r = 0.1; r < rmax; r += 0.1)
        {
            Neighbour n = {};
            n.dx = r;
            n.distance = r;

            Matrix J(1, 3, 1, 3);
            calculateAnalyticExchange(model, pars, n, cs, J);

            out << r << " " << J(1,1) << " 0.1\n";
        }
    }

    // Append the actual neighbour positions and interactions.
    for (int atom = 1; atom <= nofatoms; ++atom)
    {
        const std::vector<Neighbour> &list =
            generator.neighbours(atom);

        for (std::size_t i = 0; i < list.size(); ++i)
        {
            const Neighbour &n = list[i];

            Matrix J(1, 3, 1, 3);
            calculateAnalyticExchange(model, pars, n, cs, J);

            if (threeDimensional)
                out << n.dx << " " << n.dy << " " << n.dz;
            else
                out << n.distance;

            out << " " << J(1,1) << " 1\n";
        }
    }

    if (!out)
        throw std::runtime_error(
            "Error writing results/makenn.func.r");
}

enum class TableKind { E, F, Jp, Dm };
struct TableRow { double x,y,z,v1,v2,v3; };

std::vector<TableRow> readTable(const std::string &filename, TableKind kind)
{
    if (filename.empty())
        throw std::runtime_error("A table filename is required (template generation without a filename is not implemented yet)");
    std::ifstream in(filename.c_str());
    if (!in) throw std::runtime_error("Cannot open interaction table: " + filename);
    const int nc = (kind == TableKind::E || kind == TableKind::Jp) ? 2 :
                   (kind == TableKind::F ? 4 : 6);
    std::vector<TableRow> rows;
    std::string line;
    std::size_t lineno=0;
    while (std::getline(in,line)) {
        ++lineno;
        std::size_t p=line.find('#');
        if (p!=std::string::npos) line.erase(p);
        std::istringstream is(line);
        is >> std::ws;
        if (is.eof()) continue;
        double v[6]={0,0,0,0,0,0};
        bool ok=true;
        for (int i=0;i<nc;++i) if (!(is>>v[i])) { ok=false; break; }
        // Ignore textual headers and legacy metadata lines.
        if (!ok) continue;
        // Perl makenn tables deliberately carry descriptive trailing fields
        // (atom_i, atom_j and sometimes |Rij|).  The interaction reader uses
        // only the leading numeric columns, so retain that compatibility.
        for (int i=0;i<nc;++i)
            if (!std::isfinite(v[i]))
                throw std::runtime_error("Non-finite table value in "+filename);
        TableRow r;
        if (kind==TableKind::E || kind==TableKind::Jp) {
            r.x=v[0]; r.y=r.z=0; r.v1=v[1]; r.v2=r.v3=0;
        } else if (kind==TableKind::F) {
            r.x=v[0]; r.y=v[1]; r.z=v[2]; r.v1=v[3]; r.v2=r.v3=0;
        } else {
            r.x=v[0]; r.y=v[1]; r.z=v[2]; r.v1=v[3]; r.v2=v[4]; r.v3=v[5];
        }
        rows.push_back(r);
    }
    if (rows.empty()) throw std::runtime_error("No numeric interaction rows in "+filename);
    return rows;
}

bool makeTableTensor(TableKind kind, const std::vector<TableRow>& rows,
                     const Neighbour &n, Matrix &J)
{
    const double tol=1.0e-5;
    const TableRow *match=NULL;
    for (std::size_t i=0;i<rows.size();++i) {
        bool hit;
        if (kind==TableKind::E || kind==TableKind::Jp)
            hit=std::fabs(rows[i].x-n.distance)<tol;
        else
            // The -f and -dm table coordinates are conventional abc
            // displacements, not Cartesian ijk components.
            hit=std::fabs(rows[i].x-n.da)<tol &&
                std::fabs(rows[i].y-n.db)<tol &&
                std::fabs(rows[i].z-n.dc)<tol;
        if (hit) { match=&rows[i]; break; }
    }
    if (!match) return false;
    J=0.0;
    if (kind==TableKind::E || kind==TableKind::F) {
        if (match->v1==0.0) return false;
        J(1,1)=J(2,2)=J(3,3)=match->v1;
        return true;
    }
    if (kind==TableKind::Jp) {
        if (match->v1==0.0) return false;
        if (n.distance<=0.0) throw std::runtime_error("-jp: zero-distance neighbour");
        const double u[3]={n.dx/n.distance,n.dy/n.distance,n.dz/n.distance};
        for (int a=1;a<=3;++a)
            for (int b=1;b<=3;++b)
                J(a,b)=match->v1*u[a-1]*u[b-1];
        return true;
    }
    if (match->v1==0.0 && match->v2==0.0 && match->v3==0.0) return false;
    // Perl convention: D=(Jx,Jy,Jz), antisymmetric tensor.
    J(1,2)= match->v3; J(1,3)=-match->v2;
    J(2,1)=-match->v3; J(2,3)= match->v1;
    J(3,1)= match->v2; J(3,2)=-match->v1;
    return true;
}

void writePointChargeFiles(
    par &parameters,
    const NeighbourGenerator &generator,
    const Options &options,
    const std::string &outputDirectory)
{ 
    const InteractionOptions &o = options.interaction;

// BvK template generation does not produce point-charge files.
if (o.bvkEnabled && o.bvk.empty())
    return;
// Perl makenn: -e without a filename generates a sample table
// on stdout and does not create point-charge output files.
// Sample-table mode: do not generate point-charge files.
if ((o.eEnabled  && o.e.empty())  ||
    (o.jpEnabled && o.jp.empty()) ||
    (o.fEnabled  && o.f.empty())  ||
    (o.dmEnabled && o.dm.empty()))
{
    return;
}
    const int nt =
        (o.eEnabled  ? 1 : 0) +
        (o.fEnabled  ? 1 : 0) +
        (o.jpEnabled ? 1 : 0) +
        (o.dmEnabled ? 1 : 0);

    if (nt > 1)
        throw std::runtime_error(
            "Only one interaction table option may be selected");

    const bool useTable = (nt == 1);

    TableKind kind = TableKind::E;
    std::vector<TableRow> rows;

    if (o.eEnabled) {
        kind = TableKind::E;
        rows = readTable(o.e, kind);
    }
    else if (o.fEnabled) {
        kind = TableKind::F;
        rows = readTable(o.f, kind);
    }
    else if (o.jpEnabled) {
        kind = TableKind::Jp;
        rows = readTable(o.jp, kind);
    }
    else if (o.dmEnabled) {
        kind = TableKind::Dm;
        rows = readTable(o.dm, kind);
    }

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

            if (useTable) {
                Matrix tensor(1, 3, 1, 3);

                if (!makeTableTensor(kind, rows, n, tensor))
                    continue;
            }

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


void writeExchangeFile(
    par &parameters, const NeighbourGenerator &generator,
    const Options &options,
    int n1min, int n2min, int n3min,
    int n1max, int n2max, int n3max, const std::string &outputFilename)
{
    const int nofatoms=parameters.cs.nofatoms;
    const int nofcomponents=parameters.cs.nofcomponents;
    if (nofatoms<=0) throw std::runtime_error("Cannot write exchange file: no atoms");
    if (nofcomponents<3) throw std::runtime_error("Exchange output requires at least three components");



    const InteractionOptions &o=options.interaction;
if (o.bvkEnabled && o.bvk.empty())
{
    struct SampleBond
    {
        std::string first;
        std::string second;
        double distance;
    };

    std::vector<SampleBond> printed;

    std::cout
        << "#  atom_n_sipf atom_n'_sipf bondlength(A) "
        << "Clong(N/m) Ctrans(N/m)  generated with "
        << "Clong=25*exp(-r/A*r/A/9) N/m\n";

    for (int central = 1; central <= nofatoms; ++central)
    {
        const std::string first =
            parameters.jjj[central]->sipffilename;

        const std::vector<Neighbour> &list =
            generator.neighbours(central);

        for (std::size_t i = 0; i < list.size(); ++i)
        {
            const Neighbour &n = list[i];

            if (n.atom < 1 || n.atom > nofatoms)
                throw std::runtime_error(
                    "Invalid neighbour atom index in BvK template");

            const std::string second =
                parameters.jjj[n.atom]->sipffilename;

            bool duplicate = false;

            for (std::size_t j = 0; j < printed.size(); ++j)
            {
                const SampleBond &b = printed[j];

                const bool samePair =
                    (b.first == first && b.second == second) ||
                    (b.first == second && b.second == first);

                if (samePair &&
                    std::fabs(b.distance - n.distance) < 0.00001)
                {
                    duplicate = true;
                    break;
                }
            }

            if (duplicate)
                continue;

            SampleBond bond;
            bond.first = first;
            bond.second = second;
            bond.distance = n.distance;
            printed.push_back(bond);

            const double spring =
                25.0 * std::exp(-n.distance * n.distance / 9.0);

            std::cout << first << "   "
                      << second << "    "
                      << std::showpos << std::fixed
                      << std::setprecision(6)
                      << std::setw(10) << n.distance << "   "
                      << std::setw(10) << spring
                      << "   0\n";
        }
    }

    std::cout << std::noshowpos;
    return;
}
    if (o.cfphEnabled)
    throw std::runtime_error(
        "CFPh is not implemented in this output stage");


    const int nt=(o.eEnabled?1:0)+(o.fEnabled?1:0)+(o.jpEnabled?1:0)+(o.dmEnabled?1:0);
    if (nt>1) throw std::runtime_error("Only one interaction table option may be selected");

// Generate a sample interaction table when the option has no filename.
if ((o.eEnabled  && o.e.empty())  ||
    (o.jpEnabled && o.jp.empty()) ||
    (o.fEnabled  && o.f.empty())  ||
    (o.dmEnabled && o.dm.empty()))
{
    const bool isE  = o.eEnabled;
    const bool isJp = o.jpEnabled;
    const bool isF  = o.fEnabled;
    const bool isDm = o.dmEnabled;

        std::cout
    << "# Sample table of interaction constants for program makenn\n"
    << "#\n"
    << "# primitive unit cell range to probe for neighbours (optional):\n"
    << "#! nr1min=" << n1min
    << "  nr2min=" << n2min
    << "  nr3min=" << n3min << '\n'
    << "#! nr1max=" << n1max
    << "  nr2max=" << n2max
    << "  nr3max=" << n3max << '\n'
    << "#\n"
    << "#! ignore_neihgbours_behind=0   # if set to 1 then only nearest neighbour in each\n"
    << "#                               # direction is taken\n"
    << "#\n";

    if (isE)
    {
        std::cout
            << "# Table of exchange interaction constants J - assumed to be "
               "isotropic according to in H= -1/2 sum_ij J Ji.Jj\n"
            << "# |Rij| [A]  J [meV]  atom_i  atom_j\n";
    }
    else if (isJp)
    {
        std::cout
            << "# Table of exchange interaction constants Jp in "
               "H= -1/2 sum_ij Jp (Ji.R)(Jj.R)/R^2\n"
            << "# |Rij| [A]  Jp [meV]  atom_i  atom_j\n";
    }
    else if (isF)
    {
        std::cout
            << "# Table of exchange interaction constants J - assumed to be "
               "isotropic according to in H= -1/2 sum_ij J Ji.Jj\n"
            << "# da [a]    db [b]    dc [c]    J [meV]   "
               "atom_i  atom_j  |Rij| [A]\n";
    }
    else if (isDm)
    {
        std::cout
            << "# Table of Dzyaloshinska Moriya exchange interaction "
               "constants DM in H= -1/2 sum_ij D.(Ji x Jj)\n"
            << "# (default values are neighbour pos in [A]- please modify)\n"
            << "# da [a]    db [b]    dc [c]    Dx [meV] Dy [meV] "
               "Dz [meV] atom_i  atom_j  |Rij| [A]\n";
    }

    std::vector<TableRow> printed;

    for (int central = 1; central <= nofatoms; ++central)
    {
        const std::vector<Neighbour> &list =
            generator.neighbours(central);

        for (std::size_t i = 0; i < list.size(); ++i)
        {
            const Neighbour &n = list[i];
            bool duplicate = false;

            for (std::size_t j = 0; j < printed.size(); ++j)
            {
                if (isE || isJp)
                {
                    if (std::fabs(printed[j].x - n.distance)
                        < 0.00001)
                    {
                        duplicate = true;
                        break;
                    }
                }
                else
                {
                    if (std::fabs(printed[j].x - n.da) < 0.00001 &&
                        std::fabs(printed[j].y - n.db) < 0.00001 &&
                        std::fabs(printed[j].z - n.dc) < 0.00001)
                    {
                        duplicate = true;
                        break;
                    }
                }
            }

            if (duplicate)
                continue;

            TableRow row = {};
            row.x = (isE || isJp) ? n.distance : n.da;
            row.y = n.db;
            row.z = n.dc;
            printed.push_back(row);

            std::cout << std::showpos
                      << std::fixed << std::setprecision(6);

            if (isE || isJp)
            {
                std::cout << std::setw(10) << n.distance
                          << std::noshowpos
                          << "     0       a" << central
                          << " a" << n.atom << '\n';
            }
            else if (isF)
            {
                std::cout << std::setw(10) << n.da << ' '
                          << std::setw(10) << n.db << ' '
                          << std::setw(10) << n.dc
                          << std::noshowpos
                          << " 0        a" << central
                          << " a" << n.atom
                          << ' ' << std::showpos
                          << std::setw(10) << n.distance
                          << std::noshowpos << '\n';
            }
            else if (isDm)
            {
                std::cout << std::setw(10) << n.da << ' '
                          << std::setw(10) << n.db << ' '
                          << std::setw(10) << n.dc << "    "
                          << std::setw(10) << n.dx << ' '
                          << std::setw(10) << n.dy << ' '
                          << std::setw(10) << n.dz
                          << std::noshowpos
                          << "     a" << central
                          << " a" << n.atom
                          << ' ' << std::showpos
                          << std::setw(10) << n.distance
                          << std::noshowpos << '\n';
            }
        }
    }

    return;
}

    const bool useTable=(nt==1);
    TableKind kind=TableKind::E;
    std::vector<TableRow> rows;
    if (o.eEnabled) {
    kind = TableKind::E;
    if (!o.e.empty())
        rows = readTable(o.e, kind);
}
else if (o.fEnabled) {
    kind = TableKind::F;
    if (!o.f.empty())
        rows = readTable(o.f, kind);
}
else if (o.jpEnabled) {
    kind = TableKind::Jp;
    if (!o.jp.empty())
        rows = readTable(o.jp, kind);
}
else if (o.dmEnabled) {
    kind = TableKind::Dm;
    if (!o.dm.empty())
        rows = readTable(o.dm, kind);
}

if (useTable && rows.empty())
{
    std::ostream &out = std::cout;

    out << "# makenn interaction table template\n";

    switch (kind)
    {
        case TableKind::E:
            out << "# distance[A]  J[meV]\n";
            out << "0.0 0.0\n";
            break;

        case TableKind::F:
            out << "# da[a] db[b] dc[c] J[meV]\n";
            out << "0.0 0.0 0.0 0.0\n";
            break;

        case TableKind::Dm:
            out << "# da[a] db[b] dc[c] Jx[meV] Jy[meV] Jz[meV]\n";
            out << "0.0 0.0 0.0 0.0 0.0 0.0\n";
            break;

        case TableKind::Jp:
            out << "# distance[A] Jp[meV]\n";
            out << "0.0 0.0\n";
            break;
    }

    return;
}
if (o.bvkEnabled)
{
    par output(parameters);

    for (int atom = 1; atom <= nofatoms; ++atom)
    {
        double x, y, z;
        generator.normalizedPosition(atom, x, y, z);

        output.jjj[atom]->xyz(1) = x;
        output.jjj[atom]->xyz(2) = y;
        output.jjj[atom]->xyz(3) = z;

        output.cs.x[atom] = x;
        output.cs.y[atom] = y;
        output.cs.z[atom] = z;
    }

   std::ostringstream metadata;
metadata << "# interaction=bvk\n"
         << "# formula:Born-von-Karman spring model\n"
         << "#! spring_file=" << o.bvk << "\n";

output.save(
    outputFilename.c_str(), 1, o.distances, false, metadata.str());
FILE *celFile = std::fopen("results/makenn.Cel", "w");

if (celFile == nullptr)
{
    throw std::runtime_error(
        "Cannot create results/makenn.Cel");
}

const double pVolume = output.cs.pVol();

std::fprintf(celFile,
    "#! Primitive Unit Cell Volume [A^3]: pVol=%.12g\n",
    pVolume);

std::fprintf(celFile,
    "# Nonzero ''Elastic constants'' [meV per primitive crystal unit cell]\n"
    "# Note - these are NOT the elastic constants which can be measured\n"
    "# (see manual section Crystal Field Phonon Interaction - Elastic Energy!)\n"
    "# because a homogeneous strain is assumed within the unit cell\n"
    "# - relaxing phonon displacements will yield smaller elastic constants\n"
    "# which can be compared to experiment, use mcphasit to do a calculation\n");

output.saveCel(celFile, false);

const double confact =
    0.1e22 * 1.6021766339999e-22 / pVolume;

std::fprintf(celFile,
    "#! unit conversion: 1 meV/Primitive Unit Cell Volume =%.12g GPa\n",
    confact);

std::fclose(celFile);
    return;
}

if (o.quadrupolar)
{
    const int quadrupolarComponents = 8;

    // The Perl implementation uses one ALPHA and R2 for all sites.
    // The option is defined for a lattice containing only one ion type.
    const int parameterAtom = 1;
const jjjpar *ion = parameters.jjj[parameterAtom];

if (ion == nullptr ||
    ion->module_type != so1ion ||
    ion->iops == nullptr)
{
    throw std::runtime_error(
        "-q requires so1ion parameters for atom " +
        std::to_string(parameterAtom));
}

const double alpha = ion->iops->alpha;
const double r2 = ion->iops->r2;


    for (int i = 1; i <= nofatoms; ++i)
    {
        if (parameters.jjj[i] == nullptr ||
    parameters.jjj[i]->module_type != so1ion ||
    parameters.jjj[i]->iops == nullptr)
{
    throw std::runtime_error(
        "-q requires so1ion parameters for every atom; "
        "invalid ion parameters for atom " + std::to_string(i));
}

        const ionpars *iops = parameters.jjj[i]->iops;

        if (std::fabs(iops->alpha-alpha) >
                1e-10*(1.0+std::fabs(alpha)) ||
            std::fabs(iops->r2-r2) >
                1e-10*(1.0+std::fabs(r2)))
            throw std::runtime_error(
                "-q: all atoms must have the same ALPHA and R2");
    }

    par output(parameters);
    output.cs.nofcomponents = quadrupolarComponents;

    for (int central = 1; central <= nofatoms; ++central)
    {
        jjjpar &atom = *output.jjj[central];

        if (atom.nofcomponents > quadrupolarComponents)
            throw std::runtime_error(
                "-q: input has more than eight components");

        if (atom.nofcomponents < quadrupolarComponents)
        {
            int additional =
                quadrupolarComponents - atom.nofcomponents;
            atom.increase_nofcomponents(additional);
        }

        double x, y, z;
        generator.normalizedPosition(central, x, y, z);

        atom.xyz(1) = x;
        atom.xyz(2) = y;
        atom.xyz(3) = z;

        output.cs.x[central] = x;
        output.cs.y[central] = y;
        output.cs.z[central] = z;

        while (atom.paranz > 0)
        {
            int last = atom.paranz;
            atom.delpar(last);
        }

        atom.diagonalexchange = 0;

        const std::vector<Neighbour> &list =
            generator.neighbours(central);

        for (std::size_t i = 0; i < list.size(); ++i)
        {
            const Neighbour &n = list[i];

            Matrix tensor(1, quadrupolarComponents,
                          1, quadrupolarComponents);

            calculateQuadrupolarInteraction(
                r2, alpha, n.dx, n.dy, n.dz, tensor);

            Vector dabc(1,3), drijk(1,3);

            dabc(1) = n.da;
            dabc(2) = n.db;
            dabc(3) = n.dc;

            drijk(1) = n.dx;
            drijk(2) = n.dy;
            drijk(3) = n.dz;

            int neighbourAtomIndex = n.atom;
            const int index =
                atom.addpar(dabc, drijk, neighbourAtomIndex);

            atom.jij[index] = tensor;
        }
    }

    std::ostringstream metadata;
metadata << std::setprecision(17)
         << "# interaction=quadrupolar\n"
         << "# formula:quadrupolar_interaction(r,alpha,R2)\n"
         << "#! alpha=" << alpha << '\n'
         << "#! R2=" << r2 << " R2_unit=A^2\n"
         << "#! components=8\n";

output.save(
    outputFilename.c_str(), 1, o.distances, false, metadata.str());
    return;
}
    const ExchangeModel model=selectExchangeModel(o);
    std::vector<double> pars;
    if (!useTable) {
        switch(model) {
        case ExchangeModel::Rkky: pars=evaluateParameters(o.rkky); break;
        case ExchangeModel::Rkky3d: pars=evaluateParameters(o.rkky3d); break;
        case ExchangeModel::Rkkz: pars=evaluateParameters(o.rkkz); break;
        case ExchangeModel::Rkkz3d: pars=evaluateParameters(o.rkkz3d); break;
        case ExchangeModel::Rkkynest: pars=evaluateParameters(o.rkkynest); break;
        case ExchangeModel::Kaneyoshi: pars=evaluateParameters(o.kaneyoshi); break;
        case ExchangeModel::Kaneyoshi3d: pars=evaluateParameters(o.kaneyoshi3d); break;
        case ExchangeModel::Dipole: break;
        }
    }
const bool strain123 =
    o.djdeps1 || o.djdeps2 || o.djdeps3;

const bool strain456 =
    o.djdeps4 || o.djdeps5 || o.djdeps6;

if (strain456)
    throw std::runtime_error(
        "Strain derivatives eps4-6 are not implemented");

if (strain123 &&
    model != ExchangeModel::Rkky &&
    model != ExchangeModel::Rkky3d &&
    model != ExchangeModel::Rkkz &&
    model != ExchangeModel::Rkkz3d)
{
    throw std::runtime_error(
        "Strain derivatives are supported only for "
        "-rkky, -rkky3d, -rkkz and -rkkz3d");
}
if (o.rfunc && !useTable &&
    model != ExchangeModel::Dipole &&
    model != ExchangeModel::Rkkynest)
{
    writeRadialFunctionFile(
        generator, nofatoms, model, pars,
        parameters.cs, options.rmax);
}
// One independent output object for each selected Cartesian derivative.
std::vector<int> derivativeAxes;
std::vector<std::string> derivativeExtensions;
std::vector<std::unique_ptr<par> > derivativeOutputs;

if (o.djdx) {
    derivativeAxes.push_back(1);
    derivativeExtensions.push_back(".djdx");
}
if (o.djdy) {
    derivativeAxes.push_back(2);
    derivativeExtensions.push_back(".djdy");
}
if (o.djdz) {
    derivativeAxes.push_back(3);
    derivativeExtensions.push_back(".djdz");
}
if (o.djdeps1) {
    derivativeAxes.push_back(4);
    derivativeExtensions.push_back(".djdeps1");
}
if (o.djdeps2) {
    derivativeAxes.push_back(5);
    derivativeExtensions.push_back(".djdeps2");
}
if (o.djdeps3) {
    derivativeAxes.push_back(6);
    derivativeExtensions.push_back(".djdeps3");
}

for (std::size_t i = 0; i < derivativeAxes.size(); ++i)
    derivativeOutputs.push_back(
        std::unique_ptr<par>(new par(parameters)));

    par output(parameters);
    for (int central=1;central<=nofatoms;++central) {
        jjjpar &atom=*output.jjj[central];
        double x,y,z; generator.normalizedPosition(central,x,y,z);
        atom.xyz(1)=x; atom.xyz(2)=y; atom.xyz(3)=z;
        output.cs.x[central]=x; output.cs.y[central]=y; output.cs.z[central]=z;
        while(atom.paranz>0) { int last=atom.paranz; atom.delpar(last); }

for (std::size_t d = 0; d < derivativeOutputs.size(); ++d)
{
    par &derivativeOutput = *derivativeOutputs[d];
    jjjpar &derivativeAtom = *derivativeOutput.jjj[central];

    derivativeAtom.xyz(1) = x;
    derivativeAtom.xyz(2) = y;
    derivativeAtom.xyz(3) = z;

    derivativeOutput.cs.x[central] = x;
    derivativeOutput.cs.y[central] = y;
    derivativeOutput.cs.z[central] = z;

    while (derivativeAtom.paranz > 0) {
        int last = derivativeAtom.paranz;
        derivativeAtom.delpar(last);
    }
derivativeAtom.diagonalexchange =
    (derivativeAxes[d] >= 4) ? 1 : 0;
}

        if (useTable)
            atom.diagonalexchange=(kind==TableKind::E || kind==TableKind::F)?1:0;
        else
            atom.diagonalexchange=(model==ExchangeModel::Dipole)?0:1;

        const double g1=(atom.gJ==0.0)?1.0:atom.gJ;
        const std::vector<Neighbour> &list=generator.neighbours(central);
        for (std::size_t i=0;i<list.size();++i) {
            const Neighbour &n=list[i];
            if (n.atom<1 || n.atom>nofatoms) throw std::runtime_error("Invalid neighbour atom index");
 Matrix tensor(1,3,1,3);
tensor = 0.0;

bool include = true;

if (useTable)
    include = makeTableTensor(kind, rows, n, tensor);
else if (model == ExchangeModel::Dipole) {
    jjjpar &other = *output.jjj[n.atom];
    const double g2 = (other.gJ == 0.0) ? 1.0 : other.gJ;
    calculateClassicalDipole(
        g1, g2, n.dx, n.dy, n.dz, tensor);
}
else {
    calculateAnalyticExchange(
        model, pars, n, parameters.cs, tensor);
}

if (!include)
    continue;

if (!derivativeOutputs.empty() && useTable)
    throw std::runtime_error(
        "Cartesian derivatives with interaction tables "
        "are not implemented");

Vector dabc(1,3), drijk(1,3);
dabc(1) = n.da;
dabc(2) = n.db;
dabc(3) = n.dc;

drijk(1) = n.dx;
drijk(2) = n.dy;
drijk(3) = n.dz;
int neighbourAtomIndex = n.atom;
const int index = atom.addpar(dabc, drijk, neighbourAtomIndex);
atom.jij[index] = tensor;

// Calculate each requested derivative independently
// from the same unperturbed interaction tensor.
const double derivativeDelta = 0.0001;
for (std::size_t d = 0; d < derivativeOutputs.size(); ++d)
{
   Matrix derivativeTensor(1,3,1,3);
derivativeTensor = 0.0;

if (derivativeAxes[d] <= 3)
{
    // Cartesian finite difference.
    Neighbour shifted = n;

    if (derivativeAxes[d] == 1)
        shifted.dx += derivativeDelta;
    else if (derivativeAxes[d] == 2)
        shifted.dy += derivativeDelta;
    else if (derivativeAxes[d] == 3)
        shifted.dz += derivativeDelta;

    shifted.distance = std::sqrt(
        shifted.dx * shifted.dx +
        shifted.dy * shifted.dy +
        shifted.dz * shifted.dz);

    Matrix shiftedTensor(1,3,1,3);
    shiftedTensor = 0.0;

    if (model == ExchangeModel::Dipole) {
        jjjpar &other = *output.jjj[n.atom];
        const double g2 = (other.gJ == 0.0) ? 1.0 : other.gJ;

        calculateClassicalDipole(
            g1, g2,
            shifted.dx, shifted.dy, shifted.dz,
            shiftedTensor);
    }
    else {
        calculateAnalyticExchange(
            model, pars, shifted, parameters.cs, shiftedTensor);
    }

    for (int a = 1; a <= 3; ++a)
        for (int b = 1; b <= 3; ++b)
            derivativeTensor(a,b) =
                (shiftedTensor(a,b) - tensor(a,b)) / derivativeDelta;
}
else
{
    // Analytic strain derivatives: eps1, eps2 and eps3.
    const double A = pars.at(0);
    double q;

    if (model == ExchangeModel::Rkky ||
        model == ExchangeModel::Rkkz)
    {
        q = pars.at(1) * n.distance;
    }
    else
    {
        const double kx = pars.at(1);
        const double ky = pars.at(2);
        const double kz = pars.at(3);

        q = std::sqrt(
            kx*kx*n.dx*n.dx +
            ky*ky*n.dy*n.dy +
            kz*kz*n.dz*n.dz);
    }

    if (q == 0.0)
        throw std::runtime_error(
            "Zero k*r in strain derivative calculation");

    double value;

    if (model == ExchangeModel::Rkky ||
        model == ExchangeModel::Rkky3d)
    {
        value = tensor(1,1) +
            A * std::sin(2.0*q) / (12.0*q*q);
    }
    else
    {
        value = (4.0/3.0) * tensor(1,1) -
            A * std::sin(2.0*q) / (12.0*q*q);
    }

    derivativeTensor(1,1) = value;
    derivativeTensor(2,2) = value;
    derivativeTensor(3,3) = value;
}

    par &derivativeOutput = *derivativeOutputs[d];
    jjjpar &derivativeAtom = *derivativeOutput.jjj[central];

int derivativeNeighbourAtomIndex = n.atom;
const int derivativeIndex =
    derivativeAtom.addpar(dabc, drijk, derivativeNeighbourAtomIndex);

    derivativeAtom.jij[derivativeIndex] = derivativeTensor;
}
        }
    }
  // Always write the ordinary interaction file.
std::string baseMetadata;

if (useTable)
{
    std::ostringstream metadata;

    switch (kind)
    {
    case TableKind::E:
        metadata << "# interaction=table_e\n"
                 << "# formula:isotropic_exchange_J(R)\n"
                 << "#! table_file=" << o.e << '\n';
        break;

    case TableKind::F:
        metadata << "# interaction=table_f\n"
                 << "# formula:isotropic_exchange_J(R,displacement)\n"
                 << "#! table_file=" << o.f << '\n';
        break;

    case TableKind::Jp:
        metadata << "# interaction=table_jp\n"
                 << "# formula:directional_bilinear_exchange\n"
                 << "#! table_file=" << o.jp << '\n';
        break;

    case TableKind::Dm:
        metadata << "# interaction=table_dm\n"
                 << "# formula:Dzyaloshinskii_Moriya_exchange\n"
                 << "#! table_file=" << o.dm << '\n';
        break;
    }

    baseMetadata = metadata.str();
}
else
{
    baseMetadata = analyticInteractionMetadata(model, pars);
}
output.save(outputFilename.c_str(), 1, o.distances, false, baseMetadata);

static const char *derivativeVariables[] = {
    "", "x", "y", "z",
    "eps1", "eps2", "eps3", "eps4", "eps5", "eps6"
};

for (std::size_t d = 0; d < derivativeOutputs.size(); ++d)
{
    std::string filename = outputFilename;

    if (filename.size() >= 2 &&
        filename.substr(filename.size() - 2) == ".j")
        filename.erase(filename.size() - 2);

    filename += derivativeExtensions[d];

    const int axis = derivativeAxes[d];

    if (axis < 1 || axis > 9)
        throw std::runtime_error("Invalid derivative axis");

    std::string derivativeMetadata = baseMetadata;

    std::string derivativeName = derivativeExtensions[d];
    if (!derivativeName.empty() && derivativeName[0] == '.')
        derivativeName.erase(0, 1);

    derivativeMetadata += "#! derivative=" + derivativeName + "\n";
    derivativeMetadata += "#! derivative_variable=";
    derivativeMetadata += derivativeVariables[axis];
    derivativeMetadata += "\n";

    if (axis <= 3)
    {
        std::ostringstream step;
        step << std::setprecision(17)
             << "#! derivative_step=0.0001 A\n";
        derivativeMetadata += step.str();
    }
    else
    {
        derivativeMetadata += "#! derivative_method=analytic\n";
    }

    par &derivativeOutput = *derivativeOutputs[d];

    derivativeOutput.save(
        filename.c_str(), 1, o.distances, false, derivativeMetadata);
}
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

void writeCfphInteractionFile(
    par &parameters,
    const NeighbourGenerator &generator,
    const CfphSiteMap &siteMap,
    const std::string &outputFilename,
    const CfphScreening *screening,
    bool distances)
{
    const int originalAtomCount = siteMap.originalAtomCount;
    const int totalAtomCount = siteMap.totalAtomCount;

    if (totalAtomCount != parameters.cs.nofatoms)
        throw std::runtime_error(
            "CFPh: inconsistent atom count in site map");

    if (siteMap.sites.empty())
        throw std::runtime_error(
            "CFPh: no magnetic sites to write");

    const double cLength = parameters.cs.abc(3);

    if (cLength <= 0.0)
        throw std::runtime_error(
            "CFPh: invalid crystallographic c length");

    const double shiftDc = 0.1 / cLength;
    const double a0 = 0.5292;

    // The 27 crystal-field components used by the Perl implementation.
    // These are indices in the Blm/Llm vectors.
    const int cfIndices[27] = {
        1, 2, 3, 4, 5,
        13, 14, 15, 16, 17, 18, 19, 20, 21,
        33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45
    };

    // The corresponding McPhase operator indices differ between
    // the Blm and Llm conventions.
    const int operatorOffset =
        siteMap.convention == CfphConvention::Llm ? 6 : 3;

   
    par output(parameters);

    const int targetComponents =
    (siteMap.convention == CfphConvention::Blm) ? 48 : 51;

if (output.cs.nofcomponents > targetComponents)
    throw std::runtime_error(
        "CFPh: input number of components exceeds the "
        "required crystal-field component count");

for (int atom = 1; atom <= output.cs.nofatoms; ++atom)
{
    jjjpar *ion = output.jjj[atom];

    if (ion == NULL)
        throw std::runtime_error(
            "CFPh: null ion while resizing interaction matrices");

    if (ion->nofcomponents < targetComponents)
    {
        int additionalComponents =
            targetComponents - ion->nofcomponents;
        ion->increase_nofcomponents(additionalComponents);
    }

    if (ion->nofcomponents != targetComponents)
        throw std::runtime_error(
            "CFPh: inconsistent component count after resizing");

    // CFPh requires off-diagonal phonon/crystal-field couplings.
    ion->diagonalexchange = 2;
}

output.cs.nofcomponents = targetComponents;

const int maxOperatorIndex = targetComponents;

    // Get the Cartesian vector corresponding to conventional c.
    Vector avec(1,3), bvec(1,3), cvec(1,3);
    getConventionalCartesianVectors(
        output.cs, avec, bvec, cvec);

    Vector shiftCartesian(1,3);
    shiftCartesian = cvec;
    shiftCartesian *= shiftDc;

    // Use normalized positions in the output structure.
    for (int atom = 1; atom <= originalAtomCount; ++atom)
    {
        double x, y, z;
        generator.normalizedPosition(atom, x, y, z);

        output.jjj[atom]->xyz(1) = x;
        output.jjj[atom]->xyz(2) = y;
        output.jjj[atom]->xyz(3) = z;

        output.cs.x[atom] = x;
        output.cs.y[atom] = y;
        output.cs.z[atom] = z;
    }

    // Move the magnetic clones by 0.1 Angstrom along conventional c.
    for (std::size_t n = 0; n < siteMap.sites.size(); ++n)
    {
        const CfphSite &site = siteMap.sites[n];

        double x, y, z;
        generator.normalizedPosition(site.originalAtom, x, y, z);

        jjjpar *clone = output.jjj[site.magneticAtom];

        clone->xyz(1) = x;
        clone->xyz(2) = y;
        clone->xyz(3) = z + shiftDc;

        output.cs.x[site.magneticAtom] = x;
        output.cs.y[site.magneticAtom] = y;
        output.cs.z[site.magneticAtom] = z + shiftDc;
    }

    // The Perl implementation recreates the interaction file.
    // Therefore discard any pre-existing exchange and magnetoelastic
    // interactions in this output copy.
    for (int atom = 1; atom <= totalAtomCount; ++atom)
    {
        jjjpar *ion = output.jjj[atom];

        while (ion->paranz > 0)
        {
            int last = ion->paranz;
            ion->delpar(last);
        }

        for (int i = 1; i <= 6; ++i)
            for (int j = 1; j <= output.cs.nofcomponents; ++j)
                (*ion->G)(i,j) = 0.0;
    }

    // Cartesian lattice position of a magnetic ion.
    Vector centralAbc(1,3), centralCartesian(1,3);

    for (std::size_t s = 0; s < siteMap.sites.size(); ++s)
    {
        const CfphSite &site = siteMap.sites[s];

        const int originalAtom = site.originalAtom;
        const int cloneAtom = site.magneticAtom;

        jjjpar *clone = output.jjj[cloneAtom];

        if (clone == NULL || clone->iops == NULL)
            throw std::runtime_error(
                "CFPh: missing magnetic clone parameters");

        if (clone->nofcomponents < maxOperatorIndex)
            throw std::runtime_error(
                "CFPh: magnetic clone has insufficient components");

        const std::vector<Neighbour> &neighbours =
            generator.neighbours(originalAtom);

        double px, py, pz;
        generator.normalizedPosition(originalAtom, px, py, pz);

        centralAbc(1) = px;
        centralAbc(2) = py;
        centralAbc(3) = pz;

        dadbdc2ijk(
            centralCartesian,
            centralAbc,
            output.cs.abc);
Vector totalDx(0,45);
Vector totalDy(0,45);
Vector totalDz(0,45);

totalDx = 0.0;
totalDy = 0.0;
totalDz = 0.0;
        for (std::size_t n = 0; n < neighbours.size(); ++n)
        {
            const Neighbour &neighbour = neighbours[n];

            const int sourceAtom = neighbour.atom;

            // The point-charge environment contains only original
            // atoms. Clones must never become charge sources.
            if (sourceAtom < 1 ||
                sourceAtom > originalAtomCount)
                continue;



            jjjpar *source = output.jjj[sourceAtom];

            if (source == NULL)
                throw std::runtime_error(
                    "CFPh: missing point-charge source atom");

            const double q =
                parameters.jjj[sourceAtom]->charge;

            // Calculate derivatives for this individual charge.
            // This wrapper returns the positive finite-difference
            // derivative. The Perl pointc file stores its negative
            // and makenn.pl negates it again when writing the table.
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

const PointChargeDerivatives d =
    calculatePointChargeDerivatives(
        q, q2, q4, q6,
        neighbour.dx,
        neighbour.dy,
        neighbour.dz,
        clone->iops);



            const Vector &dx =
                siteMap.convention == CfphConvention::Blm
                    ? d.dBlmDx : d.dLlmDx;

            const Vector &dy =
                siteMap.convention == CfphConvention::Blm
                    ? d.dBlmDy : d.dLlmDy;

            const Vector &dz =
                siteMap.convention == CfphConvention::Blm
                    ? d.dBlmDz : d.dLlmDz;

            // Relative displacement from clone to charge source.
            Vector dabcClone(1,3), drClone(1,3);

            dabcClone(1) = neighbour.da;
            dabcClone(2) = neighbour.db;
            dabcClone(3) = neighbour.dc - shiftDc;

            drClone(1) = neighbour.dx - shiftCartesian(1);
            drClone(2) = neighbour.dy - shiftCartesian(2);
            drClone(3) = neighbour.dz - shiftCartesian(3);

            // Reciprocal displacement from source to clone.
            Vector dabcSource(1,3), drSource(1,3);

            dabcSource = dabcClone;
            dabcSource *= -1.0;

            drSource = drClone;
            drSource *= -1.0;

            Matrix cloneTensor(
                1, output.cs.nofcomponents,
                1, output.cs.nofcomponents);

            Matrix sourceTensor(
                1, output.cs.nofcomponents,
                1, output.cs.nofcomponents);

            cloneTensor = 0.0;
            sourceTensor = 0.0;

for (int i = 0; i <= 45; ++i)
{
    totalDx(i) += dx(i);
    totalDy(i) += dy(i);
    totalDz(i) += dz(i);
}
            // Construct reciprocal phonon <-> magnetic interactions.
            for (int lm = 0; lm < 27; ++lm)
            {
                const int vectorIndex = cfIndices[lm];
                const int operatorIndex =
                    vectorIndex + operatorOffset;

                const double values[3] = {
    -dx(vectorIndex),
    -dy(vectorIndex),
    -dz(vectorIndex)
};

                for (int axis = 1; axis <= 3; ++axis)
                {
                    // Magnetic clone -> phonon source.
                    cloneTensor(operatorIndex, axis) = values[axis-1];

                    // Phonon source -> magnetic clone.
                    sourceTensor(axis, operatorIndex) = values[axis-1];
                }
            }

            // Add the clone -> source interaction.
            int sourceSublattice = sourceAtom;

            const int cloneParameterIndex =
                clone->addpar(
                    dabcClone,
                    drClone,
                    sourceSublattice);

            clone->jij[cloneParameterIndex] = cloneTensor;

            // Add the reciprocal source -> clone interaction.
            int cloneSublattice = cloneAtom;

            const int sourceParameterIndex =
                source->addpar(
                    dabcSource,
                    drSource,
                    cloneSublattice);

            source->jij[sourceParameterIndex] = sourceTensor;

            // Absolute Cartesian position of the charge source.
            const double Rx =
                centralCartesian(1) + neighbour.dx;
            const double Ry =
                centralCartesian(2) + neighbour.dy;
            const double Rz =
                centralCartesian(3) + neighbour.dz;


            // Accumulate Gcfph. The wrapper derivative is positive;
            // this is equivalent to -R times the negative derivative
            // stored by pointc in its derivative file.
            for (int lm = 0; lm < 27; ++lm)
            {
                const int vectorIndex = cfIndices[lm];
                const int operatorIndex =
                    vectorIndex + operatorOffset;

                const double ddx = dx(vectorIndex);
                const double ddy = dy(vectorIndex);
                const double ddz = dz(vectorIndex);

                (*clone->G)(1,operatorIndex) -= Rx * ddx / a0;
(*clone->G)(2,operatorIndex) -= Ry * ddy / a0;
(*clone->G)(3,operatorIndex) -= Rz * ddz / a0;

(*clone->G)(4,operatorIndex) -=
    0.5 * (Ry * ddz + Rz * ddy) / a0;

(*clone->G)(5,operatorIndex) -=
    0.5 * (Rx * ddz + Rz * ddx) / a0;

(*clone->G)(6,operatorIndex) -=
    0.5 * (Rx * ddy + Ry * ddx) / a0;
            }
        }

const double Rx = centralCartesian(1);
const double Ry = centralCartesian(2);
const double Rz = centralCartesian(3);

for (int lm = 0; lm < 27; ++lm)
{
    const int vectorIndex = cfIndices[lm];
    const int operatorIndex = vectorIndex + operatorOffset;

    const double ddx = totalDx(vectorIndex);
    const double ddy = totalDy(vectorIndex);
    const double ddz = totalDz(vectorIndex);

    (*clone->G)(1,operatorIndex) += Rx * ddx / a0;
    (*clone->G)(2,operatorIndex) += Ry * ddy / a0;
    (*clone->G)(3,operatorIndex) += Rz * ddz / a0;

    (*clone->G)(4,operatorIndex) +=
        0.5 * (Ry * ddz + Rz * ddy) / a0;

    (*clone->G)(5,operatorIndex) +=
        0.5 * (Rx * ddz + Rz * ddx) / a0;

    (*clone->G)(6,operatorIndex) +=
        0.5 * (Rx * ddy + Ry * ddx) / a0;
}
// Add the zero-valued interaction between the original phonon
// site and its magnetic clone. The clone is displaced by 0.1 Å
// along conventional c.
jjjpar *original = output.jjj[originalAtom];

if (original == NULL)
    throw std::runtime_error(
        "CFPh: missing original phonon site");

Vector dabcOriginal(1,3), drOriginal(1,3);
Vector dabcCloneOriginal(1,3), drCloneOriginal(1,3);

dabcOriginal(1) = 0.0;
dabcOriginal(2) = 0.0;
dabcOriginal(3) = shiftDc;

drOriginal = shiftCartesian;

dabcCloneOriginal = dabcOriginal;
dabcCloneOriginal *= -1.0;

drCloneOriginal = drOriginal;
drCloneOriginal *= -1.0;

Matrix cloneTensor(
    1, output.cs.nofcomponents,
    1, output.cs.nofcomponents);

Matrix sourceTensor(
    1, output.cs.nofcomponents,
    1, output.cs.nofcomponents);

cloneTensor = 0.0;
sourceTensor = 0.0;

// The final pointc derivative row is the sum of all
// point-charge derivative rows.
for (int lm = 0; lm < 27; ++lm)
{
    const int vectorIndex = cfIndices[lm];
    const int operatorIndex =
        vectorIndex + operatorOffset;

    const double values[3] = {
        totalDx(vectorIndex),
        totalDy(vectorIndex),
        totalDz(vectorIndex)
    };

    for (int axis = 1; axis <= 3; ++axis)
    {
        // Magnetic clone -> original phonon site.
        cloneTensor(operatorIndex, axis) = values[axis-1];

        // Original phonon site -> magnetic clone.
        sourceTensor(axis, operatorIndex) = values[axis-1];
    }
}

// Original phonon -> magnetic clone.
int clonePairSublattice = cloneAtom;
int clonePairIndex = original->addpar(
    dabcOriginal, drOriginal, clonePairSublattice);

original->jij[clonePairIndex] = sourceTensor;

// Magnetic clone -> original phonon.
int originalPairSublattice = originalAtom;
int originalPairIndex = clone->addpar(
    dabcCloneOriginal, drCloneOriginal, originalPairSublattice);

clone->jij[originalPairIndex] = cloneTensor;

    }

    // noindexchange=0 lets jjjpar::save generate sparse indexexchange
    // lists from the nonzero interaction-matrix elements.
    output.save(outputFilename.c_str(), 0, distances);
}



}
