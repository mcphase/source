
#include "makenn_neighbours.hpp"

#include <iostream>
#include <iomanip>
#include <stdexcept>
#include <cmath>
#include <algorithm>

#include "martin.h"
#include "cryststruct.hpp"

namespace makenn
{

static const double SMALLdabc = 0.00001;


// ------------------------------------------------------------
// Constructor
// ------------------------------------------------------------

NeighbourGenerator::NeighbourGenerator(par &parameters,
                                       double rmax)
        : parameters_(parameters),
      rmax_(rmax),
      normalized_(false),
      generated_(false),
      cylinderEnabled_(false),
      cylinderDiameter_(0.0),
      cylinderLength_(0.0)
{
    cryststruct &cs = parameters_.cs;

    if (cs.nofatoms <= 0)
        throw std::runtime_error(
            "NeighbourGenerator: no atoms in crystal structure");

    if (rmax_ <= 0.0)
        throw std::runtime_error(
            "NeighbourGenerator: invalid cutoff radius");

    x_.resize(cs.nofatoms + 1);
    y_.resize(cs.nofatoms + 1);
    z_.resize(cs.nofatoms + 1);

    for (int n = 1; n <= cs.nofatoms; ++n)
    {
        x_[n] = cs.x[n];
        y_[n] = cs.y[n];
        z_[n] = cs.z[n];
    }

    neighbours_.resize(cs.nofatoms + 1);
}

void NeighbourGenerator::setCylinder(
    double diameter, double length)
{
    if (!std::isfinite(diameter) || diameter <= 0.0 ||
        !std::isfinite(length) || length <= 0.0)
    {
        throw std::invalid_argument(
            "Cylinder dimensions must be positive and finite");
    }

    cylinderDiameter_ = diameter;
    cylinderLength_ = length;
    cylinderEnabled_ = true;
    generated_ = false;
}
// ------------------------------------------------------------
// Normalize atomic positions into the primitive unit cell.
//
// Matrix convention: primitive lattice vectors are columns.
// ------------------------------------------------------------

void NeighbourGenerator::normalizeAtomicPositions()
{
    cryststruct &cs = parameters_.cs;

    Matrix prim = cs.prim_unitcell_ijk();
    Matrix primInv = prim.Inverse();

    for (int n = 1; n <= cs.nofatoms; ++n)
    {
        Vector dabc(1, 3);

        dabc(1) = x_[n];
        dabc(2) = y_[n];
        dabc(3) = z_[n];

        // Conventional abc coordinates -> Cartesian ijk.
        Vector rvec(1, 3);
        dadbdc2ijk(rvec, dabc, cs.abc);

        // Cartesian coordinates -> primitive coordinates.
        // The primitive lattice vectors are columns.
        Vector dprim = primInv * rvec;

        bool moved = false;

        for (int i = 1; i <= 3; ++i)
        {
            while (dprim(i) >= 1.0)
            {
                dprim(i) -= 1.0;
                moved = true;
            }
        }

        for (int i = 1; i <= 3; ++i)
        {
            while (dprim(i) < -SMALLdabc)
            {
                dprim(i) += 1.0;
                moved = true;
            }
        }

        // Primitive coordinates -> Cartesian coordinates.
        rvec = prim * dprim;

        // Cartesian coordinates -> conventional abc.
        ijk2dadbdc(dabc, rvec, cs.abc);

        if (moved)
        {
            std::cerr
                << "Warning: atom " << n
                << " translated into the primitive unit cell\n";
        }

        x_[n] = dabc(1);
        y_[n] = dabc(2);
        z_[n] = dabc(3);
    }

    normalized_ = true;
    generated_ = false;
}


// ------------------------------------------------------------
// Print normalized atomic positions
// ------------------------------------------------------------

void NeighbourGenerator::printNormalizedPositions(
    std::ostream &out) const
{
    if (!normalized_)
        throw std::runtime_error(
            "Atomic positions have not been normalized");

    out << std::setprecision(10);
    out << "\n# Normalized atomic positions (abc):\n";

    for (std::size_t n = 1; n < x_.size(); ++n)
    {
        out << "# Atom " << n << " : "
            << x_[n] << " "
            << y_[n] << " "
            << z_[n] << '\n';
    }
}


// ------------------------------------------------------------
// Generate ordered neighbour lists.
//
// Loop order deliberately matches makenn.pl:
//
// n1 -> n2 -> n3 -> basis atom
// ------------------------------------------------------------

void NeighbourGenerator::generate()
{
    if (!normalized_)
        normalizeAtomicPositions();

    cryststruct &cs = parameters_.cs;

    const int nofatoms = cs.nofatoms;

    Matrix prim = cs.prim_unitcell_ijk();

    Vector nmin(1, 3);
    Vector nmax(1, 3);

    // Reuse the existing McPhase implementation unchanged.
    nlimits_calc(nmin, nmax, rmax_, prim);

    const int n1min = static_cast<int>(nmin(1));
    const int n1max = static_cast<int>(nmax(1));
    const int n2min = static_cast<int>(nmin(2));
    const int n2max = static_cast<int>(nmax(2));
    const int n3min = static_cast<int>(nmin(3));
    const int n3max = static_cast<int>(nmax(3));

    for (int central = 1; central <= nofatoms; ++central)
    {
        std::vector<Neighbour> &list = neighbours_[central];
        list.clear();

        for (int n1 = n1min; n1 <= n1max; ++n1)
        {
            for (int n2 = n2min; n2 <= n2max; ++n2)
            {
                for (int n3 = n3min; n3 <= n3max; ++n3)
                {       
                    for (int nz = 1; nz <= nofatoms; ++nz)
                    {
                        // Difference of basis positions in abc.
                        Vector dabc(1, 3);

                        dabc(1) = x_[nz] - x_[central];
                        dabc(2) = y_[nz] - y_[central];
                        dabc(3) = z_[nz] - z_[central];

                        // Convert basis displacement to Cartesian.
                        Vector rvec(1, 3);
                        dadbdc2ijk(rvec, dabc, cs.abc);

                        // Add primitive lattice translations.
                        for (int i = 1; i <= 3; ++i)
                        {
                            rvec(i) +=
                                n1 * prim(i, 1)
                              + n2 * prim(i, 2)
                              + n3 * prim(i, 3);
                        }

                        const double dx = rvec(1);
                        const double dy = rvec(2);
                        const double dz = rvec(3);

                        const double distance =
                            std::sqrt(dx*dx + dy*dy + dz*dz);

                        // Same acceptance condition as makenn.pl.
                        bool accept = (distance > 0.0 && distance <= rmax_);

if (accept && cylinderEnabled_)
{
    const double cylinderRadius =
        std::sqrt(dx * dx + dy * dy);

    accept =
        (cylinderRadius < 0.5 * cylinderDiameter_) &&
        (std::fabs(dz) < 0.5 * cylinderLength_);
}


if (accept)
{
                            // Convert Cartesian displacement back to abc.
                            Vector abcDisplacement(1, 3);
                            ijk2dadbdc(
                                abcDisplacement, rvec, cs.abc);

                            Neighbour neighbour;

                            neighbour.atom = nz;

                            neighbour.n1 = n1;
                            neighbour.n2 = n2;
                            neighbour.n3 = n3;

                            neighbour.dx = dx;
                            neighbour.dy = dy;
                            neighbour.dz = dz;

                            neighbour.da = abcDisplacement(1);
                            neighbour.db = abcDisplacement(2);
                            neighbour.dc = abcDisplacement(3);

                            neighbour.distance = distance;

                            list.push_back(neighbour);
                        }
                    }
                }
            }
        }

std::stable_sort(
            list.begin(),
            list.end(),
            [](const Neighbour& a, const Neighbour& b)
            {
                return a.distance < b.distance;
            });

    }

    generated_ = true;
}


// ------------------------------------------------------------
// Access neighbour list for one central atom
// ------------------------------------------------------------

const std::vector<Neighbour>&
NeighbourGenerator::neighbours(int centralAtom) const
{
    if (!generated_)
        throw std::runtime_error(
            "Neighbour lists have not been generated");

    if (centralAtom < 1 ||
        centralAtom >= static_cast<int>(neighbours_.size()))
    {
        throw std::out_of_range(
            "Invalid central atom index");
    }

    return neighbours_[centralAtom];
}


// ------------------------------------------------------------
// Print neighbour counts
// ------------------------------------------------------------

void NeighbourGenerator::printNeighbourCounts(
    std::ostream &out) const
{
    if (!generated_)
        throw std::runtime_error(
            "Neighbour lists have not been generated");

    for (std::size_t n = 1; n < neighbours_.size(); ++n)
    {
        out << "# atom " << n
            << " ..." << neighbours_[n].size()
            << " neighbours found\n";
    }
}


void NeighbourGenerator::normalizedPosition(
    int atom, double &x, double &y, double &z) const
{
    if (!normalized_) {
        throw std::runtime_error(
            "Atomic positions have not been normalized");
    }

    if (atom < 1 || atom > parameters_.cs.nofatoms) {
        throw std::out_of_range(
            "Atom index out of range in normalizedPosition()");
    }

    x = x_[atom];
    y = y_[atom];
    z = z_[atom];
}

}
