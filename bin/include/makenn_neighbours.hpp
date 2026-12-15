
#ifndef MAKENN_NEIGHBOURS_HPP
#define MAKENN_NEIGHBOURS_HPP

#include <vector>
#include <iosfwd>

#include "par.hpp"

namespace makenn
{

struct Neighbour
{
    int atom;
    int n1, n2, n3;

    // Cartesian displacement in Angstrom.
    double dx, dy, dz;

    // Displacement in conventional abc coordinates.
    double da, db, dc;

    double distance;
};

class NeighbourGenerator
{
public:
    NeighbourGenerator(par &parameters, double rmax);

    void normalizeAtomicPositions();
    void printNormalizedPositions(std::ostream &out) const;

    void generate();

    const std::vector<Neighbour>&
    neighbours(int centralAtom) const;

    void printNeighbourCounts(std::ostream &out) const;
    void setCylinder(double diameter, double length);
    void normalizedPosition(int atom,
                        double &x, double &y, double &z) const;
private:
    par &parameters_;
    double rmax_;

    std::vector<double> x_;
    std::vector<double> y_;
    std::vector<double> z_;

    std::vector< std::vector<Neighbour> > neighbours_;

    bool normalized_;
    bool generated_;

bool cylinderEnabled_;
double cylinderDiameter_;
double cylinderLength_;
};



}

#endif
