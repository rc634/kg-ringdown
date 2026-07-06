#include "grid.hpp"
#include <cmath>
#include <stdexcept>

Grid::Grid(const Params& p)
    : m_N(p.N)
    , m_xL(p.rstar_L)
    , m_xR(p.rstar_R)
    , m_dx(p.dx)
    , m_data(p.N + 2*NG, 0.0)
{}

double Grid::d1(int i) const
{
    return (-m_data[i+2] + 8.0*m_data[i+1] - 8.0*m_data[i-1] + m_data[i-2])
           / (12.0 * m_dx);
}

double Grid::d2(int i) const
{
    return (-m_data[i+2] + 16.0*m_data[i+1] - 30.0*m_data[i]
            + 16.0*m_data[i-1] - m_data[i-2])
           / (12.0 * m_dx * m_dx);
}

// Quadratic (3-point) Lagrange interpolation.
// Nodes at i-1, i, i+1 with offsets -1, 0, +1 in units of dx.
// s = fractional offset from node i, in (-0.5, 0.5].
double Grid::interp(double xval) const
{
    // fractional index in the full array
    double fi = (xval - m_xL) / m_dx - 0.5 + NG;
    int i = static_cast<int>(fi + 0.5);  // nearest node

    // clamp so stencil i-1..i+1 is valid
    if (i < NG + 1)       i = NG + 1;
    if (i > NG + m_N - 2) i = NG + m_N - 2;

    double s = fi - i;  // in ~(-0.5, 0.5]

    double l0 = 0.5 * s * (s - 1.0);
    double l1 = 1.0 - s * s;
    double l2 = 0.5 * s * (s + 1.0);

    return m_data[i-1]*l0 + m_data[i]*l1 + m_data[i+1]*l2;
}
