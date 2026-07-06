#pragma once

#include <vector>
#include "params.hpp"

// 1-D cell-centred grid with NG=2 ghost cells on each side.
// Interior index range: [NG, NG+N).
// Cell centre positions: x(i) = xL + dx*(i - NG + 0.5)
class Grid
{
public:
    static constexpr int NG = 2;

    explicit Grid(const Params& p);

    // total allocated size (interior + ghosts)
    int size()           const { return m_N + 2*NG; }
    int interior_start() const { return NG; }
    int interior_end()   const { return NG + m_N; }

    double x(int i) const { return m_xL + m_dx * (i - NG + 0.5); }

    double&       operator[](int i)       { return m_data[i]; }
    const double& operator[](int i) const { return m_data[i]; }

    double* data()             { return m_data.data(); }
    const double* data() const { return m_data.data(); }

    // 2nd-order centred first derivative (call only for NG <= i < NG+N)
    double d1(int i) const;
    // 2nd-order centred second derivative
    double d2(int i) const;

    // 2nd-order (quadratic) interpolation to an arbitrary coordinate
    double interp(double xval) const;

    double dx() const { return m_dx; }
    double xL() const { return m_xL; }
    double xR() const { return m_xR; }
    int    N()  const { return m_N;  }

private:
    int    m_N;
    double m_xL, m_xR, m_dx;
    std::vector<double> m_data;
};
