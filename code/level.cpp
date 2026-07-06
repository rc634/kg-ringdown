#include "level.hpp"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>

#ifdef _OPENMP
#include <omp.h>
#endif

// Newton solve: r*(r) = r + 2M ln(r/2M - 1)  -->  r(r*)
// Initial guess: near-horizon approx r ≈ 2M(1 + exp(r*/2M - 1)) for r*<<0,
//                far-field approx r ≈ r* for r*>>0.
// Clamp r > 2M every iteration to prevent log(negative) if Newton overshoots.
double Level::rstar_to_r(double rstar, double M)
{
    const double r_min = 2.0*M * (1.0 + 1.0e-14);
    double r = (rstar < 0.0) ? 2.0*M * (1.0 + std::exp(rstar / (2.0*M) - 1.0))
                              : rstar + 2.0*M;
    r = std::max(r, r_min);

    for (int iter = 0; iter < 60; ++iter)
    {
        double F  = r + 2.0*M * std::log(r / (2.0*M) - 1.0) - rstar;
        double dF = r / (r - 2.0*M);
        double dr = -F / dF;
        r = std::max(r + dr, r_min);
        if (std::abs(dr) < 1.0e-12 * r) break;
    }
    return r;
}

Level::Level(const Params& p)
    : m_p(p)
    , m_phi_re(p), m_phi_im(p)
    , m_psi_re(p), m_psi_im(p)
    , m_tmp_phi_re(p), m_tmp_phi_im(p)
    , m_tmp_psi_re(p), m_tmp_psi_im(p)
    , m_k1_phi_re(p), m_k1_phi_im(p), m_k1_psi_re(p), m_k1_psi_im(p)
    , m_k2_phi_re(p), m_k2_phi_im(p), m_k2_psi_re(p), m_k2_psi_im(p)
    , m_k3_phi_re(p), m_k3_phi_im(p), m_k3_psi_re(p), m_k3_psi_im(p)
    , m_k4_phi_re(p), m_k4_phi_im(p), m_k4_psi_re(p), m_k4_psi_im(p)
{
    m_r.resize(m_phi_re.size());
    for (int i = 0; i < m_phi_re.size(); ++i)
        m_r[i] = rstar_to_r(m_phi_re.x(i), p.M);

    m_extract_file = std::fopen("../data/extract.dat", "w");
    if (!m_extract_file)
    {
        std::fprintf(stderr, "Level: could not open ../data/extract.dat\n");
        std::exit(1);
    }
    std::fprintf(m_extract_file,
                 "# t  phi_re  phi_im  |phi|  (r*=%.1f)\n", p.x_x);

    m_evolution_file = std::fopen("../data/evolution.dat", "w");
    if (!m_evolution_file)
    {
        std::fprintf(stderr, "Level: could not open ../data/evolution.dat\n");
        std::exit(1);
    }

    m_time_file = std::fopen("../data/time.dat", "w");
    if (!m_time_file)
    {
        std::fprintf(stderr, "Level: could not open ../data/time.dat\n");
        std::exit(1);
    }
}

Level::~Level()
{
    if (m_extract_file)   std::fclose(m_extract_file);
    if (m_evolution_file) std::fclose(m_evolution_file);
    if (m_time_file)      std::fclose(m_time_file);
}

void Level::set_initial_data()
{
    const int iS = m_phi_re.interior_start();
    const int iE = m_phi_re.interior_end();

    #pragma omp parallel for schedule(static)
    for (int i = iS; i < iE; ++i)
    {
        double x = m_phi_re.x(i);
        double x0 = m_p.x_0, width = m_p.width;
        double env = std::exp(-0.5 * (x - x0)*(x - x0) / (width*width));
        double amp = m_p.amp;

        m_phi_re[i] = amp * env * std::cos(m_p.k * x);
        m_phi_im[i] = amp * env * std::sin(m_p.k * x);
        m_psi_re[i] = 0.0;
        m_psi_im[i] = 0.0;
    }

    fill_ghosts(m_phi_re, m_phi_im, m_psi_re, m_psi_im);
}


// RHS of complex KG on Schwarzschild in tortoise coordinates.
// ∂_t φ = ψ
// ∂_t ψ = ∂²_{r*} φ - f(r)[l(l+1)/r² + 2M/r³ + dV/d|φ|²] φ
// V = mu²|φ|²(1 - 2|φ|²/σ²)²  -->  dV/d|φ|² = mu²(1 - 2|φ|²/σ²)(1 - 6|φ|²/σ²)
// Real and imaginary parts see the same Veff (it depends only on |φ|²).
void Level::rhs(const Grid& phi_re, const Grid& phi_im,
                const Grid& psi_re, const Grid& psi_im,
                Grid& dphi_re_dt, Grid& dphi_im_dt,
                Grid& dpsi_re_dt, Grid& dpsi_im_dt)
{
    const int    iS   = phi_re.interior_start();
    const int    iE   = phi_re.interior_end();
    const double M    = m_p.M;
    const double mu2  = m_p.mu * m_p.mu;
    const double sig2 = m_p.sigma * m_p.sigma;
    const double ll1  = m_p.l * (m_p.l + 1);

    #pragma omp parallel for schedule(static)
    for (int i = iS; i < iE; ++i)
    {
        const double r    = m_r[i];
        const double f    = 1.0 - 2.0*M / r;
        const double phi2 = phi_re[i]*phi_re[i] + phi_im[i]*phi_im[i];  // |phi|^2

        const double dV   = m_p.solitonic
                          ? mu2 * (1.0 - 8.0*phi2/sig2 + 12.0*pow(phi2/sig2, 2))
                          : mu2;

        const double Veff = f * (ll1 / (r*r) + 2.0*(1.-m_p.s*m_p.s)*M / (r*r*r) + dV);

        dphi_re_dt[i] = psi_re[i];
        dphi_im_dt[i] = psi_im[i];
        dpsi_re_dt[i] = phi_re.d2(i) - Veff * phi_re[i];
        dpsi_im_dt[i] = phi_im.d2(i) - Veff * phi_im[i];
    }
}

void Level::advance(double dt)
{
    const int    iS  = m_phi_re.interior_start();
    const int    iE  = m_phi_re.interior_end();
    const double dt2 = 0.5 * dt;

#define RK_TMP(a, b) \
    for (int i = iS; i < iE; ++i) { \
        m_tmp_phi_re[i] = m_phi_re[i] + (a) * m_k##b##_phi_re[i]; \
        m_tmp_phi_im[i] = m_phi_im[i] + (a) * m_k##b##_phi_im[i]; \
        m_tmp_psi_re[i] = m_psi_re[i] + (a) * m_k##b##_psi_re[i]; \
        m_tmp_psi_im[i] = m_psi_im[i] + (a) * m_k##b##_psi_im[i]; \
    }

    // k1
    rhs(m_phi_re, m_phi_im, m_psi_re, m_psi_im,
        m_k1_phi_re, m_k1_phi_im, m_k1_psi_re, m_k1_psi_im);

    // k2
    RK_TMP(dt2, 1)
    fill_ghosts(m_tmp_phi_re, m_tmp_phi_im, m_tmp_psi_re, m_tmp_psi_im);
    rhs(m_tmp_phi_re, m_tmp_phi_im, m_tmp_psi_re, m_tmp_psi_im,
        m_k2_phi_re, m_k2_phi_im, m_k2_psi_re, m_k2_psi_im);

    // k3
    RK_TMP(dt2, 2)
    fill_ghosts(m_tmp_phi_re, m_tmp_phi_im, m_tmp_psi_re, m_tmp_psi_im);
    rhs(m_tmp_phi_re, m_tmp_phi_im, m_tmp_psi_re, m_tmp_psi_im,
        m_k3_phi_re, m_k3_phi_im, m_k3_psi_re, m_k3_psi_im);

    // k4
    RK_TMP(dt, 3)
    fill_ghosts(m_tmp_phi_re, m_tmp_phi_im, m_tmp_psi_re, m_tmp_psi_im);
    rhs(m_tmp_phi_re, m_tmp_phi_im, m_tmp_psi_re, m_tmp_psi_im,
        m_k4_phi_re, m_k4_phi_im, m_k4_psi_re, m_k4_psi_im);

#undef RK_TMP

    // y_{n+1} = y_n + dt/6 * (k1 + 2k2 + 2k3 + k4)
    #pragma omp parallel for schedule(static)
    for (int i = iS; i < iE; ++i)
    {
        m_phi_re[i] += dt/6.0*(m_k1_phi_re[i] + 2.0*m_k2_phi_re[i] + 2.0*m_k3_phi_re[i] + m_k4_phi_re[i]);
        m_phi_im[i] += dt/6.0*(m_k1_phi_im[i] + 2.0*m_k2_phi_im[i] + 2.0*m_k3_phi_im[i] + m_k4_phi_im[i]);
        m_psi_re[i] += dt/6.0*(m_k1_psi_re[i] + 2.0*m_k2_psi_re[i] + 2.0*m_k3_psi_re[i] + m_k4_psi_re[i]);
        m_psi_im[i] += dt/6.0*(m_k1_psi_im[i] + 2.0*m_k2_psi_im[i] + 2.0*m_k3_psi_im[i] + m_k4_psi_im[i]);
    }
    fill_ghosts(m_phi_re, m_phi_im, m_psi_re, m_psi_im);
}

// Outflow (linear extrapolation) boundary conditions.
void Level::fill_ghosts(Grid& phi_re, Grid& phi_im,
                        Grid& psi_re, Grid& psi_im)
{
    const int NG = Grid::NG;
    const int N  = phi_re.N();

    for (int g = 1; g <= NG; ++g)
    {
        int i = NG - g;
        phi_re[i] = 2.0*phi_re[i+1] - phi_re[i+2];
        phi_im[i] = 2.0*phi_im[i+1] - phi_im[i+2];
        psi_re[i] = 2.0*psi_re[i+1] - psi_re[i+2];
        psi_im[i] = 2.0*psi_im[i+1] - psi_im[i+2];
    }

    for (int g = 0; g < NG; ++g)
    {
        int i = NG + N + g;
        phi_re[i] = 2.0*phi_re[i-1] - phi_re[i-2];
        phi_im[i] = 2.0*phi_im[i-1] - phi_im[i-2];
        psi_re[i] = 2.0*psi_re[i-1] - psi_re[i-2];
        psi_im[i] = 2.0*psi_im[i-1] - psi_im[i-2];
    }
}

void Level::print(double t) const
{
    const int iS = m_phi_re.interior_start();
    const int iE = m_phi_re.interior_end();

    for (int i = iS; i < iE; ++i)
    {
        double mod = std::sqrt(m_phi_re[i]*m_phi_re[i] + m_phi_im[i]*m_phi_im[i]);
        std::printf("%.6e  %.6e  %.6e  %.6e  %.6e\n",
                    t, m_phi_re.x(i), m_phi_re[i], m_phi_im[i], mod);
    }
}

void Level::save_tortoise() const
{
    std::FILE* fx = std::fopen("../data/x.dat", "w");
    if (!fx) { std::fprintf(stderr, "save_coords: cannot open x.dat\n"); std::exit(1); }

    const int iS = m_phi_re.interior_start();
    const int iE = m_phi_re.interior_end();
    for (int i = iS; i < iE; ++i)
        std::fprintf(fx, "%.6e\n", m_phi_re.x(i));
    std::fclose(fx);
}

void Level::save_pa_coord() const
{
    std::FILE* fr = std::fopen("../data/r.dat", "w");
    if (!fr) { std::fprintf(stderr, "save_pa_coord: cannot open r.dat\n"); std::exit(1); }

    const int iS = m_phi_re.interior_start();
    const int iE = m_phi_re.interior_end();
    for (int i = iS; i < iE; ++i)
        std::fprintf(fr, "%.6e\n", m_r[i]);
    std::fclose(fr);
}

// regge wheeler potential without Klein gordon part 
void Level::save_RW_potential() const
{
    std::FILE* fv = std::fopen("../data/Veff.dat", "w");
    if (!fv) { std::fprintf(stderr, "save_potential: cannot open Veff.dat\n"); std::exit(1); }

    const int    iS  = m_phi_re.interior_start();
    const int    iE  = m_phi_re.interior_end();
    const double M   = m_p.M;
    const double ll1 = m_p.l * (m_p.l + 1);

    for (int i = iS; i < iE; ++i)
    {
        const double r    = m_r[i];
        const double f    = 1.0 - 2.0*M / r;
        const double Veff = f * (ll1 / (r*r) + 2.0*(1.0 - m_p.s*m_p.s)*M / (r*r*r));
        std::fprintf(fv, "%.6e\n", Veff);
    }
    std::fclose(fv);
}

void Level::save_time_slice()
{
    const int iS = m_phi_re.interior_start();
    const int iE = m_phi_re.interior_end();

    for (int i = iS; i < iE; ++i)
        std::fprintf(m_evolution_file, "%.6e ", m_phi_re[i]);
    std::fprintf(m_evolution_file, "\n");

    std::fprintf(m_time_file, "%.6e\n", m_t);
}

void Level::do_analysis(double t)
{
    m_t = t;
    double re  = m_phi_re.interp(m_p.x_x);
    double im  = m_phi_im.interp(m_p.x_x);
    double mod = std::sqrt(re*re + im*im);
    std::fprintf(m_extract_file, "%.6e  %.6e  %.6e  %.6e\n", t, re, im, mod);
}

void Level::save(const std::string& name) const
{
    std::string path = "../data/" + name + ".dat";
    std::FILE* f = std::fopen(path.c_str(), "w");
    if (!f)
    {
        std::fprintf(stderr, "save: could not open %s\n", path.c_str());
        std::exit(1);
    }

    std::fprintf(f, "# rstar  phi_re  phi_im  psi_re  psi_im\n");

    const int iS = m_phi_re.interior_start();
    const int iE = m_phi_re.interior_end();

    for (int i = iS; i < iE; ++i)
        std::fprintf(f, "%.6e  %.6e  %.6e  %.6e  %.6e\n",
                     m_phi_re.x(i),
                     m_phi_re[i], m_phi_im[i],
                     m_psi_re[i], m_psi_im[i]);

    std::fclose(f);
}
