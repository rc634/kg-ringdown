#pragma once

#include <cstdio>
#include <string>
#include <vector>
#include "grid.hpp"
#include "params.hpp"

// Evolved fields: complex scalar phi = phi_re + i*phi_im,
// and psi = d_t phi = psi_re + i*psi_im.
class Level
{
public:
    explicit Level(const Params& p);
    ~Level();

    void set_initial_data();
    void advance(double dt);

    void print(double t) const;
    void save(const std::string& name) const;
    void save_tortoise() const;
    void save_pa_coord() const;
    void save_time_slice();
    void save_RW_potential() const;
    void do_analysis(double t);

private:

    const Params& m_p;

    // state
    Grid m_phi_re, m_phi_im;
    Grid m_psi_re, m_psi_im;

    // RK4 scratch: intermediate state
    Grid m_tmp_phi_re, m_tmp_phi_im;
    Grid m_tmp_psi_re, m_tmp_psi_im;

    // RK4 scratch: stage derivatives
    Grid m_k1_phi_re, m_k1_phi_im, m_k1_psi_re, m_k1_psi_im;
    Grid m_k2_phi_re, m_k2_phi_im, m_k2_psi_re, m_k2_psi_im;
    Grid m_k3_phi_re, m_k3_phi_im, m_k3_psi_re, m_k3_psi_im;
    Grid m_k4_phi_re, m_k4_phi_im, m_k4_psi_re, m_k4_psi_im;

    std::vector<double> m_r;       // areal radius at each grid point (precomputed)
    double              m_t               = 0.0;
    std::FILE*          m_extract_file    = nullptr;
    std::FILE*          m_evolution_file  = nullptr;
    std::FILE*          m_time_file       = nullptr;

    static double rstar_to_r(double rstar, double M);

    void fill_ghosts(Grid& phi_re, Grid& phi_im,
                     Grid& psi_re, Grid& psi_im);

    void rhs(const Grid& phi_re, const Grid& phi_im,
             const Grid& psi_re, const Grid& psi_im,
             Grid& dphi_re_dt, Grid& dphi_im_dt,
             Grid& dpsi_re_dt, Grid& dpsi_im_dt);
};
