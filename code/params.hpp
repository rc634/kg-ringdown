#pragma once

struct Params
{

    // grid params 
    int    N        = 32000;
    double rstar_L  = -1000.0;   // left  boundary in tortoise coords
    double rstar_R  =  1000.0;  // right boundary in tortoise coords
    double x_x      = 500.; // x extraction value

    // time evolution params
    double cfl        = 0.25; // CFL stability condition
    double tmax       = 1200.0; // end time
    int output_num    = 10;   // how many progress outputs to print
    int save_num      = 400;   // wave data output for animation frames (movie only)

    // regge-wheeler params 
    double l        = 0.;      // angular momentum quantum number
    double s        = 0.;    // spin, -2 for GW
    double M        = 1.0;   // BH mass

    // scalar field params 
    double mu        = 0.03;    // scalar field mass
    double sigma     = 28.;    // self-interaction scale
    bool   solitonic = false; // use solitonic self-interaction potential

    // wavepacket initial data 
    double amp       = 1.0;  // amplitude 
    double x_0       = 10.;  // centre 
    double k         = 0.0;  // wavenumber (gives e^{ikx} phase)
    double width     = 1.0;  // width of packet


    // derived — recompute after changing any primary param
    double dx, dt;

    Params() { derive(); }

    void derive()
    {
        dx = (rstar_R - rstar_L) / N;
        dt = cfl * dx;
    }
};
