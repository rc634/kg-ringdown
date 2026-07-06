#include <cstdio>
#include <iostream>
#include <chrono>
#include "params.hpp"
#include "level.hpp"

int main()
{
    Params p;

    auto t_start = std::chrono::steady_clock::now();

    std::cout << "========================================\n"
              << " KG ringdown\n"
              << " N=" << p.N << "  M=" << p.M
              << "  rstar=[" << p.rstar_L << ", " << p.rstar_R << "]\n"
              << " dx=" << p.dx << "  dt=" << p.dt
              << "  tmax=" << p.tmax << "\n"
              << " l=" << p.l << "  mu=" << p.mu << "  sigma=" << p.sigma << "\n"
              << "========================================\n";

    Level level(p);

    level.set_initial_data();
    level.save_tortoise();
    level.save_pa_coord();
    level.save_time_slice();
    level.save_RW_potential();
    level.save("initial");

    const int NT          = static_cast<int>(p.tmax / p.dt);
    const int print_every = NT / p.output_num;
    const int save_every  = NT / p.save_num;

    double t   = 0.0;
    int    step = 0;

    while (t < p.tmax)
    {

        // progress
        if (step % print_every == 0) {
            std::cout << " - step " << step << " / " << NT
                      << " & t = " << t << " / " << p.tmax << "\n";
        }

        // time evolution
        level.advance(p.dt);
        t    += p.dt;
        step += 1;

        // post-process

        // extraction surface
        level.do_analysis(t);

        // save cauchy slice data
        if (step % save_every == 0) {
            level.save_time_slice();
        }
        
    }


    level.save("final");

    auto t_end = std::chrono::steady_clock::now();
    double wall = std::chrono::duration<double>(t_end - t_start).count();

    std::cout << "========================================\n"
              << " Done.  Wall time: " << wall << " s\n"
              << "========================================\n";

    return 0;
}
