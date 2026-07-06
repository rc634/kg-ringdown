# kg-ringdown

1+1D finite-difference evolution of a (possibly massive, possibly self-interacting) complex scalar field on a fixed Schwarzschild background, using tortoise coordinates. Useful for studying QNM ringdown, massive scalar quasi-bound states, and gravitational-atom phenomenology.

## Physics

The evolved system is the Klein–Gordon equation on Schwarzschild in tortoise coordinates r*:

```
∂_t φ = ψ
∂_t ψ = ∂²_{r*} φ − V_eff φ
```

where

```
V_eff = f(r) [ l(l+1)/r² + 2(1−s²)M/r³ + dV/d|φ|² ]
f(r)  = 1 − 2M/r
```

The spin parameter `s` selects the Regge–Wheeler potential: `s=0` for a scalar field, `s=±2` for gravitational perturbations. The scalar self-interaction potential is

```
V(|φ|²) = μ²|φ|²(1 − 2|φ|²/σ²)²      (solitonic = true)
V(|φ|²) = μ²|φ|²                        (solitonic = false, free massive scalar)
```

The areal radius r at each grid point is recovered from r* by Newton's method.

## Numerical scheme

| Feature | Detail |
|---|---|
| Grid | 1D cell-centred uniform grid in r* |
| Spatial derivatives | 4th-order centred finite differences |
| Time integration | RK4 |
| Boundary conditions | Linear extrapolation (outflow) |
| Parallelism | OpenMP (optional) |

## Building

Two build scripts are provided in `code/`:

**`bob-the-builder.sh`** — portable, uses whatever `CXX` is set in the environment (defaults to `g++`). Tries to enable OpenMP and falls back silently if the compiler doesn't support it. Use this on Linux or if you have a working `g++` on macOS.

```bash
cd code
bash bob-the-builder.sh
```

**`greg-the-builder-gcc.sh`** — macOS-specific, targets the Homebrew GCC 15 binary (`/usr/local/opt/gcc/bin/g++-15`) which has full OpenMP support. Use this on macOS where the system `clang` does not support `-fopenmp`.

```bash
cd code
bash greg-the-builder-gcc.sh
```

Both produce the binary `code/kg_ringdown`. Requires C++17.

## Running

```bash
mkdir -p data
cd code
./kg_ringdown
```

Output is written to `../data/`. Edit `params.hpp` to change grid size, domain, BH mass, field parameters, and initial data.

## Output files

| File | Contents |
|---|---|
| `data/x.dat` | Tortoise coordinate r* at each interior grid point |
| `data/r.dat` | Areal radius r at each interior grid point |
| `data/Veff.dat` | Regge–Wheeler potential V_eff(r) at each grid point |
| `data/extract.dat` | φ_re, φ_im, \|φ\| as a function of t at the extraction point |
| `data/evolution.dat` | φ_re on the full grid at each saved time slice (rows = time) |
| `data/time.dat` | Time values corresponding to rows of evolution.dat |
| `data/initial.dat` | Full field state at t=0 |
| `data/final.dat` | Full field state at t=tmax |

## Visualisation

```bash
cd vis
python plot_extraction.py     # extraction signal vs time
python animate_evolution.py   # animation of the wave packet
```

Requires numpy and matplotlib.

## Key parameters (`params.hpp`)

| Parameter | Default | Description |
|---|---|---|
| `N` | 12000 | Number of grid points |
| `rstar_L / R` | ±2000 | Domain extent in tortoise coords |
| `tmax` | 2000 | End time |
| `M` | 1.0 | Black hole mass |
| `l` | 0 | Angular momentum quantum number |
| `s` | −2 | Spin (0 = scalar, ±2 = gravitational) |
| `mu` | 1.0 | Scalar field mass |
| `sigma` | 28 | Self-interaction scale (solitonic only) |
| `x_0` | 50 | Initial packet centre in r* |
| `width` | 5 | Gaussian envelope width |
| `k` | 0 | Carrier wavenumber |
| `amp` | 1.0 | Amplitude |
