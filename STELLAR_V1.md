# OpenSPH Stellar V1.0 — thermodynamics and initial conditions

Modified from the supplied upstream archive. This is a source release, not an executable or a new validated production SPH solver. Original license retained.

## Changes

- Correct ideal-gas temperature: T = (gamma-1) u mu M_u / R. Pressure and sound speed of the existing ideal-gas EOS are unchanged. Mean molecular weight is configurable, default 0.62 (ionized solar-like composition; change for other gases).
- New selectable `gas_radiation` EOS (fully ionized monatomic ideal gas + locally trapped LTE radiation). Consistent total internal energy, pressure, adiabatic sound speed, pressure-to-energy and energy/pressure-to-density inversion. Uses safeguarded root solving with double intermediates. Does not transport photons or calculate radiation acceleration.
- Lane–Emden integrator uses regular central series, fourth-order Runge–Kutta, surface interpolation and integrated surface derivative for mass normalization. Finite stellar models require 0 <= n < 5 and a surface within the integration domain. The n=5 infinite-radius mathematical solution remains available through solveLaneEmden.
- Polytrope IC node no longer overwrites the material adiabatic index. It constructs its own material from upstream settings, and passes the structural polytropic index separately. Default minimum density reduced from 10 to 1e-8 kg/m^3; change old saved projects explicitly. Optional solar mass override (zero preserves density-based mass input). Particle masses normalized to target mass; particle internal energy recomputed from interpolated density and pressure. Variable particle masses remain in use.
- Fixed endpoint interpolation and derivative spacing in the shared LUT implementation. This also affects other users of LUTs, so run upstream regression tests before production use.
- New `BUILD_GUI=OFF` CMake switch and independent `BUILD_STELLAR_TESTS` option.

## Compile and test (Linux or Windows CMake with a configured compiler)

```
cmake -S . -B build-stellar -DBUILD_GUI=OFF -DBUILD_STELLAR_TESTS=ON -DWITH_TBB=OFF -DWITH_HDF5=OFF -DSPH_VERSION=stellar-v1 -DCMAKE_BUILD_TYPE=Debug
cmake --build build-stellar --config Debug --target stellar-tests -j 4
ctest --test-dir build-stellar -C Debug --output-on-failure -V
```

For the normal application, install the upstream wxWidgets dependencies (and other optional dependencies if enabled), use `-DBUILD_GUI=ON` and follow the upstream README. On Windows use a Visual Studio developer prompt or an appropriate CMake generator; consult upstream requirements. GUI build was not tested here.

## Example: Cygnus X-1 companion approximate polytrope

In a material node select gas_radiation, mean molecular weight 0.62, rheology none. Connect material to polytrope ICs. Set radius 15,514,110 km (22.3 solar radii using upstream constant), mass 40.6 solar masses, structural index 3, minimum density 1e-8 kg/m^3, and particle count initially 10,000 or greater. Use pressure and self-gravity in a hydrodynamics simulation. Relax the star before using it in a binary. Do not use the surface temperature as a uniform temperature throughout the interior. The gas+radiation EOS is not valid in cool partially ionized outer layers, and the surface of this idealized polytrope is not an observed photosphere. This is a structural benchmark, not an observational fit or a stellar evolution model.

## Actual validation

Linux, GCC 14.2, Debug, default double precision, TBB/HDF5/GUI disabled. Headless core and `stellar-tests` built successfully. CTest: 1/1 test executable passed. It checks ideal-gas temperature, 12 gas/radiation states over several densities and temperatures, energy/density inversions, numerical adiabatic sound-speed derivatives, Lane–Emden roots at n=0,1,1.5,3, analytic profiles n=0,1, continuous mass and actual particle mass/pressure/EOS closure. Example 40.6 solar mass, 22.3 solar radius n=3 model: 9,995 generated particles for nominal 10,000, relative discrete mass error 1.83631e-13, continuous mass quadrature error 8.35288e-09. These numbers are from the initialization tests only, not conservation during time evolution. No full upstream test suite, GUI, single precision, long-duration hydrostatic stability or wind simulation was run. No MESA profile import, radiation transport, atmospheric opacity, fusion, GRSPH or magnetic fields yet.

## References

- PHANTOM EOS: https://phantomsph.readthedocs.io/en/master/physics/eos.html
- Trapped radiation versus transport: https://phantomsph.readthedocs.io/en/latest/physics/radiation.html
- Lane–Emden: https://zingale.github.io/stars/notebooks/polytrope/lane-emden.html
- PHANTOM stellar relaxation: https://doi.org/10.1017/pasa.2018.25
