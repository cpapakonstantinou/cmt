# Coupled Mode Theory

Coupled mode theory describes how modes exchange power along a waveguide when something couples them. This library has three cases, all in closed form:

| Case | Header | The modes | What couples them |
|---|---|---|---|
| Uniform Bragg grating | `grating.h` | a mode and the one travelling back | the steps of the effective index |
| Two parallel guides | `coupler.h` | the modes of each guide alone | the core of the other guide |
| Second and third harmonic | `harmonic.h` | a mode at the pump and one at the harmonic | $\chi^{(2)}$ or $\chi^{(3)}$ of the core |

## Theory

The amplitudes $a_j$ are scaled so that $|a_j|^2$ is the power. Along $z$ they change by [1]

$$ \frac{d a_j}{dz} = -i \, \mathrm{sgn}(j) \sum_k \kappa_{jk} \, a_k \, e^{i(\beta_j - \beta_k) z} $$

with $\mathrm{sgn}(j) = -1$ for a mode that travels along $-z$. The library has three layers:

1. `cmt.h` solves these equations for two modes from $\kappa$, half the phase mismatch $\delta$ and the length alone: `codirectional`, `contradirectional` and `driven`. They do not depend on where the numbers come from, so they also take those of another mode solver.
2. `overlap.h` calculates the coefficient. A polarization $\mathbf{P}$ of the medium adds to a mode $\mathbf{e}$ of 1 W/m by Lorentz reciprocity

$$ \kappa = \frac{\omega}{4} \int \mathbf{e}^* \cdot \mathbf{P} \, dx $$

&emsp;&emsp;For a change of the permittivity $\mathbf{P} = (\varepsilon' - \varepsilon) \, \mathbf{e}_k$.

3. `Grating`, `Coupler` and `HarmonicGeneration` put the two together. The modes of a slab are those of [eim](https://github.com/cpapakonstantinou/eim).

### Uniform Bragg Grating

The effective index is $n_1$ over the part $DC$ of the period $\Lambda$ and $n_2$ over the rest. Its Fourier coefficient at the order $m$ couples the two directions:

$$ |\kappa| = k_0 |c_m| = \frac{2 |n_1 - n_2|}{m \lambda_B} |\sin(\pi m \, DC)|, \qquad m \lambda_B = 2 \Lambda n_{eff} $$

For $m = 1$ and $DC = 1/2$ this is the $\kappa = 2 \Delta n / \lambda_B$ of [2], where $\Delta n = n_2 - n_1$ is the whole step and each of the two interfaces of a period reflects $\Delta n / 2 n_{eff}$. A sinusoidal index with the same extremes has $\pi/4$ of it. With $\delta = \beta - m \pi / \Lambda$ and $\gamma^2 = |\kappa|^2 - \delta^2$

$$ r = \frac{-i \kappa \sinh(\gamma L)}{\gamma \cosh(\gamma L) + i \delta \sinh(\gamma L)}, \qquad R_{peak} = \tanh^2(|\kappa| L) $$

```c++
#include <grating.h>
const cmt::Grating grating(0.3229e-6, 0.5, 200, 2.39, 2.41); // period, duty cycle, periods, n1, n2
const auto [R, T, phase_r, phase_t] = grating.scattering_coefficients(1.55e-6);
```

It is the limit of a small step of the index. `tmm::Bragg` of [tmm](https://github.com/cpapakonstantinou/tmm) is exact for the layers and has the same arguments and results.

### Two Parallel Guides

The core of each guide perturbs the mode of the other one:

$$ \kappa_{12} = \frac{\omega \varepsilon_0}{4} (n_2^2 - n^2) \int_{\text{core 2}} \mathbf{e}_1^* \cdot \mathbf{e}_2 \, dx $$

For equal guides the power in the second one is $\sin^2(\kappa L)$ ([2], Eq. (4.1), where $\kappa$ is called $C$). In general it is $\kappa^2 / s^2 \, \sin^2(s L)$ with $s^2 = \kappa^2 + \delta^2$ and $\delta = (\beta_1 - \beta_2) / 2$. `supermodes` returns the effective indices of the two modes of both guides together, whose distance is $2 s / k_0$, to compare with an eigenmode simulation.

```c++
#include <coupler.h>
using eim::TE, eim::SlabMode, eim::solve_slab;
const double lambda = 1.55e-6, W = 0.6e-6;
const SlabMode<TE> guide(*solve_slab<TE>(1.44, 2.0, 1.44, lambda, W, 0), 1.44, 2.0, 1.44, lambda, W, 0);

const cmt::Coupler<TE> coupler(guide, guide, 0.4e-6); // gap
const auto [through, cross] = coupler.power(10e-6);
const auto [even, odd] = coupler.supermodes();
```

The overlap of the two modes themselves is left out, so it is the limit of a wide gap.

### Harmonics

The pump is not depleted. With $\Delta k = m \beta_1 - \beta_m$ the power in the harmonic $m$ is

$$ P_m = \kappa^2 P_1^m L^2 \, \mathrm{sinc}^2(\Delta k L / 2) $$

with $\mathbf{P} = \varepsilon_0 \chi^{(2)} E^2 / 2$ or $\varepsilon_0 \chi^{(3)} E^3 / 4$ in the core ([3], Eqs. (2.7.9), (1.5.20) and (1.2.13)). For TM the field has a component along the propagation too, and the third harmonic takes $\chi_{1111}$ and $\chi_{1122}$, one third of the first when it is left out (isotropic, [3], Eqs. (4.2.2) and (4.2.4)). The second harmonic of a TM pump depends on more elements and does not compile.

```c++
#include <harmonic.h>
const SlabMode<TE> pump(*solve_slab<TE>(1.44, 2.0, 1.44, lambda, W, 0), 1.44, 2.0, 1.44, lambda, W, 0);
const SlabMode<TE> response(*solve_slab<TE>(1.46, 2.1, 1.46, lambda / 3, W, 2), 1.46, 2.1, 1.46, lambda / 3, W, 2);

const cmt::HarmonicGeneration<TE, cmt::THG> generation(pump, response, 1e-20); // chi3 in m^2/V^2
const double power = generation.power(1e6, 10e-6); // W/m, for a pump of 1 W/um after 10 um
```

## Build

`make` builds the library `libcmt.so`, `make install` installs it with the headers and a pkg-config file under `PREFIX`, `/usr/local` by default. [eim](https://github.com/cpapakonstantinou/eim) has to be installed, and [tmm](https://github.com/cpapakonstantinou/tmm) for the unit tests. Both are found with pkg-config, elsewhere than `/usr/local` with `PKG_CONFIG_PATH`. The settings are in `Makefile`, the rules in `rules.mk`.

## Test

`make unit_test` compares

- the solutions with Runge-Kutta steps of the coupled mode equations,
- the grating with the transfer matrix method, in power and phase, at the peak, the band edge and a side lobe, for several duty cycles and orders. The error is halved when the step of the index is,
- the coupler with the exact supermodes of both guides together. The error decays with the gap like the field of a mode,
- the harmonics with a solution of Maxwell's equations with the driving polarization in the core.

## References

[1] N. A. F. Jaeger, Lecture notes on coupled mode theory. SiEPIC Passives Workshop, ELEC 582, 2024 (unpublished).

[2] L. Chrostowski and M. Hochberg, Silicon Photonics Design. Cambridge University Press, 2015.

[3] R. W. Boyd, Nonlinear Optics, 3rd ed. Academic Press, 2008.
