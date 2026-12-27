/**
 * \brief Test the harmonics of slab modes against a solution of Maxwell's equations with the driving polarization.
 * \file harmonic_test.cc
 * \author c. papakonstantinou
 */
// Copyright (c) 2026  Constantine Papakonstantinou
//
// Permission is hereby granted, free of charge, to any person obtaining a copy
// of this software and associated documentation files (the "Software"), to deal
// in the Software without restriction, including without limitation the rights
// to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
// copies of the Software, and to permit persons to whom the Software is
// furnished to do so, subject to the following conditions:
//
// The above copyright notice and this permission notice shall be included in
// all copies or substantial portions of the Software.
//
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
// IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
// AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
// OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
// THE SOFTWARE.

#include <harmonic.h>
#include <array>
#include <functional>
#include "check.h"

using namespace cmt;
using namespace eim;

/// The core is driven by P(x) exp(-i beta z), and the field that goes along with it is bound to the slab
template<Mode mode>
struct Driven
{
	using State = std::array<field_t, 2>; // TE: Ey and its slope, TM: Hy and Ez
	static constexpr int steps = 4000;
	static constexpr field_t i{0.0, 1.0};

	const SlabMode<mode>& slab;
	double beta, omega;
	std::function<std::array<field_t, 2>(double)> P; ///< across the slab (TE: along y) and along z

	/// Maxwell's equations for d/dy = 0 and d/dz = -i beta
	State slope(const State& s, double x, double source) const
	{
		const auto [Pt, Pz] = P(x);
		const double k0 = slab.k0, n = slab.n2;
		if constexpr (mode == TE)
			return {s[1], (beta * beta - k0 * k0 * n * n) * s[0] - k0 * k0 / eps0 * source * Pt};
		else // (mode == TM)
			return {i * omega * (eps0 * n * n * s[1] + source * Pz), i * omega * mu0 * s[0] - i * beta * Ex(s, x, source)};
	}

	/// TM, from the curl of H
	field_t Ex(const State& s, double x, double source) const
	{
		return (beta * s[0] - omega * source * P(x)[0]) / (omega * eps0 * slab.n2 * slab.n2);
	}

	/// Runge Kutta steps through the core from a state at x = 0
	std::vector<State> integrate(State s, double source) const
	{
		const double h = slab.W / steps;
		auto add = [](const State& a, double t, const State& b) { return State{a[0] + t * b[0], a[1] + t * b[1]}; };
		std::vector<State> out{s};
		for (int k = 0; k < steps; k++)
		{
			const double x = h * k;
			const State s1 = slope(s, x, source);
			const State s2 = slope(add(s, h / 2, s1), x + h / 2, source);
			const State s3 = slope(add(s, h / 2, s2), x + h / 2, source);
			const State s4 = slope(add(s, h, s3), x + h, source);
			s = add(add(add(add(s, h / 6, s1), h / 3, s2), h / 3, s3), h / 6, s4);
			out.push_back(s);
		}
		return out;
	}

	/// The amplitude of the mode, scaled to 1 W/m, in the driven field: integral of (E x h^* + e^* x H)_z / 4
	field_t amplitude() const
	{
		const double k0 = slab.k0;
		const double g1 = std::sqrt(beta * beta - std::pow(k0 * slab.n1, 2)); // decay outside of the core
		const double g3 = std::sqrt(beta * beta - std::pow(k0 * slab.n3, 2));
		auto outside = [&](double g, double n) -> field_t { // second component over the first one
			return (mode == TE) ? field_t(g) : g / (i * omega * eps0 * n * n); 
		};

		// one solution without P and one with it, and the sum that decays on the other side
		const auto free = integrate({1.0, outside(g1, slab.n1)}, 0);
		const auto forced = integrate({0.0, 0.0}, 1);
		const field_t end = outside(-g3, slab.n3);
		const field_t A = -(forced.back()[1] - end * forced.back()[0]) / (free.back()[1] - end * free.back()[0]);

		auto product = [&](field_t first, field_t Ex, const typename SlabMode<mode>::Fields& e) {
			if constexpr (mode == TE)
				return -(first * std::conj(e.Ht) - std::conj(e.Et) * beta / (omega * mu0) * first) / 4.0;
			else // (mode == TM)
				return (Ex * std::conj(e.Ht) + std::conj(e.Et) * first) / 4.0;
		};
		auto outer = [&](field_t first, double n) { return beta * first / (omega * eps0 * n * n); };

		field_t sum = 0;
		for (int k = 0; k <= steps; k++)
		{
			const double x = (k == steps) ? slab.W : slab.W * k / steps;
			const State s{A * free[k][0] + forced[k][0], A * free[k][1] + forced[k][1]};
			const double weight = (k == 0 || k == steps) ? 1 : (k % 2 ? 4 : 2);
			sum += weight * slab.W / steps / 3 * product(s[0], Ex(s, x, 1), slab(x));
		}
		// both decay exponentially outside
		const field_t first = A, last = A * free.back()[0] + forced.back()[0];
		sum += product(first, outer(first, slab.n1), slab(-1e-30)) / (g1 + slab.gamma1);
		sum += product(last, outer(last, slab.n3), slab(std::nextafter(slab.W, 1.0))) / (g3 + slab.gamma3);
		return sum / std::sqrt(slab.power());
	}
};

/**
 * \brief The coupling coefficient against the driven field
 * Along with exp(-i m beta_1 z) the equation of the amplitude has the solution a_m = kappa a_1^m / Delta k.
 */
template<Mode mode, Harmonic harmonic>
static void 
driven(const char* what, double W, std::array<double, 3> n, std::array<double, 3> N, int j, int J, double chi, double chi1122)
{
	const double lambda = 1.55e-6;
	const SlabMode<mode> pump(*solve_slab<mode>(n[0], n[1], n[2], lambda, W, j), n[0], n[1], n[2], lambda, W, j);
	const SlabMode<mode> response(*solve_slab<mode>(N[0], N[1], N[2], lambda / int(harmonic), W, J), N[0], N[1], N[2], lambda / int(harmonic), W, J);
	const HarmonicGeneration<mode, harmonic> generation(pump, response, chi, chi1122);

	const double scale = 1 / std::sqrt(pump.power()); // 1 W/m
	auto P = [&](double x) -> std::array<field_t, 2>
	{
		const auto fields = pump(std::min(x, W));
		const field_t Et = scale * fields.Et, Ez = scale * fields.Fz;
		if constexpr (harmonic == SHG)
			return {eps0 * chi / 2 * Et * Et, 0.0};
		else if constexpr (mode == TE)
			return {eps0 * chi / 4 * Et * Et * Et, 0.0};
		else // each element of the tensor written out
			return {eps0 / 4 * (chi * Et * Et * Et + 3 * chi1122 * Et * Ez * Ez), 
				eps0 / 4 * (chi * Ez * Ez * Ez + 3 * chi1122 * Ez * Et * Et)};
	};
	const Driven<mode> field{response, double(harmonic) * pump.k0 * pump.neff, c * response.k0, P};
	const double kappa = generation.coupling();
	check(what, std::real(field.amplitude()) * generation.mismatch() / kappa, 1, 1e-7);
}

int main()
{
	printf("test: what,value,exact,status\n");

	// asymmetric slabs with dispersion, the fundamental and higher modes of the harmonic
	for (int J : {0, 1, 2})
	{
		driven<TE, SHG>("SHG TE", 0.6e-6, {1.44, 2.0, 1.0}, {1.45, 2.05, 1.0}, 0, J, 1e-12, 0);
		driven<TE, THG>("THG TE", 0.6e-6, {1.44, 2.0, 1.0}, {1.46, 2.1, 1.0}, 0, J, 1e-20, 0);
		driven<TM, THG>("THG TM isotropic", 0.6e-6, {1.44, 2.0, 1.0}, {1.46, 2.1, 1.0}, 0, J, 3e-20, 1e-20);
		driven<TM, THG>("THG TM cubic", 0.6e-6, {1.44, 2.0, 1.0}, {1.46, 2.1, 1.0}, 0, J, 3e-20, 2e-20);
	}
	driven<TE, THG>("THG TE1", 1.2e-6, {1.44, 2.0, 1.0}, {1.46, 2.1, 1.0}, 1, 1, 1e-20, 0);
	driven<TM, THG>("THG TM1", 1.2e-6, {1.44, 2.0, 1.0}, {1.46, 2.1, 1.0}, 1, 1, 3e-20, 1e-20);

	const double lambda = 1.55e-6, W = 0.6e-6;
	auto te0 = [&](double lambda, double n1, double n2) {
		return SlabMode<TE>(*solve_slab<TE>(n1, n2, 1.0, lambda, W, 0), n1, n2, 1.0, lambda, W, 0);
	};
	const HarmonicGeneration<TE, THG> generation(te0(lambda, 1.44, 2.0), te0(lambda / 3, 1.46, 2.1), 1e-20);

	// modes that do not belong together
	auto refused = [&](const SlabMode<TE>& pump, const SlabMode<TE>& response) {
		try { HarmonicGeneration<TE, THG>(pump, response, 1e-20); }
		catch (const std::invalid_argument&) { return 1; }
		return 0;
	};
	check("wrong wavelength", refused(te0(lambda, 1.44, 2.0), te0(lambda / 2, 1.46, 2.1)), 1, 0);

	printf("test: %d failed\n", failures);
	return failures != 0;
}
