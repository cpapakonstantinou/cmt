/**
 * \brief Test the coupler against the supermodes of both guides together.
 * \file coupler_test.cc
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

#include <coupler.h>
#include <slot.h>
#include <vector>
#include "check.h"

using namespace cmt;
using eim::TE, eim::TM, eim::Mode;

struct Layer { double width, n; };

/**
 * \brief The two supermodes, exact: the field from layer to layer, in closed form
 * f is Ey or Hy, g its derivative over 1 or n^2. Both are continuous.
 */
template<Mode mode>
static std::pair<double, double> 
supermodes(double n, const std::vector<Layer>& layers, double lambda, double middle)
{
	const double k0 = 2 * M_PI / lambda;
	auto p = [](double n) { return mode == TM ? n * n : 1.0; };
	// the growing part of the field above the layers
	auto mismatch = [&](double neff)
	{
		const double gamma = k0 * std::sqrt(neff * neff - n * n);
		std::complex<double> f = 1, g = gamma / p(n);
		for (const auto& layer : layers)
		{
			const std::complex<double> q = k0 * std::sqrt(std::complex<double>(neff * neff - layer.n * layer.n));
			const std::complex<double> next = f * std::cosh(q * layer.width) + g * p(layer.n) * std::sinh(q * layer.width) / q;
			g = f * q / p(layer.n) * std::sinh(q * layer.width) + g * std::cosh(q * layer.width);
			f = next;
		}
		return std::real(g + gamma / p(n) * f);
	};
	// one supermode above and one below the mean of the guides alone
	auto root = [&](double direction)
	{
		double a = middle, step = 1e-7 * direction;
		while (mismatch(a) * mismatch(a + step) > 0)
			a += step, step *= 1.05;
		double b = a + step;
		for (int k = 0; k < 80; k++)
		{
			const double c = (a + b) / 2;
			(mismatch(a) * mismatch(c) > 0 ? a : b) = c;
		}
		return (a + b) / 2;
	};
	return {root(1), root(-1)};
}

template<Mode mode>
static eim::SlabMode<mode> 
guide(double n, double n_core, double lambda, double W)
{
	return {*eim::solve_slab<mode>(n, n_core, n, lambda, W, 0), n, n_core, n, lambda, W, 0};
}

/// The error of the splitting has to go to zero with the gap, as fast as the field of a mode in the other core
template<Mode mode>
static void 
converges(const char* what, double n, double n_core, double W1, double W2, double first_gap)
{
	const double lambda = 1.55e-6;
	const auto first = guide<mode>(n, n_core, lambda, W1), second = guide<mode>(n, n_core, lambda, W2);
	const double gamma = std::min(first.gamma1, second.gamma1);
	for (double gap = first_gap; gap < first_gap + 3.5 / gamma; gap += 1 / gamma)
	{
		const Coupler<mode> coupler(first, second, gap);
		const auto [high, low] = coupler.supermodes();
		const auto [exact_high, exact_low] = supermodes<mode>(n, {{W1, n_core}, {gap, n}, {W2, n_core}}, lambda, (first.neff + second.neff) / 2);

		const double error = std::fabs((high - low) / (exact_high - exact_low) - 1);
		printf("# %s gap %.0f nm: splitting %.4e exact %.4e error %.2e\n", what, gap * 1e9, high - low, exact_high - exact_low, error);
		check(what, error, 0, 0.15 * std::exp(-gamma * gap));
	}
}

int main()
{
	printf("test: what,value,exact,status\n");

	converges<TE>("TE, silicon in oxide", 1.44, 3.47, 0.22e-6, 0.22e-6, 0.1e-6);
	converges<TM>("TM, silicon in oxide", 1.44, 3.47, 0.3e-6, 0.3e-6, 0.1e-6);
	converges<TE>("TE, nitride in oxide", 1.44, 2.0, 0.6e-6, 0.6e-6, 0.2e-6);
	converges<TM>("TM, nitride in oxide", 1.44, 2.0, 0.6e-6, 0.6e-6, 0.2e-6);
	converges<TE>("TE, different guides", 1.44, 2.0, 0.6e-6, 0.61e-6, 0.2e-6);
	converges<TM>("TM, different guides", 1.44, 2.0, 0.6e-6, 0.61e-6, 0.2e-6);

	// the exact supermodes above are the even and the odd mode of the 5 layer slab of eim
	const auto [even, odd] = supermodes<TE>(1.44, {{0.6e-6, 2.0}, {0.3e-6, 1.44}, {0.6e-6, 2.0}}, 1.55e-6, guide<TE>(1.44, 2.0, 1.55e-6, 0.6e-6).neff);
	check("even supermode", even, *eim::solve_slot_slab<TE, eim::EVEN>(1.44, 2.0, 1.44, 1.55e-6, 0.3e-6, 0.6e-6, 0), 1e-10);
	check("odd supermode", odd, *eim::solve_slot_slab<TE, eim::ODD>(1.44, 2.0, 1.44, 1.55e-6, 0.3e-6, 0.6e-6, 0), 1e-10);

	// all of the power crosses between equal guides, not between different ones, and none is lost
	const auto guide_1 = guide<TE>(1.44, 2.0, 1.55e-6, 0.6e-6), guide_2 = guide<TE>(1.44, 2.0, 1.55e-6, 0.65e-6);
	const Coupler<TE> equal(guide_1, guide_1, 0.5e-6), different(guide_1, guide_2, 0.5e-6);
	for (double L : {3e-6, 11e-6}) // Chrostowski and Hochberg, Eqs. (4.1) and (4.2)
	{
		check("equal guides, sin^2", std::get<1>(equal.power(L)), pow(sin(equal.coupling() * L), 2), 1e-12);
		check("equal guides, cos^2", std::get<0>(equal.power(L)), pow(cos(equal.coupling() * L), 2), 1e-12);
	}
	check("equal guides, cross", std::get<1>(equal.power(equal.coupling_length())), 1, 1e-12);
	const auto [through, cross] = different.power(different.coupling_length());
	check("different guides, cross", cross, pow(different.coupling(), 2) / (pow(different.coupling(), 2) + pow(different.mismatch() / 2, 2)), 1e-12);
	check("different guides, power", through + cross, 1, 1e-12);

	printf("test: %d failed\n", failures);
	return failures != 0;
}
