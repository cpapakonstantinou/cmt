/**
 * \brief Test the solutions against steps of the coupled mode equations.
 * \file cmt_test.cc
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

#include <cmt.h>
#include <utility>
#include "check.h"

using namespace cmt;

/// Runge Kutta steps of d a_j / dz = -i sgn(j) kappa_jk a_k exp(i (beta_j - beta_k) z) from the start to the end
static std::pair<complex, complex> 
steps(complex a, complex b, complex kappa_12, complex kappa_21, double sign, double depletion, complex delta, double L)
{
	constexpr complex i(0.0, 1.0);
	auto slope = [&](double z, complex a, complex b) -> std::pair<complex, complex> {
		return {-i * depletion * kappa_12 * b * std::exp(2.0 * i * delta * z), -i * sign * kappa_21 * a * std::exp(-2.0 * i * delta * z)};
	};
	const int N = 4000;
	const double h = L / N;
	for (int k = 0; k < N; k++)
	{
		const double z = h * k;
		const auto [a1, b1] = slope(z, a, b);
		const auto [a2, b2] = slope(z + h / 2, a + h / 2 * a1, b + h / 2 * b1);
		const auto [a3, b3] = slope(z + h / 2, a + h / 2 * a2, b + h / 2 * b2);
		const auto [a4, b4] = slope(z + h, a + h * a3, b + h * b3);
		a += h / 6 * (a1 + 2.0 * a2 + 2.0 * a3 + a4);
		b += h / 6 * (b1 + 2.0 * b2 + 2.0 * b3 + b4);
	}
	return {a, b};
}

static void 
compare(const char* what, complex value, complex exact)
{
	check(what, std::abs(value - exact), 0, 1e-10);
}

int main()
{
	printf("test: what,value,exact,status\n");

	const double L = 1.3;
	const complex kappa_12 = std::polar(1.1, 0.4), kappa_21 = std::polar(1.1, -0.4);
	// in phase, at the edge of the stop band, out of phase, and with loss
	for (complex delta : {complex(0.0), complex(1.1), complex(-3.0), complex(0.7, -0.2)})
	{
		const auto [a, b] = steps(1, 0, kappa_12, kappa_21, 1, 1, delta, L);
		const auto along = codirectional(kappa_12, kappa_21, delta, L);
		compare("codirectional first", along.first, a);
		compare("codirectional second", along.second, b);

		// the backward mode is 0 at the end: from there back to the start, scaled to 1 at the start
		const auto [start, reflected] = steps(1, 0, kappa_12 * std::exp(2.0 * complex(0, 1) * delta * L), 
			kappa_21 * std::exp(-2.0 * complex(0, 1) * delta * L), -1, 1, delta, -L);
		const auto against = contradirectional(kappa_12, kappa_21, delta, L);
		compare("contradirectional first", against.first, 1.0 / start);
		compare("contradirectional second", against.second, reflected / start);

		compare("driven", driven(kappa_21, delta, L), steps(1, 0, kappa_12, kappa_21, 1, 0, delta, L).second);
	}

	// a grating that is long does not overflow
	const auto lossless = contradirectional(1, 1, 0.3, 1e4);
	check("long grating reflects all", std::norm(lossless.second), 1, 1e-12);
	check("long grating transmits nothing", std::norm(lossless.first), 0, 1e-12);

	printf("test: %d failed\n", failures);
	return failures != 0;
}
