/**
 * \brief Test the uniform grating against the transfer matrix method.
 * \file grating_test.cc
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

#include <grating.h>
#include <bragg.h>
#include "check.h"

/**
 * \brief The reflection of a grating of the same strength with a smaller and smaller step of the index
 * 
 * tmm is exact for the layers. Coupled mode theory is the limit of a small step, so its error has to go to
 * zero along with the step while kappa L, and with it the reflection, stays.
 */
static void 
converges(const char* what, double duty_cycle, int order, double kappa_L, double detuning)
{
	const double n = 2.4, lambda = 1.55e-6;
	double last = 0;
	for (double dn : {0.04, 0.02, 0.01, 0.005})
	{
		const double n1 = n - dn * (1 - duty_cycle), n2 = n + dn * duty_cycle; // the average stays n
		const double period = order * lambda / (2 * n);
		const double kappa = std::abs(cmt::Grating(period, duty_cycle, 1, n1, n2, order).coupling(lambda));
		const size_t N = std::lround(kappa_L / (kappa * period));
		cmt::Grating grating(period, duty_cycle, N, n1, n2, order);

		// detuned by a multiple of kappa
		const double wavelength = 1 / (1 / lambda + detuning * kappa / (2 * M_PI * n));
		const auto [R, T, r, t] = grating.scattering_coefficients(wavelength);
		const auto [Re, Te, re, te] = tmm::Bragg(period, duty_cycle, N, n1, n2).scattering_coefficients(wavelength, 0.0, tmm::TE);
		check((std::string(what) + " power").c_str(), R + T, 1, 1e-12);

		const double error = std::abs(std::polar(std::sqrt(R), r) - std::polar(std::sqrt(Re), re)) + 
			std::abs(std::polar(std::sqrt(T), t) - std::polar(std::sqrt(Te), te));
		check((std::string(what) + " error").c_str(), error, 0, 2 * order * dn); // of a higher order, kappa is smaller and the grating longer
		if (last > 0) // it is halved with the step, or goes faster
			check((std::string(what) + " order").c_str(), std::min(last / error, 2.0), 2, 0.15);
		last = error;
	}
}

int main()
{
	printf("test: what,value,exact,status\n");

	converges("DC 1/2 peak", 0.5, 1, 1.0, 0);
	converges("DC 1/2 strong", 0.5, 1, 3.0, 0);
	converges("DC 1/2 band edge", 0.5, 1, 1.0, 1.0);
	converges("DC 1/2 side lobe", 0.5, 1, 1.0, -4.0);
	converges("DC 1/4 peak", 0.25, 1, 1.0, 0);
	converges("DC 1/4 second order", 0.25, 2, 1.0, 0.5);
	converges("DC 0.7 third order", 0.7, 3, 1.0, 0);

	// kappa = 2 dn / lambda_B, and the peak tanh^2(kappa L)
	const cmt::Grating grating(1.55e-6 / 4.8, 0.5, 200, 2.39, 2.41);
	const double kappa = 2 * 0.02 / 1.55e-6;
	check("Bragg wavelength", grating.bragg_wavelength() / 1.55e-6, 1, 1e-12);
	check("coupling", std::abs(grating.coupling(1.55e-6)) / kappa, 1, 1e-12);
	check("peak", std::get<0>(grating.scattering_coefficients(1.55e-6)), pow(tanh(kappa * 200 * 1.55e-6 / 4.8), 2), 1e-12);

	// with loss
	const double alpha = 2e3, k0 = 2 * M_PI / 1.55e-6;
	const cmt::complex n1(2.399, -alpha / (2 * k0)), n2(2.401, -alpha / (2 * k0));
	const auto [R, T, r, t] = cmt::Grating(1.55e-6 / 4.8, 0.5, 1500, n1, n2).scattering_coefficients(1.55e-6);
	const auto [Re, Te, re, te] = tmm::Bragg(1.55e-6 / 4.8, 0.5, 1500, n1, n2).scattering_coefficients(1.55e-6, 0.0, tmm::TE);
	check("loss R", R, Re, 1e-3);
	check("loss T", T, Te, 1e-3);

	printf("test: %d failed\n", failures);
	return failures != 0;
}
