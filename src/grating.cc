/**
 * \brief Uniform Bragg grating.
 * \file grating.cc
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
#include <stdexcept>

namespace cmt
{
	static constexpr double pi = M_PI;
	static constexpr complex i(0.0, 1.0);

	Grating::Grating(double period, double duty_cycle, size_t N, complex n1, complex n2, int order) :
	_period(period), 
	_duty_cycle(duty_cycle), 
	_N(N), 
	_n1(n1), 
	_n2(n2), 
	_order(order)
	{
		if (order < 1)
			throw std::invalid_argument("cmt: the order of a grating starts at 1");
		if (duty_cycle < 0 || duty_cycle > 1)
			throw std::invalid_argument("cmt: the duty cycle is between 0 and 1");
	}

	complex 
	Grating::neff() const
	{
		return _n1 * _duty_cycle + _n2 * (1 - _duty_cycle);
	}

	double 
	Grating::bragg_wavelength() const
	{
		return 2 * _period * neff().real() / _order;
	}

	complex 
	Grating::coupling(double wavelength) const
	{
		const double phase = pi * _order * _duty_cycle;
		return 2 * pi / wavelength * (_n1 - _n2) / (pi * _order) * sin(phase) * std::exp(-i * phase);
	}

	complex 
	Grating::detuning(double wavelength) const
	{
		return 2 * pi / wavelength * neff() - pi * _order / _period;
	}

	std::tuple<double, double, double, double> 
	Grating::scattering_coefficients(double wavelength) const
	{
		const double L = _N * _period;
		// c_-m couples the backward mode to the forward one: the same with the other sign of the phase
		const complex kappa = coupling(wavelength);
		const complex back = kappa * std::exp(2.0 * i * (pi * _order * _duty_cycle));
		const auto [forward, r] = contradirectional(back, kappa, detuning(wavelength), L);
		const complex t = forward * std::exp(-i * (2 * pi / wavelength) * neff() * L);
		return {std::norm(r), std::norm(t), std::arg(r), std::arg(t)};
	}
}//namespace cmt
