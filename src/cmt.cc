/**
 * \brief Solutions of the coupled mode equations.
 * \file cmt.cc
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

namespace cmt
{
	static constexpr complex i(0.0, 1.0);

	/// sin(x) / x
	static complex 
	sinc(complex x)
	{
		return (std::abs(x) < 1e-4) ? 1.0 - x * x / 6.0 : std::sin(x) / x;
	}

	Amplitudes 
	codirectional(complex kappa_12, complex kappa_21, complex delta, double L)
	{
		const complex s = std::sqrt(kappa_12 * kappa_21 + delta * delta);
		const complex sin_s = L * sinc(s * L); // sin(s L) / s
		return {
			std::exp(i * delta * L) * (std::cos(s * L) - i * delta * sin_s), 
			-i * kappa_21 * std::exp(-i * delta * L) * sin_s
		};
	}

	Amplitudes 
	contradirectional(complex kappa_12, complex kappa_21, complex delta, double L)
	{
		// Both divided by cosh(gamma L), which overflows for a long grating. The root has a real part >= 0.
		const complex gamma = std::sqrt(kappa_12 * kappa_21 - delta * delta);
		const complex decay = std::exp(-gamma * L);
		const complex sech = 2.0 * decay / (1.0 + decay * decay);
		const complex tanh_gamma = (std::abs(gamma * L) < 1e-4) ? // tanh(gamma L) / gamma
			L * (1.0 - gamma * gamma * L * L / 3.0) : (1.0 - decay * decay) / (1.0 + decay * decay) / gamma;
		const complex denominator = 1.0 + i * delta * tanh_gamma;
		return {std::exp(i * delta * L) * sech / denominator, -i * kappa_21 * tanh_gamma / denominator};
	}

	complex 
	driven(complex kappa_21, complex delta, double L)
	{
		return -i * kappa_21 * L * std::exp(-i * delta * L) * sinc(delta * L);
	}
}//namespace cmt
