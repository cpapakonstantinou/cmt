#ifndef __CMT_H__
#define __CMT_H__
/**
 * \brief Solutions of the coupled mode equations.
 * \file cmt.h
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

#include <cmath>
#include <complex>

namespace cmt
{
	using complex = std::complex<double>;

	/**
	 * The amplitudes a_j of the modes, scaled so that |a_j|^2 is the power, change along z by
	 * 
	 *   d a_j / dz = -i sgn(j) sum_k kappa_jk a_k exp(i (beta_j - beta_k) z)
	 * 
	 * with sgn(j) = -1 for a mode that travels along -z. The fields go as exp(i omega t - i beta z). Each function
	 * below is the solution for two modes over a length L, from the coefficients alone. Where they come from,
	 * a grating, a second guide or a susceptibility, and which solver gave the modes, makes no difference here.
	 */

	/// The amplitudes of the two modes where they leave, for the first one entering with 1 and the second one with 0
	struct Amplitudes
	{
		complex first;
		complex second;
	};

	/**
	 * \brief Two modes that travel along each other: the power goes back and forth between them
	 * 
	 * With s^2 = kappa_12 kappa_21 + delta^2
	 * 
	 *   a_1(L) = exp(i delta L) (cos(s L) - i delta / s sin(s L))
	 *   a_2(L) = -i kappa_21 exp(-i delta L) sin(s L) / s
	 * 
	 * \param kappa_12 coefficient of the second mode in the equation of the first one, in 1/m
	 * \param kappa_21 coefficient of the first mode in the equation of the second one, in 1/m
	 * \param delta half of the phase mismatch, (beta_1 - beta_2) / 2, in 1/m
	 * \param L length in meter
	 * \returns both amplitudes at z = L
	 */
	Amplitudes codirectional(complex kappa_12, complex kappa_21, complex delta, double L);

	/**
	 * \brief A mode and the one it is reflected into
	 * 
	 * With gamma^2 = kappa_12 kappa_21 - delta^2
	 * 
	 *   a_1(L) = exp(i delta L) gamma / (gamma cosh(gamma L) + i delta sinh(gamma L))
	 *   a_2(0) = -i kappa_21 sinh(gamma L) / (gamma cosh(gamma L) + i delta sinh(gamma L))
	 * 
	 * \param kappa_12 coefficient of the backward mode in the equation of the forward one, in 1/m
	 * \param kappa_21 coefficient of the forward mode in the equation of the backward one, in 1/m
	 * \param delta half of the phase mismatch that is left with the grating, in 1/m
	 * \param L length in meter
	 * \returns the forward amplitude at z = L, transmitted, and the backward one at z = 0, reflected
	 */
	Amplitudes contradirectional(complex kappa_12, complex kappa_21, complex delta, double L);

	/**
	 * \brief A mode driven by one that does not change
	 * 
	 *   a_2(L) = -i kappa_21 L exp(-i delta L) sin(delta L) / (delta L)
	 * 
	 * It is the limit of the other two for a small kappa_21 L, and the solution when a_1 is not depleted.
	 * 
	 * \param kappa_21 coefficient of the first mode in the equation of the second one, in 1/m
	 * \param delta half of the phase mismatch, in 1/m
	 * \param L length in meter
	 * \returns the amplitude at z = L
	 */
	complex driven(complex kappa_21, complex delta, double L);
}//namespace cmt

#endif //__CMT_H__
