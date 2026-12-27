#ifndef __GRATING_H__
#define __GRATING_H__
/**
 * \brief Uniform Bragg grating.
 * \file grating.h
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

#include <cstddef>
#include <tuple>
#include <cmt.h>

namespace cmt
{
	/**
	 * \brief Uniform Bragg grating, a waveguide whose effective index has two values that alternate
	 * 
	 * The first section takes the part DC of the period and has the effective index n1, the second one has n2. The
	 * Fourier coefficient of the index at the order m of the grating is
	 * 
	 *   c_m = (n1 - n2) / (pi m) sin(pi m DC) exp(-i pi m DC)
	 * 
	 * and couples the forward mode to the backward one, |kappa| = k0 |c_m|. At the Bragg wavelength of that order,
	 * m lambda_B = 2 period neff,
	 * 
	 *   |kappa| = 2 |n1 - n2| / (m lambda_B) |sin(pi m DC)|
	 * 
	 * For m = 1 and DC = 1/2 it is 2 dn / lambda_B: the two interfaces of a period reflect dn / (2 neff) each. See
	 * L. Chrostowski and M. Hochberg, Silicon Photonics Design, on the uniform grating. dn is the whole step n2 - n1.
	 * 
	 * It holds for a weak grating, |n1 - n2| << neff, near the Bragg wavelength of the order.
	 */
	class Grating
	{
		double _period; ///< period in meter
		double _duty_cycle; ///< part of the period that the first section takes
		size_t _N; ///< number of periods
		complex _n1, _n2; ///< effective index of the sections
		int _order; ///< order of the grating
	public:

		/**
		 * \param period The period of the grating in meter
		 * \param duty_cycle The part of the period that the first section takes
		 * \param N The number of periods
		 * \param n1 Effective index of the first section, n - i alpha / (2 k0) with a loss alpha of the power
		 * \param n2 Effective index of the second section
		 * \param order The order of the grating that is near the wavelength of interest
		 */
		Grating(double period, double duty_cycle, size_t N, complex n1, complex n2, int order = 1);

		/// The effective index averaged over the period
		complex neff() const;

		/// The Bragg wavelength of the order in meter
		double bragg_wavelength() const;

		/**
		 * \brief The coupling coefficient at a wavelength
		 * \param wavelength Wavelength in meter
		 * \returns k0 c_m in 1/m, its phase is that of the reflection
		 */
		complex coupling(double wavelength) const;

		/// The detuning from the Bragg condition, beta - m pi / period, in 1/m
		complex detuning(double wavelength) const;

		/**
		 * \brief The reflected and the transmitted power and phases, between waveguides of the average index
		 * \param wavelength Wavelength in meter
		 * \returns R, T, reflection phase at the start and transmission phase at the end, as Bragg of tmm
		 */
		std::tuple<double, double, double, double> scattering_coefficients(double wavelength) const;
	};
}//namespace cmt

#endif //__GRATING_H__
