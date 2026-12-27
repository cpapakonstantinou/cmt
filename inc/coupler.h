#ifndef __COUPLER_H__
#define __COUPLER_H__
/**
 * \brief Coupling between two parallel guides.
 * \file coupler.h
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

#include <tuple>
#include <cmt.h>
#include <overlap.h>

namespace cmt
{
	/**
	 * \brief Two parallel slab guides, with one medium around both cores
	 * 
	 *  x ^
	 *    | n
	 *    | n_2, W_2
	 *    | n          <- gap
	 *    | n_1, W_1
	 *    | n
	 *    +-------------> z
	 * 
	 * Each guide alone has its mode. The core of the other guide is the perturbation,
	 * 
	 *   kappa_12 = omega eps0 / 4 (n_2^2 - n^2) integral of e_1^* . e_2 over the core of guide 2
	 * 
	 * and kappa_21 the same with the guides exchanged. For equal guides the two are equal. For others the theory gives
	 * them different, by an amount that goes with beta_1 - beta_2, and the root of the product is used for both, so that
	 * the power is conserved.
	 * 
	 * For equal guides the power goes over as sin^2(kappa L) and stays as cos^2(kappa L), Eqs. (4.1) and (4.2) of
	 * L. Chrostowski and M. Hochberg, Silicon Photonics Design, where the coefficient is C and comes from the
	 * supermodes.
	 * 
	 * It holds for a gap that is wide against the decay of the modes. The modes of the two guides are not orthogonal,
	 * which is left out, as is the change of each beta by the other core.
	 * 
	 * \tparam mode TE or TM
	 */
	template<eim::Mode mode>
	class Coupler
	{
		eim::SlabMode<mode> _first; ///< The mode of the first guide alone
		eim::SlabMode<mode> _second; ///< The mode of the second guide alone
		double _coupling; ///< The coupling coefficient
	public:

		/**
		 * \param first The mode of the first guide alone, with lambda and W in meter
		 * \param second The mode of the second guide alone, at the same wavelength
		 * \param gap Distance between the cores in meter
		 * \throws std::invalid_argument when the wavelengths or the media around the cores differ
		 */
		Coupler(const eim::SlabMode<mode>& first, const eim::SlabMode<mode>& second, double gap);

		/// The coupling coefficient in 1/m
		double coupling() const;

		/// The phase mismatch beta_1 - beta_2 in 1/m
		double mismatch() const;

		/// The length after which the most power is in the second guide, in meter
		double coupling_length() const;

		/**
		 * \brief The power in each guide after a length, for 1 in the first guide
		 * \param length Length in meter
		 * \returns through, cross: the power in the first and in the second guide
		 */
		std::tuple<double, double> power(double length) const;

		/**
		 * \brief The effective indices of the two supermodes
		 * 
		 *   (neff_1 + neff_2) / 2 +- sqrt(((neff_1 - neff_2) / 2)^2 + (kappa / k0)^2)
		 * 
		 * \returns the larger one and the smaller one
		 */
		std::tuple<double, double> supermodes() const;
	};
}//namespace cmt

#endif //__COUPLER_H__
