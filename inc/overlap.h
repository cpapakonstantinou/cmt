#ifndef __OVERLAP_H__
#define __OVERLAP_H__
/**
 * \brief The coupling coefficient between modes of a slab.
 * \file overlap.h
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

#include <array>
#include <functional>
#include <slab.h>

namespace cmt
{
	/// The polarization P / eps0 across the slab (TE: along y, TM: along x) and along the propagation, in V/m
	using Polarization = std::function<std::array<eim::field_t, 2>(double)>;

	/**
	 * \brief What a polarization of the medium adds to the amplitude of a mode
	 * 
	 * By Lorentz reciprocity between the mode e and the field that P radiates
	 * 
	 *   kappa = omega / 4 integral of e^* . P dx,   d a / dz = -i kappa exp(i (beta - beta_P) z)
	 * 
	 * with e scaled to 1 W/m and P going as exp(-i beta_P z). A change of the permittivity is P = (eps' - eps) e_k,
	 * and kappa the coupling coefficient of the mode k.
	 * 
	 * \param e the mode, with its wavelength and thickness in meter
	 * \param P the polarization over eps0 at a position of the mode
	 * \param from first position where P is not zero
	 * \param to last position where P is not zero. The mode and P must be smooth in between.
	 * \returns kappa in 1/m times the root of W/m
	 */
	template<eim::Mode mode>
	eim::field_t overlap(const eim::SlabMode<mode>& e, const Polarization& P, double from, double to);
}//namespace cmt

#endif //__OVERLAP_H__
