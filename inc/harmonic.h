#ifndef __CMT_HARMONIC_H__
#define __CMT_HARMONIC_H__

/**
 * \brief Second and third harmonic of a guided slab mode.
 * \file harmonic.h The harmonic by coupled mode theory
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

#include <optional>
#include <cmt.h>
#include <overlap.h>

namespace cmt
{
	/**
	 * \brief The harmonic of the pump, the value is the number of pump fields that drive it
	 */
	enum Harmonic : uint8_t
	{
		SHG = 2, ///< second harmonic generation, chi2
		THG = 3 ///< third harmonic generation, chi3
	};

	/**
	 * \brief The harmonic that a guided mode of a slab generates in a guided mode of the same slab
	 * 
	 * The equations cited are those of R. W. Boyd, Nonlinear Optics, 3rd ed. The pump is not depleted (Section
	 * 2.2.1), and its field is the linear one. It drives in the core the polarization
	 * 
	 *   P(2 omega) = eps0 chi2 E^2 / 2, Eq. (2.7.9) with chi2 = 2 deff, Eq. (1.5.20)
	 *   P(3 omega) = eps0 chi3 E^3 / 4, Eq. (1.2.13)
	 * 
	 * For TE, chi is the element yyy or yyyy and P is along E. For TM, E has a component across the slab and one
	 * along the propagation, and
	 * 
	 *   P_i = eps0 ((chi1111 - 3 chi1122) E_i^3 + 3 chi1122 E_i (E.E)) / 4,
	 * 
	 * which is a cubic crystal with its axes along x, y and z, or with chi1122 = chi1111 / 3 an isotropic medium,
	 * Eqs. (4.2.2) and (4.2.4). The second harmonic of a TM pump takes elements of chi2 that depend on the
	 * crystal, it does not compile.
	 * 
	 * With m the harmonic and the modes scaled to 1 W/m, P adds to the amplitude of the harmonic
	 * 
	 *   d a_m / dz = -i kappa a_1^m exp(-i Delta k z),   Delta k = m beta_1 - beta_m
	 * 
	 * with kappa from overlap.h, so that after a length L, with the same sinc^2 as for plane waves, Eq. (2.2.18),
	 * 
	 *   P_m = kappa^2 P_1^m L^2 sinc^2(Delta k L / 2)
	 * 
	 * The harmonic builds up over the coherence length pi / |Delta k| and is taken down again over the next one.
	 * It holds while kappa L P_1^((m - 1) / 2) is small against 1, and with it the part of the pump that is converted.
	 * The change of neff with the intensity of the pump, by the same chi3, is not included.
	 * 
	 * \tparam mode TE or TM, of both modes
	 * \tparam harmonic SHG or THG
	 */
	template<eim::Mode mode, Harmonic harmonic>
	requires (mode == eim::TE || harmonic == THG)
	class HarmonicGeneration
	{
		eim::SlabMode<mode> _pump; ///< The mode at the pump
		eim::SlabMode<mode> _response; ///< The mode at the harmonic
		double _coupling; ///< The coupling coefficient
	public:

		/**
		 * \brief Construct from the modes at the two frequencies, each with the refractive indices there
		 * 
		 * \param pump The mode of the pump, with lambda and W in meter
		 * \param response The mode of the same slab at the wavelength of the pump divided by the harmonic, of any order
		 * \param chi Susceptibility of the core, m/V for SHG, m^2/V^2 for THG
		 * \param chi1122 For TM, the element 1122. Left out, the core is isotropic: chi / 3.
		 * \throws std::invalid_argument when the widths or the wavelengths of the modes do not belong together
		 */
		HarmonicGeneration(const eim::SlabMode<mode>& pump, const eim::SlabMode<mode>& response, double chi, std::optional<double> chi1122 = std::nullopt);

		/// The coupling coefficient kappa, in 1/m for a pump of 1 W/m
		double coupling() const;

		/// The phase mismatch Delta k in 1/m
		double mismatch() const;

		/**
		 * \brief The power in the mode of the harmonic
		 * \param pump Power per length along y in the mode of the pump, in W/m
		 * \param length Length along the propagation in meter
		 * \returns power per length along y in W/m
		 */
		double power(double pump, double length) const;
	};
}//namespace cmt

#endif //__CMT_HARMONIC_H__
