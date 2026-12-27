/**
 * \brief Second and third harmonic of a guided slab mode.
 * \file harmonic.cc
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

#include <harmonic.h>

namespace cmt
{
	template<eim::Mode mode, Harmonic harmonic>
	requires (mode == eim::TE || harmonic == THG)
	HarmonicGeneration<mode, harmonic>::HarmonicGeneration(const eim::SlabMode<mode>& pump, const eim::SlabMode<mode>& response, double chi, std::optional<double> chi1122) :
	_pump(pump), 
	_response(response)
	{
		if (pump.W != response.W)
			throw std::invalid_argument("cmt: the slabs at the pump and at the harmonic differ");
		if (std::fabs(response.k0 / (double(harmonic) * pump.k0) - 1) > 1e-9)
			throw std::invalid_argument("cmt: the second mode is not at the wavelength of the harmonic");

		const double chi1111 = chi;
		const double cross = chi1122.value_or(chi / 3); // isotropic, Eqs. (4.2.2) and (4.2.4)
		const double scale = 1 / sqrt(pump.power()); // 1 W/m
		auto P = [&](double x) -> std::array<eim::field_t, 2>
		{
			const auto fields = pump(x);
			const eim::field_t Et = scale * fields.Et;
			if constexpr (harmonic == SHG)
				return {chi / 2 * Et * Et, 0.0}; // Eq. (2.7.9)
			else if constexpr (mode == eim::TE)
				return {chi / 4 * Et * Et * Et, 0.0}; // Eq. (1.2.13)
			else
			{
				const eim::field_t Ez = scale * fields.Fz;
				const eim::field_t EE = Et * Et + Ez * Ez;
				return {
					((chi1111 - 3 * cross) * Et * Et * Et + 3 * cross * Et * EE) / 4.0, 
					((chi1111 - 3 * cross) * Ez * Ez * Ez + 3 * cross * Ez * EE) / 4.0
				};
			}
		};
		_coupling = std::real(overlap<mode>(response, P, 0, response.W));
	}

	template<eim::Mode mode, Harmonic harmonic>
	requires (mode == eim::TE || harmonic == THG)
	double 
	HarmonicGeneration<mode, harmonic>::coupling() const
	{
		return _coupling;
	}

	template<eim::Mode mode, Harmonic harmonic>
	requires (mode == eim::TE || harmonic == THG)
	double 
	HarmonicGeneration<mode, harmonic>::mismatch() const
	{
		return double(harmonic) * _pump.k0 * (_pump.neff - _response.neff);
	}

	template<eim::Mode mode, Harmonic harmonic>
	requires (mode == eim::TE || harmonic == THG)
	double 
	HarmonicGeneration<mode, harmonic>::power(double pump, double length) const
	{
		return std::norm(driven(_coupling, mismatch() / 2, length)) * pow(pump, int(harmonic));
	}

	template class HarmonicGeneration<eim::TE, SHG>;
	template class HarmonicGeneration<eim::TE, THG>;
	template class HarmonicGeneration<eim::TM, THG>;
}//namespace cmt
