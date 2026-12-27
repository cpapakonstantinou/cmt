/**
 * \brief The coupling coefficient between modes of a slab.
 * \file overlap.cc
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

#include <overlap.h>

namespace cmt
{
	template<eim::Mode mode>
	eim::field_t 
	overlap(const eim::SlabMode<mode>& e, const Polarization& P, double from, double to)
	{
		auto integrand = [&](double x)
		{
			const auto fields = e(x);
			const auto [Pt, Pz] = P(x);
			if constexpr (mode == eim::TE) // Hz is not an electric field
				return std::conj(fields.Et) * Pt;
			else // (mode == eim::TM)
				return std::conj(fields.Et) * Pt + std::conj(fields.Fz) * Pz;
		};

		// Simpson's rule
		constexpr int N = 2000;
		const double h = (to - from) / N;
		eim::field_t sum = integrand(from) + integrand(to);
		for (int k = 1; k < N; k++)
			sum += (k % 2 ? 4.0 : 2.0) * integrand(from + k * h);

		const double omega = eim::c * e.k0;
		return omega / 4 * eim::eps0 * sum * h / 3.0 / sqrt(e.power());
	}

	template eim::field_t overlap<eim::TE>(const eim::SlabMode<eim::TE>&, const Polarization&, double, double);
	template eim::field_t overlap<eim::TM>(const eim::SlabMode<eim::TM>&, const Polarization&, double, double);
}//namespace cmt
