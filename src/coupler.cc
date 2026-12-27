/**
 * \brief Coupling between two parallel guides.
 * \file coupler.cc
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

#include <coupler.h>

namespace cmt
{
	/// The coefficient of the mode of the guide in the equation of the other one, whose core is at the distance shift
	template<eim::Mode mode>
	static double 
	core(const eim::SlabMode<mode>& other, const eim::SlabMode<mode>& guide, double shift)
	{
		// e_other^* . e_guide over the core of the guide, by the overlap with the mode of the guide
		const double contrast = pow(guide.n2, 2) - pow(guide.n1, 2);
		auto P = [&](double x) -> std::array<eim::field_t, 2>
		{
			const auto fields = other(x + shift);
			return {contrast * fields.Et, contrast * fields.Fz};
		};
		return std::real(overlap<mode>(guide, P, 0, guide.W)) / sqrt(other.power());
	}

	template<eim::Mode mode>
	Coupler<mode>::Coupler(const eim::SlabMode<mode>& first, const eim::SlabMode<mode>& second, double gap) :
	_first(first), 
	_second(second)
	{
		if (std::fabs(first.k0 / second.k0 - 1) > 1e-9)
			throw std::invalid_argument("cmt: the modes of the two guides are at different wavelengths");
		if (first.n1 != first.n3 || second.n1 != second.n3 || first.n1 != second.n1)
			throw std::invalid_argument("cmt: the medium around the two cores differs");
		if (gap <= 0)
			throw std::invalid_argument("cmt: the two cores touch");

		const double kappa_12 = core<mode>(first, second, first.W + gap);
		const double kappa_21 = core<mode>(second, first, -(first.W + gap));
		_coupling = sqrt(std::fabs(kappa_12 * kappa_21));
	}

	template<eim::Mode mode>
	double 
	Coupler<mode>::coupling() const
	{
		return _coupling;
	}

	template<eim::Mode mode>
	double 
	Coupler<mode>::mismatch() const
	{
		return _first.k0 * (_first.neff - _second.neff);
	}

	template<eim::Mode mode>
	double 
	Coupler<mode>::coupling_length() const
	{
		return eim::pi / (2 * std::hypot(_coupling, mismatch() / 2));
	}

	template<eim::Mode mode>
	std::tuple<double, double> 
	Coupler<mode>::power(double length) const
	{
		const auto [first, second] = codirectional(_coupling, _coupling, mismatch() / 2, length);
		return {std::norm(first), std::norm(second)};
	}

	template<eim::Mode mode>
	std::tuple<double, double> 
	Coupler<mode>::supermodes() const
	{
		const double mean = (_first.neff + _second.neff) / 2;
		const double split = std::hypot(_coupling, mismatch() / 2) / _first.k0;
		return {mean + split, mean - split};
	}

	template class Coupler<eim::TE>;
	template class Coupler<eim::TM>;
}//namespace cmt
