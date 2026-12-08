/****************************************************************************
* VCGLib                                                            o o     *
* Visual and Computer Graphics Library                            o     o   *
*                                                                _   O  _   *
* Copyright(C) 2004-2016                                           \/)\/    *
* Visual Computing Lab                                            /\/|      *
* ISTI - Italian National Research Council                           |      *
*                                                                    \      *
* All rights reserved.                                                      *
*                                                                           *
* This program is free software; you can redistribute it and/or modify      *
* it under the terms of the GNU General Public License as published by      *
* the Free Software Foundation; either version 2 of the License, or         *
* (at your option) any later version.                                       *
*                                                                           *
* This program is distributed in the hope that it will be useful,           *
* but WITHOUT ANY WARRANTY; without even the implied warranty of            *
* MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the             *
* GNU General Public License (http://www.gnu.org/licenses/gpl.txt)          *
* for more details.                                                         *
*                                                                           *
****************************************************************************/

#ifndef VCG_POINT_MATCHING_SCALE
#define VCG_POINT_MATCHING_SCALE

#include <vcg/math/matrix44.h>
#include <vcg/space/point3.h>
#include <vcg/space/box3.h>
#include <wrap/newuoa/include/newuoa.h>

namespace vcg {

template <class Scalar>
struct RotoTranslation
{
	RotoTranslation(){}
	Scalar _v[6];
	void toMatrix(vcg::Matrix44<Scalar> & m)
	{
		vcg::Matrix44<Scalar> rot,tra;
		rot.FromEulerAngles(_v[0],_v[1],_v[2]);
		tra.SetTranslate(vcg::Point3<Scalar>(_v[3],_v[4],_v[5]));
		m = tra * rot;
	}
};

/**
 * Least-squares fits of a uniform scaling, alone or with a rototranslation, that
 * brings a set of moving points onto their fixed partners, minimized numerically
 * with NEWUOA. Every call works on its arguments only (no static state), so
 * concurrent calls from different threads are safe.
 */
class PointMatchingScale {
public:
	/**
	 * Compute a scaling transformation that bring PMov point as close as possible to Pfix
	 * Pfix[i] is the partner of Pmov[i]; the scaling is centered on the center of
	 * Pmov's bounding box, so res = translate(c*(1-s)) * scale(s).
	 */
	static void computeScalingMatchMatrix(
			vcg::Matrix44d &res,
			std::vector<vcg::Point3d> &Pfix,
			std::vector<vcg::Point3d> &Pmov)
	{
		const vcg::Point3d c = movCenter(Pmov);
		auto errorScale = [&](int n, double *x) {
			assert(n==1); (void)n;
			double dist = 0;
			for (size_t i = 0; i < Pmov.size(); ++i)
				dist += vcg::SquaredDistance((Pmov[i]-c)*(*x)+c, Pfix[i]);
			return dist;
		};

		double scale = 1.0;
		min_newuoa(1,&scale,errorScale);

		res.SetTranslate( c*(1.0-scale));
		res[0][0] = res[1][1] = res[2][2] = scale;
	}

	/**
	 * Compute a rototranslation + scaling transformation that bring PMov point as close as possible to Pfix
	 * Pfix[i] is the partner of Pmov[i]. res = R * S, where S scales by s about the
	 * center of Pmov's bounding box and R is the rototranslation (Euler angles plus
	 * translation, see RotoTranslation) found together with s.
	 */
	static void computeRotoTranslationScalingMatchMatrix(
			vcg::Matrix44d &res,
			std::vector<vcg::Point3d> &Pfix,
			std::vector<vcg::Point3d> &Pmov)
	{
		const vcg::Point3d c = movCenter(Pmov);
		auto errorRotoTranslationScale = [&](int n, double *x) {
			assert(n==7); (void)n;
			vcg::Matrix44d m;
			toRotoTranslation(x+1, m);
			double dist = 0;
			for (size_t i = 0; i < Pmov.size(); ++i)
				dist += vcg::SquaredDistance(m*((Pmov[i]-c)*(x[0])+c), Pfix[i]);
			return dist;
		};

		double x[7]={1.0,0.0,0.0,0.0,0.0,0.0,0.0};
		min_newuoa(7,&x[0],errorRotoTranslationScale);

		// rtm = rototranslation
		vcg::Matrix44d rtm;
		toRotoTranslation(x+1, rtm);

		// res= scaling w.r.t. barycenter
		res.SetTranslate( c*(1.0-x[0]));
		res[0][0] = res[1][1] = res[2][2] = x[0];
		res = rtm*res;
	}

private:
	/// Center of the bounding box of pts: the fixed point of the fitted scaling.
	static vcg::Point3d movCenter(const std::vector<vcg::Point3d> &pts)
	{
		vcg::Box3d b;
		for (const vcg::Point3d &p : pts)
			b.Add(p);
		return b.Center();
	}

	/// Builds into m the rototranslation of the six NEWUOA unknowns v (three Euler angles, then the translation).
	static void toRotoTranslation(const double *v, vcg::Matrix44d &m)
	{
		RotoTranslation<double> rt;
		for (unsigned int i = 0; i < 6; ++i)
			rt._v[i] = v[i];
		rt.toMatrix(m);
	}
};

}

#endif
