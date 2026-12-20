/****************************************************************************
* VCGLib                                                            o o     *
* Visual and Computer Graphics Library                            o     o   *
*                                                                _   O  _   *
* Copyright(C) 2004-2026                                           \/)\/    *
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

#ifndef VCG_CONVEX_HULL2_H
#define VCG_CONVEX_HULL2_H

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

#include <vcg/space/point2.h>

namespace vcg {

/** The convex hull of points in the plane, and the smallest rectangle around it.

Hull() is Andrew's monotone chain; MinAreaRectangle() measures the rectangle of least area, in
any orientation, that encloses a convex polygon: one of its sides lies along a side of the
polygon (Freeman and Shapira, 1975), so every side is tried.
*/
template <class SCALAR_TYPE>
class ConvexHull2
{
public:
    typedef SCALAR_TYPE ScalarType;
    typedef Point2<ScalarType> Point2x;

    /// The convex hull of `points`, counter-clockwise, without repeated or collinear points.
    /// Fewer than three distinct points bound no area and come back sorted, without repeats.
    static std::vector<Point2x> Hull(std::vector<Point2x> points)
    {
        std::sort(points.begin(), points.end(), [](const Point2x &a, const Point2x &b) {
            return a.X() < b.X() || (a.X() == b.X() && a.Y() < b.Y());
        });
        points.erase(std::unique(points.begin(), points.end()), points.end());
        if (points.size() < 3)
            return points;
        // Twice the signed area of (o, a, b), in double so that float points keep their sign.
        const auto cross = [](const Point2x &o, const Point2x &a, const Point2x &b) {
            return double(a.X() - o.X()) * double(b.Y() - o.Y()) - double(a.Y() - o.Y()) * double(b.X() - o.X());
        };
        std::vector<Point2x> hull(2 * points.size());
        size_t k = 0;
        for (const Point2x &p : points) {
            while (k >= 2 && cross(hull[k - 2], hull[k - 1], p) <= 0.0)
                --k;
            hull[k++] = p;
        }
        const size_t lower = k + 1;
        for (size_t i = points.size() - 1; i-- > 0;) {
            while (k >= lower && cross(hull[k - 2], hull[k - 1], points[i]) <= 0.0)
                --k;
            hull[k++] = points[i];
        }
        hull.resize(k - 1);
        return hull;
    }

    /// The area of the smallest rectangle that encloses the convex polygon `hull` (as Hull()
    /// returns it), and in `angle`, when given, the direction of one of its sides, in radians
    /// from the x axis. Every side of the polygon is tried, so the cost is quadratic in the number
    /// of its corners. A polygon of fewer than three corners has area 0, and angle 0.
    static ScalarType MinAreaRectangle(const std::vector<Point2x> &hull, ScalarType *angle = nullptr)
    {
        ScalarType best = hull.size() < 3 ? 0 : std::numeric_limits<ScalarType>::max();
        ScalarType bestAngle = 0;
        for (size_t i = 0; i < hull.size() && hull.size() >= 3; ++i) {
            const Point2x u = Normalized(hull[(i + 1) % hull.size()] - hull[i]), v(-u.Y(), u.X());
            // Both sides of the side are measured: a side between two corners that differ only
            // by rounding has an arbitrary direction, and the polygon is not on its left.
            ScalarType minU = 0, maxU = 0, minV = 0, maxV = 0;
            for (const Point2x &p : hull) {
                const Point2x d = p - hull[i];
                minU = std::min(minU, d * u);
                maxU = std::max(maxU, d * u);
                minV = std::min(minV, d * v);
                maxV = std::max(maxV, d * v);
            }
            if ((maxU - minU) * (maxV - minV) < best) {
                best = (maxU - minU) * (maxV - minV);
                bestAngle = std::atan2(u.Y(), u.X());
            }
        }
        if (angle != nullptr)
            *angle = bestAngle;
        return best;
    }
};

} // namespace vcg

#endif // VCG_CONVEX_HULL2_H
