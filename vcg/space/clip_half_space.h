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

#ifndef VCG_CLIP_HALF_SPACE_H
#define VCG_CLIP_HALF_SPACE_H

namespace vcg {

/// Whether points exactly on the clipping plane belong to the kept half-space.
enum class HalfSpaceBoundary { Open, Closed };

/// Position of the closing edge's intersection in a clipped polygon's output.
enum class ClosingEdgeOrder { BeforeFirst, AfterLast };

/** Traverse the part of an outline on the positive side of a plane.
 *
 * The input is an ordered convex polygon, a segment with two endpoints, or a
 * single point. An empty input emits nothing. signedDistance defines the plane
 * and its positive side. intersect(a, b, da, db) returns the intersection in
 * the caller's coordinate type and precision, with da and db the signed
 * distances of the edge's endpoints. emitPoint receives each kept vertex or
 * intersection. It must leave the input buffer intact.
 *
 * For a closed half-space, retain points on the plane and intersect only
 * strict sign changes so plane endpoints are emitted once. For an open
 * half-space, emit an intersection when exactly one endpoint is inside.
 * The closing edge is visited only for polygons. Selecting its emission
 * order preserves the first vertex where it matters for later triangulation.
 */
template <class Point, class Distance, class Intersection, class Emit>
void ClipOutlineByHalfSpace(const Point *points, int count,
                            HalfSpaceBoundary boundary, ClosingEdgeOrder order,
                            Distance signedDistance, Intersection intersect, Emit emitPoint)
{
    if (count <= 0)
        return;

    const bool includePlane = boundary == HalfSpaceBoundary::Closed;
    const auto inside = [includePlane](auto d) { return includePlane ? d >= 0 : d > 0; };
    // Visit each intersected edge exactly once. An inclusive boundary
    // already emits endpoints on the plane as vertices.
    const auto emitCrossing = [&](int a, int b, auto da, auto db) {
        const bool crossed = includePlane
            ? (da < 0 && db > 0) || (da > 0 && db < 0)
            : inside(da) != inside(db);
        if (crossed)
            emitPoint(intersect(points[a], points[b], da, db));
    };

    const auto firstDistance = signedDistance(points[0]);
    if (count > 2 && order == ClosingEdgeOrder::BeforeFirst)
        emitCrossing(count - 1, 0, signedDistance(points[count - 1]), firstDistance);

    auto distance = firstDistance;
    for (int i = 0; i < count; ++i) {
        if (inside(distance))
            emitPoint(points[i]);
        if (i + 1 < count) {
            const auto nextDistance = signedDistance(points[i + 1]);
            emitCrossing(i, i + 1, distance, nextDistance);
            distance = nextDistance;
        }
    }

    if (count > 2 && order == ClosingEdgeOrder::AfterLast)
        emitCrossing(count - 1, 0, distance, firstDistance);
}

} // namespace vcg
#endif
