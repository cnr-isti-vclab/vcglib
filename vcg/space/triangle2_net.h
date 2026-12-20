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
#ifndef __VCG_TRIANGLE2_NET_H__
#define __VCG_TRIANGLE2_NET_H__

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

#include <vcg/space/box2.h>
#include <vcg/space/convex_hull2.h>
#include <vcg/space/intersection2.h>
#include <vcg/space/triangle2.h>

namespace vcg {

/** Overlaps among many triangles in the plane, and the splitting of an unfolded net.

An unfolded net (a paper pattern, or a chart laid out face by face) places every face of a
mesh in the plane, each one hinged to the face it was unfolded from: the hinges form a tree,
or a forest when there are several pieces. A net is usable only if no two of its faces
overlap. OverlappingPairs() finds the faces that do, with TriangleTriangleOverlap2D (contact
along an edge or at a vertex is allowed, containment is not), and SplitOverlappingNet() cuts
hinges until no piece overlaps itself. Pieces are not moved: separating them in the plane is
left to a packer.
*/
template <class SCALAR_TYPE>
class Triangle2Net
{
public:
    typedef SCALAR_TYPE ScalarType;
    typedef Triangle2<ScalarType> Triangle2x;

    /// The pairs (i, j), i < j, of triangles whose interiors overlap by more than `tolerance`,
    /// a length in the triangles' units (see TriangleTriangleOverlap2D). With `group`, only
    /// triangles with the same group value are compared, so overlaps between different pieces
    /// of a net are ignored. Triangles are swept in order of their leftmost x and compared only
    /// while their bounding boxes meet, so the cost is close to linear for a spread-out layout.
    static std::vector<std::pair<int, int>> OverlappingPairs(const std::vector<Triangle2x> &tris,
                                                             const ScalarType tolerance,
                                                             const std::vector<int> *group = nullptr)
    {
        if (group != nullptr && group->size() != tris.size())
            throw std::invalid_argument("Triangle2Net: one group per triangle is needed");
        const int n = int(tris.size());
        std::vector<Box2<ScalarType>> box(n);
        for (int i = 0; i < n; ++i)
            for (int k = 0; k < 3; ++k)
                box[i].Add(tris[i].P(k));
        std::vector<int> order(n);
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(),
                  [&](int a, int b) { return box[a].min.X() < box[b].min.X(); });

        std::vector<std::pair<int, int>> pairs;
        for (int ia = 0; ia < n; ++ia) {
            const int a = order[ia];
            for (int ib = ia + 1; ib < n && box[order[ib]].min.X() <= box[a].max.X(); ++ib) {
                const int b = order[ib];
                if (group != nullptr && (*group)[a] != (*group)[b])
                    continue;
                if (box[b].min.Y() > box[a].max.Y() || box[a].min.Y() > box[b].max.Y())
                    continue;
                if (TriangleTriangleOverlap2D(tris[a], tris[b], tolerance))
                    pairs.push_back({std::min(a, b), std::max(a, b)});
            }
        }
        return pairs;
    }

    /// Cuts hinges of a net until no piece has two overlapping triangles.
    ///
    /// `parent[i]` is the triangle that triangle i is hinged to, or -1 for the root of a piece;
    /// it must describe a forest (no cycles), else std::invalid_argument is thrown. For every
    /// overlapping pair inside one piece, the hinge halfway along the tree path between the two
    /// triangles is cut, which separates them while keeping both halves as large as possible;
    /// the pairs are then found again, until none is left. A cut sets `parent[i]` to -1, so on
    /// return `parent` describes the pieces, and `pieceOf[i]` numbers them from 0 in the order
    /// of their roots. Returns the number of pieces.
    static int SplitOverlappingNet(const std::vector<Triangle2x> &tris,
                                   std::vector<int> &parent,
                                   const ScalarType tolerance,
                                   std::vector<int> &pieceOf)
    {
        const int n = int(tris.size());
        if (int(parent.size()) != n)
            throw std::invalid_argument("Triangle2Net: one parent per triangle is needed");
        for (int i = 0; i < n; ++i) {
            if (parent[i] < -1 || parent[i] >= n)
                throw std::invalid_argument("Triangle2Net: parent index out of range");
            int steps = 0;
            for (int x = i; x != -1; x = parent[x])
                if (++steps > n)
                    throw std::invalid_argument("Triangle2Net: the parents form a cycle");
        }

        for (;;) {
            LabelPieces(parent, pieceOf);
            const std::vector<std::pair<int, int>> pairs = OverlappingPairs(tris, tolerance, &pieceOf);
            if (pairs.empty())
                break;
            for (const std::pair<int, int> &p : pairs) {
                const std::vector<int> pathA = PathToRoot(parent, p.first);
                const std::vector<int> pathB = PathToRoot(parent, p.second);
                if (pathA.back() != pathB.back())
                    continue; // an earlier cut of this round already separated them
                // Drop the common part of the two paths: what is left are the triangles below
                // the lowest common ancestor, each standing for the hinge to its parent.
                size_t common = 0;
                while (common < pathA.size() && common < pathB.size()
                       && pathA[pathA.size() - 1 - common] == pathB[pathB.size() - 1 - common])
                    ++common;
                const size_t da = pathA.size() - common, db = pathB.size() - common;
                const size_t mid = (da + db) / 2;
                const int cut = (mid < da) ? pathA[mid] : pathB[da + db - 1 - mid];
                parent[cut] = -1;
            }
        }
        return pieceOf.empty() ? 0 : 1 + *std::max_element(pieceOf.begin(), pieceOf.end());
    }

    /// Numbers the pieces of the forest `parent` from 0, in the order of their roots, and
    /// writes each triangle's piece to `pieceOf`. The forest must have no cycle. Returns the
    /// number of pieces.
    static int LabelPieces(const std::vector<int> &parent, std::vector<int> &pieceOf)
    {
        const int n = int(parent.size());
        std::vector<int> rootPiece(n, -1);
        int count = 0;
        for (int i = 0; i < n; ++i)
            if (parent[i] == -1)
                rootPiece[i] = count++;
        pieceOf.assign(n, -1);
        for (int i = 0; i < n; ++i) {
            int r = i;
            while (parent[r] != -1)
                r = parent[r];
            pieceOf[i] = rootPiece[r];
        }
        return count;
    }

    /// The fraction of paper a net covers: the area of its triangles over the summed areas of the
    /// smallest rectangles around each of its pieces (ConvexHull2::MinAreaRectangle), the pieces
    /// numbered by `pieceOf` as LabelPieces() does. Packing gaps between pieces are not counted.
    /// 1 for a rectangle; 0 for no area.
    static ScalarType Coverage(const std::vector<Triangle2x> &tris, const std::vector<int> &pieceOf)
    {
        if (pieceOf.size() != tris.size())
            throw std::invalid_argument("Triangle2Net: one piece per triangle is needed");
        const int pieces = pieceOf.empty() ? 0 : 1 + *std::max_element(pieceOf.begin(), pieceOf.end());
        std::vector<std::vector<Point2<ScalarType>>> corners(static_cast<size_t>(pieces));
        ScalarType area = 0, rectangles = 0;
        for (size_t i = 0; i < tris.size(); ++i) {
            area += std::abs((tris[i].P(1) - tris[i].P(0)) ^ (tris[i].P(2) - tris[i].P(0))) / 2;
            for (int k = 0; k < 3; ++k)
                corners[size_t(pieceOf[i])].push_back(tris[i].P(k));
        }
        for (const auto &c : corners)
            rectangles += ConvexHull2<ScalarType>::MinAreaRectangle(ConvexHull2<ScalarType>::Hull(c));
        return rectangles > 0 ? area / rectangles : 0;
    }

private:
    /// The triangles from `i` up to the root of its piece, both included.
    static std::vector<int> PathToRoot(const std::vector<int> &parent, int i)
    {
        std::vector<int> path;
        for (; i != -1; i = parent[i])
            path.push_back(i);
        return path;
    }
};

} // namespace vcg

#endif // __VCG_TRIANGLE2_NET_H__
