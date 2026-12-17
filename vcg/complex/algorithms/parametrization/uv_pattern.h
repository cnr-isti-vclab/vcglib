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

#ifndef VCG_COMPLEX_ALGORITHMS_PARAMETRIZATION_UV_PATTERN_H
#define VCG_COMPLEX_ALGORITHMS_PARAMETRIZATION_UV_PATTERN_H

#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

#include <vcg/complex/algorithms/mesh_assert.h>
#include <vcg/complex/algorithms/parametrization/uv_utils.h>
#include <vcg/complex/algorithms/update/topology.h>
#include <vcg/simplex/face/topology.h>
#include <vcg/space/intersection2.h>

namespace vcg {
namespace tri {

/** A UV layout read as a pattern to cut out and assemble, as paper or fabric.

Each UV chart is a piece. Every side of every face is one of three kinds:
- a **border** of the mesh: cut, and glued to nothing;
- a **seam**: an edge shared in 3D whose two sides have different UV, so it is cut, and the
  side across it (its partner, in the same or another chart) is where it is glued back; the
  two copies carry the same label;
- a **fold**: an edge inside a chart, folded by its dihedral angle.

Nothing here depends on how the layout was made: it reads the per-wedge texture coordinates
and the 3D positions. Each chart also gets its scale (UV length per 3D length) and how far its
edges depart from that scale, so a caller printing at true size can tell an isometric chart
(an unfolded one, stretch 0) from a distorted one. Glue tabs are placed by PlaceTabs.

The printed side of a piece is the outside of the surface, when the faces are counter-clockwise
in UV. A fold with a positive dihedral angle (a convex edge) then folds away from the viewer, a
mountain fold; a negative one is a valley fold.
*/
template <class MeshType>
class UVPattern
{
public:
    typedef typename MeshType::ScalarType ScalarType;
    typedef typename MeshType::FaceType FaceType;
    typedef vcg::Point2<ScalarType> Point2x;
    typedef vcg::Box2<ScalarType> Box2x;
    typedef vcg::Triangle2<ScalarType> Triangle2x;

    enum class SideKind { Border, Seam, Fold };

    /// One side of a face in the layout: side `edge` of face `face` (indices in m.face), from
    /// UV `a` (at wedge `edge`) to `b` (at the next wedge).
    struct Side
    {
        int face = -1;
        int edge = -1;
        int chart = -1;
        SideKind kind = SideKind::Border;
        int partner = -1;         ///< Seam: index of the other copy in the side list.
        int label = 0;            ///< Seam: from 1, the same on both copies; 0 otherwise.
        ScalarType dihedral = 0;  ///< Fold: signed dihedral angle in radians, positive if convex.
        Point2x a, b;
    };

    /// A chart of the layout, that is one piece of the pattern.
    struct Chart
    {
        int faceNum = 0;
        ScalarType uvPer3D = 0;   ///< Total UV length of its face sides over their 3D length.
        ScalarType stretch = 0;   ///< Largest |UV length / (3D length * uvPer3D) - 1| of a side.
        Box2x box;                ///< UV bounding box.
    };

    /// A glue tab: the trapezoid a, b, c, d outside side `side`, whose a and b are the side's ends.
    struct Tab
    {
        int side = -1;
        std::array<Point2x, 4> corner;
    };

    /// Classifies every side of every face, pairs and labels the seams, and measures the charts.
    ///
    /// Fills `sides` with each border and seam side and each fold once (from the face of lower
    /// index), `charts` with the UV charts (UV_Utils::PerWedgeCharts) and `faceChart` with the
    /// chart of each face (-1 for a deleted face). Returns the number of charts.
    /// Needs per-wedge texture coordinates and the face-face adjacency of the surface; throws
    /// (MeshAssert) if that adjacency is not initialized or an edge has more than two faces.
    /// The face-face adjacency is rebuilt from the surface on return (PerWedgeCharts replaces it
    /// with the texture one while it runs).
    static int Analyse(MeshType &m, std::vector<Side> &sides, std::vector<Chart> &charts,
                       std::vector<int> &faceChart)
    {
        RequireFFAdjacency(m);
        RequirePerFaceWedgeTexCoord(m);
        MeshAssert<MeshType>::FFAdjacencyIsInitialized(m);
        MeshAssert<MeshType>::FFTwoManifoldEdge(m);
        sides.clear();
        charts.clear();
        // Until the partners are known, a seam's partner holds the 3 * face + edge of the other copy.
        std::vector<int> sideOf(3 * m.face.size(), -1);
        for (size_t fi = 0; fi < m.face.size(); ++fi)
        {
            FaceType &f = m.face[fi];
            if (f.IsD()) continue;
            for (int i = 0; i < 3; ++i)
            {
                Side s;
                s.face = int(fi);
                s.edge = i;
                s.a = f.cWT(i).P();
                s.b = f.cWT((i + 1) % 3).P();
                if (face::IsBorder(f, i))
                    s.kind = SideKind::Border;
                else if (UpdateTopology<MeshType>::IsTexCoordSeam(f, i))
                {
                    s.kind = SideKind::Seam;
                    s.partner = 3 * int(Index(m, f.FFp(i))) + f.FFi(i);
                }
                else
                {
                    if (int(Index(m, f.FFp(i))) < int(fi)) continue;
                    s.kind = SideKind::Fold;
                    s.dihedral = face::DihedralAngleRad(f, i);
                }
                sideOf[3 * fi + i] = int(sides.size());
                sides.push_back(s);
            }
        }
        int label = 0;
        for (Side &s : sides)
            if (s.kind == SideKind::Seam) s.partner = sideOf[s.partner];
        for (Side &s : sides)
            if (s.kind == SideKind::Seam && s.label == 0)
                s.label = sides[s.partner].label = ++label;

        const int chartNum = UV_Utils<MeshType>::PerWedgeCharts(m, faceChart);
        UpdateTopology<MeshType>::FaceFace(m);
        charts.assign(chartNum, Chart());
        std::vector<ScalarType> length3D(chartNum, 0), lengthUV(chartNum, 0);
        for (size_t fi = 0; fi < m.face.size(); ++fi)
        {
            const FaceType &f = m.face[fi];
            if (f.IsD()) continue;
            Chart &c = charts[faceChart[fi]];
            ++c.faceNum;
            for (int i = 0; i < 3; ++i)
            {
                c.box.Add(f.cWT(i).P());
                length3D[faceChart[fi]] += Distance(f.cP(i), f.cP((i + 1) % 3));
                lengthUV[faceChart[fi]] += Distance(f.cWT(i).P(), f.cWT((i + 1) % 3).P());
            }
        }
        for (int c = 0; c < chartNum; ++c)
            charts[c].uvPer3D = length3D[c] > 0 ? lengthUV[c] / length3D[c] : ScalarType(0);
        for (size_t fi = 0; fi < m.face.size(); ++fi)
        {
            const FaceType &f = m.face[fi];
            if (f.IsD()) continue;
            Chart &c = charts[faceChart[fi]];
            for (int i = 0; i < 3; ++i)
            {
                const ScalarType l3 = Distance(f.cP(i), f.cP((i + 1) % 3)) * c.uvPer3D;
                if (l3 > 0)
                    c.stretch = std::max(c.stretch,
                        std::abs(Distance(f.cWT(i).P(), f.cWT((i + 1) % 3).P()) / l3 - ScalarType(1)));
            }
        }
        for (Side &s : sides)
            s.chart = faceChart[s.face];
        return chartNum;
    }

    /// Places one glue tab for each pair of seam sides, where it fits.
    ///
    /// A tab is a trapezoid outside a side, `height` deep (in 3D units: each chart converts it
    /// with its uvPer3D) with sides at 45 degrees, steeper on short sides so that its far edge
    /// keeps a fifth of the side's length. It must not overlap its own chart or another tab of the
    /// chart (contact is allowed, see TriangleTriangleOverlap2D). For each pair the first copy is
    /// tried full height, then half height, then the partner the same way; a pair where nothing
    /// fits gets no tab. `sides`, `charts` and `faceChart` are what Analyse returned for m.
    /// Fills `tabs` and returns the number of seam pairs left without a tab. Throws
    /// std::invalid_argument if `height` is not positive.
    static int PlaceTabs(const MeshType &m, const std::vector<int> &faceChart,
                         const std::vector<Side> &sides, const std::vector<Chart> &charts,
                         const ScalarType height, std::vector<Tab> &tabs)
    {
        if (!(height > 0))
            throw std::invalid_argument("UVPattern::PlaceTabs: the tab height must be positive");
        tabs.clear();
        // The triangles each tab must keep clear of: its chart's faces, then the tabs placed so far.
        std::vector<std::vector<Triangle2x>> obstacles(charts.size());
        for (size_t fi = 0; fi < m.face.size(); ++fi)
            if (!m.face[fi].IsD())
                obstacles[faceChart[fi]].push_back(Triangle2x(m.face[fi].cWT(0).P(),
                    m.face[fi].cWT(1).P(), m.face[fi].cWT(2).P()));
        int untabbed = 0;
        for (size_t k = 0; k < sides.size(); ++k)
        {
            if (sides[k].kind != SideKind::Seam || sides[k].partner < int(k)) continue;
            bool placed = false;
            for (const int s : { int(k), sides[k].partner })
                for (const ScalarType fraction : { ScalarType(1), ScalarType(0.5) })
                {
                    if (placed) break;
                    const Side &side = sides[s];
                    const ScalarType h = height * fraction * charts[side.chart].uvPer3D;
                    Tab tab;
                    if (!(h > 0) || !MakeTab(m.face[side.face], side, h, tab)) continue;
                    const Triangle2x halves[2] = { Triangle2x(tab.corner[0], tab.corner[1], tab.corner[2]),
                                                   Triangle2x(tab.corner[0], tab.corner[2], tab.corner[3]) };
                    std::vector<Triangle2x> &around = obstacles[side.chart];
                    if (Overlaps(halves[0], around, h * ScalarType(1e-6)) ||
                        Overlaps(halves[1], around, h * ScalarType(1e-6))) continue;
                    tab.side = s;
                    tabs.push_back(tab);
                    around.push_back(halves[0]);
                    around.push_back(halves[1]);
                    placed = true;
                }
            if (!placed) ++untabbed;
        }
        return untabbed;
    }

private:
    /// Builds the tab of depth `h` (UV units) outside `side` of face f, on the side away from the
    /// face's third corner. Returns false for a side of zero length.
    static bool MakeTab(const FaceType &f, const Side &side, const ScalarType h, Tab &tab)
    {
        Point2x d = side.b - side.a;
        const ScalarType length = d.Norm();
        if (!(length > 0)) return false;
        d /= length;
        Point2x out(d.Y(), -d.X());
        if ((f.cWT((side.edge + 2) % 3).P() - side.a) * out > 0) out = -out;
        const ScalarType inset = std::min(h, length * ScalarType(0.4));
        tab.corner = { side.a, side.b, side.b + out * h - d * inset, side.a + out * h + d * inset };
        return true;
    }

    /// Whether t overlaps any of `others` by more than `tolerance` (TriangleTriangleOverlap2D),
    /// testing bounding boxes first.
    static bool Overlaps(const Triangle2x &t, const std::vector<Triangle2x> &others, const ScalarType tolerance)
    {
        const auto box = [](const Triangle2x &x) {
            Box2x b;
            for (int i = 0; i < 3; ++i) b.Add(x.P(i));
            return b;
        };
        const Box2x tb = box(t);
        for (const Triangle2x &o : others)
            if (tb.Collide(box(o)) && TriangleTriangleOverlap2D(t, o, tolerance))
                return true;
        return false;
    }
};

} // namespace tri
} // namespace vcg

#endif // VCG_COMPLEX_ALGORITHMS_PARAMETRIZATION_UV_PATTERN_H
