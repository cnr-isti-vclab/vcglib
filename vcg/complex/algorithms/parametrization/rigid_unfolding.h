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

#ifndef VCG_RIGID_UNFOLDING_H
#define VCG_RIGID_UNFOLDING_H

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <vector>

#include <vcg/complex/algorithms/mesh_assert.h>
#include <vcg/complex/algorithms/update/flag.h>
#include <vcg/math/random_generator.h>
#include <vcg/space/triangle2.h>

namespace vcg {
namespace tri {

/** Rigid unfolding of a triangle mesh along a set of cut edges, the cuts being the face-edge
  selection (FaceEdgeS), the form in which the rest of the library marks the sides of faces.

  An unfolding lays every face flat with its true shape, hinged to a neighbor across an edge that
  is not cut: the hinges form a forest, one tree per piece, and the layout is an isometric
  parametrization (a paper net). Choosing the cuts is the hard part: SelectShortestCutTree() gives
  a short cut set that often works, and otherwise it is left to the caller (a search, or a person
  picking edges). Around the choice, this class does the two mesh-side steps:
  - UnfoldAlongSelectedFaceEdges() lays the faces out along given cuts, and counts the cuts that
    must be added to them;
  - WeldAndSelectCuts() makes the corners that meet across a fold exactly equal and writes the
    cuts of a layout back to the face-edge selection, so the two steps round-trip.

  Triangles are indexed as the faces in m.face (tri::Index), deleted faces included, whose entries
  are left untouched. The layout is in the mesh's units, every triangle counter-clockwise.
*/
template <class MeshType>
class RigidUnfolding
{
public:
    typedef typename MeshType::FaceType FaceType;
    typedef Triangle2<double> Triangle2d;

    /// Lays out every face of `m` flat, hinged across the face edges that are neither selected
    /// (FaceEdgeS, on either side) nor on a border, breadth first from the lowest-indexed face
    /// of each piece, which keeps its own side 0 on the x axis from the origin.
    ///
    /// Unfolding along a tree of hinges always succeeds, but where the hinges close a cycle the
    /// cycle may not close in the plane: around a vertex with an angle defect, or around a handle.
    /// Every hinge that the breadth-first tree did not use is checked, and when its two sides
    /// land more than `tolerance` (a length in mesh units) apart it is a cut as well, counted in
    /// the returned value; the selection is not changed, and WeldAndSelectCuts() with the same
    /// tolerance selects it. The cuts added this way run from each curved vertex away from the
    /// root, where breadth first meets itself; their number is not minimized. The pieces may
    /// overlap: see Triangle2Net::OverlappingPairs.
    ///
    /// On return `tris[i]` is face i in the plane, corners in the face's vertex order, and
    /// `parent[i]` the face it is hinged to, -1 for the root of a piece (the form
    /// Triangle2Net::LabelPieces and SplitOverlappingNet take).
    /// Needs FF adjacency, manifold edges, coherent orientation and no face of zero area; throws
    /// vcg::MissingPreconditionException otherwise.
    static int UnfoldAlongSelectedFaceEdges(MeshType &m, std::vector<Triangle2d> &tris,
                                            std::vector<int> &parent, double tolerance)
    {
        MeshAssert<MeshType>::FFAdjacencyIsInitialized(m);
        MeshAssert<MeshType>::FFTwoManifoldEdge(m);
        MeshAssert<MeshType>::NoZeroAreaFace(m);
        tris.resize(m.face.size());
        parent.assign(m.face.size(), -1);
        std::vector<int> parentSide(m.face.size(), -1); // the side of a face its parent is across
        const auto isCut = [](const FaceType &f, int i) {
            return face::IsBorder(f, i) || f.IsFaceEdgeS(i) || f.cFFp(i)->IsFaceEdgeS(f.cFFi(i));
        };

        UpdateFlags<MeshType>::FaceClearV(m);
        std::vector<FaceType *> queue;
        for (FaceType &r : m.face) {
            if (r.IsD() || r.IsV())
                continue;
            const double len = Distance(r.cP(0), r.cP(1));
            tris[Index(m, r)] = PlaceFace(r, 0, Point2d(0, 0), Point2d(len, 0));
            r.SetV();
            queue.assign(1, &r);
            for (size_t head = 0; head < queue.size(); ++head) {
                FaceType &f = *queue[head];
                const Triangle2d &tf = tris[Index(m, f)];
                for (int i = 0; i < 3; ++i) {
                    FaceType &g = *f.FFp(i);
                    if (isCut(f, i) || g.IsV())
                        continue;
                    const int j = f.FFi(i);
                    if (g.cV(j) != f.cV((i + 1) % 3))
                        throw MissingPreconditionException("The faces are not coherently oriented");
                    // g's side j runs from f's corner i + 1 to f's corner i, so g lands across it.
                    tris[Index(m, g)] = PlaceFace(g, j, tf.P((i + 1) % 3), tf.P(i));
                    parent[Index(m, g)] = int(Index(m, f));
                    parentSide[Index(m, g)] = j;
                    g.SetV();
                    queue.push_back(&g);
                }
            }
        }

        int added = 0;
        for (FaceType &f : m.face) {
            if (f.IsD())
                continue;
            const size_t fi = Index(m, f);
            for (int i = 0; i < 3; ++i) {
                FaceType &g = *f.FFp(i);
                const size_t gi = Index(m, g);
                const int j = f.FFi(i);
                if (gi <= fi || isCut(f, i) || (parent[gi] == int(fi) && parentSide[gi] == j)
                    || (parent[fi] == int(gi) && parentSide[fi] == i))
                    continue;
                if (Distance(tris[gi].P(j), tris[fi].P((i + 1) % 3)) > tolerance
                    || Distance(tris[gi].P((j + 1) % 3), tris[fi].P(i)) > tolerance)
                    ++added;
            }
        }
        return added;
    }

    /// Writes the cuts of the layout `tris` (indexed as m.face, see the class) to the face-edge
    /// selection, replacing it, and returns how many edges it selected. An edge inside the mesh
    /// is a fold, and stays unselected, when its two faces are in the same piece (`pieceOf`, by
    /// face index) and both its ends land within `tolerance` (mesh units) of each other on the
    /// two sides; every other edge inside the mesh is a cut, selected on both sides. Border edges
    /// are not selected.
    ///
    /// The corners that meet across folds are then made exactly equal, each group taking the
    /// position of one of its corners: they differ by rounding at most, and texture coordinates
    /// written from the layout must be equal for the seam tests (UpdateTopology::IsTexCoordSeam,
    /// UVPattern) to see a fold there. Needs FF adjacency.
    static int WeldAndSelectCuts(MeshType &m, std::vector<Triangle2d> &tris,
                                 const std::vector<int> &pieceOf, double tolerance)
    {
        MeshAssert<MeshType>::FFAdjacencyIsInitialized(m);
        // Union-find over the corners, corner k of face i being 3 i + k.
        std::vector<size_t> group(3 * m.face.size());
        std::iota(group.begin(), group.end(), size_t(0));
        const auto find = [&group](size_t c) {
            while (group[c] != c)
                c = group[c] = group[group[c]];
            return c;
        };
        const auto corner = [&tris](size_t c) { return tris[c / 3].P(int(c % 3)); };

        UpdateFlags<MeshType>::FaceClearFaceEdgeS(m);
        int cuts = 0;
        for (FaceType &f : m.face) {
            if (f.IsD())
                continue;
            const size_t fi = Index(m, f);
            for (int i = 0; i < 3; ++i) {
                if (face::IsBorder(f, i))
                    continue;
                FaceType &g = *f.FFp(i);
                const size_t gi = Index(m, g);
                if (gi <= fi)
                    continue;
                const int j = f.FFi(i);
                // f's side i runs from its corner i to i + 1, g's side j the other way round.
                const size_t a = 3 * fi + i, b = 3 * fi + (i + 1) % 3;
                const size_t ga = 3 * gi + (j + 1) % 3, gb = 3 * gi + j;
                if (pieceOf[fi] == pieceOf[gi] && Distance(corner(a), corner(ga)) <= tolerance
                    && Distance(corner(b), corner(gb)) <= tolerance) {
                    group[find(ga)] = find(a);
                    group[find(gb)] = find(b);
                } else {
                    f.SetFaceEdgeS(i);
                    g.SetFaceEdgeS(j);
                    ++cuts;
                }
            }
        }
        for (size_t c = 0; c < group.size(); ++c)
            if (!m.face[c / 3].IsD())
                tris[c / 3].P(int(c % 3)) = corner(find(c));
        return cuts;
    }

    /// Selects (FaceEdgeS, both sides) a short set of cuts that lets `m` unfold, replacing the
    /// selection, and returns how many edges it selected.
    ///
    /// A surface lies flat around a vertex only if a cut reaches it, unless the vertex is flat
    /// itself (its angles add up to 2 pi within `flatAngle`, in radians); a closed surface of
    /// genus 0 cut along a tree that reaches every curved vertex unfolds into one piece. The tree
    /// is the minimum spanning tree of the vertices by edge length, the mesh border counting as one
    /// vertex already in the tree, with the branches that end at a flat vertex trimmed off: an
    /// approximation of the shortest such tree (a Steiner tree, which is NP-hard). On a capped
    /// cylinder it cuts the two rims but one edge each and one edge down the side, the familiar
    /// rectangle with two discs. It ignores overlaps, so the result may overlap where a longer cut
    /// would not; for a surface with handles UnfoldAlongSelectedFaceEdges() adds the cuts the tree
    /// cannot provide. Needs FF adjacency and manifold edges.
    ///
    /// `randomness`, in [0, 1], blends the shortest tree with a random one, to get a different net
    /// when the shortest one overlaps: each edge of the spanning tree is drawn at random, by `seed`,
    /// among about the shortest `randomness` fraction of the edges left, instead of being the
    /// shortest. 0 is the minimum spanning tree, 0.01 draws among the shortest 1%, 1 among all of
    /// them (a random spanning tree). The flat branches are trimmed in every case.
    static int SelectShortestCutTree(MeshType &m, double flatAngle, double randomness = 0,
                                     unsigned int seed = 0)
    {
        MeshAssert<MeshType>::FFAdjacencyIsInitialized(m);
        MeshAssert<MeshType>::FFTwoManifoldEdge(m);
        const size_t vn = m.vert.size();
        std::vector<double> angleSum(vn, 0.0);
        std::vector<bool> border(vn, false);
        struct Edge { double length; size_t a, b; FaceType *f; int i; };
        std::vector<Edge> edges;
        for (FaceType &f : m.face) {
            if (f.IsD())
                continue;
            for (int i = 0; i < 3; ++i) {
                const size_t a = Index(m, f.cV(i)), b = Index(m, f.cV((i + 1) % 3));
                angleSum[a] += Angle(Point3d::Construct(f.cP((i + 1) % 3) - f.cP(i)),
                                     Point3d::Construct(f.cP((i + 2) % 3) - f.cP(i)));
                if (face::IsBorder(f, i))
                    border[a] = border[b] = true;
                else if (&f < f.cFFp(i))
                    edges.push_back({Distance(Point3d::Construct(f.cP(i)), Point3d::Construct(f.cP((i + 1) % 3))),
                                     a, b, &f, i});
            }
        }
        std::vector<bool> terminal(vn);
        for (size_t v = 0; v < vn; ++v)
            terminal[v] = border[v] || std::abs(2 * M_PI - angleSum[v]) > flatAngle;

        // Kruskal, with every border vertex in one set from the start, each edge drawn among the
        // first `window` of those left. Swapping the drawn edge in place keeps the others within
        // the next window, which shrinks by at most one, so the order is only locally disturbed.
        std::vector<size_t> set(vn);
        std::iota(set.begin(), set.end(), size_t(0));
        const auto find = [&set](size_t c) {
            while (set[c] != c)
                c = set[c] = set[set[c]];
            return c;
        };
        const auto firstBorder = std::find(border.begin(), border.end(), true);
        for (size_t v = 0; v < vn; ++v)
            if (border[v])
                set[v] = size_t(firstBorder - border.begin());
        std::sort(edges.begin(), edges.end(), [](const Edge &x, const Edge &y) { return x.length < y.length; });
        std::vector<Edge> tree;
        std::vector<std::vector<size_t>> incident(vn);
        math::MarsenneTwisterRNG rng;
        rng.initialize(seed);
        for (size_t first = 0; first < edges.size(); ++first) {
            const double left = double(edges.size() - first);
            const size_t window = std::max<size_t>(1, size_t(std::ceil(std::clamp(randomness, 0.0, 1.0) * left)));
            if (window > 1)
                std::swap(edges[first], edges[first + rng.generate(unsigned(window))]);
            const Edge &e = edges[first];
            if (find(e.a) == find(e.b))
                continue;
            set[find(e.a)] = find(e.b);
            incident[e.a].push_back(tree.size());
            incident[e.b].push_back(tree.size());
            tree.push_back(e);
        }

        // Trim the branches that end at a flat vertex, leaf by leaf.
        std::vector<bool> kept(tree.size(), true);
        std::vector<int> degree(vn);
        std::vector<size_t> leaves;
        for (size_t v = 0; v < vn; ++v) {
            degree[v] = int(incident[v].size());
            if (degree[v] == 1 && !terminal[v])
                leaves.push_back(v);
        }
        while (!leaves.empty()) {
            const size_t v = leaves.back();
            leaves.pop_back();
            for (const size_t k : incident[v]) {
                if (!kept[k])
                    continue;
                kept[k] = false;
                const size_t other = tree[k].a == v ? tree[k].b : tree[k].a;
                --degree[v];
                if (--degree[other] == 1 && !terminal[other])
                    leaves.push_back(other);
            }
        }

        UpdateFlags<MeshType>::FaceClearFaceEdgeS(m);
        int selected = 0;
        for (size_t k = 0; k < tree.size(); ++k) {
            if (!kept[k])
                continue;
            FaceType &f = *tree[k].f;
            f.SetFaceEdgeS(tree[k].i);
            f.FFp(tree[k].i)->SetFaceEdgeS(f.FFi(tree[k].i));
            ++selected;
        }
        return selected;
    }

private:
    /// Face f in the plane with its side i laid from `a` to `b` and its third corner on the left
    /// of that direction, so that the triangle is counter-clockwise; corners in f's vertex order.
    /// `a` and `b` are taken as given, not re-measured, so that a face shares its hinge's corners
    /// exactly with the face it is unfolded from; their distance should be the side's length.
    static Triangle2d PlaceFace(const FaceType &f, int i, const Point2d &a, const Point2d &b)
    {
        const Point3d p = Point3d::Construct(f.cP(i));
        const Point3d e = Point3d::Construct(f.cP((i + 1) % 3)) - p;
        const Point3d d = Point3d::Construct(f.cP((i + 2) % 3)) - p;
        const double len = e.Norm();
        const Point2d u = (b - a) / (b - a).Norm(), v(-u.Y(), u.X());
        Triangle2d t;
        t.P(i) = a;
        t.P((i + 1) % 3) = b;
        t.P((i + 2) % 3) = a + u * ((d * e) / len) + v * ((e ^ d).Norm() / len);
        return t;
    }
};

} // namespace tri
} // namespace vcg

#endif // VCG_RIGID_UNFOLDING_H
