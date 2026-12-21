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
#ifndef VCG_COMPLEX_ALGORITHMS_CORE_SPLIT_H
#define VCG_COMPLEX_ALGORITHMS_CORE_SPLIT_H

#include <algorithm>
#include <cmath>
#include <map>
#include <vector>
#include <vcg/complex/complex.h>
#include <vcg/complex/append.h>
#include <vcg/complex/algorithms/clip.h>
#include <vcg/complex/algorithms/closest.h>
#include <vcg/complex/algorithms/fast_winding_number.h>
#include <vcg/complex/algorithms/update/normal.h>
#include <vcg/complex/algorithms/update/topology.h>
#include <vcg/math/matrix44.h>
#include <vcg/space/index/grid_static_ptr.h>
#include <vcg/space/intersection3.h>
#include <vcg/space/triangle3.h>

namespace vcg {
namespace tri {

/** \brief Split a closed solid into rigid panels around a convex core, and fold them flat.

  The construction of Print&Fold (Kumar et al., UIST 2026), stated for any convex core rather
  than a box. With the core's faces as planes n_i . x = c_i and d_i(x) = n_i . x - c_i, the
  part of the solid outside the core is split by giving each point to the face it lies
  farthest outside: panel i is where d_i >= 0 and d_i >= d_j for every other face j. The
  boundary between panels i and j is the plane d_i = d_j, which bisects the dihedral angle of
  the two faces, so the two walls a panel boundary leaves are the same region of that plane:
  folded back around the core they meet face to face, and they are the chamfers a fold needs
  with no step of their own.

  Each panel is rigid. Unfolding turns each one about the core edge it shares with its parent
  in a spanning tree of the core's faces until its face lies in the parent's plane, so that
  all the faces of the core end in one plane, each panel standing on it.

  The typical use: CoreFromConvexMesh on the core, Panel for each face, NetTree once, then
  Pose to place each panel folded (fraction 0), flat (1) or anywhere between.
 */
template <class MeshType>
class CoreSplit
{
public:
  typedef typename MeshType::ScalarType ScalarType;
  typedef typename MeshType::CoordType CoordType;
  typedef typename MeshType::FaceType FaceType;
  typedef typename MeshType::FacePointer FacePointer;
  typedef Matrix44<ScalarType> MatrixType;

  /// A planar face of the core: its plane, with the unit normal pointing out of the core, and
  /// its area.
  struct Face
  {
    Plane3<ScalarType> plane;
    ScalarType area = 0;
  };

  /// Where two faces of the core meet: the faces, and the segment they share.
  struct Edge
  {
    int f0 = -1, f1 = -1;
    CoordType a, b;
  };

  /// A convex core: its planar faces and the edges between them.
  struct Core
  {
    std::vector<Face> faces;
    std::vector<Edge> edges;
  };

  /** \brief Read the planar faces of a closed convex triangle mesh.

    Triangles whose normals differ by less than \a angleDeg degrees across an edge are one
    face, so a box made of 12 triangles gives 6 faces. Each face's plane takes the
    area-weighted normal of its triangles and passes through their area-weighted centroid.

    \param core   a closed, two-manifold, outward-oriented triangle mesh with no deleted
                  elements; its face-face adjacency and face normals are recomputed. FF
                  adjacency must be available (on optional components, enabled).
    \param out    the faces and edges, filled only on success.
    \param angleDeg how far apart, in degrees, two triangle normals may be and still belong to
                  one planar face.
    \return false, leaving \a out untouched, when the mesh has a border edge, fewer than 4
            planar faces, or a vertex lying outside the plane of some face by more than
            PlaneTolerance (it is not convex, or not oriented outward).
   */
  static bool CoreFromConvexMesh(MeshType &core, Core &out, ScalarType angleDeg = 1)
  {
    RequireFFAdjacency(core);
    UpdateTopology<MeshType>::FaceFace(core);
    UpdateNormal<MeshType>::PerFaceNormalized(core);
    UpdateBounding<MeshType>::Box(core);
    const ScalarType cosTol = std::cos(math::ToRad(angleDeg));
    const size_t fn = core.face.size();

    // Grow each planar face over the edges where the normals agree.
    std::vector<int> group(fn, -1);
    int groups = 0;
    for (size_t s = 0; s < fn; ++s) {
      if (core.face[s].IsD() || group[s] >= 0) continue;
      std::vector<size_t> stack{s};
      group[s] = groups;
      const CoordType seedNormal = core.face[s].cN();
      while (!stack.empty()) {
        FaceType &f = core.face[stack.back()];
        stack.pop_back();
        for (int e = 0; e < 3; ++e) {
          if (face::IsBorder(f, e)) return false;
          const size_t g = tri::Index(core, f.FFp(e));
          if (group[g] < 0 && core.face[g].cN() * seedNormal > cosTol) {
            group[g] = groups;
            stack.push_back(g);
          }
        }
      }
      ++groups;
    }
    if (groups < 4) return false;

    Core result;
    std::vector<CoordType> normalSum(groups, CoordType(0, 0, 0)), centroidSum(groups, CoordType(0, 0, 0));
    result.faces.resize(groups);
    for (size_t i = 0; i < fn; ++i) {
      if (group[i] < 0) continue;
      const FaceType &f = core.face[i];
      const ScalarType area = DoubleArea(f) / 2;
      normalSum[group[i]] += f.cN() * area;
      centroidSum[group[i]] += Barycenter(f) * area;
      result.faces[group[i]].area += area;
    }
    for (int g = 0; g < groups; ++g) {
      if (result.faces[g].area <= 0) return false;
      const CoordType n = normalSum[g].Normalize();
      result.faces[g].plane.Init(centroidSum[g] / result.faces[g].area, n);
    }

    // Convexity: every vertex on the inner side of every face plane.
    const ScalarType tolerance = PlaneTolerance(core);
    for (const auto &v : core.vert) {
      if (v.IsD()) continue;
      for (const Face &f : result.faces)
        if (PlaneDistance(f.plane, v.cP()) > tolerance) return false;
    }

    // Edges between faces. On a convex polyhedron two faces share at most one segment, which
    // may be split over several triangle edges: keep its extremes along the first one.
    std::map<std::pair<int, int>, Edge> edges;
    for (size_t i = 0; i < fn; ++i) {
      if (group[i] < 0) continue;
      FaceType &f = core.face[i];
      for (int e = 0; e < 3; ++e) {
        const int g0 = group[i], g1 = group[tri::Index(core, f.FFp(e))];
        if (g0 >= g1) continue;
        const CoordType p0 = f.cP0(e), p1 = f.cP1(e);
        auto found = edges.find({g0, g1});
        if (found == edges.end()) {
          Edge edge;
          edge.f0 = g0;
          edge.f1 = g1;
          edge.a = p0;
          edge.b = p1;
          edges.emplace(std::make_pair(g0, g1), edge);
          continue;
        }
        Edge &edge = found->second;
        const CoordType dir = edge.b - edge.a;
        for (const CoordType &p : {p0, p1}) {
          if ((p - edge.a) * dir < 0) edge.a = p;
          else if ((p - edge.a) * dir > dir.SquaredNorm()) edge.b = p;
        }
      }
    }
    for (const auto &entry : edges) result.edges.push_back(entry.second);
    out = std::move(result);
    return true;
  }

  /** \brief Build panel \a i: the part of \a m that core face \a i lies farthest inside.

    \a m is copied into \a panel and clipped, with ClipMeshWithPlane and its cap, by the plane
    of face i (keeping the side out of the core) and by the plane d_i = d_j for every other
    face j. A plane that misses the panel leaves it as it is, so the faces whose bisectors never
    reach it cost one pass each and nothing more.

    \param m       a closed, two-manifold, outward-oriented triangle mesh containing the core.
    \param core    from CoreFromConvexMesh, in the same coordinates as \a m.
    \param i       the face, 0 <= i < core.faces.size().
    \param panel   cleared and filled with the panel: a closed solid when every cap closed. Must
                   have FF adjacency available, which the clipping needs; per-vertex and
                   per-face normals are recomputed before each cut, since the cap falls back on
                   them where the planar tessellator rejects an outline.
    \param refinement how the caps are refined (see CapPlanarBoundary).
    \param report  when not null, the outlines of every cut summed (see PlanarCapReport).
    \return false when nothing of \a m lies in the panel's region.
   */
  static bool Panel(const MeshType &m, const Core &core, int i, MeshType &panel,
                    const PlanarRefinement &refinement = PlanarRefinement(), PlanarCapReport *report = nullptr)
  {
    panel.Clear();
    Append<MeshType, MeshType>::MeshCopyConst(panel, m);
    PlanarCapReport total;
    const Plane3<ScalarType> &own = core.faces[i].plane;
    std::vector<Plane3<ScalarType>> planes{own};
    for (size_t j = 0; j < core.faces.size(); ++j) {
      if (int(j) == i) continue;
      const Plane3<ScalarType> &other = core.faces[j].plane;
      // d_i - d_j >= 0. Set scales the offset with the direction; SetDirection alone would
      // normalize the direction and leave the offset, moving the plane.
      Plane3<ScalarType> bisector;
      bisector.Set(own.Offset() - other.Offset(), own.Direction() - other.Direction());
      planes.push_back(bisector);
    }
    for (const Plane3<ScalarType> &plane : planes) {
      if (panel.FN() == 0) break;
      UpdateBounding<MeshType>::Box(panel);
      UpdateNormal<MeshType>::PerVertexNormalizedPerFaceNormalized(panel);
      PlanarCapReport cut;
      ClipMeshWithPlane(panel, plane, true, ScalarType(0), refinement, &cut);
      total.planar += cut.planar;
      total.earCut += cut.earCut;
      total.notClosed += cut.notClosed;
      total.holesRejected += cut.holesRejected;
      total.nonManifold += cut.nonManifold;
      total.noNormals += cut.noNormals;
    }
    if (report) *report = total;
    if (panel.FN() == 0) return false;
    Allocator<MeshType>::CompactEveryVector(panel);
    UpdateBounding<MeshType>::Box(panel);
    UpdateNormal<MeshType>::PerVertexNormalizedPerFaceNormalized(panel);
    return true;
  }

  /** \brief The unfolding tree: for each face of the core, the edge to its parent.

    Breadth first from \a root: each face hangs from a face one step nearer the root, the one
    it shares its longest edge with (ties to the lower index), so the tree is the same on every
    run. For a box rooted at its bottom this is the cross: the four sides on the bottom, the top
    on the side it shares the longest edge with.

    \return one entry per face: the index in core.edges of the edge to its parent, -1 for the
            root, and -2 for a face not reachable from it (only on a core whose edges were
            not all found).
   */
  static std::vector<int> NetTree(const Core &core, int root)
  {
    const int n = int(core.faces.size());
    std::vector<int> level(n, -1), parentEdge(n, -2);
    level[root] = 0;
    parentEdge[root] = -1;
    // One level per pass: a face joins the tree from the level completed last.
    for (int depth = 0;; ++depth) {
      bool grown = false;
      for (int f = 0; f < n; ++f) {
        if (level[f] >= 0) continue;
        ScalarType longest = -1;
        for (size_t e = 0; e < core.edges.size(); ++e) {
          const Edge &edge = core.edges[e];
          const int other = edge.f0 == f ? edge.f1 : edge.f1 == f ? edge.f0 : -1;
          if (other < 0 || level[other] != depth) continue;
          const ScalarType length = Distance(edge.a, edge.b);
          if (length > longest) {
            longest = length;
            parentEdge[f] = int(e);
          }
        }
      }
      for (int f = 0; f < n; ++f)
        if (level[f] < 0 && parentEdge[f] >= 0) {
          level[f] = depth + 1;
          grown = true;
        }
      if (!grown) break;
    }
    return parentEdge;
  }

  /** \brief Where each face's panel goes when the net is unfolded by \a fraction.

    A face turns about the edge to its parent by \a fraction of the angle between their normals,
    which at 1 brings it into the parent's plane on the far side of the edge; the turns compose
    from the root down, as a fold does. The root does not move.

    \param core       from CoreFromConvexMesh.
    \param parentEdge from NetTree.
    \param fraction   0 leaves every panel where it is (the folded solid), 1 lays the net flat.
    \return one matrix per face, to apply to its panel's coordinates; identity for a face not
            in the tree.
   */
  static std::vector<MatrixType> Pose(const Core &core, const std::vector<int> &parentEdge, ScalarType fraction)
  {
    const int n = int(core.faces.size());
    std::vector<MatrixType> pose(n);
    std::vector<bool> done(n, false);
    for (int f = 0; f < n; ++f) {
      pose[f].SetIdentity();
      done[f] = parentEdge[f] < 0;
    }
    // Parents before children: repeat until no face is left whose parent is placed.
    for (bool placed = true; placed;) {
      placed = false;
      for (int f = 0; f < n; ++f) {
        if (done[f]) continue;
        const Edge &edge = core.edges[parentEdge[f]];
        const int parent = edge.f0 == f ? edge.f1 : edge.f0;
        if (!done[parent]) continue;
        const CoordType nf = core.faces[f].plane.Direction(), np = core.faces[parent].plane.Direction();
        // Turning nf onto np about nf ^ np: the edge is the axis, and the panel opens away from
        // the parent's face rather than onto it.
        CoordType axis = nf ^ np;
        const ScalarType angle = std::atan2(axis.Norm(), nf * np);
        MatrixType turn, toOrigin, back;
        turn.SetIdentity();
        if (axis.Norm() > 0) turn.SetRotateRad(fraction * angle, axis.Normalize());
        toOrigin.SetTranslate(-edge.a);
        back.SetTranslate(edge.a);
        pose[f] = pose[parent] * back * turn * toOrigin;
        done[f] = true;
        placed = true;
      }
    }
    return pose;
  }

  /** \brief How many pairs of faces of \a a and \a b pass through each other.

    Contact is not counted: each triangle is shrunk towards its centroid by a millionth of its
    size first, so two panels touching along a hinge or at a corner, as the faces of an unfolded
    net do, count nothing, while panels that overlap by any visible amount still count.

    \param a,b  triangle meshes; \a b is not changed, but its faces are indexed in a grid.
    \return the number of intersecting pairs, one face of \a a and one of \a b.
   */
  static int CountIntersectingFaces(const MeshType &a, MeshType &b)
  {
    Box3<ScalarType> overlap = a.bbox;
    overlap.Intersect(b.bbox);
    if (overlap.IsNull() || b.FN() == 0 || a.FN() == 0) return 0;
    GridStaticPtr<FaceType, ScalarType> grid;
    grid.Set(b.face.begin(), b.face.end());
    EmptyTMark<MeshType> marker;
    const auto shrunk = [](const FaceType &f, int k) {
      const Point3d c = (Point3d::Construct(f.cP(0)) + Point3d::Construct(f.cP(1)) + Point3d::Construct(f.cP(2))) / 3.0;
      return c + (Point3d::Construct(f.cP(k)) - c) * (1.0 - 1e-6);
    };
    int count = 0;
    std::vector<FacePointer> near;
    for (const FaceType &f : a.face) {
      if (f.IsD()) continue;
      Box3<ScalarType> box;
      for (int k = 0; k < 3; ++k) box.Add(f.cP(k));
      near.clear();
      grid.GetInBox(marker, box, near);
      const Point3d p0 = shrunk(f, 0), p1 = shrunk(f, 1), p2 = shrunk(f, 2);
      for (const FacePointer g : near)
        if (!g->IsD() && IntersectionTriangleTriangle(p0, p1, p2, shrunk(*g, 0), shrunk(*g, 1), shrunk(*g, 2)))
          ++count;
    }
    return count;
  }

  /** \brief The smallest distance between the surface of \a m and that of the core.

    Measured both ways at the vertices: each vertex of the core to the surface of \a m, each
    vertex of \a m to the surface of the core. It can exceed the true distance by where an edge
    of the core passes closer to the surface of \a m than any vertex of either does, which on a
    finely tessellated \a m is less than its edge length.

    \param m     a closed, outward-oriented triangle mesh with no deleted elements (the
                 winding number indexes it as it is); its faces are indexed in a grid and its
                 face normals recomputed.
    \param core  the core as a triangle mesh, in the same coordinates; its face normals are
                 recomputed.
    \return the distance, or -1 when the core is not inside \a m: a face of one crosses a face of
            the other, or the core's centroid has a winding number in \a m below one half.
   */
  static ScalarType Clearance(MeshType &m, MeshType &core)
  {
    if (m.FN() == 0 || core.FN() == 0) return -1;
    // The point-to-face distances below read the face normals.
    UpdateNormal<MeshType>::PerFaceNormalized(m);
    UpdateNormal<MeshType>::PerFaceNormalized(core);
    UpdateBounding<MeshType>::Box(m);
    UpdateBounding<MeshType>::Box(core);
    GridStaticPtr<FaceType, ScalarType> grid;
    grid.Set(m.face.begin(), m.face.end());
    EmptyTMark<MeshType> marker;
    std::vector<FacePointer> near;
    CoordType centroid(0, 0, 0);
    int vertices = 0;
    for (const auto &v : core.vert)
      if (!v.IsD()) { centroid += v.cP(); ++vertices; }
    centroid /= ScalarType(vertices);

    // Crossing faces.
    for (const FaceType &c : core.face) {
      if (c.IsD()) continue;
      Box3<ScalarType> box;
      for (int k = 0; k < 3; ++k) box.Add(c.cP(k));
      near.clear();
      grid.GetInBox(marker, box, near);
      for (const FacePointer f : near)
        if (!f->IsD() && IntersectionTriangleTriangle(c, *f)) return -1;
    }

    // Inside: the generalized winding number of the centroid. The faces do not cross, so the
    // whole core is inside when its centroid is. Accuracy scale 0 sums every face exactly: the
    // default of 2 expands a cluster as soon as the point is half its radius away, and on a
    // sphere around an off-centre point that reads as outside.
    FastWindingNumber<MeshType> winding;
    winding.init(m);
    if (winding.computeSolidAngle(centroid, 0) / (16 * std::atan(ScalarType(1))) < ScalarType(0.5)) return -1;

    ScalarType clearance = m.bbox.Diag() + core.bbox.Diag();
    face::PointDistanceBaseFunctor<ScalarType> distance;
    for (const auto &v : core.vert) {
      if (v.IsD()) continue;
      ScalarType dist = clearance;
      CoordType closest;
      if (grid.GetClosest(distance, marker, v.cP(), clearance, dist, closest)) clearance = std::min(clearance, dist);
    }
    for (const auto &v : m.vert) {
      if (v.IsD()) continue;
      for (const FaceType &c : core.face) {
        if (c.IsD()) continue;
        ScalarType dist = clearance;
        CoordType closest;
        if (face::PointDistanceBase(c, v.cP(), dist, closest)) clearance = std::min(clearance, dist);
      }
    }
    return clearance;
  }
};

} // namespace tri
} // namespace vcg

#endif // VCG_COMPLEX_ALGORITHMS_CORE_SPLIT_H
