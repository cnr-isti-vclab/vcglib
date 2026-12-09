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
#pragma once

#include <vcg/space/index/kdtree/kdtree.h>
#include <vcg/complex/algorithms/clustering.h>

namespace vcg {
namespace tri {

/*!
\ingroup trimesh

\headerfile sphere_accessibility.h vcg/complex/algorithms/sphere_accessibility.h

\brief Per-face sphere accessibility: the radius of the largest sphere that touches a face
from the side its normal points to without containing any other part of the surface.

The surface is represented by the face barycenters, and the sphere is tangent to each face at
its barycenter, its radius found with Miller's tangent-sphere formula. Small values mark narrow
concavities and crevices. The radius is capped at a maximum, the bounding-box diagonal unless
the caller gives a smaller one: faces that nothing limits within it get the cap. The result is
a length in the units of the mesh coordinates, written to face quality.

- ComputeLocal() looks only at the barycenters within a few face rings (6 by default): fast, and an upper bound on
  the global value.
- ComputeGlobal() looks at every barycenter, through a kd-tree.

Both need unit face normals, FF adjacency, the per-face mark and an up-to-date bounding box.
*/
template <class MeshType>
class SphereAccessibility
{
public:
    typedef typename MeshType::VertexType     VertexType;
	typedef typename MeshType::VertexPointer  VertexPointer;
	typedef typename MeshType::VertexIterator VertexIterator;
	typedef typename MeshType::FaceType       FaceType;
	typedef typename MeshType::FacePointer    FacePointer;
	typedef typename MeshType::FaceIterator   FaceIterator;
	typedef typename MeshType::EdgeIterator   EdgeIterator;
	typedef typename MeshType::EdgeType       EdgeType;

/// Counters filled by ComputeGlobal(), for profiling.
class Statistics
{
public:
    int queryCnt = 0;   ///< kd-tree queries issued, about 1.5 per face on a 168k-face scan
};

// Compute the radius of the tangent circle given a point X, its normal N, and a point Q on the circle
static float TangentSphereRadius_Miller(const Point3f &X, const Point3f &N, const Point3f &Q)
{
  Point3f d = Q - X;
  float h = N * d;                       // height of Q above the tangent plane
  return h > 0 ? d.SquaredNorm() / (2 * h) : std::numeric_limits<float>::max();
}

static void NeighboringFaceCentersBF(FaceType &f, std::vector<Point3f> &centers, MeshType &m, int maxDist = 1)
{
  tri::UnMarkAll(m);
  std::queue<std::pair<FaceType*, int>> q;   // a face and the ring it lies in
  q.push({&f, 0});
  tri::Mark(m, &f);
  while (!q.empty()) {
    int d = q.front().second;
    FaceType* cur = q.front().first; 
    q.pop();
    if (d == maxDist) continue;            // its neighbours would lie beyond the last ring
    for (int i = 0; i < 3; ++i) {
      FaceType *nb = cur->FFp(i);            // on a border FFp(i) is cur itself, already marked
      if (tri::IsMarked(m, nb)) continue;
      tri::Mark(m, nb);
      centers.push_back(Barycenter(*nb));
      q.push({nb, d + 1});
    }
  }
}

/** \brief Local sphere accessibility of one face: the smallest tangent radius, by
    TangentSphereRadius_Miller(), over the barycenters of the faces within \a ringNum face rings
    of \a f (rings are walked through FF adjacency), capped at \a maxRadius.

    Seeing only a subset of the barycenters, it is never below the global value, and it is the
    upper bound ComputeGlobal() starts from. More rings see farther, so the value can only drop
    as \a ringNum grows, at a cost that grows with the number of faces in the rings; with no ring
    (\a ringNum 0) it is the cap.

    \param f       the face; its normal must be unit length
    \param m       the mesh \a f belongs to, with FF adjacency, per-face mark and an up-to-date
                   bounding box; the face marks are overwritten
    \param ringNum   number of face rings searched around \a f
    \param maxRadius the cap, in the units of the mesh coordinates; 0 or less means the
                     bounding-box diagonal
    \return the radius, in the units of the mesh coordinates
*/
static float ComputeLocal(FaceType &f, MeshType &m, int ringNum = 6, float maxRadius = 0)
{
  Point3f faceCenter = Barycenter(f);
  Point3f faceNormal = f.N();
  // Collect centers of the neighboring faces
  std::vector<Point3f> neighborCenters;
  NeighboringFaceCentersBF(f, neighborCenters, m, ringNum);
  float minRadius = maxRadius > 0 ? maxRadius : m.bbox.Diag();

  for(auto &neighborCenter : neighborCenters)
  {
    float radius = TangentSphereRadius_Miller(faceCenter, faceNormal, neighborCenter);
      minRadius = std::min(minRadius, radius);
  }
  return minRadius;
}

/** \brief Global sphere accessibility of one face: the radius of the largest sphere tangent to
    \a f at its barycenter, on the side its normal points to, that holds no other face barycenter.

    The search starts from \a upper, which must not be below the answer (ComputeLocal() of the
    same face is such a bound, being a minimum over a subset of the barycenters), and only shrinks:
    the kd-tree proposes the barycenter p nearest to the current sphere's center, and while p lies
    inside, the radius drops to p's own tangent radius, which puts p on the boundary. Whether p is
    inside is decided by that tangent radius rather than by comparing distances: for a nearly
    coplanar neighbor the radius |d|^2/2h is ill-conditioned, and a distance tolerance as small as
    1e-5 relative was measured to move it by more than 2x.

    \param f       the face; its normal must be unit length
    \param m       the mesh \a f belongs to; compact
    \param upper   an upper bound on the result, and its cap: a face that no barycenter limits
                   below it gets \a upper
    \param tree    kd-tree over \a centers
    \param centers one vertex per face of \a m, at its barycenter, in the same order as m.face
    \param pq      scratch queue, reused across calls to avoid reallocating it
    \param stats   counts the kd-tree queries
    \return the radius, in the units of the mesh coordinates
*/
static float ComputeGlobalFace(FaceType &f, MeshType &m, float upper, KdTree<float> &tree,
                               const MeshType &centers, KdTree<float>::PriorityQueue &pq,
                               Statistics &stats)
{
  const int self = int(tri::Index(m, f));
  const Point3f faceCenter = Barycenter(f);
  const Point3f faceNormal = f.N();
  // Tangent radius of the barycenter nearest to the center of the sphere of radius r,
  // skipping the face's own barycenter, which always lies on that sphere.
  auto candidate = [&](float r) {
    ++stats.queryCnt;
    tree.doQueryK(faceCenter + faceNormal*r, 2, pq);
    int idx = -1;
    float d2 = std::numeric_limits<float>::max();
    for (int k = 0; k < pq.getNofElements(); ++k)
      if (pq.getIndex(k) != self && pq.getWeight(k) < d2) { d2 = pq.getWeight(k); idx = pq.getIndex(k); }
    return idx < 0 ? std::numeric_limits<float>::max()
                   : TangentSphereRadius_Miller(faceCenter, faceNormal, centers.vert[idx].cP());
  };
  float r = upper;
  float rp = candidate(r);
  while (rp < r) {   // a barycenter is inside: shrink to it
    r = rp;
    rp = candidate(r);
  }
  return r;
}

/** \brief Local sphere accessibility of every face, stored in face quality: see
    ComputeLocal(FaceType &, MeshType &, int, float).

    Preconditions: the mesh is compact, with FF adjacency, per-face mark and quality, unit face
    normals and an up-to-date bounding box.
    \param ringNum   number of face rings searched around each face
    \param maxRadius the cap; 0 or less means the bounding-box diagonal
*/
static void ComputeLocal(MeshType &m, int ringNum = 6, float maxRadius = 0)
{
  tri::RequireCompactness(m);
  
  for(auto &f : m.face)
  {
    f.Q() = ComputeLocal(f, m, ringNum, maxRadius);
  }
}


/** \brief Global sphere accessibility of every face, stored in face quality: see ComputeGlobalFace().

    Computes ComputeLocal() first and uses it as the starting upper bound of each face's search,
    so the result is never above the local one and the two share the same cap, \a maxRadius, on
    faces that no barycenter limits within it. A smaller cap is also faster: the search starts
    from a smaller sphere, whose center the kd-tree query reaches sooner.

    Preconditions: the mesh is compact, has per-face FF adjacency, mark and quality, unit face
    normals and an up-to-date bounding box. Missing components throw MissingComponentException.
    \param cb    progress callback; returning false cancels, leaving the face quality partly written
    \param stats     optional counters
    \param maxRadius the cap, in the units of the mesh coordinates; 0 or less means the
                     bounding-box diagonal
    \return false if canceled through \a cb, true otherwise
*/
static bool ComputeGlobal(MeshType &m, CallBackPos *cb = nullptr, Statistics *stats = nullptr,
                          float maxRadius = 0)
{
  tri::RequireCompactness(m);
  tri::RequireFFAdjacency(m);
  tri::RequirePerFaceMark(m);
  tri::RequirePerFaceQuality(m);
  Statistics localStats;
  if (!stats) stats = &localStats;

  MeshType faceCentersMesh;
  for (auto &f : m.face)
    tri::Allocator<MeshType>::AddVertex(faceCentersMesh, Barycenter(f));
  VertexConstDataWrapper<MeshType> ww(faceCentersMesh);
  KdTree<float> tree(ww);
  KdTree<float>::PriorityQueue pq;

  const size_t faceNum = m.face.size();
  for (size_t i = 0; i < faceNum; ++i)
  {
    if (cb && i % 1024 == 0 && !cb(int(100 * i / faceNum), "Computing sphere accessibility"))
      return false;
    FaceType &f = m.face[i];
    f.Q() = ComputeGlobalFace(f, m, ComputeLocal(f, m, 6, maxRadius), tree, faceCentersMesh, pq, *stats);
  }
  return true;
}

};

} // namespace tri
} // namespace vcg