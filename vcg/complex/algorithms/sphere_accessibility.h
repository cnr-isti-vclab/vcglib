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

\headerfile color.h vcg/complex/algorithms/update/color.h

\brief Generation and processing of per-vertex and per-face colors according to various strategy.

This class is used to compute per face or per vertex color with respect to a number of algorithms.
There is a wide range of algorithms for processing vertex color in a \i photoshop-like mode (changing for example contrast, white balance, gamma)
Basic Tools for mapping quality into a color according to standard color ramps are here.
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

// New version of FaceSphereAccessibility using Miller's tangent sphere radius method
static float ComputeLocal(FaceType &f, MeshType &m)
{
  Point3f faceCenter = Barycenter(f);
  Point3f faceNormal = f.N();
  // Collect centers of the neighboring faces
  std::vector<Point3f> neighborCenters;
  NeighboringFaceCentersBF(f, neighborCenters, m, 6);
  float minRadius = m.bbox.Diag();

  for(auto &neighborCenter : neighborCenters)
  {
    float radius = TangentSphereRadius_Miller(faceCenter, faceNormal, neighborCenter);
      minRadius = std::min(minRadius, radius);
  }
  return minRadius;
}

// Compute the global face sphere accessibility using a kdtree over the face centers
static float ComputeGlobal(FaceType &f, MeshType &m, KdTree<float> &tree)
{
  KdTree<float>::PriorityQueue queue;
  Point3f faceCenter = Barycenter(f);
  Point3f faceNormal = f.N();
  float maxRadius = m.bbox.Diag()/2.0;
  float bestRadius=0;
  float currentRadius = m.bbox.Diag()/100.0;
  float tolerance = m.bbox.Diag()/100000.0;
  // Collect centers of the neighboring faces
  std::vector<Point3f> neighborCenters;
 

  // test current radius. 
  // If it is valid we keep is as the best radius and we double currentradius.
  // if it is not valid, we have to move currentRadius toward the best radius by half of the distance 
  while((currentRadius - bestRadius > tolerance) && (currentRadius < maxRadius)) // continue until the difference is very small
  {
    Point3f queryPoint = faceCenter+(currentRadius+tolerance)*faceNormal;
    unsigned int index;
    float dist;
    tree.doQueryClosest(queryPoint, index, dist);
    if(dist < currentRadius * currentRadius)
        currentRadius = (currentRadius + bestRadius) / 2.0;      
    else 
     {
      bestRadius = currentRadius;
      currentRadius *= 2;
    }  
  }

  return bestRadius;
}

static void ComputeLocal(MeshType &m)
{
  for(auto &f : m.face)
  {
    f.Q() = ComputeLocal(f, m);
  }
}


static void ComputeGlobal(MeshType &m)
{
  MeshType faceCentersMesh;
  for(auto &f : m.face)
  {
    tri::Allocator<MeshType>::AddVertex(faceCentersMesh, Barycenter(f));
  }
  float thr = m.bbox.Diag() / 30.0;
  printf("Threshold: %f\n", thr);

  vcg::tri::Clustering<MeshType, tri::AverageColorCell<MeshType> > Grid1(m.bbox,0,thr, false);
  Grid1.AddPointSet(faceCentersMesh);
  MeshType clusteredFaceCentersMesh;
  Grid1.ExtractPointSet(clusteredFaceCentersMesh);
  printf("Original face centers: %zu\n", faceCentersMesh.vert.size());
  printf("Clustered face centers: %zu\n", clusteredFaceCentersMesh.vert.size());
  
  VertexConstDataWrapper<MeshType> ww(faceCentersMesh);
  KdTree<float> tree(ww);

  VertexConstDataWrapper<MeshType> ww1(clusteredFaceCentersMesh);
  KdTree<float> treeclustered(ww1);
  int fineClusterUseCnt;
  for(auto &f : m.face)
  {
    f.Q() = ComputeGlobal(f, m, treeclustered);
    if(f.Q() < thr){
        f.Q() = ComputeGlobal(f, m, tree);
        fineClusterUseCnt++;
    } 
  }
  printf("Fine cluster used: %d times on %zu faces\n", fineClusterUseCnt, m.face.size());   
}

};

} // namespace tri
} // namespace vcg