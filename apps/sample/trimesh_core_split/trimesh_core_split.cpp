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
/*! \file trimesh_core_split.cpp
\ingroup code_sample

\brief Split a solid into rigid panels around a convex core, and lay them out flat

A sphere is split around a box inside it, one panel per face of the box, and the panels are
turned about the box's edges until they all stand on the plane of its bottom face: the net of
a print that folds back into the sphere around a hollow box (Print&Fold).
*/

#include <string>
#include <vcg/complex/complex.h>
#include <vcg/complex/algorithms/core_split.h>
#include <vcg/complex/algorithms/create/platonic.h>
#include <vcg/complex/algorithms/update/position.h>
#include <wrap/io_trimesh/export_ply.h>

class MyVertex;
class MyFace;
struct MyUsedTypes : public vcg::UsedTypes<vcg::Use<MyVertex>::AsVertexType, vcg::Use<MyFace>::AsFaceType> {};
class MyVertex : public vcg::Vertex<MyUsedTypes, vcg::vertex::Coord3f, vcg::vertex::Normal3f, vcg::vertex::BitFlags> {};
class MyFace : public vcg::Face<MyUsedTypes, vcg::face::VertexRef, vcg::face::Normal3f, vcg::face::FFAdj,
                                vcg::face::BitFlags> {};
class MyMesh : public vcg::tri::TriMesh<std::vector<MyVertex>, std::vector<MyFace>> {};

int main()
{
  using CoreSplit = vcg::tri::CoreSplit<MyMesh>;

  MyMesh sphere, box;
  vcg::tri::Sphere(sphere, 4);
  vcg::tri::UpdatePosition<MyMesh>::Scale(sphere, 10.0f);
  vcg::tri::Hexahedron(box);
  vcg::tri::UpdatePosition<MyMesh>::Scale(box, 4.5f);

  CoreSplit::Core core;
  if (!CoreSplit::CoreFromConvexMesh(box, core)) return 1;
  printf("clearance between box and sphere: %f\n", CoreSplit::Clearance(sphere, box));

  // Root the net at the face pointing down (-Z), as a print stands on its bottom.
  int root = 0;
  for (size_t i = 1; i < core.faces.size(); ++i)
    if (core.faces[i].plane.Direction().Z() < core.faces[root].plane.Direction().Z()) root = int(i);
  const std::vector<int> tree = CoreSplit::NetTree(core, root);
  const std::vector<vcg::Matrix44f> flat = CoreSplit::Pose(core, tree, 1.0f);

  for (size_t i = 0; i < core.faces.size(); ++i) {
    MyMesh panel;
    if (!CoreSplit::Panel(sphere, core, int(i), panel)) continue;
    vcg::tri::UpdatePosition<MyMesh>::Matrix(panel, flat[i], true);
    vcg::tri::io::ExporterPLY<MyMesh>::Save(panel, ("panel" + std::to_string(i) + ".ply").c_str());
  }
  return 0;
}
