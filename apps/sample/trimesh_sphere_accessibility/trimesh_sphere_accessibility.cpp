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
/*! \file trimesh_base.cpp
\ingroup code_sample

\brief the minimal example of using the SphereAccessibility functionality


*/

#include<vcg/complex/complex.h>
#include<wrap/io_trimesh/import_off.h>
#include<wrap/io_trimesh/export_ply.h>
  
#include<vcg/complex/algorithms/sphere_accessibility.h>

class MyVertex; class MyEdge; class MyFace;
struct MyUsedTypes : public vcg::UsedTypes<vcg::Use<MyVertex>   ::AsVertexType,
                                           vcg::Use<MyEdge>     ::AsEdgeType,
                                           vcg::Use<MyFace>     ::AsFaceType>{};

class MyVertex  : public vcg::Vertex< MyUsedTypes, vcg::vertex::Coord3f, vcg::vertex::Normal3f, vcg::vertex::BitFlags  >{};
class MyFace    : public vcg::Face<   MyUsedTypes, vcg::face::FFAdj,  
vcg::face::VertexRef, vcg::face::Qualityf, 
vcg::face::Color4b, vcg::face::Mark, 
vcg::face::Normal3f, vcg::face::BitFlags > {};
class MyEdge    : public vcg::Edge<   MyUsedTypes> {};

class MyMesh    : public vcg::tri::TriMesh< std::vector<MyVertex>, std::vector<MyFace> , std::vector<MyEdge>  > {};

using namespace vcg;

int main( int argc, char **argv )
{
  if(argc<2)
  {
    printf("Usage trimesh_accessibilty <meshfilename.off>\n");
    return -1;
  }
  /*!
    */
  MyMesh m;

  if(vcg::tri::io::ImporterOFF<MyMesh>::Open(m,argv[1])!=vcg::tri::io::ImporterOFF<MyMesh>::NoError)
  {
    printf("Error reading file  %s\n",argv[1]);
    exit(0);
  }

  vcg::tri::RequirePerVertexNormal(m);
  vcg::tri::UpdateBounding<MyMesh>::Box(m);
  vcg::tri::UpdateNormal<MyMesh>::PerVertexNormalized(m);
  vcg::tri::UpdateNormal<MyMesh>::PerFaceNormalized(m);
  tri::UpdateTopology<MyMesh>::FaceFace(m); 
  
  int start = clock();
  tri::SphereAccessibility<MyMesh>::ComputeLocal(m);
  int end = clock();
  printf("Time for FaceSphereAccessibility: %f\n", double(end - start) / CLOCKS_PER_SEC);
  tri::io::ExporterPLY<MyMesh>::Save(m, "localAccessibility.ply", tri::io::Mask::IOM_FACEQUALITY);
  
  start = clock();
  tri::SphereAccessibility<MyMesh>::ComputeGlobal(m);
  end = clock();
  printf("Time for GlobalFaceSphereAccessibility: %f\n", double(end - start) / CLOCKS_PER_SEC);
  tri::io::ExporterPLY<MyMesh>::Save(m, "globalAccessibility.ply", tri::io::Mask::IOM_FACEQUALITY);

  return 0;
}
