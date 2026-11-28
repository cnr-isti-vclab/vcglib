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
/*! \file trimesh_texture_resampling.cpp
\ingroup code_sample

\brief Carrying a texture from one parametrization to another (TextureResampling).

A quad textured with an 8 x 8 image is re-parametrized by turning its texture coordinates a
quarter turn; TextureResampling then fills the new image from the old one. A quarter turn moves
every texel centre onto a texel centre, so every texel is copied exactly.
*/
#include <vcg/complex/complex.h>
#include <vcg/complex/algorithms/parametrization/texture_resampling.h>

#include <cstdio>
#include <vector>

using namespace vcg;

class MyFace;
class MyVertex;
struct MyUsedTypes : public UsedTypes<Use<MyVertex>::AsVertexType, Use<MyFace>::AsFaceType> {};
class MyVertex : public Vertex<MyUsedTypes, vertex::Coord3f, vertex::BitFlags> {};
class MyFace : public Face<MyUsedTypes, face::VertexRef, face::WedgeTexCoord2f, face::BitFlags> {};
class MyMesh : public tri::TriMesh<std::vector<MyVertex>, std::vector<MyFace>> {};

int main()
{
    // A unit quad, its two triangles mapped onto the whole image.
    MyMesh m;
    tri::Allocator<MyMesh>::AddVertex(m, Point3f(0, 0, 0));
    tri::Allocator<MyMesh>::AddVertex(m, Point3f(1, 0, 0));
    tri::Allocator<MyMesh>::AddVertex(m, Point3f(1, 1, 0));
    tri::Allocator<MyMesh>::AddVertex(m, Point3f(0, 1, 0));
    tri::Allocator<MyMesh>::AddFace(m, 0, 1, 2);
    tri::Allocator<MyMesh>::AddFace(m, 0, 2, 3);
    for (MyFace &f : m.face)
        for (int k = 0; k < 3; ++k) {
            f.WT(k).U() = f.V(k)->P()[0];
            f.WT(k).V() = f.V(k)->P()[1];
            f.WT(k).N() = 0;
        }

    // The image, one value per texel; texel (x, y) is old[y * 8 + x], rows from the bottom.
    const int w = 8, h = 8;
    std::vector<int> oldImage(w * h), newImage(w * h, -1);
    for (int i = 0; i < w * h; ++i)
        oldImage[i] = i;

    // Keep where every face was, then turn the coordinates a quarter turn about the centre.
    std::vector<tri::TextureResampling<MyMesh>::OldWedges> old(m.face.size());
    for (size_t i = 0; i < m.face.size(); ++i) {
        for (int k = 0; k < 3; ++k) {
            old[i].uv[k] = m.face[i].WT(k).P();
            const Point2f p = m.face[i].WT(k).P();
            m.face[i].WT(k).P() = Point2f(1 - p[1], p[0]);
        }
        old[i].n = 0;
    }

    int exact = 0, sampled = 0;
    tri::TextureResampling<MyMesh>::Resample(
        m, old, [&](int) { return Point2i(w, h); }, [&](int) { return Point2i(w, h); },
        [&](const tri::TextureResampling<MyMesh>::Texel &t) {
            const Point2i p = t.newTexel;
            if (p[0] < 0 || p[1] < 0 || p[0] >= w || p[1] >= h)
                return;
            if (t.exact) {
                newImage[p[1] * w + p[0]] = oldImage[int(t.oldTexel[1]) * w + int(t.oldTexel[0])];
                ++exact;
            } else {
                ++sampled;   // a fractional position: sample the old image there (bilinearly)
            }
        });
    printf("%i texels copied exactly, %i resampled\n", exact, sampled);
    return 0;
}
