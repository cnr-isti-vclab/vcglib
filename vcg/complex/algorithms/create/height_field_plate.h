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

#ifndef VCG_HEIGHT_FIELD_PLATE_H
#define VCG_HEIGHT_FIELD_PLATE_H

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include <vcg/complex/algorithms/create/platonic.h>
#include <vcg/complex/algorithms/update/bounding.h>
#include <vcg/complex/algorithms/update/normal.h>

namespace vcg {
namespace tri {

// Close a regular height field with vertical sides and a planar backing. Only
// the rim is duplicated: the backing needs no samples from the interior grid.
template <class MeshType>
class HeightFieldPlate
{
public:
    /// Replace mesh with an outward-oriented plate backed by a plane.
    /// width and height are sample counts, each at least two. heights contains
    /// width * height finite Z coordinates in row-major order. sizeX, sizeY,
    /// and thickness are positive lengths in the same units as heights.
    /// The backing sits thickness below the lowest sample. The result includes
    /// updated normals and bounds. Invalid dimensions throw std::invalid_argument.
    static void Build(MeshType &mesh, int width, int height, float sizeX, float sizeY,
                      std::vector<float> &heights, float thickness)
    {
        const auto count = static_cast<long long>(width) * height;
        if (width < 2 || height < 2 || count > std::numeric_limits<int>::max() / 4 ||
            heights.size() != std::size_t(count) || !std::isfinite(sizeX) || sizeX <= 0 ||
            !std::isfinite(sizeY) || sizeY <= 0 || !std::isfinite(thickness) || thickness <= 0)
            throw std::invalid_argument("Invalid height-field plate dimensions.");

        float minHeight = heights.front();
        for (float z : heights) {
            if (!std::isfinite(z))
                throw std::invalid_argument("The height field contains a non-finite value.");
            minHeight = std::min(minHeight, z);
        }
        const float backZ = minHeight - thickness;
        if (!std::isfinite(backZ) || backZ >= minHeight)
            throw std::invalid_argument("The backing is too thin for the height-field coordinates.");

        Grid(mesh, width, height, sizeX, sizeY, heights.data());
        // Grid's winding points down and its diagonals are marked faux.
        // Give the plate outward-facing triangles with ordinary edges.
        for (auto &face : mesh.face) {
            std::swap(face.V(1), face.V(2));
            if (HasPerFaceFlags(mesh))
                face.ClearF(2);
        }

        std::vector<int> rim;
        for (int x = 0; x < width - 1; ++x)
            rim.push_back(x);
        for (int y = 0; y < height - 1; ++y)
            rim.push_back(y * width + width - 1);
        for (int x = width - 1; x > 0; --x)
            rim.push_back((height - 1) * width + x);
        for (int y = height - 1; y > 0; --y)
            rim.push_back(y * width);

        const int base = mesh.VN();
        const int sides = int(rim.size());
        const int center = base + sides;
        Allocator<MeshType>::AddVertices(mesh, sides + 1);
        for (int i = 0; i < sides; ++i) {
            mesh.vert[base + i].P() = mesh.vert[rim[i]].P();
            mesh.vert[base + i].P().Z() = backZ;
        }
        mesh.vert[center].P() = typename MeshType::CoordType(sizeX / 2, sizeY / 2, backZ);

        auto face = Allocator<MeshType>::AddFaces(mesh, 3 * sides);
        const auto add = [&](int a, int b, int c) {
            face->V(0) = &mesh.vert[a];
            face->V(1) = &mesh.vert[b];
            face->V(2) = &mesh.vert[c];
            ++face;
        };
        for (int i = 0; i < sides; ++i) {
            const int j = (i + 1) % sides;
            add(rim[i], base + i, rim[j]);
            add(rim[j], base + i, base + j);
            add(center, base + j, base + i);
        }
        UpdateBounding<MeshType>::Box(mesh);
        UpdateNormal<MeshType>::PerVertexNormalizedPerFaceNormalized(mesh);
    }
};

} // namespace tri
} // namespace vcg
#endif
