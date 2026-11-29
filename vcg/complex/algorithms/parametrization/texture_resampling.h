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

#ifndef VCG_COMPLEX_ALGORITHMS_PARAMETRIZATION_TEXTURE_RESAMPLING_H
#define VCG_COMPLEX_ALGORITHMS_PARAMETRIZATION_TEXTURE_RESAMPLING_H

#include <vcg/complex/algorithms/point_sampling.h>
#include <vcg/space/point2.h>

#include <cmath>
#include <limits>
#include <vector>

namespace vcg {
namespace tri {

/** \brief Carries texture images from one parametrization of a mesh to another.

A parametrization gives the faces new wedge texture coordinates (and texture indices); the
images painted on the old ones then have to follow. Resample() visits, for every face, each texel
that its new coordinates cover in its new image (texture-space rasterization, as
SurfaceSampling::Texture does), and tells where that texel's content was: the texel's barycentric
coordinates on the face, applied to the old coordinates. The faces are the same, so nothing is
searched for and the correspondence is exact.

Most texels need no resampling at all. When a face's old and new texel triangles differ only by
one of the eight rigid symmetries of the texel grid -- a rotation by a multiple of 90 degrees,
possibly mirrored -- and a translation by a whole number of texels, every new texel centre falls
on an old texel centre: the texel is reported as exact, with the symmetry, and the caller copies
it bit for bit (a tangent-space normal map swaps and negates its tangent components on the stored
values). Packing and atlas defragmentation move most charts in just this way. Any other texel
has a fractional position in the old image, where the caller samples (bilinearly, say), which
loses some of the image's finest detail.

The caller keeps the images: it gives their sizes and writes each texel. Texel (x, y) has its
centre at texture coordinates ((x + 0.5) / w, (y + 0.5) / h): rows count from the bottom, as in
SurfaceSampling::Texture.

The texels just outside each chart, which mipmapping reads, are visited too when the faces'
border flags mark the chart borders in texture space (UpdateTopology::FaceFaceFromTexCoord, then
UpdateFlags::FaceBorderFromFF): they get the chart's edge content and a positive edge distance,
so that a texel inside a face can take precedence. With the flags cleared, only texels inside
faces are visited.
*/
template <class MeshType>
class TextureResampling
{
public:
    typedef typename MeshType::ScalarType ScalarType;
    typedef typename MeshType::FaceType FaceType;
    typedef typename MeshType::CoordType CoordType;
    typedef Point2<ScalarType> Point2x;

    /// Where a face was in the parametrization the images were painted on: its wedge texture
    /// coordinates and its texture index (negative: the face had no texture).
    struct OldWedges
    {
        Point2x uv[3];
        int n = -1;
    };

    /// One texel to fill: which new image and texel; where its content is in which old image, in
    /// texel units with texel centres at whole numbers; whether that is a texel centre (exact),
    /// and then by which symmetry the new texel axes map to the old ones (a signed permutation:
    /// new x axis = axis[0] in old texels, new y axis = axis[1]); its distance from the face, 0
    /// inside it.
    struct Texel
    {
        const FaceType *face = nullptr;
        int newIndex = -1;
        Point2i newTexel;
        int oldIndex = -1;
        Point2x oldTexel;
        bool exact = false;
        Point2i axis[2];
        ScalarType edgeDist = 0;
    };

    /// Visits the texels of every face that has a texture index in both parametrizations: the
    /// new one in the faces' wedges (WT), the old one in old (indexed by tri::Index of the face).
    /// newSize(int) and oldSize(int) give the size, as a Point2i, of a new and an old image;
    /// fill(const Texel &) writes one texel.
    template <class NewSize, class OldSize, class Fill>
    static void Resample(MeshType &m, const std::vector<OldWedges> &old, NewSize newSize, OldSize oldSize,
                         Fill fill, CallBackPos *cb = nullptr)
    {
        if (old.size() != m.face.size())
            throw vcg::MissingPreconditionException("one old parametrization entry per face");
        size_t visited = 0;
        for (FaceType &f : m.face) {
            if (cb && (++visited % 1024) == 0)
                cb(int(100 * visited / m.face.size()), "Resampling textures");
            const OldWedges &o = old[tri::Index(m, f)];
            if (f.IsD() || f.WT(0).N() < 0 || o.n < 0)
                continue;
            const Point2i ns = newSize(int(f.WT(0).N())), os = oldSize(o.n);
            if (ns[0] <= 0 || ns[1] <= 0 || os[0] <= 0 || os[1] <= 0)
                continue;
            // Both triangles in texel units, texel centres at whole numbers.
            Point2x pn[3], po[3];
            for (int k = 0; k < 3; ++k) {
                pn[k] = Point2x(f.WT(k).U() * ns[0] - 0.5, f.WT(k).V() * ns[1] - 0.5);
                po[k] = Point2x(o.uv[k][0] * os[0] - 0.5, o.uv[k][1] * os[1] - 0.5);
            }
            FaceSampler<Fill> sampler(f, int(f.WT(0).N()), o.n, pn, po, fill);
            if (!sampler.valid)
                continue;
            SurfaceSampling<MeshType, FaceSampler<Fill>>::SingleFaceRaster(f, sampler, pn[0], pn[1], pn[2], true);
        }
    }

    /// The tangent frame of face f that a tangent-space normal map is expressed in, for the wedge
    /// coordinates uv: the tangent along increasing u and the bitangent along increasing v, in the
    /// face's plane, made orthonormal against the normal n by Gram-Schmidt. False for coordinates
    /// that span no area, whose frame is undefined.
    static bool TangentFrame(const FaceType &f, const Point2x uv[3], const CoordType &n, CoordType &tangent,
                             CoordType &bitangent)
    {
        const CoordType dp1 = f.cP(1) - f.cP(0), dp2 = f.cP(2) - f.cP(0);
        const Point2x duv1 = uv[1] - uv[0], duv2 = uv[2] - uv[0];
        // Degenerate relative to the coordinates' own size, so that the small triangles of a
        // dense mesh's atlas are not taken for degenerate ones.
        const ScalarType det = duv1[0] * duv2[1] - duv1[1] * duv2[0];
        if (std::abs(det) <= std::numeric_limits<ScalarType>::epsilon() * duv1.Norm() * duv2.Norm())
            return false;
        tangent = (dp1 * duv2[1] - dp2 * duv1[1]) / det;
        bitangent = (dp2 * duv1[0] - dp1 * duv2[0]) / det;
        tangent -= n * (n * tangent);
        if (tangent.Norm() == 0)
            return false;
        tangent.Normalize();
        bitangent -= n * (n * bitangent) + tangent * (tangent * bitangent);
        if (bitangent.Norm() == 0)
            return false;
        bitangent.Normalize();
        return true;
    }

private:
    // The per-face sampler SurfaceSampling::SingleFaceRaster calls for each texel: it maps the
    // texel to the old image through the affine map that takes the new texel triangle to the old
    // one, and finds once per face whether that map is a texel-grid symmetry.
    template <class Fill>
    struct FaceSampler
    {
        FaceSampler(const FaceType &f, int newIndex, int oldIndex, const Point2x pn[3], const Point2x po[3], Fill &fill)
            : fill(fill)
        {
            texel.face = &f;
            texel.newIndex = newIndex;
            texel.oldIndex = oldIndex;
            for (int k = 0; k < 3; ++k)
                old[k] = po[k];
            // old = a * new + t, from the two edge vectors of each triangle.
            const Point2x e1 = pn[1] - pn[0], e2 = pn[2] - pn[0];
            const Point2x g1 = po[1] - po[0], g2 = po[2] - po[0];
            const ScalarType det = e1[0] * e2[1] - e1[1] * e2[0];
            valid = std::abs(det) > ScalarType(1e-12);
            if (!valid)
                return;
            // The columns of a are the images of the new x and y axes.
            a[0] = Point2x((g1[0] * e2[1] - g2[0] * e1[1]) / det, (g1[1] * e2[1] - g2[1] * e1[1]) / det);
            a[1] = Point2x((g2[0] * e1[0] - g1[0] * e2[0]) / det, (g2[1] * e1[0] - g1[1] * e2[0]) / det);
            t = po[0] - a[0] * pn[0][0] - a[1] * pn[0][1];
            // Exact: a is a signed permutation and t a whole number of texels.
            const ScalarType eps = ScalarType(1e-3);
            const auto whole = [eps](ScalarType v) { return std::abs(v - std::round(v)) < eps; };
            bool exact = whole(t[0]) && whole(t[1]);
            for (int c = 0; c < 2 && exact; ++c) {
                const int x = int(std::round(a[c][0])), y = int(std::round(a[c][1]));
                exact = whole(a[c][0]) && whole(a[c][1]) && std::abs(x) + std::abs(y) == 1;
                texel.axis[c] = Point2i(x, y);
            }
            texel.exact = exact && texel.axis[0][0] * texel.axis[1][1] - texel.axis[0][1] * texel.axis[1][0] != 0;
        }

        void AddTextureSample(const FaceType &, const CoordType &bary, const Point2i &tp, float edgeDist)
        {
            texel.newTexel = tp;
            texel.edgeDist = edgeDist;
            // Inside the face, the affine map; in the border band, the barycentric coordinates the
            // rasterizer moved onto the face's edge, so that the chart's edge content is repeated.
            if (edgeDist == 0)
                texel.oldTexel = a[0] * ScalarType(tp[0]) + a[1] * ScalarType(tp[1]) + t;
            else
                texel.oldTexel = old[0] * bary[0] + old[1] * bary[1] + old[2] * bary[2];
            if (texel.exact)
                texel.oldTexel = Point2x(std::round(texel.oldTexel[0]), std::round(texel.oldTexel[1]));
            fill(static_cast<const Texel &>(texel));
        }

        Fill &fill;
        Texel texel;
        Point2x old[3];
        Point2x a[2];
        Point2x t;
        bool valid = false;
    };
};

} // namespace tri
} // namespace vcg

#endif // VCG_COMPLEX_ALGORITHMS_PARAMETRIZATION_TEXTURE_RESAMPLING_H
