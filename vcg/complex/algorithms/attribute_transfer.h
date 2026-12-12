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
#ifndef VCG_ATTRIBUTE_TRANSFER_H
#define VCG_ATTRIBUTE_TRANSFER_H

#include <vcg/complex/complex.h>
#include <vcg/complex/algorithms/closest.h>
#include <vcg/complex/algorithms/vertex_interpolation.h>
#include <vcg/space/index/grid_static_ptr.h>
#include <vcg/space/triangle3.h>
#include <wrap/callback.h>
#include <typeindex>

namespace vcg {
namespace tri {

/** \ingroup trimesh
 * \brief Gives a remeshed surface the attributes of the surface it was made from.
 *
 * For algorithms that rebuild a mesh with no record of where each new element came from
 * (an external remesher, a subdivision run on another mesh type): every element of \a dst
 * takes the attributes of the closest point of \a src, so a color, a scalar field or a
 * texture survives the rebuild instead of being reset. FromOlderElements does the same within
 * one mesh, for the elements an algorithm appended without a source (a hole fill).
 *
 * - A vertex: normal, color, quality and texture coordinate interpolated at the closest point
 *   (VertexInterpolator::Barycentric), and so is every per-vertex float or double attribute.
 * - A face: color and quality of the source face closest to its barycenter, and every per-face
 *   attribute both meshes have; its wedge texture coordinates are that face's, interpolated at
 *   the corners (extrapolated when a corner lies outside it), so a new face never straddles a
 *   texture seam.
 *
 * Named float and double attributes of \a src whose name \a dst does not use are added to it.
 * Per-vertex attributes of other types are left alone; per-face ones of any type are copied
 * when \a dst has one of the same name and type. Positions are left alone.
 */
template <class MeshType>
class AttributeTransfer
{
  typedef typename MeshType::ScalarType ScalarType;
  typedef typename MeshType::CoordType CoordType;
  typedef typename MeshType::VertexType VertexType;
  typedef typename MeshType::FaceType FaceType;
  typedef GridStaticPtr<FaceType, ScalarType> FaceGrid;

public:
  /// Transfers every attribute \a src has onto \a dst (see the class description). \a src must
  /// be compact and have faces; \a dst must have, enabled, every optional component \a src has
  /// (color, quality, texture coordinates), or a MissingComponentException is thrown.
  static void FromClosestSurface(MeshType &src, MeshType &dst, CallBackPos *cb = nullptr)
  {
    RequireCompactness(src);
    if (src.fn == 0) throw vcg::MissingPreconditionException("the source mesh has no faces");
    Transfer(src, src.face.size(), dst, 0, 0, cb);
  }

  /// The elements an algorithm appended to \a m -- vertices from \a firstNewVertex, faces from
  /// \a firstNewFace on -- take the attributes of the closest point of the faces before them,
  /// for an algorithm that adds elements with no source of their own (filling a hole, pivoting a
  /// ball over existing faces). Faces deleted but not yet compacted away count as sources, so a
  /// face rebuilt in place takes the values of the one it replaced. Nothing happens if there is
  /// no face before \a firstNewFace.
  static void FromOlderElements(MeshType &m, size_t firstNewVertex, size_t firstNewFace, CallBackPos *cb = nullptr)
  {
    if (firstNewFace == 0 || firstNewFace > m.face.size()) return;
    Transfer(m, firstNewFace, m, firstNewVertex, firstNewFace, cb);
  }

private:
  /// The shared body: the first \a srcFaces faces of \a src, deleted ones included, are the
  /// surface; the vertices of \a dst from \a firstVertex on and its faces from \a firstFace on
  /// receive. \a src and \a dst may be the same mesh.
  static void Transfer(MeshType &src, size_t srcFaces, MeshType &dst, size_t firstVertex, size_t firstFace, CallBackPos *cb)
  {
    if (HasPerVertexColor(src)) RequirePerVertexColor(dst);
    if (HasPerVertexQuality(src)) RequirePerVertexQuality(dst);
    if (HasPerVertexTexCoord(src)) RequirePerVertexTexCoord(dst);
    if (HasPerFaceColor(src)) RequirePerFaceColor(dst);
    if (HasPerFaceQuality(src)) RequirePerFaceQuality(dst);
    if (HasPerWedgeTexCoord(src)) RequirePerFaceWedgeTexCoord(dst);
    AddMissingAttributes<float>(src, dst);
    AddMissingAttributes<double>(src, dst);

    FaceGrid grid;
    grid.Set(src.face.begin(), src.face.begin() + srcFaces);
    Box3<ScalarType> box;
    for (const VertexType &v : src.vert) box.Add(v.cP());
    for (const VertexType &v : dst.vert) if (!v.IsD()) box.Add(v.cP());
    const ScalarType maxDist = box.Diag() + 1;

    // The source face closest to p, and p's barycentric coordinates in its plane. No marker: a
    // face met twice in the grid costs a second distance, and marks would need the optional
    // per-face mark component.
    EmptyTMark<MeshType> marker;
    face::PointDistanceBaseFunctor<ScalarType> distance;
    const auto closest = [&](const CoordType &p, CoordType &bary) {
      ScalarType dist = maxDist;
      CoordType onSurface;
      FaceType *f = grid.GetClosest(distance, marker, p, maxDist, dist, onSurface);
      if (f) InterpolationParameters(*f, TriangleNormal(*f), p, bary);
      return f;
    };

    const size_t total = dst.vert.size() + dst.face.size();
    size_t done = 0;
    for (size_t vi = firstVertex; vi < dst.vert.size(); ++vi) {
      VertexType &v = dst.vert[vi];
      if (cb && (++done % 4096) == 0) (*cb)(int(100 * done / total), "Transferring vertex attributes");
      if (v.IsD()) continue;
      CoordType bary;
      const FaceType *f = closest(v.cP(), bary);
      if (!f) continue;
      VertexInterpolator<MeshType>::Barycentric(src, v, *f->cV(0), *f->cV(1), *f->cV(2), bary);
      const size_t to = Index(dst, v);
      for (const auto &d : dst.vert_attr) {
        const auto s = src.vert_attr.find(d);
        if (s == src.vert_attr.end() || d._name.empty() || s->_type != d._type) continue;
        if (d._type == std::type_index(typeid(float))) Blend<float>(src, *f, bary, *s, d, to);
        else if (d._type == std::type_index(typeid(double))) Blend<double>(src, *f, bary, *s, d, to);
      }
    }
    for (size_t fi = firstFace; fi < dst.face.size(); ++fi) {
      FaceType &f = dst.face[fi];
      if (cb && (++done % 4096) == 0) (*cb)(int(100 * done / total), "Transferring face attributes");
      if (f.IsD()) continue;
      CoordType bary;
      const FaceType *g = closest(Barycenter(f), bary);
      if (!g) continue;
      if (HasPerFaceColor(src)) f.C() = g->cC();
      if (HasPerFaceQuality(src)) f.Q() = g->cQ();
      if (HasPerWedgeTexCoord(src)) {
        const CoordType n = TriangleNormal(*g);
        for (int k = 0; k < 3; ++k) {
          InterpolationParameters(*g, n, f.cP(k), bary);
          f.WT(k).P() = g->cWT(0).P() * bary[0] + g->cWT(1).P() * bary[1] + g->cWT(2).P() * bary[2];
          f.WT(k).N() = g->cWT(0).N();
        }
      }
      for (const auto &d : dst.face_attr) {
        const auto s = src.face_attr.find(d);
        if (s != src.face_attr.end() && !d._name.empty() && s->_type == d._type)
          d._handle->CopyValue(Index(dst, f), Index(src, g), s->_handle);
      }
    }
  }

  /// Adds to \a dst every named per-vertex and per-face attribute of type \a T that \a src has
  /// and whose name \a dst does not use yet (an attribute of another type keeps the name).
  template <class T>
  static void AddMissingAttributes(const MeshType &src, MeshType &dst)
  {
    for (const auto &a : src.vert_attr)
      if (!a._name.empty() && a._type == std::type_index(typeid(T)) && dst.vert_attr.find(a) == dst.vert_attr.end())
        Allocator<MeshType>::template AddPerVertexAttribute<T>(dst, a._name);
    for (const auto &a : src.face_attr)
      if (!a._name.empty() && a._type == std::type_index(typeid(T)) && dst.face_attr.find(a) == dst.face_attr.end())
        Allocator<MeshType>::template AddPerFaceAttribute<T>(dst, a._name);
  }

  /// Writes into element \a to of the \a d attribute of the destination the value of the \a s
  /// attribute of \a src interpolated at barycentric coordinates \a bary of face \a f.
  template <class T>
  static void Blend(const MeshType &src, const FaceType &f, const CoordType &bary,
                    const PointerToAttribute &s, const PointerToAttribute &d, size_t to)
  {
    T sum = 0;
    for (int i = 0; i < 3; ++i) sum += *static_cast<const T *>(s._handle->At(Index(src, f.cV(i)))) * T(bary[i]);
    *static_cast<T *>(d._handle->At(to)) = sum;
  }
};

} // end namespace tri
} // end namespace vcg

#endif // VCG_ATTRIBUTE_TRANSFER_H
