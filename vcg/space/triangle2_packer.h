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
#ifndef __VCG_TRIANGLE2_PACKER_H__
#define __VCG_TRIANGLE2_PACKER_H__

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

#include <vcg/space/point2.h>
#include <vcg/math/similarity2.h>
#include <wrap/callback.h>

namespace vcg
{

/** Packs many independent triangles into a square container, all with one common scale.

  The outline packers (outline2_packer.h, rasterized_outline2_packer.h) handle charts of any
  shape, but their cost grows too fast for the case where every chart is a single triangle and
  there are hundreds of thousands of them, as in a parametrization that gives each face its own
  chart. This packer exploits the shape instead: each triangle is turned so that its longest
  edge lies horizontal, the triangles are sorted by height and laid out on shelves, alternately
  pointing up and down so that the slanted sides of neighbours interlock. The cost is linear in
  the number of triangles for each of a few layout passes.

  Only rotations and one uniform scale are used, never a reflection or a per-triangle scale, so
  the packed triangles keep their shape and their relative size exactly.
*/
template <class SCALAR_TYPE>
class Triangle2Packer
{
public:
  typedef SCALAR_TYPE ScalarType;
  typedef Point2<ScalarType> Point2x;
  typedef std::array<Point2x, 3> Triangle2x;

  /** Lays out `tris` in a square container of `containerSize` units (texels, typically).

    \param tris          the triangles, in any position, orientation and common unit.
    \param containerSize side of the square container; must be positive.
    \param gutter        empty space kept between any two triangles and along the container's
                         border, in container units; must be smaller than `containerSize`.
    \param trVec         output, one transform per triangle: `trVec[i] * tris[i][k]` is where
                         vertex k lands in the container. Every transform has the same `sca`.
    \param cb            optional progress callback.
    \return the common scale, container units per input unit; 0 when there is nothing to pack
            (no triangles, or all of them degenerate to a point).

    Throws std::invalid_argument when `containerSize` or `gutter` are out of range. Degenerate
    triangles (collinear vertices) are packed as segments of zero height.
  */
  static ScalarType Pack(const std::vector<Triangle2x> &tris, ScalarType containerSize, ScalarType gutter,
                         std::vector<Similarity2<ScalarType>> &trVec, CallBackPos *cb = nullptr)
  {
    if (!(containerSize > 0) || !(gutter >= 0) || !(gutter < containerSize))
      throw std::invalid_argument("Triangle2Packer::Pack: containerSize must be positive and gutter in [0, containerSize)");
    trVec.assign(tris.size(), Similarity2<ScalarType>());

    std::vector<Canonical> can(tris.size());
    double sumArea = 0, maxW = 0;
    for (size_t i = 0; i < tris.size(); ++i) {
      can[i] = MakeCanonical(tris[i]);
      sumArea += can[i].w * can[i].h;
      maxW = std::max(maxW, can[i].w);
    }
    if (maxW <= 0)
      return 0;
    std::vector<size_t> order(tris.size());
    std::iota(order.begin(), order.end(), size_t(0));
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return can[a].h > can[b].h; });

    // The shelf width and the gutter in input units both depend on the final scale, which depends
    // on the layout: iterate towards a square layout whose gutter, once scaled, is what was asked.
    const double room = double(containerSize) - double(gutter);
    std::vector<Placement> place(tris.size());
    // The layout's extent, in input units, once laid out on shelves `width` wide and `g` apart.
    auto extentOf = [&](double width, double g) {
      const double height = Layout(can, order, width, g, place);
      double used = 0;
      for (const Placement &p : place)
        used = std::max(used, p.right);
      return std::make_pair(std::max(used, height), height);
    };
    // First the shape: shelves as wide as the layout ends up tall, for a square that fills the
    // container. The gutter in input units follows the extent of the previous pass.
    double width = std::max(std::sqrt(sumArea), maxW), extent = width;
    for (int iter = 0; iter < 8; ++iter) {
      const auto [e, height] = extentOf(width, double(gutter) * extent / room);
      extent = e;
      width = std::max(maxW, std::sqrt(width * height));
      if (cb)
        cb(10 * iter, "Packing triangles");
    }
    // Then the gutter: computed from an extent at least as large as the final one, it is at least
    // `gutter` once scaled. Each retry grows it a little until the layout no longer outgrows it.
    for (int iter = 0; iter < 32; ++iter) {
      const double e = extentOf(width, double(gutter) * extent / room).first;
      if (e <= extent) {
        extent = e > 0 ? std::min(extent, e) : extent;
        break;
      }
      extent = e * 1.001;
    }

    const double sca = room / extent;
    const double offset = double(gutter) / 2;
    for (size_t i = 0; i < tris.size(); ++i) {
      const Canonical &c = can[i];
      const Placement &p = place[i];
      Similarity2<ScalarType> &tr = trVec[i];
      tr.sca = ScalarType(sca);
      // Canonical frame: rotate by c.rot, then subtract the rotated base origin. A triangle that
      // points down is the canonical one turned by half a turn about its base midpoint and shelf.
      Point2<double> o = Rotated(c.origin, c.rot);
      if (!p.down) {
        tr.rotRad = ScalarType(c.rot);
        tr.tra = Point2x(ScalarType((p.x - o.X()) * sca + offset), ScalarType((p.y - o.Y()) * sca + offset));
      } else {
        tr.rotRad = ScalarType(c.rot + M_PI);
        // R(rot+pi)(q) = -R(rot)(q); the base then spans [x, x+w] at the shelf's top, y + shelfH.
        tr.tra = Point2x(ScalarType((p.x + c.w + o.X()) * sca + offset), ScalarType((p.y + p.shelfH + o.Y()) * sca + offset));
      }
    }
    return ScalarType(sca);
  }

private:
  /// A triangle in its packing frame: base from (0,0) to (w,0), apex (a,h) with 0 <= a <= w, h >= 0.
  /// `rot` turns the input triangle into that frame once `origin` (the input base start) is moved to 0.
  struct Canonical { double w = 0, a = 0, h = 0, rot = 0; Point2<double> origin; };
  /// Where one triangle went: base start `x`, shelf bottom `y` and height, and whether it points down.
  struct Placement { double x = 0, y = 0, shelfH = 0, right = 0; bool down = false; };

  /// Rotates `p` by `angle` radians, as Point2::Rotate does (counterclockwise).
  static Point2<double> Rotated(const Point2<double> &p, double angle)
  {
    const double c = std::cos(angle), s = std::sin(angle);
    return Point2<double>(c * p.X() - s * p.Y(), s * p.X() + c * p.Y());
  }

  /// Puts a triangle in its packing frame: the longest edge becomes the base, traversed so that
  /// the apex lies above it (a rotation never mirrors, so the direction is what decides).
  static Canonical MakeCanonical(const Triangle2x &t)
  {
    int best = 0;
    double bestLen = -1;
    for (int k = 0; k < 3; ++k) {
      const double len = Distance(Point2<double>::Construct(t[k]), Point2<double>::Construct(t[(k + 1) % 3]));
      if (len > bestLen) { bestLen = len; best = k; }
    }
    Point2<double> p0 = Point2<double>::Construct(t[best]), p1 = Point2<double>::Construct(t[(best + 1) % 3]);
    const Point2<double> apex = Point2<double>::Construct(t[(best + 2) % 3]);
    if (((p1 - p0) ^ (apex - p0)) < 0)
      std::swap(p0, p1);
    Canonical c;
    c.w = bestLen;
    c.origin = p0;
    if (c.w <= 0)
      return c;
    const Point2<double> d = (p1 - p0) / c.w;
    c.rot = -std::atan2(d.Y(), d.X());
    c.a = std::clamp((apex - p0) * d, 0.0, c.w);
    c.h = std::max(0.0, (d ^ (apex - p0)));
    return c;
  }

  static const int kBands = 8; ///< horizontal bands of a shelf in which neighbours are kept apart

  /// Horizontal extent [left, right] of a triangle placed at x = 0 on a shelf of height H, over the
  /// heights [y0, y1] of the shelf. Both sides are linear in y, so their extremes are at the ends of
  /// the part of [y0, y1] the triangle covers. Returns false when it covers none of it.
  static bool Span(const Canonical &c, bool down, double H, double y0, double y1, double &left, double &right)
  {
    const double lo = down ? H - c.h : 0, hi = down ? H : c.h;
    const double a = std::max(y0, lo), b = std::min(y1, hi);
    if (a > b)
      return false;
    left = std::numeric_limits<double>::max();
    right = -left;
    for (double y : { a, b }) {
      // t: 0 on the base, 1 at the apex
      const double t = c.h > 0 ? (down ? (H - y) / c.h : y / c.h) : 0;
      const double l = down ? (c.w - c.a) * t : c.a * t;
      const double r = down ? c.w - c.a * t : c.w - (c.w - c.a) * t;
      left = std::min(left, l);
      right = std::max(right, r);
    }
    return true;
  }

  /// One layout pass on shelves no wider than `width`, `g` apart, in input units. Fills `place`
  /// and returns the total height. Each triangle goes right after the previous ones on its shelf,
  /// as far left as the bands allow, pointing whichever way ends further left.
  static double Layout(const std::vector<Canonical> &can, const std::vector<size_t> &order, double width, double g,
                       std::vector<Placement> &place)
  {
    double shelfY = 0, shelfH = -1, top = 0;
    std::array<double, kBands> frontier;
    for (size_t idx : order) {
      const Canonical &c = can[idx];
      for (int attempt = 0; attempt < 2; ++attempt) {
        if (shelfH < 0) { // open a shelf, as tall as the tallest triangle left
          shelfH = c.h;
          frontier.fill(-std::numeric_limits<double>::max());
        }
        Placement best;
        best.right = std::numeric_limits<double>::max();
        for (bool down : { false, true }) {
          double x = 0;
          std::array<double, kBands> l, r;
          std::array<bool, kBands> in;
          for (int b = 0; b < kBands; ++b) {
            in[b] = Span(c, down, shelfH, shelfH * b / kBands, shelfH * (b + 1) / kBands, l[b], r[b]);
            if (in[b] && frontier[b] > -std::numeric_limits<double>::max())
              x = std::max(x, frontier[b] + g - l[b]);
          }
          if (x + c.w < best.right) {
            best.x = x; best.down = down; best.right = x + c.w;
          }
        }
        if (best.right <= width || frontier[0] == -std::numeric_limits<double>::max()) {
          best.y = shelfY;
          best.shelfH = shelfH;
          for (int b = 0; b < kBands; ++b) {
            double l, r;
            if (Span(c, best.down, shelfH, shelfH * b / kBands, shelfH * (b + 1) / kBands, l, r))
              frontier[b] = std::max(frontier[b], best.x + r);
          }
          place[idx] = best;
          top = std::max(top, shelfY + shelfH);
          break;
        }
        shelfY += shelfH + g; // full: next shelf
        shelfH = -1;
      }
    }
    return top;
  }
};

} // namespace vcg

#endif // __VCG_TRIANGLE2_PACKER_H__
