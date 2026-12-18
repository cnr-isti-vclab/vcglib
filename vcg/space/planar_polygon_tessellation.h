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

#ifndef __VCGLIB_PLANAR_POLYGON_TESSELLATOR
#define __VCGLIB_PLANAR_POLYGON_TESSELLATOR

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <deque>
#include <limits>
#include <random>
#include <set>
#include <utility>
#include <vector>
#include <vcg/space/point2.h>
#include <vcg/space/point3.h>

namespace vcg {

/** \addtogroup space */
/*@{*/
namespace planar_polygon_detail {

/// Floating-point expansions (Shewchuk 1997): a number held exactly as a sum of doubles,
/// nonoverlapping and in increasing magnitude, so that the last component carries the sign
/// of the whole. Used only by the exact fallbacks of the predicates below, which run when
/// their floating-point filter cannot decide (nearly degenerate input). Exactness assumes
/// IEEE double arithmetic (no -ffast-math), a correctly rounded std::fma, and no overflow or
/// underflow.
///
/// The capacity N is the most components the operations producing it can give, so that
/// the expansions live on the stack: cocircular input (points on a circle, grid points)
/// sends most incircle tests here, and heap allocations used to dominate them. Zeros are
/// dropped, so the components actually used stay few (a handful for an incircle) and the
/// quadratic operations below stay cheap.
template <int N>
struct Expansion
{
	double c[N];
	int n = 0;

	/// Add \a q, exactly (Shewchuk's Grow-Expansion, dropping zeros). Gives at most one
	/// more component.
	void Grow(double q)
	{
		int k = 0;
		for (int i = 0; i < n; ++i) {
			const double h = c[i], s = q + h, bv = s - q;
			const double err = (q - (s - bv)) + (h - bv);
			if (err != 0) c[k++] = err;
			q = s;
		}
		n = k;
		if (q != 0) c[n++] = q;
	}
	/// The value, approximately, with its sign exact.
	long double Estimate() const { return n == 0 ? 0.0L : static_cast<long double>(c[n - 1]); }
};

/// x - y, exactly, as an expansion of at most two components.
inline Expansion<2> ExpansionDiff(double x, double y)
{
	Expansion<2> e;
	e.Grow(x);
	e.Grow(-y);
	return e;
}

/// e + s * f, exactly; s is +1 or -1.
template <int N, int M>
Expansion<N + M> ExpansionSum(const Expansion<N> &e, const Expansion<M> &f, double s = 1)
{
	Expansion<N + M> r;
	std::copy(e.c, e.c + e.n, r.c);
	r.n = e.n;
	for (int i = 0; i < f.n; ++i) r.Grow(s * f.c[i]);
	return r;
}

/// e * f, exactly: each product of two components is p + err, with err from std::fma.
template <int N, int M>
Expansion<2 * N * M> ExpansionProduct(const Expansion<N> &e, const Expansion<M> &f)
{
	Expansion<2 * N * M> r;
	for (int i = 0; i < e.n; ++i)
		for (int j = 0; j < f.n; ++j) {
			const double p = e.c[i] * f.c[j];
			r.Grow(p);
			r.Grow(std::fma(e.c[i], f.c[j], -p));
		}
	return r;
}

/// The exact part of Orient2D, apart so that the filtered test stays small enough to be
/// inlined in the tessellators' inner loops; nearly collinear points are rare.
inline long double Orient2DExact(const Point2d &a, const Point2d &b, const Point2d &c)
{
	return ExpansionSum(
		ExpansionProduct(ExpansionDiff(b.X(), a.X()), ExpansionDiff(c.Y(), a.Y())),
		ExpansionProduct(ExpansionDiff(b.Y(), a.Y()), ExpansionDiff(c.X(), a.X())), -1).Estimate();
}

/// The exact part of InCircle2D: the same determinant, from exact differences, products and
/// sums. Its sign is exact; its value only approximate. About 40 KB of stack at most.
inline long double InCircle2DExact(const Point2d &a, const Point2d &b, const Point2d &c, const Point2d &d)
{
	const Expansion<2> adx = ExpansionDiff(a.X(), d.X()), ady = ExpansionDiff(a.Y(), d.Y());
	const Expansion<2> bdx = ExpansionDiff(b.X(), d.X()), bdy = ExpansionDiff(b.Y(), d.Y());
	const Expansion<2> cdx = ExpansionDiff(c.X(), d.X()), cdy = ExpansionDiff(c.Y(), d.Y());
	const auto cross = [](const Expansion<2> &ux, const Expansion<2> &uy, const Expansion<2> &vx, const Expansion<2> &vy) {
		return ExpansionSum(ExpansionProduct(ux, vy), ExpansionProduct(uy, vx), -1);
	};
	const auto lift = [](const Expansion<2> &x, const Expansion<2> &y) {
		return ExpansionSum(ExpansionProduct(x, x), ExpansionProduct(y, y));
	};
	const auto det = ExpansionSum(ExpansionSum(
		ExpansionProduct(lift(adx, ady), cross(bdx, bdy, cdx, cdy)),
		ExpansionProduct(lift(bdx, bdy), cross(cdx, cdy, adx, ady))),
		ExpansionProduct(lift(cdx, cdy), cross(adx, ady, bdx, bdy)));
	return det.Estimate();
}

/// Twice the signed area of the triangle (a, b, c): positive when it turns
/// counterclockwise, negative when clockwise, zero when the points are collinear.
///
/// The sign is exact (Shewchuk's adaptive orientation test): the determinant is
/// computed in double together with a bound on its rounding error, and when it does
/// not clear that bound -- nearly collinear points -- it is recomputed exactly, from
/// error-free differences and products (std::fma) summed as a floating-point expansion.
/// So callers comparing with 0 get decisions that agree with each other, which an
/// epsilon cannot promise; the value is only approximate. Exactness assumes IEEE
/// double arithmetic (no -ffast-math) and coordinates far from overflow and underflow.
/// (Before this, the plain determinant was computed in long double, which on many
/// platforms, Apple Silicon among them, is just double.)
inline long double Orient2D(const Point2d &a, const Point2d &b, const Point2d &c)
{
	const double l = (b.X() - a.X()) * (c.Y() - a.Y());
	const double r = (b.Y() - a.Y()) * (c.X() - a.X());
	const double det = l - r;
	const double eps = std::numeric_limits<double>::epsilon() / 2;   // unit roundoff
	if (std::abs(det) >= (3 + 16 * eps) * eps * (std::abs(l) + std::abs(r)))
		return det;
	return Orient2DExact(a, b, c);
}

/// The floating-point stage of InCircle2D: true, with the determinant in \a det, when its
/// sign is certain; false when \a a, \a b, \a c, \a d are too close to cocircular to tell.
inline bool InCircle2DFilter(const Point2d &a, const Point2d &b, const Point2d &c, const Point2d &d, long double &det)
{
	const double adx = a.X() - d.X(), ady = a.Y() - d.Y();
	const double bdx = b.X() - d.X(), bdy = b.Y() - d.Y();
	const double cdx = c.X() - d.X(), cdy = c.Y() - d.Y();
	const double bc1 = bdx * cdy, bc2 = cdx * bdy, ca1 = cdx * ady, ca2 = adx * cdy, ab1 = adx * bdy, ab2 = bdx * ady;
	const double alift = adx * adx + ady * ady, blift = bdx * bdx + bdy * bdy, clift = cdx * cdx + cdy * cdy;
	det = alift * (bc1 - bc2) + blift * (ca1 - ca2) + clift * (ab1 - ab2);
	const double permanent = (std::abs(bc1) + std::abs(bc2)) * alift
	                       + (std::abs(ca1) + std::abs(ca2)) * blift
	                       + (std::abs(ab1) + std::abs(ab2)) * clift;
	const double eps = std::numeric_limits<double>::epsilon() / 2;   // unit roundoff
	return std::abs(det) > (10 + 96 * eps) * eps * permanent;   // Shewchuk's iccerrboundA
}

/// Positive when \a d is inside the circle through \a a, \a b, \a c (taken counterclockwise),
/// negative when outside, zero when the four points are cocircular: the determinant of the
/// incircle test, lifting each point onto the paraboloid x^2 + y^2.
///
/// The sign is exact, like Orient2D's (Shewchuk's adaptive test, first stage): the
/// determinant is computed in double with a bound on its rounding error, and recomputed
/// exactly when it does not clear it. The value is only approximate. If \a a, \a b, \a c
/// turn clockwise the sign is reversed. Delaunay decisions taken with it agree with each
/// other however close to cocircular the points are, which a tolerance cannot promise.
inline long double InCircle2D(const Point2d &a, const Point2d &b, const Point2d &c, const Point2d &d)
{
	long double det;
	return InCircle2DFilter(a, b, c, d, det) ? det : InCircle2DExact(a, b, c, d);
}

struct IndexedPoint2
{
	Point2d point;
	int index;
};

inline long double SignedDoubleArea(const std::vector<IndexedPoint2> &contour)
{
	long double area = 0;
	for (size_t i = 0; i < contour.size(); ++i) {
		const Point2d &a = contour[i].point;
		const Point2d &b = contour[(i + 1) % contour.size()].point;
		area += static_cast<long double>(a.X()) * static_cast<long double>(b.Y()) -
		        static_cast<long double>(a.Y()) * static_cast<long double>(b.X());
	}
	return area;
}

inline bool PointOnSegment(
	const Point2d &point,
	const Point2d &a,
	const Point2d &b,
	long double epsilon)
{
	if (std::abs(Orient2D(a, b, point)) > epsilon)
		return false;
	const long double edgeScale = std::max(
		std::abs(static_cast<long double>(b.X()) - a.X()),
		std::abs(static_cast<long double>(b.Y()) - a.Y()));
	const long double coordinateEpsilon = epsilon
		/ std::max(edgeScale, std::sqrt(epsilon));
	return point.X() >= std::min(a.X(), b.X()) - coordinateEpsilon
		&& point.X() <= std::max(a.X(), b.X()) + coordinateEpsilon
		&& point.Y() >= std::min(a.Y(), b.Y()) - coordinateEpsilon
		&& point.Y() <= std::max(a.Y(), b.Y()) + coordinateEpsilon;
}

inline bool PointInContour(
	const Point2d &point,
	const std::vector<IndexedPoint2> &contour,
	long double epsilon)
{
	bool inside = false;
	for (size_t i = 0, j = contour.size() - 1; i < contour.size(); j = i++) {
		const Point2d &a = contour[j].point;
		const Point2d &b = contour[i].point;
		if (PointOnSegment(point, a, b, epsilon))
			return false;
		if ((a.Y() > point.Y()) != (b.Y() > point.Y())) {
			const long double intersectionX = static_cast<long double>(a.X()) +
				(static_cast<long double>(b.X()) - a.X()) *
				(static_cast<long double>(point.Y()) - a.Y()) / (b.Y() - a.Y());
			if (static_cast<long double>(point.X()) < intersectionX)
				inside = !inside;
		}
	}
	return inside;
}

/// A hash map from edges, each a pair of vertex indices packed into one key, to values:
/// open addressing with linear probing in one array, so that inserting and erasing allocate
/// nothing (std::unordered_map allocates a node each time). Used to build FlipTriangulation's
/// adjacency and for the refinement's boundary edges. Kept at most half full; erasing shifts
/// the following entries back, so no tombstones build up.
template <class V>
struct EdgeMap
{
	static constexpr std::uint64_t Empty = ~std::uint64_t(0);   // the edge (-1, -1), never used
	std::vector<std::pair<std::uint64_t, V>> slot;
	size_t used = 0;
	int shift = 64;

	/// The key of the directed edge (a, b).
	static std::uint64_t Key(int a, int b) { return (std::uint64_t(std::uint32_t(a)) << 32) | std::uint32_t(b); }
	/// The key of the undirected edge {a, b}.
	static std::uint64_t UndirectedKey(int a, int b) { return Key(std::min(a, b), std::max(a, b)); }
	/// Where key k is, or the empty slot where it would go; the table must not be empty.
	size_t Slot(std::uint64_t k) const
	{
		const size_t mask = slot.size() - 1;
		size_t i = size_t((k * 0x9E3779B97F4A7C15ULL) >> shift);   // Fibonacci hashing
		while (slot[i].first != k && slot[i].first != Empty) i = (i + 1) & mask;
		return i;
	}
	/// The value of key k, or null when it is absent.
	const V *Find(std::uint64_t k) const
	{
		if (slot.empty()) return nullptr;
		const size_t i = Slot(k);
		return slot[i].first == k ? &slot[i].second : nullptr;
	}
	bool Contains(std::uint64_t k) const { return Find(k) != nullptr; }
	/// The value of key k, inserted as V() when absent.
	V &operator[](std::uint64_t k)
	{
		if (2 * (used + 1) > slot.size()) Rehash(slot.empty() ? 16 : 2 * slot.size());
		const size_t i = Slot(k);
		if (slot[i].first == Empty) { slot[i] = { k, V() }; ++used; }
		return slot[i].second;
	}
	/// Remove key k, if present.
	void Erase(std::uint64_t k)
	{
		if (slot.empty()) return;
		const size_t mask = slot.size() - 1;
		size_t i = Slot(k);
		if (slot[i].first != k) return;
		for (size_t j = (i + 1) & mask; slot[j].first != Empty; j = (j + 1) & mask) {
			// The entry at j may fill the hole at i unless its home slot lies after i.
			const size_t home = size_t((slot[j].first * 0x9E3779B97F4A7C15ULL) >> shift);
			if (((j - home) & mask) >= ((j - i) & mask)) { slot[i] = slot[j]; i = j; }
		}
		slot[i].first = Empty;
		--used;
	}
	/// Room for n entries without rehashing.
	void Reserve(size_t n) { if (2 * n > slot.size()) { size_t size = 16; while (size < 2 * n) size *= 2; Rehash(size); } }
	/// Move every entry into a table of \a size slots, a power of two.
	void Rehash(size_t size)
	{
		std::vector<std::pair<std::uint64_t, V>> old(size, { Empty, V() });
		old.swap(slot);
		shift = 64;
		for (size_t s = size; s > 1; s /= 2) --shift;
		used = 0;
		for (const auto &e : old)
			if (e.first != Empty) { slot[Slot(e.first)] = e; ++used; }
	}
};

/// A triangulation as counterclockwise index triples, with the adjacency that flips and
/// insertions need. Shared by the constrained Delaunay flips and the quality refinement.
/// \a orient decides convexity and should have an exact sign; \a len2 is the squared length
/// angles are measured with, which may differ from the frame \a orient works in (a projection
/// or a barycentric frame keeps orientations, not angles); \a fixed(a, b) says whether an
/// edge must stay.
///
/// Corners are positions in tris; corner c holds a vertex and the edge from it to the next
/// vertex of its triangle. Each corner knows the corner across its edge (opp) and each vertex
/// one of its corners (vc), so a neighbor is one array read and an edge (a, b) is found by
/// turning around a. A boundary corner, with no triangle across, holds -1 - tag instead: a
/// label of the caller's for that edge (0 unless set with SetTag), which flips and splits
/// carry along, the two halves of a split boundary edge both keeping it. (This replaces a hash map from directed edges to corners, whose random
/// probes dominated the refinement.) A vertex where the region touches itself has several
/// fans of triangles that do not reach each other; it keeps one corner in each (fans), so
/// that Find stays complete. Such vertices come only from the input: flips and splits never
/// make or merge fans.
///
/// Triangles are rewritten only by Flip, SplitTriangle and SplitEdge, which keep the
/// adjacency. Optionally journaled: between BeginJournal() and Undo() every array write is
/// logged, so an insertion that turns out to be unwanted can be taken back exactly.
template <class ORIENT, class LEN2, class FIXED>
struct FlipTriangulation
{
	std::vector<int> &tris;
	ORIENT orient;
	LEN2 len2;
	FIXED fixed;
	std::vector<int> opp;     // per corner: the corner across its edge (where that edge runs back); on the boundary -1 - tag
	std::vector<int> vc;      // per vertex: one of its corners, -1 for none
	std::vector<int> fanAt;   // per vertex: -1, or for a vertex with several fans where they are listed in fans
	std::vector<int> fans;    // per such vertex: how many fans, then a corner in each
	struct Queued { int a, b; size_t at; };
	std::vector<Queued> work; // Legalize's queue, kept for its storage

	static size_t NextCorner(size_t c) { return c % 3 == 2 ? c - 2 : c + 1; }
	static size_t PrevCorner(size_t c) { return c % 3 == 0 ? c + 2 : c - 1; }
	int Next(size_t pos) const { return tris[NextCorner(pos)]; }
	int Apex(size_t pos) const { return tris[PrevCorner(pos)]; }

	FlipTriangulation(std::vector<int> &t, ORIENT o, LEN2 l, FIXED f) : tris(t), orient(o), len2(l), fixed(f)
	{
		// The adjacency, from a map of the directed edges built once.
		EdgeMap<int> corner;
		corner.Reserve(tris.size());
		int top = -1;
		for (size_t c = 0; c < tris.size(); ++c) {
			corner[EdgeMap<int>::Key(tris[c], Next(c))] = int(c);
			top = std::max(top, tris[c]);
		}
		opp.assign(tris.size(), -1);
		for (size_t c = 0; c < tris.size(); ++c)
			if (const int *q = corner.Find(EdgeMap<int>::Key(Next(c), tris[c]))) opp[c] = *q;
		vc.assign(size_t(top + 1), -1);
		fanAt.assign(size_t(top + 1), -1);
		// An open fan has one corner whose previous edge, the one ending at its vertex, has no
		// twin; a vertex with more than one such corner has several fans. (In the plane a
		// vertex with a closed fan has no other.)
		std::vector<int> ends(size_t(top + 1), 0);
		for (size_t c = 0; c < tris.size(); ++c) {
			vc[size_t(tris[c])] = int(c);
			if (opp[PrevCorner(c)] < 0) ++ends[size_t(tris[c])];
		}
		for (size_t c = 0; c < tris.size(); ++c) {
			const size_t v = size_t(tris[c]);
			if (ends[v] < 2 || opp[PrevCorner(c)] >= 0) continue;
			if (fanAt[v] < 0) {
				fanAt[v] = int(fans.size());
				fans.push_back(0);
				fans.resize(fans.size() + size_t(ends[v]), -1);
			}
			const size_t at = size_t(fanAt[v]);
			fans[at + 1 + size_t(fans[at]++)] = int(c);
		}
	}

	/// In the fan of triangles around the vertex at corner c0, the triangle having the directed
	/// edge from that vertex to w (\a out) or from w to it (not \a out), and in \a pos the
	/// corner of that edge. Turns counterclockwise, then, if the fan is open, clockwise, for at
	/// most \a limit steps. 1 when found, 0 when not in the fan, -1 when the limit came first.
	int FindInFan(size_t c0, int w, bool out, size_t limit, size_t &pos) const
	{
		const auto match = [&](size_t c) {
			if (out ? Next(c) != w : Apex(c) != w) return false;
			pos = out ? c : PrevCorner(c);
			return true;
		};
		size_t c = c0, steps = 0;
		for (;;) {
			if (match(c)) return 1;
			if (++steps > limit) return -1;
			const int n = opp[PrevCorner(c)];
			if (n < 0) break;
			c = size_t(n);
			if (c == c0) return 0;
		}
		for (c = c0;;) {
			const int o = opp[c];
			if (o < 0) return 0;
			c = NextCorner(size_t(o));
			if (c == c0) return 0;
			if (match(c)) return 1;
			if (++steps > limit) return -1;
		}
	}
	/// FindInFan over every fan of v.
	int FindAround(int v, int w, bool out, size_t limit, size_t &pos) const
	{
		if (v < 0 || size_t(v) >= vc.size() || vc[size_t(v)] < 0) return 0;
		if (fanAt[size_t(v)] < 0) return FindInFan(size_t(vc[size_t(v)]), w, out, limit, pos);
		const size_t at = size_t(fanAt[size_t(v)]);
		int result = 0;
		for (int i = 1; i <= fans[at]; ++i) {
			const int r = FindInFan(size_t(fans[at + size_t(i)]), w, out, limit, pos);
			if (r == 1) return 1;
			if (r < 0) result = -1;
		}
		return result;
	}
	/// The position in tris of a, in the triangle that has the directed edge (a, b). Turns
	/// around a for a few steps, then around b: a vertex can have thousands of triangles (one
	/// vertex of a fan-like triangulation of cocircular points), and the cost is then that of
	/// the other end.
	bool Find(int a, int b, size_t &pos) const
	{
		const int r = FindAround(a, b, true, 16, pos);
		if (r >= 0) return r == 1;
		return FindAround(b, a, false, size_t(-1), pos) == 1;
	}

	// The journal: every write to tris (0), opp (1), vc (2) and fans (3), with the old value,
	// except to elements appended since BeginJournal(), which Undo() drops.
	struct Write { int array; size_t index; int old; };
	bool journaling = false;
	size_t trisSize = 0, vertexSize = 0;
	std::vector<Write> journal;
	void BeginJournal() { journaling = true; trisSize = tris.size(); vertexSize = vc.size(); journal.clear(); }
	void EndJournal() { journaling = false; }
	std::vector<int> &Array(int k) { return k == 0 ? tris : k == 1 ? opp : k == 2 ? vc : fans; }
	/// Array k, element i, becomes v; logged when journaling.
	void Put(int k, size_t i, int v)
	{
		std::vector<int> &a = Array(k);
		if (journaling && (k == 3 || i < (k == 2 ? vertexSize : trisSize))) journal.push_back({ k, i, a[i] });
		a[i] = v;
	}
	void Undo()
	{
		for (auto w = journal.rbegin(); w != journal.rend(); ++w) Array(w->array)[w->index] = w->old;
		tris.resize(trisSize);
		opp.resize(trisSize);
		vc.resize(vertexSize);
		fanAt.resize(vertexSize);
		journaling = false;
	}
	/// The tag of boundary corner c (opp[c] < 0).
	int Tag(size_t c) const { return -1 - opp[c]; }
	/// Boundary corner c gets \a tag, at least 0; not journaled.
	void SetTag(size_t c, int tag) { opp[c] = -1 - tag; }
	/// Corner p and corner q face each other, or p is on the boundary with the tag in q < 0.
	void Link(size_t p, int q)
	{
		Put(1, p, q);
		if (q >= 0) Put(1, size_t(q), int(p));
	}
	/// Triangle t becomes (a, b, c), appended when t is the end of tris; its adjacency is set
	/// apart, with Link.
	void Triangle(size_t t, int a, int b, int c)
	{
		if (t == tris.size()) { tris.insert(tris.end(), { a, b, c }); opp.insert(opp.end(), { -1, -1, -1 }); }
		else { Put(0, t, a); Put(0, t + 1, b); Put(0, t + 2, c); }
	}
	/// After the triangles at \a ts were rewritten: point their vertices at corners in them
	/// (every vertex of the triangles before is in them after), new vertices included.
	void Register(std::initializer_list<size_t> ts)
	{
		for (size_t t : ts)
			for (size_t c = t; c < t + 3; ++c) {
				const size_t v = size_t(tris[c]);
				if (v >= vc.size()) { vc.resize(v + 1, -1); fanAt.resize(v + 1, -1); }
				Put(2, v, int(c));
				if (fanAt[v] < 0) continue;
				// A fan's corner in a rewritten triangle moves to v's corner there.
				const size_t at = size_t(fanAt[v]);
				for (size_t i = at + 1; i <= at + size_t(fans[at]); ++i)
					for (size_t u : ts)
						if (size_t(fans[i]) - size_t(fans[i]) % 3 == u && tris[size_t(fans[i])] != int(v)) Put(3, i, int(c));
			}
	}

	/// Flip the edge (a, b) at corner p1, of t = (a, b, c), shared with u = (b, a, d): t
	/// becomes (c, a, d) and u (d, b, c), in their slots.
	void Flip(size_t p1)
	{
		const size_t p2 = size_t(opp[p1]), t = p1 - p1 % 3, u = p2 - p2 % 3;
		const int a = tris[p1], b = Next(p1), c = Apex(p1), d = Apex(p2);
		const int bc = opp[NextCorner(p1)], ca = opp[PrevCorner(p1)], ad = opp[NextCorner(p2)], db = opp[PrevCorner(p2)];
		Triangle(t, c, a, d);
		Triangle(u, d, b, c);
		Link(t, ca); Link(t + 1, ad); Link(t + 2, int(u + 2));
		Link(u, db); Link(u + 1, bc);
		Register({ t, u });
	}
	/// Put the new vertex x inside triangle t = (a, b, c): t becomes (a, b, x), and (b, c, x),
	/// (c, a, x) are appended. Its edges are queued for Legalize().
	void SplitTriangle(size_t t, int x)
	{
		const int a = tris[t], b = tris[t + 1], c = tris[t + 2];
		const int ab = opp[t], bc = opp[t + 1], ca = opp[t + 2];
		const size_t t1 = tris.size(), t2 = t1 + 3;
		Triangle(t, a, b, x);
		Triangle(t1, b, c, x);
		Triangle(t2, c, a, x);
		Link(t, ab); Link(t + 1, int(t1 + 2)); Link(t + 2, int(t2 + 1));
		Link(t1, bc); Link(t1 + 1, int(t2 + 2));
		Link(t2, ca);
		Register({ t, t1, t2 });
		Queue(a, b, t); Queue(b, c, t1); Queue(c, a, t2);
	}
	/// Put the new vertex x on the edge (a, b) at corner p, of t = (a, b, c): t becomes
	/// (a, x, c) and (x, b, c) is appended; when the edge has a twin, in u = (b, a, d), u
	/// becomes (b, x, d) and (x, a, d) is appended too. The edges opposite x are queued for
	/// Legalize().
	void SplitEdge(size_t p, int x)
	{
		const size_t t = p - p % 3, t1 = tris.size();
		const int a = tris[p], b = Next(p), c = Apex(p), q = opp[p];
		const int bc = opp[NextCorner(p)], ca = opp[PrevCorner(p)];
		Triangle(t, a, x, c);
		Triangle(t1, x, b, c);
		Link(t + 1, int(t1 + 2)); Link(t + 2, ca); Link(t1 + 1, bc);
		Queue(b, c, t1 + 1); Queue(c, a, t + 2);
		if (q < 0) {
			Link(t, q); Link(t1, q);   // both halves keep the boundary tag
			Register({ t, t1 });
			return;
		}
		const size_t u = size_t(q) - size_t(q) % 3, u1 = t1 + 3;
		const int d = Apex(size_t(q)), ad = opp[NextCorner(size_t(q))], db = opp[PrevCorner(size_t(q))];
		Triangle(u, b, x, d);
		Triangle(u1, x, a, d);
		Link(t, int(u1)); Link(t1, int(u));
		Link(u + 1, int(u1 + 2)); Link(u + 2, db); Link(u1 + 1, ad);
		Register({ t, t1, u, u1 });
		Queue(a, d, u1 + 1); Queue(d, b, u + 2);
	}

	/// The largest cosine among the angles of (a, b, c): larger as its smallest angle shrinks.
	double MaxCos(int a, int b, int c) const
	{
		const double ab = len2(a, b), bc = len2(b, c), ca = len2(c, a);
		const double lab = std::sqrt(ab), lbc = std::sqrt(bc), lca = std::sqrt(ca);   // products of lengths, not of squares, stay in range
		return std::max({ (ab + ca - bc) / (2 * lab * lca),
		                  (ab + bc - ca) / (2 * lab * lbc),
		                  (bc + ca - ab) / (2 * lbc * lca) });
	}
	/// The cosine of the angle at c of the triangle (a, b, c), the one facing the edge (a, b).
	double CosAt(int c, int a, int b) const
	{
		const double ca = len2(c, a), cb = len2(c, b);
		return (ca + cb - len2(a, b)) / (2 * std::sqrt(ca) * std::sqrt(cb));
	}
	/// Lawson's flips over the queued edges: an edge (a, b) that is not fixed is flipped when its
	/// two triangles (a, b, c) and (b, a, d) form a strictly convex quad and it is not locally
	/// Delaunay: d is inside the circle through a, b, c, that is the angles at c and d facing
	/// it add up to more than pi, cos C + cos D < 0. This is the incircle test written with
	/// lengths alone, so it holds in the metric of len2. The flips then stop (each lowers the
	/// lifted surface of the Delaunay lifting map) at the constrained Delaunay triangulation.
	/// Boundary edges, with one triangle, stay. The small tolerance only keeps nearly cocircular
	/// quads from flipping back and forth.
	///
	/// (Comparing the smallest angles instead, as this did before, is equivalent in exact
	/// arithmetic but not in floating point: in a thin region the smallest angle often sits at
	/// a corner the flip barely changes, so the Delaunay choice improves it by less than any
	/// tolerance, and visibly non-Delaunay triangles stayed. Their circumcenters fall outside
	/// the region, which breaks the quality refinement built on these flips.)
	///
	///
	/// The queue is filled by Queue(), and by the splits with the edges around the new vertex.
	/// Each edge carries the corner it was put at, used while it still holds the edge (a
	/// directed edge is in one place only), so that it need not be looked up.
	void Legalize()
	{
		for (size_t head = 0; head < work.size(); ++head) {
			const int a = work[head].a, b = work[head].b;
			size_t p1 = work[head].at;
			if (!(p1 < tris.size() && tris[p1] == a && Next(p1) == b) && !Find(a, b, p1)) continue;
			if (opp[p1] < 0 || fixed(a, b)) continue;
			const size_t p2 = size_t(opp[p1]), t = p1 - p1 % 3, u = p2 - p2 % 3;
			const int c = Apex(p1), d = Apex(p2);
			if (!(orient(c, a, d) > 0 && orient(d, b, c) > 0)) continue;
			if (!(CosAt(c, a, b) + CosAt(d, b, a) < -1e-12)) continue;
			Flip(p1);   // t = (c, a, d), u = (d, b, c)
			work.insert(work.end(), { { a, d, t + 1 }, { d, b, u }, { b, c, u + 1 }, { c, a, t } });
		}
		work.clear();
	}
	/// Queue the edge (a, b), at corner \a at if known, for Legalize().
	void Queue(int a, int b, size_t at = size_t(-1)) { work.push_back({ a, b, at }); }
	void LegalizeAll()
	{
		for (size_t i = 0; i < tris.size(); ++i)
			if (tris[i] < Next(i)) Queue(tris[i], Next(i), i);
		Legalize();
	}
};

template <class ORIENT, class LEN2, class FIXED>
FlipTriangulation<ORIENT, LEN2, FIXED> MakeFlipTriangulation(std::vector<int> &t, ORIENT o, LEN2 l, FIXED f)
{
	return FlipTriangulation<ORIENT, LEN2, FIXED>(t, o, l, f);
}

} // namespace planar_polygon_detail

/**
 * Flip a triangulation to the constrained Delaunay one (Lawson's flips).
 *
 * \a tris holds counterclockwise triangles as index triples. An interior edge that is
 * not in \a fixed (pairs, smaller index first) is flipped when its two triangles form a
 * strictly convex quad and it is not locally Delaunay (the two angles facing it add up to
 * more than pi); the flips stop at the constrained Delaunay triangulation. Boundary edges,
 * having one triangle, never flip. \a orient(a, b, c)
 * decides convexity and should have an exact sign (Orient2D); \a len2(a, b) is the squared
 * length the angles are measured with, which may differ from the frame \a orient works in:
 * a projection or a barycentric frame keeps orientations but not angles.
 *
 * Used where triangle quality matters: the faces rebuilt around an embedded curve
 * (CoMEmbed) and, on request, the planar contour tessellators.
 */
template <class ORIENT, class LEN2>
void FlipToConstrainedDelaunay(std::vector<int> &tris, const std::set<std::pair<int, int>> &fixed,
                               ORIENT orient, LEN2 len2)
{
	auto ft = planar_polygon_detail::MakeFlipTriangulation(tris, orient, len2,
		[&fixed](int a, int b) { return fixed.count({std::min(a, b), std::max(a, b)}) > 0; });
	ft.LegalizeAll();
}

/// How RefinePlanarTriangulation2 refines.
struct PlanarRefinement
{
	double minAngle = 20;        ///< degrees; no triangle should have a smaller angle, unless the input forces it
	bool splitBoundary = false;  ///< may points be added on the boundary edges? Needed for the guarantee near the boundary
	int maxSteiner = -1;         ///< at most this many points; negative: a default sized on the input, see RefinePlanarTriangulation2
};

/// A point RefinePlanarTriangulation2 added, and how: on the boundary edge from input point
/// \a a to input point \a b at parameter \a t (\a c < 0), or inside the triangle (\a a, \a b,
/// \a c) -- input or earlier added points -- with barycentric weights \a w. Enough for a
/// caller to give it the attributes of where it lies, in the order the points were added.
struct SteinerPoint
{
	int a = -1, b = -1, c = -1;
	double t = 0;
	double w[3] = { 0, 0, 0 };
};

/**
 * Refine a constrained Delaunay triangulation of a planar region by adding points, until
 * no triangle has an angle below \a opt.minAngle (Delaunay refinement: Ruppert 1995, with
 * the improvements described by Shewchuk 2002).
 *
 * \a points are the vertices, \a tris counterclockwise triples, Delaunay with respect to
 * their boundary edges (FlipToConstrainedDelaunay, or TessellatePlanarContours2).
 * The boundary is the edges that have one triangle; it is the only
 * constraint. Added points are appended to \a points, the triangulation is rewritten in
 * \a tris, and each added point is described in \a added.
 *
 * A bad triangle is split at its circumcenter, or at Ungor's off-center, closer in, when
 * that is enough: the apex of the isosceles triangle on its shortest edge whose apex angle
 * is the target, which reaches the same quality with fewer points. A point that would
 * encroach on a boundary edge (lie inside the circle having that edge as diameter) is not
 * inserted; the edge is split instead, at its midpoint or, next to an input vertex, at a
 * power-of-two distance from it ("concentric shells"), so two edges meeting at a small
 * angle do not split each other forever. A thin triangle whose small angle comes from the
 * input itself -- its shortest edge joins two points on two boundary edges, equidistant
 * from the input vertex where those meet -- is left alone (Miller, Pav and Walkington).
 *
 * Without \a opt.splitBoundary the boundary is kept as it is: a point that would land
 * beyond a boundary edge, or encroach on one, is not inserted, and the triangles along the
 * boundary are improved only as far as that allows. Points on a boundary edge are on it exactly by construction: tests
 * involving them and that edge treat them as collinear.
 *
 * Returns the number of points added. Below about 20.7 degrees the refinement provably
 * stops; up to about 33 it does in practice; the budget \a opt.maxSteiner stops it in any
 * case, and \a opt.minAngle is clamped to 34. The default budget is twenty times the input
 * points plus a hundred and, with \a opt.splitBoundary, four times the boundary length over
 * its shortest edge: a thin region needs points along its whole boundary, spaced like its
 * width (a 1:N rectangle about N). It is capped at 2^24 points, to bound memory.
 *
 * A boundary edge is not split once its midpoint would round onto an endpoint, so the
 * refinement never makes duplicate points or degenerate triangles; where that happens (edges
 * a few units in the last place long, for coordinates large next to the region) it stops
 * short of \a opt.minAngle there.
 */
inline int RefinePlanarTriangulation2(std::vector<Point2d> &points, std::vector<int> &tris,
                                      const PlanarRefinement &opt, std::vector<SteinerPoint> &added)
{
	using namespace planar_polygon_detail;
	const int inputCount = int(points.size());
	const double pi = std::acos(-1.0);
	const double minAngle = std::min(opt.minAngle, 34.0) * pi / 180;
	if (!(minAngle > 0) || tris.empty()) return 0;
	const double cosMax = std::cos(minAngle);
	const double offDistance = 0.475 / std::tan(minAngle / 2);   // from the shortest edge, times its length
	const auto ukey = [](int a, int b) { return EdgeMap<int>::UndirectedKey(a, b); };

	// The boundary edges, each remembered as a piece of the input edge it came from: the tag
	// of its corner in the triangulation (FlipTriangulation::Tag) indexes segments.
	std::vector<std::array<int, 2>> segments;            // the input boundary edges
	std::vector<int> pointSegment(points.size(), -1);     // the input edge a point was added on
	const auto onSegment = [&](int p, int s) {
		return p == segments[size_t(s)][0] || p == segments[size_t(s)][1] || pointSegment[size_t(p)] == s;
	};
	// Points added on an input edge are on it exactly: three points of one edge are collinear.
	const auto orient = [&](int a, int b, int c) -> long double {
		for (int s : { pointSegment[size_t(a)], pointSegment[size_t(b)], pointSegment[size_t(c)] })
			if (s >= 0 && onSegment(a, s) && onSegment(b, s) && onSegment(c, s)) return 0;
		return Orient2D(points[size_t(a)], points[size_t(b)], points[size_t(c)]);
	};
	const auto len2 = [&](int a, int b) { return (points[size_t(a)] - points[size_t(b)]).SquaredNorm(); };
	// The boundary edges have one triangle, so Legalize leaves them without being told.
	auto ft = MakeFlipTriangulation(tris, orient, len2, [](int, int) { return false; });
	for (size_t c = 0; c < tris.size(); ++c)
		if (ft.opp[c] < 0) { ft.SetTag(c, int(segments.size())); segments.push_back({{tris[c], ft.Next(c)}}); }
	int budget = opt.maxSteiner;
	if (budget < 0) {
		double length = 0, shortest = std::numeric_limits<double>::max();
		for (const auto &s : segments) {
			const double l = std::sqrt((points[size_t(s[0])] - points[size_t(s[1])]).SquaredNorm());
			length += l;
			if (l > 0) shortest = std::min(shortest, l);
		}
		const double perBoundary = opt.splitBoundary && length > 0 ? 4 * length / shortest : 0;
		budget = int(std::min(20.0 * inputCount + 100 + perBoundary, double(1 << 24)));
	}
	// p inside the circle that has ab as diameter.
	const auto encroaches = [&](int p, int a, int b) {
		return (points[size_t(a)] - points[size_t(p)]).dot(points[size_t(b)] - points[size_t(p)]) < 0;
	};

	// The bad triangles, worst first, with their vertices and the corner of the first, which
	// spares looking the triangle up while it is still there. A bucket queue, as in Triangle:
	// buckets by smallest angle, roughly linear in it (by the square root of 1 - cos), first in
	// first out within one. A heap ordered them exactly, at a logarithmic cost that showed.
	// The order changes how many points are added, within a few percent on most inputs, up
	// to 15% more on cocircular ones; last in first out within a bucket did worse there.
	constexpr int bucketCount = 1024;
	std::vector<std::vector<std::array<int, 4>>> bucket(bucketCount);
	std::vector<size_t> bucketHead(bucketCount, 0);   // the first entry of each not yet taken
	int topBucket = -1;                               // no bucket above it has entries
	const auto pushBad = [&](double cs, const std::array<int, 4> &t) {
		const double s = std::sqrt(std::max(0.0, (1 - cs) / (1 - cosMax)));
		const int b = std::clamp(int((1 - s) * bucketCount), 0, bucketCount - 1);
		bucket[size_t(b)].push_back(t);
		topBucket = std::max(topBucket, b);
	};
	// The worst bad triangle, taken off the queue; false when there is none.
	const auto popBad = [&](std::array<int, 4> &t) {
		for (; topBucket >= 0; --topBucket) {
			std::vector<std::array<int, 4>> &q = bucket[size_t(topBucket)];
			size_t &h = bucketHead[size_t(topBucket)];
			if (h < q.size()) { t = q[h++]; return true; }
			q.clear();   // drained: its storage is reused from the start
			h = 0;
		}
		return false;
	};
	const auto test = [&](int a, int b, int c, size_t at) {
		if (!(len2(a, b) > 0 && len2(b, c) > 0 && len2(c, a) > 0)) return;
		const double cs = ft.MaxCos(a, b, c);
		if (!(cs > cosMax)) return;
		int p = a, q = b;   // the shortest edge
		if (len2(b, c) < len2(p, q)) { p = b; q = c; }
		if (len2(c, a) < len2(p, q)) { p = c; q = a; }
		// The small angle is the input's: the shortest edge joins points added on two input
		// edges, equidistant from the input vertex where these meet. Splitting would not end.
		const int sp = pointSegment[size_t(p)], sq = pointSegment[size_t(q)];
		if (sp >= 0 && sq >= 0 && sp != sq)
			for (int j : segments[size_t(sp)])
				if (j == segments[size_t(sq)][0] || j == segments[size_t(sq)][1]) {
					const double d1 = len2(j, p), d2 = len2(j, q);
					if (d1 < 1.001 * d2 && d1 > 0.999 * d2) return;
				}
		pushBad(cs, {{a, b, c, int(at)}});
	};
	for (size_t t = 0; t < tris.size(); t += 3) test(tris[t], tris[t + 1], tris[t + 2], t);

	// The corners of v in the triangles around it, starting from the triangle at slot t; in a
	// buffer reused from one call to the next.
	std::vector<size_t> around;
	const auto star = [&](int v, size_t t) -> const std::vector<size_t> & {
		size_t start = t;
		while (tris[start] != v) ++start;
		around.clear();
		size_t cur = start;
		for (;;) {   // counterclockwise: across the edge (apex, v)
			around.push_back(cur);
			const int next = ft.opp[ft.PrevCorner(cur)];
			if (next < 0) break;                          // the boundary
			if (size_t(next) == start) return around;     // all the way round
			cur = size_t(next);
		}
		for (cur = start;;) {   // stopped by the boundary: clockwise from the start as well
			const int back = ft.opp[cur];                 // across the edge (v, next)
			if (back < 0) break;
			cur = ft.NextCorner(size_t(back));            // v's corner in that triangle
			around.push_back(cur);
		}
		return around;
	};
	std::deque<std::pair<int, int>> encroached;   // boundary edges to split
	EdgeMap<bool> unsplittable;                    // boundary edges too short to split in double
	const auto splittable = [&](int a, int b) { return !unsplittable.Contains(ukey(a, b)); };
	// After v went in: queue the triangles around it that are bad. With \a listEncroached,
	// also queue in encroached the boundary edges of those triangles that are encroached on by
	// the opposite vertex: the edges facing v, and, when v was added on the boundary, the two
	// halves it split the edge into, whose opposite vertex may be the old one or a new one
	// after the flips. Leaving the halves out keeps long encroached edges in place, so
	// circumcenters fall outside the domain, and Ruppert's guarantee that they do not is lost.
	const auto afterInsert = [&](int v, size_t t, bool listEncroached) {
		for (size_t c : star(v, t)) {
			if (listEncroached)
				for (size_t e : { ft.NextCorner(c), c, ft.PrevCorner(c) })   // the edges (n, o), (v, n), (o, v)
					if (ft.opp[e] < 0 && splittable(tris[e], ft.Next(e)) && encroaches(ft.Apex(e), tris[e], ft.Next(e)))
						encroached.push_back({tris[e], ft.Next(e)});
			test(v, ft.Next(c), ft.Apex(c), c);
		}
	};
	if (opt.splitBoundary)
		for (size_t i = 0; i < tris.size(); ++i)
			if (ft.opp[i] < 0 && encroaches(ft.Apex(i), tris[i], ft.Next(i)))
				encroached.push_back({tris[i], ft.Next(i)});

	int steiner = 0;
	std::vector<std::pair<int, int>> enc;   // per insertion, the boundary edges it encroaches on
	std::array<int, 4> tri;
	// Split the boundary edge (a, b), triangle (a, b, c), at the point x on it; nothing when
	// (a, b) is no longer a boundary edge. Instead, mark the edge unsplittable when x rounds
	// onto an endpoint or would not make two counterclockwise triangles with c: the edge is
	// down to a few units in the last place, and splitting it would make duplicate points and
	// degenerate triangles.
	const auto splitBoundaryEdge = [&](int a, int b) {
		size_t pos;
		if (!ft.Find(a, b, pos) || ft.opp[pos] >= 0) return;
		const int s = ft.Tag(pos);
		const int c = ft.Apex(pos);
		// Midway, or next to an input vertex at a power-of-two distance from it: edges that
		// meet at a small angle are then split at the same radii and stop encroaching.
		const double l = std::sqrt(len2(a, b));
		double f = 0.5;
		if ((a < inputCount) != (b < inputCount)) {
			double p2 = 1;
			while (l > 3 * p2) p2 *= 2;
			while (l < 1.5 * p2) p2 /= 2;
			f = (a < inputCount) ? p2 / l : 1 - p2 / l;
		}
		const Point2d xp = points[size_t(a)] + (points[size_t(b)] - points[size_t(a)]) * f;
		if (xp == points[size_t(a)] || xp == points[size_t(b)]
		    || !(Orient2D(points[size_t(a)], xp, points[size_t(c)]) > 0)
		    || !(Orient2D(xp, points[size_t(b)], points[size_t(c)]) > 0)) {
			unsplittable[ukey(a, b)] = true;
			return;
		}
		const int x = int(points.size());
		points.push_back(xp);
		pointSegment.push_back(s);
		const size_t t = pos - pos % 3;
		ft.SplitEdge(pos, x);
		ft.Legalize();
		SteinerPoint sp;
		const int o0 = segments[size_t(s)][0], o1 = segments[size_t(s)][1];
		sp.a = o0; sp.b = o1;
		sp.t = std::sqrt(len2(o0, x) / len2(o0, o1));
		added.push_back(sp);
		++steiner;
		afterInsert(x, t, true);
	};

	while (steiner < budget) {
		if (!encroached.empty()) {
			// Split whatever is still a boundary edge: it was encroached on by a vertex, by a
			// point that was taken back, or lay between a bad triangle and its circumcenter.
			const auto e = encroached.front();
			encroached.pop_front();
			if (splittable(e.first, e.second)) splitBoundaryEdge(e.first, e.second);
			continue;
		}
		if (!popBad(tri)) break;
		size_t pos = size_t(tri[3]);
		if (!(pos < tris.size() && tris[pos] == tri[0] && ft.Next(pos) == tri[1])
		    && !ft.Find(tri[0], tri[1], pos)) continue;
		if (ft.Apex(pos) != tri[2]) continue;   // gone meanwhile
		// The circumcenter, or the off-center when it is closer to the shortest edge.
		const Point2d &A = points[size_t(tri[0])], &B = points[size_t(tri[1])], &C = points[size_t(tri[2])];
		const Point2d ab = B - A, ac = C - A;
		const double d = 2 * (ab[0] * ac[1] - ab[1] * ac[0]);
		if (!(std::abs(d) > 0)) continue;
		const Point2d cc = A + Point2d((ac[1] * ab.SquaredNorm() - ab[1] * ac.SquaredNorm()) / d,
		                               (ab[0] * ac.SquaredNorm() - ac[0] * ab.SquaredNorm()) / d);
		int p = tri[0], q = tri[1];
		if (len2(tri[1], tri[2]) < len2(p, q)) { p = tri[1]; q = tri[2]; }
		if (len2(tri[2], tri[0]) < len2(p, q)) { p = tri[2]; q = tri[0]; }
		const Point2d mid = (points[size_t(p)] + points[size_t(q)]) * 0.5;
		const double h = offDistance * std::sqrt(len2(p, q)), toCc = (cc - mid).Norm();
		const Point2d x = (h < toCc) ? mid + (cc - mid) * (h / toCc) : cc;
		if (!std::isfinite(x[0]) || !std::isfinite(x[1])) continue;

		// Locate it, walking from the bad triangle.
		const int xi = int(points.size());
		points.push_back(x);
		pointSegment.push_back(-1);
		enum { Inside, OnEdge, OnBoundary, Beyond, Nowhere } where = Nowhere;
		size_t t = pos - pos % 3;
		int ea = -1, eb = -1;
		size_t onCorner = 0;   // for OnEdge, the corner of the edge (ea, eb)
		for (size_t step = 0; step < tris.size(); ++step) {
			int neg = -1, zeros = 0, zeroEdge = -1;
			for (int k = 0; k < 3; ++k) {
				const int k1 = int((k + step) % 3);
				const long double o = orient(tris[t + k1], tris[t + (k1 + 1) % 3], xi);
				if (o < 0 && neg < 0) neg = k1;
				if (o == 0) { ++zeros; zeroEdge = k1; }
			}
			if (neg >= 0) {
				ea = tris[t + neg]; eb = tris[t + (neg + 1) % 3];
				const int back = ft.opp[t + size_t(neg)];
				if (back < 0) { where = Beyond; break; }   // a boundary edge
				t = size_t(back) - size_t(back) % 3;
				continue;
			}
			if (zeros == 0) where = Inside;
			else if (zeros == 1) {
				onCorner = t + size_t(zeroEdge);
				ea = tris[onCorner]; eb = tris[t + (zeroEdge + 1) % 3];
				where = ft.opp[onCorner] < 0 ? OnBoundary : OnEdge;
			}
			break;
		}
		if (where != Inside && where != OnEdge) {
			points.pop_back();
			pointSegment.pop_back();
			// Beyond a boundary edge, or on one: that edge is in the way. Split it, if allowed,
			// and come back to this triangle.
			if (opt.splitBoundary && (where == Beyond || where == OnBoundary) && splittable(ea, eb)) {
				encroached.push_back({ea, eb});
				pushBad(ft.MaxCos(tri[0], tri[1], tri[2]), {{tri[0], tri[1], tri[2], int(pos)}});
			}
			continue;
		}
		// Where it goes, for the caller: the triangle it falls in and its weights there.
		SteinerPoint sp;
		sp.a = tris[t]; sp.b = tris[t + 1]; sp.c = tris[t + 2];
		{
			const long double area = Orient2D(points[size_t(sp.a)], points[size_t(sp.b)], points[size_t(sp.c)]);
			sp.w[0] = double(Orient2D(points[size_t(sp.b)], points[size_t(sp.c)], x) / area);
			sp.w[1] = double(Orient2D(points[size_t(sp.c)], points[size_t(sp.a)], x) / area);
			sp.w[2] = 1 - sp.w[0] - sp.w[1];
		}
		ft.BeginJournal();
		if (where == Inside) ft.SplitTriangle(t, xi);
		else ft.SplitEdge(onCorner, xi);
		ft.Legalize();
		enc.clear();
		for (size_t c : star(xi, t)) {
			const size_t e = ft.NextCorner(c);   // the edge facing xi
			if (ft.opp[e] < 0 && encroaches(xi, tris[e], ft.Next(e))) enc.push_back({tris[e], ft.Next(e)});
		}
		if (!enc.empty()) {
			// It would encroach on the boundary: take it back. The edges it encroaches on are
			// split instead, when that is allowed, and the triangle tried again; otherwise the
			// triangle stays as it is, since a point that close to a fixed edge would only
			// make thinner triangles against it.
			ft.Undo();
			points.pop_back();
			pointSegment.pop_back();
			// Only the edges that can still be split: the triangle is tried again only after a
			// split, which either adds a point or marks the edge, so the retries end.
			enc.erase(std::remove_if(enc.begin(), enc.end(), [&](const auto &e) { return !splittable(e.first, e.second); }), enc.end());
			if (opt.splitBoundary && !enc.empty()) {
				encroached.insert(encroached.end(), enc.begin(), enc.end());
				pushBad(ft.MaxCos(tri[0], tri[1], tri[2]), {{tri[0], tri[1], tri[2], int(pos)}});
			}
			continue;
		}
		ft.EndJournal();
		added.push_back(sp);
		++steiner;
		afterInsert(xi, t, false);
	}
	return steiner;
}

namespace planar_polygon_detail {

/**
 * A constrained Delaunay triangulation of points in the plane, built incrementally: the
 * builder behind the planar tessellators, through ConstrainedDelaunayLoops.
 *
 * Triangles are counterclockwise vertex triples with, for each edge k (from vertex k to
 * vertex k+1), the triangle across it (-1 for none) and how many constraints lie on it.
 * Every decision is an exact predicate (Orient2D, InCircle2D) on the input coordinates, used
 * as given: no translation, which would round collinear or cocircular points apart (the
 * caller may scale by a power of two, which is exact). The coordinates must be of moderate
 * magnitude, as ConstrainedDelaunayLoops makes them (the largest about 1): the predicates
 * assume that their products neither overflow nor underflow. Three vertices far outside the input enclose it, so every point falls inside a
 * triangle; they are outside every constraint and cannot be seen across one, so they do not
 * change the triangulation of a region bounded by constraints, and the region is then
 * extracted by parity.
 *
 * Usage: construct with the points, Insert() each point once (InsertAll() does them all, in
 * a spatially coherent random order), then InsertSegment() each constraint, then
 * EvenOddRegion().
 */
struct ConstrainedDelaunay2
{
	std::vector<Point2d> p;                       // the points, then the three enclosing vertices
	struct Triangle { std::array<int, 3> v, n, c; };   // vertices, neighbors, constraint counts
	std::vector<Triangle> tri;
	std::vector<int> vt;                          // per vertex: a triangle having it, -1 before its insertion
	int last = 0;                                 // where the next point location starts
	std::vector<int> stack;                       // scratch: triangles Insert legalizes, EvenOddRegion visits
	int superBase = 0;                            // index of the first enclosing vertex
	bool touching = false;                        // has InsertSegment split a segment at a vertex on it?

	static int Nx(int k) { return k == 2 ? 0 : k + 1; }
	static int Pv(int k) { return k == 0 ? 2 : k - 1; }
	long double Orient(int a, int b, int c) const { return Orient2D(p[size_t(a)], p[size_t(b)], p[size_t(c)]); }

	/// \a points must be finite and distinct (merge repeated points first). They are taken
	/// over; room for three more spares a reallocation.
	explicit ConstrainedDelaunay2(std::vector<Point2d> points) : p(std::move(points)), vt(p.size() + 3, -1)
	{
		Point2d lo = p.empty() ? Point2d(0, 0) : p[0], hi = lo;
		for (const Point2d &q : p) {
			lo = Point2d(std::min(lo.X(), q.X()), std::min(lo.Y(), q.Y()));
			hi = Point2d(std::max(hi.X(), q.X()), std::max(hi.Y(), q.Y()));
		}
		const Point2d c = (lo + hi) * 0.5;
		// The extent, or for input with none (a single point) a size its coordinates can
		// still resolve 1e3 times over, so that the enclosing vertices stay distinct from it.
		double m = std::max({ hi.X() - lo.X(), hi.Y() - lo.Y(), 1e-12 * std::max(std::abs(c.X()), std::abs(c.Y())) });
		if (m == 0) m = 1;
		superBase = int(p.size());
		p.reserve(p.size() + 3);
		const size_t triangles = 2 * p.size() + 1;   // n points and 3 enclosing vertices
		tri.reserve(triangles);
		stack.reserve(64);
		// Deliberately not symmetric about c: mirror-image enclosing vertices are exactly
		// cocircular with any two input points mirrored the same way (two corners of the
		// bounding box at one height, say), which sent an incircle test per polygon face to
		// the exact fallback.
		p.push_back(c + Point2d(-1e3 * m, -0.9e3 * m));
		p.push_back(c + Point2d(1.1e3 * m, -1e3 * m));
		p.push_back(c + Point2d(0.05e3 * m, 1e3 * m));
		tri.push_back({ { { superBase, superBase + 1, superBase + 2 } }, { { -1, -1, -1 } }, { { 0, 0, 0 } } });
		for (int k = 0; k < 3; ++k) vt[size_t(superBase + k)] = 0;
	}

	/// Write triangle t (appending it when t is the next index) and register its vertices.
	void Set(int t, const std::array<int, 3> &v, const std::array<int, 3> &n, const std::array<int, 3> &c)
	{
		if (t == int(tri.size())) tri.push_back({ v, n, c });
		else tri[size_t(t)] = { v, n, c };
		for (int k = 0; k < 3; ++k) vt[size_t(v[k])] = t;
	}
	/// In the triangle x across an edge of t, point that edge (the one starting at vertex
	/// \a from in x) to \a t.
	void Relink(int x, int from, int t)
	{
		if (x < 0) return;
		for (int k = 0; k < 3; ++k)
			if (tri[size_t(x)].v[k] == from) { tri[size_t(x)].n[k] = t; return; }
	}
	int IndexIn(int t, int v) const { return tri[size_t(t)].v[0] == v ? 0 : (tri[size_t(t)].v[1] == v ? 1 : 2); }
	/// The triangle having the directed edge (a, b), and the edge's index there; false if
	/// none. Turns counterclockwise around a, then clockwise if the fan is open (only the
	/// enclosing vertices have open fans).
	bool FindEdge(int a, int b, int &t, int &k) const
	{
		const int start = vt[size_t(a)];
		for (int turn = 0; turn < 2; ++turn) {
			t = start;
			do {
				k = IndexIn(t, a);
				if (tri[size_t(t)].v[Nx(k)] == b) return true;
				t = tri[size_t(t)].n[turn == 0 ? Pv(k) : k];   // across (prev, a), or across (a, next)
			} while (t >= 0 && t != start);
			if (t == start) return false;
		}
		return false;
	}

	/// Flip edge k of t, (a, b), shared with u = (b, a, d): t becomes (c, a, d), u (d, b, c).
	void Flip(int t, int k)
	{
		const std::array<int, 3> V = tri[size_t(t)].v, N = tri[size_t(t)].n, C = tri[size_t(t)].c;
		const int a = V[k], b = V[Nx(k)], c = V[Pv(k)], u = N[k];
		const int j = IndexIn(u, b);
		const std::array<int, 3> U = tri[size_t(u)].v, M = tri[size_t(u)].n, D = tri[size_t(u)].c;
		const int d = U[Pv(j)];
		const int tbc = N[Nx(k)], tca = N[Pv(k)], uad = M[Nx(j)], udb = M[Pv(j)];
		Set(t, { { c, a, d } }, { { tca, uad, u } }, { { C[Pv(k)], D[Nx(j)], 0 } });
		Set(u, { { d, b, c } }, { { udb, tbc, t } }, { { D[Pv(j)], C[Nx(k)], 0 } });
		Relink(tbc, c, u);
		Relink(uad, d, t);
	}

	/// Restore the Delaunay property around the queued edges (Lawson's flips with the exact
	/// incircle test); constrained edges stay.
	void Legalize(std::vector<std::pair<int, int>> &queue)
	{
		while (!queue.empty()) {
			const auto [a, b] = queue.back();
			queue.pop_back();
			int t, k;
			if (!FindEdge(a, b, t, k) || tri[size_t(t)].c[k] > 0) continue;
			const int u = tri[size_t(t)].n[k];
			if (u < 0) continue;
			const int c = tri[size_t(t)].v[Pv(k)], d = tri[size_t(u)].v[Pv(IndexIn(u, b))];
			if (!(InCircle2D(p[size_t(a)], p[size_t(b)], p[size_t(c)], p[size_t(d)]) > 0)) continue;
			Flip(t, k);
			queue.insert(queue.end(), { { a, d }, { d, b }, { b, c }, { c, a } });
		}
	}

	/// Restore the Delaunay property after inserting q, given in \a stack the new triangles,
	/// each having q (Lawson's flips with the exact incircle test, by triangle rather than by
	/// edge: de Berg et al., 9.3). Only the edges facing q can be illegal, and flipping one
	/// gives two triangles that have q again, so the stack never goes stale and no edge has to
	/// be looked up. Points are inserted before any constraint, so no edge is constrained yet.
	void LegalizeAround(int q)
	{
		while (!stack.empty()) {
			const int t = stack.back();
			stack.pop_back();
			const int k = Nx(IndexIn(t, q)), u = tri[size_t(t)].n[k];   // the edge (a, b) facing q
			if (u < 0) continue;
			const int a = tri[size_t(t)].v[k], b = tri[size_t(t)].v[Nx(k)], d = tri[size_t(u)].v[Pv(IndexIn(u, b))];
			if (!(InCircle2D(p[size_t(a)], p[size_t(b)], p[size_t(q)], p[size_t(d)]) > 0)) continue;
			Flip(t, k);   // t becomes (q, a, d), u (d, b, q)
			stack.push_back(t);
			stack.push_back(u);
		}
	}

	/// Insert point q (an index into the points), Delaunay-legalizing around it.
	void Insert(int q)
	{
		// Locate by a visibility walk: step across an edge q lies beyond. In a Delaunay
		// triangulation it ends; the rotating first edge avoids revisiting in ties.
		int t = last, on = -1;
		for (int step = 0;; ++step) {
			int next = -1, zeros = 0;
			on = -1;
			for (int i = 0; i < 3; ++i) {
				const int k = (i + step) % 3;
				const long double o = Orient(tri[size_t(t)].v[k], tri[size_t(t)].v[Nx(k)], q);
				if (o < 0) { next = tri[size_t(t)].n[k]; break; }
				if (o == 0) { ++zeros; on = k; }
			}
			if (next < 0) { if (zeros == 0) on = -1; break; }
			t = next;
		}
		const std::array<int, 3> V = tri[size_t(t)].v, N = tri[size_t(t)].n, C = tri[size_t(t)].c;
		if (on < 0) {   // inside: (a, b, c) becomes (a, b, q), (b, c, q), (c, a, q)
			const int a = V[0], b = V[1], c = V[2];
			const int t1 = int(tri.size()), t2 = t1 + 1;
			Set(t, { { a, b, q } }, { { N[0], t1, t2 } }, { { C[0], 0, 0 } });
			Set(t1, { { b, c, q } }, { { N[1], t2, t } }, { { C[1], 0, 0 } });
			Set(t2, { { c, a, q } }, { { N[2], t, t1 } }, { { C[2], 0, 0 } });
			Relink(N[1], c, t1);
			Relink(N[2], a, t2);
			stack.assign({ t, t1, t2 });
		} else {   // on edge (a, b) of t = (a, b, c) and u = (b, a, d): four triangles
			const int a = V[on], b = V[Nx(on)], c = V[Pv(on)], u = N[on];
			const int j = IndexIn(u, b);
			const std::array<int, 3> U = tri[size_t(u)].v, M = tri[size_t(u)].n, D = tri[size_t(u)].c;
			const int d = U[Pv(j)];
			const int t1 = int(tri.size()), u1 = t1 + 1, cab = C[on];
			Set(t, { { a, q, c } }, { { u1, t1, N[Pv(on)] } }, { { cab, 0, C[Pv(on)] } });
			Set(t1, { { q, b, c } }, { { u, N[Nx(on)], t } }, { { cab, C[Nx(on)], 0 } });
			Set(u, { { b, q, d } }, { { t1, u1, M[Pv(j)] } }, { { cab, 0, D[Pv(j)] } });
			Set(u1, { { q, a, d } }, { { t, M[Nx(j)], u } }, { { cab, D[Nx(j)], 0 } });
			Relink(N[Nx(on)], c, t1);
			Relink(M[Nx(j)], d, u1);
			stack.assign({ t, t1, u, u1 });
		}
		last = t;
		LegalizeAround(q);
	}

	/// Insert every point, in a biased randomized insertion order (Amenta, Choi and Rote):
	/// rounds of doubling size, each sorted along a Morton curve, so that point location walks
	/// are short and the expected cost stays O(n log n). Deterministic.
	void InsertAll()
	{
		const int n = superBase;
		if (n <= 64) {   // a polygon face, typically: the order cannot matter, and seeding would dominate
			for (int i = 0; i < n; ++i) Insert(i);
			return;
		}
		std::vector<int> order(static_cast<size_t>(n));
		for (int i = 0; i < n; ++i) order[size_t(i)] = i;
		std::mt19937 rng(0x5eed);
		std::shuffle(order.begin(), order.end(), rng);
		Point2d lo = p[0], hi = lo;
		for (int i = 1; i < n; ++i) {
			lo = Point2d(std::min(lo.X(), p[size_t(i)].X()), std::min(lo.Y(), p[size_t(i)].Y()));
			hi = Point2d(std::max(hi.X(), p[size_t(i)].X()), std::max(hi.Y(), p[size_t(i)].Y()));
		}
		const double sx = hi.X() > lo.X() ? 4294967295.0 / (hi.X() - lo.X()) : 0;
		const double sy = hi.Y() > lo.Y() ? 4294967295.0 / (hi.Y() - lo.Y()) : 0;
		std::vector<std::uint64_t> key(static_cast<size_t>(n));
		const auto morton = [&](int i) {
			const auto spread = [](std::uint64_t x) {
				x &= 0xffffffffULL;
				x = (x | (x << 16)) & 0x0000ffff0000ffffULL;
				x = (x | (x << 8)) & 0x00ff00ff00ff00ffULL;
				x = (x | (x << 4)) & 0x0f0f0f0f0f0f0f0fULL;
				x = (x | (x << 2)) & 0x3333333333333333ULL;
				return (x | (x << 1)) & 0x5555555555555555ULL;
			};
			return spread(std::uint64_t((p[size_t(i)].X() - lo.X()) * sx))
			     | (spread(std::uint64_t((p[size_t(i)].Y() - lo.Y()) * sy)) << 1);
		};
		for (int i = 0; i < n; ++i) key[size_t(i)] = morton(i);
		for (int end = n; end > 0; end /= 2) {   // rounds: the last half, then a quarter, ...
			const int begin = end / 2 > 32 ? end / 2 : 0;
			std::sort(order.begin() + begin, order.begin() + end, [&](int x, int y) { return key[size_t(x)] < key[size_t(y)]; });
			if (begin == 0) break;
		}
		for (int i : order) Insert(i);
	}

	/// Count one more constraint on edge k of triangle t, on both of its sides.
	void Constrain(int t, int k)
	{
		++tri[size_t(t)].c[k];
		const int u = tri[size_t(t)].n[k];
		if (u >= 0) ++tri[size_t(u)].c[IndexIn(u, tri[size_t(t)].v[Nx(k)])];
	}

	/// Make the segment (a, b) an edge of the triangulation and count it as a constraint.
	/// A vertex lying exactly on it splits it into two pieces, each inserted in turn; an edge
	/// counted twice cancels out under EvenOddRegion. False when it crosses a constraint
	/// already inserted away from a vertex, leaving the triangulation valid but incomplete.
	bool InsertSegment(int a0, int b0)
	{
		int t0, k0;
		if (a0 != b0 && FindEdge(a0, b0, t0, k0)) {   // the usual case: already an edge
			Constrain(t0, k0);
			return true;
		}
		std::vector<std::pair<int, int>> pending{ { a0, b0 } };
		while (!pending.empty()) {
			const int a = pending.back().first, b = pending.back().second;   // not a structured binding: the lambda below captures them
			pending.pop_back();
			if (a == b) continue;
			// Around a, the triangle whose opposite edge the segment crosses, or the edge or
			// vertex already on it.
			int t = vt[size_t(a)], e = -1, split = -1;
			const int start = t;
			bool present = false;
			do {
				const int i = IndexIn(t, a), v1 = tri[size_t(t)].v[Nx(i)], v2 = tri[size_t(t)].v[Pv(i)];
				if (v1 == b) { present = true; e = i; break; }
				const long double o1 = Orient(a, v1, b), o2 = Orient(a, v2, b);
				const auto ahead = [&](int v) { return (p[size_t(v)] - p[size_t(a)]) * (p[size_t(b)] - p[size_t(a)]) > 0; };
				if (o1 == 0 && ahead(v1)) { split = v1; break; }
				if (o1 > 0 && o2 < 0) { e = Nx(i); break; }
				t = tri[size_t(t)].n[Pv(i)];
			} while (t >= 0 && t != start);
			if (split >= 0) { touching = true; pending.push_back({ split, b }); pending.push_back({ a, split }); continue; }
			if (!present) {
				if (e < 0) return false;   // cannot happen in a valid triangulation
				// Walk along the segment, listing the edges it crosses.
				std::vector<std::pair<int, int>> crossed;
				for (;;) {
					if (tri[size_t(t)].c[e] > 0) return false;   // crosses a constraint
					const int v1 = tri[size_t(t)].v[e], v2 = tri[size_t(t)].v[Nx(e)];   // v1 right of ab, v2 left
					crossed.push_back({ v1, v2 });
					const int u = tri[size_t(t)].n[e], j = IndexIn(u, v2), w = tri[size_t(u)].v[Pv(j)];
					if (w == b) break;
					const long double ow = Orient(a, b, w);
					if (ow == 0) { split = w; break; }
					t = u;
					e = ow > 0 ? Nx(j) : Pv(j);   // (v1, w) when w is left of ab, else (w, v2)
				}
				if (split >= 0) { touching = true; pending.push_back({ split, b }); pending.push_back({ a, split }); continue; }
				// Flip the crossed edges away (Sloan 1993): a crossed edge is flipped when its
				// quad is strictly convex, and queued again while its replacement still crosses.
				std::vector<std::pair<int, int>> created;
				std::deque<std::pair<int, int>> queue(crossed.begin(), crossed.end());
				while (!queue.empty()) {
					const auto [x, y] = queue.front();
					queue.pop_front();
					int s, k;
					FindEdge(x, y, s, k);
					const int u = tri[size_t(s)].n[k];
					const int c = tri[size_t(s)].v[Pv(k)], d = tri[size_t(u)].v[Pv(IndexIn(u, y))];
					if (!(Orient(c, x, d) > 0 && Orient(d, y, c) > 0)) { queue.push_back({ x, y }); continue; }
					Flip(s, k);
					const long double oc = Orient(a, b, c), od = Orient(a, b, d);
					if (c != a && c != b && d != a && d != b && ((oc > 0 && od < 0) || (oc < 0 && od > 0)))
						queue.push_back({ c, d });
					else
						created.push_back({ c, d });
				}
				std::vector<std::pair<int, int>> legal;
				for (const auto &x : created)
					if (!((x.first == a && x.second == b) || (x.first == b && x.second == a))) legal.push_back(x);
				int s, k;
				FindEdge(a, b, s, k);
				Constrain(s, k);   // first, so that the flips restoring the Delaunay property keep it
				Legalize(legal);
				continue;
			}
			Constrain(t, e);   // present: edge e of t is (a, b)
		}
		return true;
	}

	/// Append to \a out the triangles inside an odd number of constraints (even-odd rule), as
	/// vertex triples; those having an enclosing vertex are outside by construction.
	void EvenOddRegion(std::vector<int> &out)
	{
		std::vector<signed char> parity(tri.size(), -1);
		stack.assign(1, vt[size_t(superBase)]);
		parity[size_t(stack[0])] = 0;
		while (!stack.empty()) {
			const int t = stack.back();
			stack.pop_back();
			if (parity[size_t(t)] == 1)
				out.insert(out.end(), tri[size_t(t)].v.begin(), tri[size_t(t)].v.end());
			for (int k = 0; k < 3; ++k) {
				const int u = tri[size_t(t)].n[k];
				if (u < 0 || parity[size_t(u)] >= 0) continue;
				parity[size_t(u)] = static_cast<signed char>(parity[size_t(t)] ^ (tri[size_t(t)].c[k] & 1));
				stack.push_back(u);
			}
		}
	}
};

/**
 * The tessellation behind the planar tessellators: the constrained Delaunay triangulation
 * of closed loops of segments, restricted to the even-odd region. \a input holds the loops'
 * points one loop after another, loop i ending before index \a ends[i] (\a loops of them);
 * it is taken over, and room for three more points spares a reallocation. Repeated points
 * are merged (the output uses the first input index of each), segments are split where a
 * vertex touches them, and a segment given twice cancels out. Triangles are appended to
 * \a output, counterclockwise. False when a loop has fewer than three points or a point a
 * non-finite coordinate, when two segments cross away from a vertex, or when the region is
 * empty; \a output is then left unchanged.
 *
 * With \a simple the loops must not touch at all: a repeated point or a vertex on a segment
 * is refused too. Together with the refusal of crossings this accepts exactly the loops
 * that are simple and disjoint, which is how TessellatePlanarPolygon2 tells a simple
 * polygon from one touching itself (a triangle count cannot: a polygon crossing itself
 * through a vertex lying on two of its edges can still give n-2 triangles on all n
 * vertices, with the wrong region).
 *
 * Allocations are kept few, since polygon faces come here one at a time by the million.
 */
inline bool ConstrainedDelaunayLoops(std::vector<Point2d> input, const int *ends, size_t loops, std::vector<int> &output,
                                     bool simple = false)
{
	if (input.empty()) return false;
	for (size_t i = 0; i < loops; ++i)
		if (ends[i] - (i == 0 ? 0 : ends[i - 1]) < 3) return false;
	for (const Point2d &x : input)
		if (!std::isfinite(x.X()) || !std::isfinite(x.Y())) return false;
	// Scale by a power of two so that the largest coordinate is about 1: exact, so every
	// predicate keeps its answer, and it keeps the products in the predicates (up to the
	// fourth power of a coordinate) from overflowing or underflowing.
	double largest = 0;
	for (const Point2d &x : input) largest = std::max({ largest, std::abs(x.X()), std::abs(x.Y()) });
	if (largest > 0) {
		int exponent;
		std::frexp(largest, &exponent);
		for (Point2d &x : input) x = Point2d(std::ldexp(x.X(), -exponent), std::ldexp(x.Y(), -exponent));
	}
	// Merge repeated points: each input index maps to a distinct vertex, which remembers the
	// first input index it came from. Without repeated points (the usual case) both maps are
	// the identity and are not built.
	std::vector<int> byPosition(input.size()), vertexOf, inputOf;
	for (size_t i = 0; i < input.size(); ++i) byPosition[i] = int(i);
	std::sort(byPosition.begin(), byPosition.end(), [&](int x, int y) {
		return input[size_t(x)].X() < input[size_t(y)].X()
		    || (input[size_t(x)].X() == input[size_t(y)].X() && (input[size_t(x)].Y() < input[size_t(y)].Y()
		        || (input[size_t(x)].Y() == input[size_t(y)].Y() && x < y)));
	});
	bool repeated = false;
	for (size_t r = 1; r < byPosition.size() && !repeated; ++r)
		repeated = input[size_t(byPosition[r])] == input[size_t(byPosition[r - 1])];
	if (repeated && simple) return false;
	if (repeated) {
		std::vector<Point2d> vertices;
		vertices.reserve(input.size() + 3);
		vertexOf.resize(input.size());
		for (size_t r = 0; r < byPosition.size(); ++r) {
			const int i = byPosition[r];
			if (r == 0 || !(input[size_t(i)] == input[size_t(byPosition[r - 1])])) {
				vertices.push_back(input[size_t(i)]);
				inputOf.push_back(i);
			}
			vertexOf[size_t(i)] = int(vertices.size()) - 1;
		}
		input.swap(vertices);
	}
	const auto vertex = [&](int i) { return repeated ? vertexOf[size_t(i)] : i; };
	ConstrainedDelaunay2 cdt(std::move(input));
	cdt.InsertAll();
	for (size_t l = 0; l < loops; ++l) {
		const int first = l == 0 ? 0 : ends[l - 1], n = ends[l] - first;
		for (int i = 0; i < n; ++i)
			if (!cdt.InsertSegment(vertex(first + i), vertex(first + (i + 1) % n))) return false;
	}
	if (simple && cdt.touching) return false;
	const size_t before = output.size();
	cdt.EvenOddRegion(output);
	if (output.size() == before) return false;
	if (repeated)
		for (size_t i = before; i < output.size(); ++i) output[i] = inputOf[size_t(output[i])];
	return true;
}

/// ConstrainedDelaunayLoops on contours: a container of point containers, each a loop.
template <class CONTOUR_CONTAINER>
bool ConstrainedDelaunayContours(const CONTOUR_CONTAINER &contours, std::vector<int> &output)
{
	std::vector<Point2d> input;
	std::vector<int> ends;
	size_t total = 0;
	for (const auto &contour : contours) total += contour.size();
	input.reserve(total + 3);
	for (const auto &contour : contours) {
		for (const auto &q : contour) input.push_back(Point2d(static_cast<double>(q[0]), static_cast<double>(q[1])));
		ends.push_back(int(input.size()));
	}
	return ConstrainedDelaunayLoops(std::move(input), ends.data(), ends.size(), output);
}

} // namespace planar_polygon_detail

/**
 * Triangulate one finite, simple 2D polygon, as its constrained Delaunay triangulation.
 *
 * The input must be one boundary loop without holes, repeated points, or a vertex
 * touching or crossing another edge. The result is a triangulation of the polygon's
 * own vertices: n-2 triangles, every edge a polygon side or a diagonal, every vertex
 * used, which is what a polygonal mesh face needs (each corner is a mesh vertex).
 * Collinear vertices are supported; no zero-area triangles are emitted. Every
 * decision is exact. Output indices are local to points, retain its winding, and are
 * appended only on success. False means the polygon is degenerate or not simple, and
 * leaves output unchanged.
 */
template <class POINT_CONTAINER>
bool TessellatePlanarPolygon2(const POINT_CONTAINER &points, std::vector<int> &output)
{
	using namespace planar_polygon_detail;
	const size_t count = points.size();
	if (count < 3)
		return false;
	if (count == 4) {
		// Quads, most polygon faces, decided directly. With all four corners turning the same
		// way the quad is convex and the diagonal is the Delaunay one; nearly cocircular (a
		// rectangle) both are, and the shorter is taken. With one corner turning the other way
		// it is reflex and the diagonal starts there. A corner with no turn, or two each way
		// (a bowtie), is left to the general path.
		Point2d q[4];
		for (int i = 0; i < 4; ++i) {
			q[i] = Point2d(static_cast<double>(points[size_t(i)][0]), static_cast<double>(points[size_t(i)][1]));
			if (!std::isfinite(q[i].X()) || !std::isfinite(q[i].Y())) return false;
		}
		int sign[4], positive = 0, negative = 0;
		for (int i = 0; i < 4; ++i) {
			const long double o = Orient2D(q[(i + 3) % 4], q[i], q[(i + 1) % 4]);
			sign[i] = (o > 0) - (o < 0);
			positive += sign[i] > 0;
			negative += sign[i] < 0;
		}
		int from = -1;   // the diagonal from corner 'from' to 'from + 2'
		if (positive == 4 || negative == 4) {
			long double det;
			if (InCircle2DFilter(q[0], q[1], q[2], q[3], det))
				from = (positive == 4) == (det > 0) ? 1 : 0;   // q[3] inside the circle of q[0..2]: diagonal 1-3
			else
				from = (q[0] - q[2]).SquaredNorm() > (q[1] - q[3]).SquaredNorm() ? 1 : 0;
		}
		else if (positive + negative == 4 && (positive == 1 || negative == 1))
			for (int i = 0; i < 4; ++i)
				if (sign[i] == (positive == 1 ? 1 : -1)) from = i;
		if (from >= 0) {
			const int a = from, b = (from + 1) % 4, c = (from + 2) % 4, d = (from + 3) % 4;
			output.insert(output.end(), { a, b, c, c, d, a });
			return true;
		}
	}
	std::vector<Point2d> p;
	p.reserve(count + 3);
	for (const auto &q : points)
		p.push_back(Point2d(static_cast<double>(q[0]), static_cast<double>(q[1])));
	// The winding is the turn at the lowest vertex, which a simple polygon makes strictly.
	size_t low = 0;
	for (size_t i = 1; i < count; ++i)
		if (p[i].Y() < p[low].Y() || (p[i].Y() == p[low].Y() && p[i].X() < p[low].X()))
			low = i;
	const bool clockwise = Orient2D(p[(low + count - 1) % count], p[low], p[(low + 1) % count]) < 0;
	// Refused unless simple; then the result is n-2 triangles on all n vertices.
	const int end = int(count);
	const size_t before = output.size();
	if (!ConstrainedDelaunayLoops(std::move(p), &end, 1, output, true))
		return false;
	if (clockwise)
		for (size_t i = before; i < output.size(); i += 3)
			std::swap(output[i + 1], output[i + 2]);
	return true;
}

/**
 * Triangulate finite, simple 2D contours using the even-odd fill rule, as their
 * constrained Delaunay triangulation.
 *
 * Contours may have arbitrary winding and order and may describe disconnected
 * regions, holes, and islands nested to any depth. They may touch: repeated
 * points are merged (triangles use the first input index of each), a vertex on
 * a segment splits it, and a segment given twice, by two contours sharing an
 * edge or by a zero-width spike, bounds nothing. Segments must not cross away
 * from a vertex. Every decision is exact, on the coordinates as given. Output
 * indices address the input points flattened in contour order and all
 * triangles are counter-clockwise. False means that a contour has fewer than
 * three points or a non-finite coordinate, that two segments cross, or that the
 * region is empty, and leaves output unchanged.
 *
 * Expected O(n log n): points inserted in a biased randomized order, segments
 * recovered by flips (Sloan), the region found by an even-odd flood.
 */
template <class CONTOUR_CONTAINER>
bool TessellatePlanarContours2(const CONTOUR_CONTAINER &inputContours, std::vector<int> &output)
{
	return planar_polygon_detail::ConstrainedDelaunayContours(inputContours, output);
}

/**
 * Project and triangulate finite, coplanar 3D contours with even-odd filling, as their
 * constrained Delaunay triangulation in their plane (angles measured in 3D, not in the
 * projection). Output indices address the input points flattened in contour order.
 * Triangle winding follows the Newell normal of the first non-degenerate contour.
 */
template <class CONTOUR_CONTAINER>
bool TessellatePlanarContours3(const CONTOUR_CONTAINER &contours, std::vector<int> &output)
{
	if (contours.empty())
		return false;
	Point3d origin;
	bool haveOrigin = false;
	double scale = 0;
	std::vector<std::vector<Point3d>> relative;
	relative.reserve(contours.size());
	for (const auto &contour : contours) {
		if (contour.size() < 3)
			return false;
		std::vector<Point3d> relativeContour;
		relativeContour.reserve(contour.size());
		for (const auto &point : contour) {
			const Point3d absolute{
				double(point[0]), double(point[1]), double(point[2])};
			if (!std::isfinite(absolute.X()) || !std::isfinite(absolute.Y())
				|| !std::isfinite(absolute.Z()))
				return false;
			if (!haveOrigin) {
				origin = absolute;
				haveOrigin = true;
			}
			relativeContour.push_back(absolute - origin);
			scale = std::max(scale, relativeContour.back().Norm());
		}
		relative.push_back(std::move(relativeContour));
	}

	Point3d normal(0, 0, 0);
	for (const auto &contour : relative) {
		Point3d candidate(0, 0, 0);
		for (size_t i = 0; i < contour.size(); ++i)
			candidate += contour[i] ^ contour[(i + 1) % contour.size()];
		if (candidate.Norm() > scale * scale * contour.size() * 64
			* std::numeric_limits<double>::epsilon()) {
			normal = candidate;
			break;
		}
	}
	if (!(normal.Norm() > 0))
		return false;
	normal.Normalize();
	const double planeTolerance = std::max(
		scale * 1e-10, scale * 128 * std::numeric_limits<double>::epsilon());
	for (const auto &contour : relative)
		for (const Point3d &point : contour)
			if (std::abs(point * normal) > planeTolerance)
				return false;

	const Point3d absoluteNormal(
		std::abs(normal.X()), std::abs(normal.Y()), std::abs(normal.Z()));
	const int droppedAxis = absoluteNormal.X() >= absoluteNormal.Y()
			&& absoluteNormal.X() >= absoluteNormal.Z()
		? 0 : (absoluteNormal.Y() >= absoluteNormal.Z() ? 1 : 2);
	std::vector<std::vector<Point2d>> projected(relative.size());
	for (size_t i = 0; i < relative.size(); ++i) {
		projected[i].reserve(relative[i].size());
		for (const Point3d &point : relative[i]) {
			if (droppedAxis == 0)
				projected[i].push_back(Point2d(point.Y(), point.Z()));
			else if (droppedAxis == 1)
				projected[i].push_back(Point2d(point.X(), point.Z()));
			else
				projected[i].push_back(Point2d(point.X(), point.Y()));
		}
	}
	std::vector<int> triangles;
	if (!planar_polygon_detail::ConstrainedDelaunayContours(projected, triangles))
		return false;
	{
		// The projection along an axis keeps orientations, so convexity is decided on it
		// exactly, but not angles: the triangulation that is Delaunay in the projection is
		// flipped to the one that is Delaunay on the contours themselves.
		std::vector<Point2d> flatProjected;
		std::vector<Point3d> flatRelative;
		for (size_t i = 0; i < relative.size(); ++i) {
			flatProjected.insert(flatProjected.end(), projected[i].begin(), projected[i].end());
			flatRelative.insert(flatRelative.end(), relative[i].begin(), relative[i].end());
		}
		FlipToConstrainedDelaunay(triangles, {},
			[&](int a, int b, int c) { return planar_polygon_detail::Orient2D(flatProjected[size_t(a)], flatProjected[size_t(b)], flatProjected[size_t(c)]); },
			[&](int a, int b) { return (flatRelative[size_t(a)] - flatRelative[size_t(b)]).SquaredNorm(); });
	}
	const double projectedNormalComponent = droppedAxis == 0
		? normal.X() : (droppedAxis == 1 ? -normal.Y() : normal.Z());
	if (projectedNormalComponent < 0)
		for (size_t i = 0; i < triangles.size(); i += 3)
			std::swap(triangles[i + 1], triangles[i + 2]);
	output.insert(output.end(), triangles.begin(), triangles.end());
	return true;
}

/**
 * Triangulate one finite polygon embedded in 3D.
 *
 * The preferred path projects along the dominant component of its Newell
 * normal and uses TessellatePlanarPolygon2 above. Real-world polygon meshes
 * frequently contain non-planar, degenerate, or self-intersecting faces, so a
 * failed projection is not a fatal error: quads are split along their shorter
 * diagonal and larger polygons use a deterministic fan. Such a fallback may
 * contain degenerate, overlapping, or crossing triangles, but always preserves
 * the input boundary order and emits exactly n-2 triangles.
 *
 * False is reserved for inputs for which triangle indices cannot be produced
 * (fewer than three points or non-finite coordinates), and leaves output
 * unchanged. Callers interested in geometry quality may inspect usedFallback.
 */
template <class POINT_CONTAINER>
bool TessellatePlanarPolygon3(
	const POINT_CONTAINER &points,
	std::vector<int> &output,
	bool *usedFallback = nullptr)
{
	if (usedFallback)
		*usedFallback = false;
	const size_t count = points.size();
	if (count < 3)
		return false;

	const Point3d origin{
		static_cast<double>(points[0][0]),
		static_cast<double>(points[0][1]),
		static_cast<double>(points[0][2])};
	std::vector<Point3d> relative(count);
	double scale = 0;
	for (size_t i = 0; i < count; ++i) {
		relative[i] = Point3d(
			double(points[i][0]) - origin.X(),
			double(points[i][1]) - origin.Y(),
			double(points[i][2]) - origin.Z());
		if (!std::isfinite(relative[i].X()) || !std::isfinite(relative[i].Y())
			|| !std::isfinite(relative[i].Z()))
			return false;
		scale = std::max(scale, relative[i].Norm());
	}
	Point3d normal(0, 0, 0);
	for (size_t i = 0; i < count; ++i)
		normal += relative[i] ^ relative[(i + 1) % count];
	const double normalNorm = normal.Norm();
	const double normalTolerance = scale * scale * count * 64
		* std::numeric_limits<double>::epsilon();
	if (normalNorm > normalTolerance) {
		normal /= normalNorm;
		std::vector<Point2d> projected;
		projected.reserve(count);
		const Point3d absoluteNormal(
			std::abs(normal.X()), std::abs(normal.Y()), std::abs(normal.Z()));
		for (size_t i = 0; i < count; ++i) {
			if (absoluteNormal.X() >= absoluteNormal.Y() && absoluteNormal.X() >= absoluteNormal.Z())
				projected.push_back(Point2d(relative[i].Y(), relative[i].Z()));
			else if (absoluteNormal.Y() >= absoluteNormal.Z())
				projected.push_back(Point2d(relative[i].X(), relative[i].Z()));
			else
				projected.push_back(Point2d(relative[i].X(), relative[i].Y()));
		}
		if (TessellatePlanarPolygon2(projected, output))
			return true;
	}

	if (usedFallback)
		*usedFallback = true;
	std::vector<int> triangles;
	triangles.reserve(3 * (count - 2));
	if (count == 4
		&& (relative[0] - relative[2]).SquaredNorm()
			> (relative[1] - relative[3]).SquaredNorm()) {
		triangles = {0, 1, 3, 1, 2, 3};
	}
	else {
		for (size_t i = 1; i + 1 < count; ++i) {
			triangles.push_back(0);
			triangles.push_back(int(i));
			triangles.push_back(int(i + 1));
		}
	}
	output.insert(output.end(), triangles.begin(), triangles.end());
	return true;
}

/*@}*/
} // end namespace
#endif
