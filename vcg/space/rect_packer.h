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
#ifndef __VCG_RectPacker__
#define __VCG_RectPacker__

#include <stdio.h>
#include <assert.h>
#include <algorithm>
#include <cmath>
#include <vector>
#include <ctime>
#include <limits>
#include <stdexcept>
#include <vcg/space/box2.h>
#include <vcg/space/point2.h>
#include <vcg/math/similarity2.h>

namespace vcg
{

template <class SCALAR_TYPE>
class RectPacker
{
  typedef typename vcg::Box2<SCALAR_TYPE> Box2x;
  typedef typename vcg::Point2<SCALAR_TYPE> Point2x;
  typedef typename vcg::Similarity2<SCALAR_TYPE> Similarity2x;
public:
  class Stat
  {
  public:
    void clear() {
      pack_attempt_num=0;
      pack_attempt_time=0;
      pack_total_time=0;
    }

    int pack_attempt_num;
    float pack_attempt_time;
    float pack_total_time;
  };


  static Stat &stat() { static Stat _s; return _s; }

  /// How Pack() places the rectangles once they are scaled to whole cells.
  /// - Skyline (PackIntSkyline) keeps only the upper outline of what is placed: its cost depends on
  ///   the number of rectangles and on the length of that outline, not on the container's resolution.
  ///   It never fills a hole left under an already placed rectangle.
  /// - Grid (PackInt) keeps an occupancy grid of the whole container and can fill such holes, but
  ///   rescans the filled area for every rectangle: about n^1.5 times the container side, which takes
  ///   minutes for tens of thousands of rectangles.
  enum class Method { Skyline, Grid };


  /// Packs the rectangles into the container at the largest common scale found: PackOccupancy is
  /// tried at a growing fraction of the container's area until it fails, and the last placement
  /// that fitted is returned in `trVec` and `coveredContainer`. Returns false, leaving them as they
  /// were, only when no scale fits.
  static  bool Pack(const std::vector<Box2x > & rectVec,  /// the set of rectangles that have to be packed (generic floats, no req.)
                    const Point2i containerSizeX,         /// the size of the container where they has to be fitted (usually in pixel size)
                    std::vector<Similarity2x> &trVec,     /// the result, a set of similarity transformation that have to be applied to the rect to get their position
                    Point2x &coveredContainer,            /// the sub portion of the container covered by the solution.
                    Method method = Method::Skyline,      /// the placement algorithm, see Method.
                    int gutter = 0)                       /// empty container cells kept between rectangles, see PackOccupancy.
{
  float bestOccupancy=0,currOccupancy=0.1f;
  std::vector<Similarity2x> currTrVec;
  Point2x currCovered;
  int start_t=clock();
  stat().clear();
  while(true)
  {
    stat().pack_attempt_num++;
    int t0=clock();
    const bool ret=PackOccupancy(rectVec,containerSizeX,currOccupancy,currTrVec,currCovered,method,gutter);
    stat().pack_attempt_time = float(clock()-t0)/float(CLOCKS_PER_SEC);
    if(ret)
    {
      assert(currOccupancy>bestOccupancy);
      bestOccupancy = currOccupancy;
      trVec=currTrVec;
      coveredContainer=currCovered;
      currOccupancy = (2.0f*currOccupancy+1.0f)/3.0f;
    }
    // Elongated rectangles cannot cover a tenth of the container (a single one n times longer
    // than wide covers at most about 1/n of a square), so until something fits the occupancy is
    // halved instead, down to a floor far below any usable scale.
    else if(bestOccupancy==0 && currOccupancy>1e-6f)
      currOccupancy *= 0.5f;
    else
      break;
  }
  stat().pack_total_time=float(clock()-start_t)/float(CLOCKS_PER_SEC);;
  if(bestOccupancy>0) return true;
  return false;
}


static  bool PackOccupancy(const std::vector<Box2x > & rectVec,  /// the set of rectangles that have to be packed
                  const Point2i containerSizeX,         /// the size of the container where they has to be fitted (usually in pixel size)
                  const SCALAR_TYPE occupancyRatio,     /// the expected percentage of the container that has to be covered
                  std::vector<Similarity2x> &trVec,     /// the result, a set of similarity transformation that have to be applied to the rect to get their position
                  Point2x &coveredContainer,            /// the sub portion of the container covered by the solution.
                  Method method = Method::Skyline,      /// the placement algorithm, see Method.
                  int gutter = 0)                       /// empty container cells (pixels) kept between rectangles
  {
    // The gutter is counted in container cells, after scaling: a margin given in the
    // rectangles' own units would shrink to nothing, or swallow the container, depending on
    // how large the input happens to be. Each rectangle is grown by the whole gutter and
    // placed half a gutter in, so neighbours are a full gutter apart and the container's
    // edges half of one.
    if(gutter<0) throw std::invalid_argument("RectPacker: the gutter must not be negative");
    Point2x maxSize(0,0);
    const vcg::Point2i containerSize=Point2i::Construct(containerSizeX);
    SCALAR_TYPE areaSum=0;
    SCALAR_TYPE areaContainer = containerSize[0]*containerSize[1];

    for (size_t i=0;i<rectVec.size();++i)
    {
      maxSize[0]=std::max(maxSize[0],rectVec[i].DimX());
      maxSize[1]=std::max(maxSize[1],rectVec[i].DimY());
      areaSum += rectVec[i].DimX() * rectVec[i].DimY();
    }

    Point2x scaleFactor2(containerSize[0]/maxSize[0],containerSize[1]/maxSize[1]);

//    SCALAR_TYPE unitScaleFactor = std::min(scaleFactor2[0],scaleFactor2[1]);

    SCALAR_TYPE scaleFactor = (sqrt(areaContainer)/sqrt(areaSum))*sqrt(occupancyRatio);

//    printf("unitScaleFactor %6.3f\n",unitScaleFactor);
//    printf("scaleFactor %6.3f\n",scaleFactor);
//    printf("areaContainer %6.3f\n",areaContainer);
//    printf("areaSum %6.3f\n",areaSum);
    std::vector<vcg::Point2i> sizes(rectVec.size());
    for (size_t i=0;i<rectVec.size();++i)
    {
      sizes[i][0]=int(ceil(rectVec[i].DimX()*scaleFactor))+gutter;
      sizes[i][1]=int(ceil(rectVec[i].DimY()*scaleFactor))+gutter;
    }

    std::vector<vcg::Point2i> posiz;
    vcg::Point2i global_size;

    bool res = (method == Method::Grid) ? PackInt(sizes,containerSize,posiz,global_size)
                                        : PackIntSkyline(sizes,containerSize,posiz,global_size);
    if(!res) return false;

    trVec.resize(rectVec.size());
    for (size_t i=0;i<rectVec.size();++i)
    {
      trVec[i].tra = Point2x::Construct(posiz[i]) + Point2x(gutter,gutter)*SCALAR_TYPE(0.5) - rectVec[i].min*scaleFactor;
      trVec[i].sca = scaleFactor;

//      qDebug("rectVec[ %5i ] (%6.2f %6.2f) - (%6.2f %6.2f) : SizeI (%6i %6i) Posiz (%6i %6i)",i,
//             rectVec[i].min[0],rectVec[i].min[1],  rectVec[i].max[0],rectVec[i].max[1],
//             sizes[i][0],sizes[i][1],  posiz[i][0],posiz[i][1]);
    }
//    printf("globalSize (%6i %6i)\n",global_size[0],global_size[1]);
    coveredContainer = Point2x::Construct(global_size);
    return true;
  }
static  bool PackMulti(const std::vector<Box2x > & rectVec,  /// the set of rectangles that have to be packed (generic floats, no req.)
                  const Point2i containerSizeI,         /// the size of the container where they has to be fitted (usually in pixel size)
                  const int containerNum,
                  std::vector<Similarity2x> &trVec,     /// the result, a set of similarity transformation that have to be applied to the rect to get their position
                  std::vector<int> &indVec,
                  std::vector<Point2x> &coveredContainer)            /// the sub portion of the container covered by the solution.
{
  float bestOccupancy=0,currOccupancy=0.1f;
  std::vector<Similarity2x> currTrVec;
  std::vector<int> currIndVec;
  std::vector<Point2x> currCovered;
  int start_t=clock();
  stat().clear();
  bool ret=true;
  while(ret && bestOccupancy < 0.99f)
  {
    stat().pack_attempt_num++;
    int t0=clock();
    ret=PackOccupancyMulti(rectVec,containerSizeI,containerNum,currOccupancy,currTrVec, currIndVec, currCovered);
    stat().pack_attempt_time = float(clock()-t0)/float(CLOCKS_PER_SEC);
    if(ret)
    {
      printf("CurrOccupancy %f\n",currOccupancy);
      assert(currOccupancy>bestOccupancy);
      bestOccupancy = currOccupancy;
      trVec=currTrVec;
      indVec=currIndVec;
      coveredContainer=currCovered;
      currOccupancy = (2.0*currOccupancy+1.0)/3.0;
    }
  }
  stat().pack_total_time=float(clock()-start_t)/float(CLOCKS_PER_SEC);;
  if(bestOccupancy>0) return true;
  return false;
}

static  bool PackOccupancyMulti(const std::vector<Box2x > & rectVec,  /// the set of rectangles that have to be packed
                                const Point2i containerSizeX,         /// the size of the container where they has to be fitted (usually in pixel size)
                                const int containerNum,
                                const SCALAR_TYPE occupancyRatio,     /// the expected percentage of the container that has to be covered
                                std::vector<Similarity2x> &trVec,     /// the result, a set of similarity transformation that have to be applied to the rect to get their position
                                std::vector<int> &indVec,
                                std::vector<Point2x> &coveredContainer)            /// the sub portion of the container covered by the solution.
{
    Point2x maxSize(0,0);
    const vcg::Point2i containerSize=Point2i::Construct(containerSizeX);
    SCALAR_TYPE areaSum=0;
    SCALAR_TYPE areaContainer = containerSize[0]*containerSize[1]*containerNum;

    for (size_t i=0;i<rectVec.size();++i)
    {
      maxSize[0]=std::max(maxSize[0],rectVec[i].DimX());
      maxSize[1]=std::max(maxSize[1],rectVec[i].DimY());
      areaSum += rectVec[i].DimX() * rectVec[i].DimY();
    }

    Point2x scaleFactor2(containerSize[0]/maxSize[0],containerSize[1]/maxSize[1]);

    SCALAR_TYPE scaleFactor = (sqrt(areaContainer)/sqrt(areaSum))*sqrt(occupancyRatio);

//    printf("unitScaleFactor %6.3f\n",unitScaleFactor);
//    printf("scaleFactor %6.3f\n",scaleFactor);
//    printf("areaContainer %6.3f\n",areaContainer);
//    printf("areaSum %6.3f\n",areaSum);
    std::vector<vcg::Point2i> sizes(rectVec.size());
    for (size_t i=0;i<rectVec.size();++i)
    {
      sizes[i][0]=ceil(rectVec[i].DimX()*scaleFactor);
      sizes[i][1]=ceil(rectVec[i].DimY()*scaleFactor);
    }

    std::vector<vcg::Point2i> posiz;
    std::vector<vcg::Point2i> global_sizeVec;

    bool res = PackIntMulti(sizes,containerNum,containerSize,posiz,indVec,global_sizeVec);
    if(!res) return false;

    trVec.resize(rectVec.size());
    for (size_t i=0;i<rectVec.size();++i)
    {
      trVec[i].tra = Point2x::Construct(posiz[i]) - rectVec[i].min*scaleFactor;
      trVec[i].sca = scaleFactor;

//      qDebug("rectVec[ %5i ] (%6.2f %6.2f) - (%6.2f %6.2f) : SizeI (%6i %6i) Posiz (%6i %6i)",i,
//             rectVec[i].min[0],rectVec[i].min[1],  rectVec[i].max[0],rectVec[i].max[1],
//             sizes[i][0],sizes[i][1],  posiz[i][0],posiz[i][1]);
    }
//    printf("globalSize (%6i %6i)\n",global_size[0],global_size[1]);
    coveredContainer.resize(containerNum);
    for(int i=0;i<containerNum;++i)
      coveredContainer[i] = Point2x::Construct(global_sizeVec[i]);
    return true;
  }

  /// Packs rectangles at their own size, without scaling them, onto as few pages as possible.
  ///
  /// The other Pack functions choose the scale that fills a container; this one is for layouts
  /// whose size is fixed, such as the pieces of a paper pattern in millimetres on sheets of paper.
  /// Positions are found on a grid of square cells of side `cellSize`, in the rectangles' units:
  /// each rectangle takes a whole number of cells, so a smaller cell wastes less paper and costs
  /// more time (the grid of every page is scanned, see PackIntMulti). `spacing` is the empty
  /// distance kept between rectangles, and half of it is kept from the page's edges; it is
  /// rounded up to whole cells. A rectangle that fits a page only turned by a quarter, such as a
  /// long piece on a portrait page, is turned (its rotRad is pi/2); the others keep their angle.
  ///
  /// On success, `trVec[i]` moves rectangle i to its place on page `pageVec[i]` (scale 1, page
  /// coordinates from 0 to `pageSize`), and the number of pages is returned. Returns 0, and
  /// leaves the outputs empty, when a rectangle does not fit on a page even alone, either way. Throws
  /// std::invalid_argument on a non-positive page size or cell size or a negative spacing.
  static int PackOnPages(const std::vector<Box2x> &rectVec,
                         const Point2x pageSize,
                         const SCALAR_TYPE cellSize,
                         const SCALAR_TYPE spacing,
                         std::vector<Similarity2x> &trVec,
                         std::vector<int> &pageVec)
  {
    if (!(pageSize[0] > 0 && pageSize[1] > 0 && cellSize > 0))
      throw std::invalid_argument("RectPacker::PackOnPages: the page and cell sizes must be positive");
    if (!(spacing >= 0))
      throw std::invalid_argument("RectPacker::PackOnPages: the spacing must not be negative");
    trVec.clear();
    pageVec.clear();
    const int n = int(rectVec.size());
    if (n == 0) return 0;
    const int gutter = int(std::ceil(spacing / cellSize));
    const Point2i page(int(std::floor(pageSize[0] / cellSize)), int(std::floor(pageSize[1] / cellSize)));
    const auto cells = [&](const Box2x &b) {
      return Point2i(int(std::ceil(b.DimX() / cellSize)) + gutter, int(std::ceil(b.DimY() / cellSize)) + gutter);
    };
    const auto fits = [&](const Point2i &s) { return s[0] <= page[0] && s[1] <= page[1]; };
    // Each rectangle as it is packed: turned by a quarter (Point2::Rotate(pi/2) maps (x,y) to
    // (-y,x)) when only that way it fits a page.
    std::vector<Box2x> placed(rectVec);
    std::vector<bool> turned(n, false);
    std::vector<Point2i> sizes(n);
    double cellSum = 0;
    for (int i = 0; i < n; ++i)
    {
      sizes[i] = cells(rectVec[i]);
      if (!fits(sizes[i]))
      {
        placed[i] = Box2x();
        placed[i].Add(Point2x(-rectVec[i].max[1], rectVec[i].min[0]));
        placed[i].Add(Point2x(-rectVec[i].min[1], rectVec[i].max[0]));
        turned[i] = true;
        sizes[i] = cells(placed[i]);
        if (!fits(sizes[i])) return 0;
      }
      cellSum += double(sizes[i][0]) * double(sizes[i][1]);
    }
    // No fewer pages than the area needs; PackIntMulti fails with more pages than rectangles.
    std::vector<Point2i> posiz, pageUsed;
    int pages = std::max(1, int(std::ceil(cellSum / (double(page[0]) * double(page[1])))));
    while (!PackIntMulti(sizes, pages, page, posiz, pageVec, pageUsed))
      if (++pages > n) { pageVec.clear(); return 0; }
    trVec.resize(n);
    for (int i = 0; i < n; ++i)
    {
      trVec[i].rotRad = turned[i] ? SCALAR_TYPE(M_PI / 2) : SCALAR_TYPE(0);
      trVec[i].tra = (Point2x::Construct(posiz[i]) + Point2x(gutter, gutter) * SCALAR_TYPE(0.5)) * cellSize - placed[i].min;
    }
    return pages;
  }

/* This is the low level function that packs a set of int rects onto a grid.

Based on the criptic code written by Claudio Rocchini

Greedy algorithm.
Sort the rect according their height (larger first)
and then place them in the position that minimize the area of the bbox of all the placed rectangles

To efficiently skip occupied areas it fills the grid with the id of the already placed rectangles.
*/
static bool PackInt(const std::vector<vcg::Point2i> & sizes, // the sizes of the rect to be packed
	const vcg::Point2i & max_size,           // the size of the container
	std::vector<vcg::Point2i> & posiz,       // the found positionsof each rect
	vcg::Point2i & global_size)              // the size of smallest rect covering all the packed rect
{
	int n = (int)(sizes.size());
	assert(n>0 && max_size[0]>0 && max_size[1]>0);

	int gridSize = max_size[0] * max_size[1];		// Size dell griglia
	int i, j, x, y;

	posiz.resize(n, Point2i(-1, -1));
	std::vector<int> grid(gridSize, 0);			// Creazione griglia

#define Grid(q,w)	(grid[(q)+(w)*max_size[0]])

												// Build a permutation that keeps the reordiering of the sizes vector according to their width
	std::vector<int> perm(n);
	for (i = 0; i<n; i++) perm[i] = i;
	ComparisonFunctor cmp(sizes);
	sort(perm.begin(), perm.end(), cmp);

	if (sizes[perm[0]][0]>max_size[0] || sizes[perm[0]][1]>max_size[1])
		return false;

	// Posiziono il primo
	j = perm[0];
	global_size = sizes[j];
	posiz[j] = Point2i(0, 0);

	// Fill the grid with the id(+1) of the first
	for (y = 0; y<global_size[1]; y++)
		for (x = 0; x<global_size[0]; x++)
		{
			assert(x >= 0 && x<max_size[0]);
			assert(y >= 0 && y<max_size[1]);
			grid[x + y*max_size[0]] = j + 1;
		}

	// Posiziono tutti gli altri
	for (i = 1; i<n; ++i)
	{
		j = perm[i];
		assert(j >= 0 && j<n);
		assert(posiz[j][0] == -1);

		int bestx, besty, bestsx, bestsy, bestArea;

		bestArea = -1;

		int sx = sizes[j][0];	// Pe comodita' mi copio la dimensione
		int sy = sizes[j][1];
		assert(sx>0 && sy>0);

		// Calcolo la posizione limite
		int lx = std::min(global_size[0], max_size[0] - sx);
		int ly = std::min(global_size[1], max_size[1] - sy);

		assert(lx>0 && ly>0);

		int finterior = 0;

		for (y = 0; y <= ly; y++)
		{
			for (x = 0; x <= lx;)
			{
				int px;
				int c = Grid(x, y + sy - 1);
				// Intersection check
				if (!c) c = Grid(x + sx - 1, y + sy - 1);
				if (!c)
				{
					for (px = x; px<x + sx; px++)
					{
						c = Grid(px, y);
						if (c) break;
					}
				}

				if (c)	// Salto il rettangolo
				{
					--c;  // we store id+1...
					assert(c >= 0 && c<n);
					assert(posiz[c][0] != -1);
					x = posiz[c][0] + sizes[c][0];
				}
				else // x,y are an admissible position where we can put the rectangle
				{
					int nsx = std::max(global_size[0], x + sx);
					int nsy = std::max(global_size[1], y + sy);
					int area = nsx*nsy;

					if (bestArea == -1 || bestArea>area)
					{
						bestx = x;
						besty = y;
						bestsx = nsx;
						bestsy = nsy;
						bestArea = area;
						if (bestsx == global_size[0] && bestsy == global_size[1])
							finterior = 1;
					}
					break;
				}
				if (finterior) break;
			}
			if (finterior) break;
		}

		if (bestArea == -1)
		{
			return false;
		}

		posiz[j][0] = bestx;
		posiz[j][1] = besty;
		global_size[0] = bestsx;
		global_size[1] = bestsy;
		for (y = posiz[j][1]; y<posiz[j][1] + sy; y++)
			for (x = posiz[j][0]; x<posiz[j][0] + sx; x++)
			{
				assert(x >= 0 && x<max_size[0]);
				assert(y >= 0 && y<max_size[1]);
				grid[x + y*max_size[0]] = j + 1;
			}
	}

#undef Grid

	return true;
}

/** Packs a set of integer rectangles into a container keeping only its skyline.

  Same contract as PackInt: `sizes` are the rectangles, `max_size` the container, `posiz` receives
  the lower-left corner of each one, `global_size` the extent of the packed rectangles. Returns false,
  leaving the output partial, when a rectangle does not fit. A rectangle with a zero side is packed
  as one cell wide or tall.

  The rectangles are taken in the same order as PackInt (taller first), and each goes where its top
  ends lowest along the skyline -- the upper outline of what is placed, a list of horizontal
  segments -- the leftmost such place on ties. Placing one replaces the segments under it with its
  top. The cost of a placement is the length of the skyline, so it does not depend on the resolution
  of the container; the price is that space below the skyline, under an overhang, is never reused.
*/
static bool PackIntSkyline(const std::vector<vcg::Point2i> & sizes,
	const vcg::Point2i & max_size,
	std::vector<vcg::Point2i> & posiz,
	vcg::Point2i & global_size)
{
	struct Segment { int x, y, w; };          // [x, x+w) of the outline is at height y
	const int n = int(sizes.size());
	posiz.assign(n, Point2i(-1, -1));
	global_size = Point2i(0, 0);
	std::vector<int> perm(n);
	for (int i = 0; i < n; i++) perm[i] = i;
	std::vector<vcg::Point2i> clamped(sizes);
	for (vcg::Point2i &s : clamped) { s[0] = std::max(s[0], 1); s[1] = std::max(s[1], 1); }
	ComparisonFunctor cmp(clamped);
	std::sort(perm.begin(), perm.end(), cmp);

	std::vector<Segment> sky{ { 0, 0, max_size[0] } };
	std::vector<Segment> next;
	for (int j : perm)
	{
		const int sx = clamped[j][0], sy = clamped[j][1];
		int bestTop = std::numeric_limits<int>::max(), bestX = -1;
		// Try the rectangle's left side at the start of every segment: the lowest top over all of
		// them is the lowest over every x, since moving right inside a segment never lowers it.
		for (size_t i = 0; i < sky.size() && sky[i].x + sx <= max_size[0]; ++i)
		{
			int y = 0;
			for (size_t k = i; k < sky.size() && sky[k].x < sky[i].x + sx; ++k)
				y = std::max(y, sky[k].y);
			if (y + sy <= max_size[1] && y + sy < bestTop) { bestTop = y + sy; bestX = sky[i].x; }
		}
		if (bestX < 0) return false;
		posiz[j] = Point2i(bestX, bestTop - sy);
		global_size[0] = std::max(global_size[0], bestX + sx);
		global_size[1] = std::max(global_size[1], bestTop);

		// The new skyline: what lies left of the rectangle, its top, what lies right of it, with
		// neighbours at the same height merged.
		const int L = bestX, R = bestX + sx;
		next.clear();
		auto append = [&next](int x, int y, int w) {
			if (w <= 0) return;
			if (!next.empty() && next.back().y == y) next.back().w += w;
			else next.push_back({ x, y, w });
		};
		bool placed = false;
		for (const Segment &s : sky)
		{
			append(s.x, s.y, std::min(s.x + s.w, L) - s.x);
			if (!placed && s.x + s.w > L) { append(L, bestTop, sx); placed = true; }
			const int from = std::max(s.x, R);
			append(from, s.y, s.x + s.w - from);
		}
		sky.swap(next);
	}
	return true;
}

private:


class ComparisonFunctor
{
public:
  const std::vector<vcg::Point2i> & v;
  inline ComparisonFunctor( const std::vector<vcg::Point2i> & nv ) : v(nv) { }

  inline bool operator() ( int a, int b )
  {
    const Point2i &va=v[a];
    const Point2i &vb=v[b];

    return	 (va[1]!=vb[1])?(va[1]>vb[1]):
                (va[0]>vb[0]);
  }
};


// Versione multitexture
static bool PackIntMulti( const std::vector<Point2i> & sizes,
                          const int ntexture,
                          const vcg::Point2i & max_size,
                          std::vector<Point2i> & posiz,
                          std::vector<int> & texin,
                          std::vector<Point2i> & globalsize  )
{
  int n = sizes.size();
  assert(n>0);
  assert(max_size[0]>0);
  assert(max_size[1]>0);


  int gdim = max_size[0]*max_size[1];		// Size dell griglia

  int i,j,k,x,y;

  globalsize.resize(ntexture);		// creazione globalsize

  posiz.resize(n);
  texin.resize(n);
  for(i=0;i<n;i++)					// Azzero le posizioni e indici
  {
    posiz[i].X() = -1;
    texin[i]    = -1;
  }

  std::vector< std::vector<int> > grid;			// Creazione griglie
  grid.resize(ntexture);
  for(k=0;k<ntexture;++k)
  {
    grid[k].resize(gdim);
    for(i=0;i<gdim;++i)
      grid[k][i] = 0;
  }

#define Grid(k,q,w)	(grid[k][(q)+(w)*max_size[0]])

  std::vector<int> perm(n);			// Creazione permutazione
  for(i=0;i<n;i++) perm[i] = i;
  ComparisonFunctor conf(sizes);
  sort(perm.begin(),perm.end(),conf);

  if(sizes[perm[0]].X()>max_size[0] ||	// Un pezzo piu' grosso del contenitore
     sizes[perm[0]].Y()>max_size[1] )
    return false;

  if(n<ntexture)						// Piu' contenitore che pezzi
    return false;

  // Posiziono i primi
  for(k=0;k<ntexture;++k)
  {
    j = perm[k];
    globalsize[k].X() = sizes[j].X();
    globalsize[k].Y() = sizes[j].Y();
    posiz[j].X() = 0;
    posiz[j].Y() = 0;
    texin[j]     = k;
    for(y=0;y<globalsize[k].Y();y++)
      for(x=0;x<globalsize[k].X();x++)
      {
        assert(x>=0);
        assert(x<max_size[0]);
        assert(y>=0);
        assert(y<max_size[1]);
        Grid(k,x,y) = j+1;
      }
  }

  // Posiziono tutti gli altri
  for(i=ntexture;i<n;++i)
  {
    j = perm[i];
    assert(j>=0);
    assert(j<n);
    assert(posiz[j].X()==-1);


    int sx = sizes[j].X();	// Pe comodita' mi copio la dimensione
    int sy = sizes[j].Y();
    assert(sx>0);
    assert(sy>0);


    int gbestx,gbesty,gbestsx,gbestsy,gbestk;
    int gbesta = -1;

    for(k=0;k<ntexture;++k)
    {
      int bestx,besty,bestsx,bestsy,besta;
      int starta;

      besta = -1;

      // Calcolo la posizione limite
      int lx = std::min(globalsize[k].X(),max_size[0]-sx);
      int ly = std::min(globalsize[k].Y(),max_size[1]-sy);

      starta = globalsize[k].X()*globalsize[k].Y();

      assert(lx>0);
      assert(ly>0);

      int finterior = 0;

      for(y=0;y<=ly;y++)
      {
        for(x=0;x<=lx;)
        {
          int px;
          int c;
          // Controllo intersezione
          c = Grid(k,x,y+sy-1);
          if(!c) c = Grid(k,x+sx-1,y+sy-1);
          if(!c)
          {
            for(px=x;px<x+sx;px++)
            {
              c = Grid(k,px,y);
              if(c) break;
            }
          }

          if(c)	// Salto il rettangolo
          {
            --c;
            assert(c>=0);
            assert(c<n);
            assert(posiz[c].X()!=-1);
            x = posiz[c].X() + sizes[c].X();
          }
          else
          {
            int nsx = std::max(globalsize[k].X(),x+sx);
            int nsy = std::max(globalsize[k].Y(),y+sy);
            int a   = nsx*nsy;

            if(besta==-1 || besta>a)
            {
              bestx  = x;
              besty  = y;
              bestsx = nsx;
              bestsy = nsy;
              besta  = a;
              if( bestsx==globalsize[k].X() && bestsy==globalsize[k].Y() )
                finterior = 1;
            }
            break;
          }
          if(finterior) break;
        }
        if( finterior ) break;
      }

      if(besta==-1) continue;		// non c'e' spazio

      besta -= starta;

      if(gbesta==-1 || gbesta>besta)
      {
        gbesta  = besta;
        gbestx  = bestx;
        gbesty  = besty;
        gbestsx = bestsx;
        gbestsy = bestsy;
        gbestk  = k;
      }
    }

    if(gbesta==-1)
    {
      return false;
    }

    assert(gbestx>=0);
    assert(gbesty>=0);
    assert(gbestk>=0);
    assert(gbestx<=max_size[0]);
    assert(gbesty<=max_size[1]);
    assert(gbestk<ntexture);

    posiz[j].X() = gbestx;
    posiz[j].Y() = gbesty;
    texin[j]     = gbestk;
    globalsize[gbestk].X() = gbestsx;
    globalsize[gbestk].Y() = gbestsy;
    for(y=posiz[j].Y();y<posiz[j].Y()+sy;y++)
      for(x=posiz[j].X();x<posiz[j].X()+sx;x++)
      {
        assert(x>=0);
        assert(x<max_size[0]);
        assert(y>=0);
        assert(y<max_size[1]);
        Grid(gbestk,x,y) = j+1;
      }
  }
#undef Grid

  return true;
}

}; // end class
} // end namespace vcg
#endif
