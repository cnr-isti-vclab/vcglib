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


#ifndef VCG_REGULAR_GRID_MULTIGRID_H
#define VCG_REGULAR_GRID_MULTIGRID_H

#include <algorithm>
#include <functional>
#include <limits>
#include <stdexcept>
#include <vector>

#include <Eigen/Cholesky>
#include <Eigen/Core>

namespace vcg {

/// Geometric V-cycle preconditioner for the unit-weight 2D grid graph
/// Laplacian with free outer boundaries. An optional foreground mask fixes
/// zero-mask samples; without fixed samples, sample zero is pinned. Vectors
/// are double precision and row-major. Use one instance per concurrent solve.
class RegularGridMultigrid
{
public:
    using RowTask = std::function<void(int first, int last)>;
    using RowExecutor = void (*)(int count, int grain, const RowTask &task);

    /// Set an optional synchronous executor. It may run disjoint ranges of
    /// [0, count) concurrently and must finish all work before returning.
    /// Grain is the requested number of rows per range. Null runs serially.
    void SetRowExecutor(RowExecutor executor) { executor_ = executor; }

    /// Set the dimensions before calling compute(). Both counts must be positive
    /// and their product must fit in an int. An optional row-major foreground
    /// mask must have width * height entries and remain alive through compute().
    /// An all-foreground mask uses the same pin as an omitted mask.
    void SetGrid(int width, int height, const std::vector<unsigned char> *foreground = nullptr)
    {
        if (width <= 0 || height <= 0 || 1LL * width * height > std::numeric_limits<int>::max())
            throw std::invalid_argument("Invalid multigrid dimensions.");
        if (foreground && foreground->size() != std::size_t(width) * height)
            throw std::invalid_argument("Multigrid mask size does not match the grid.");
        width_ = width;
        height_ = height;
        foreground_ = foreground;
    }

    /// Build the hierarchy for the configured grid. matrix must be its pinned
    /// Laplacian, with an identity row/column for each fixed sample.
    template <class Matrix>
    RegularGridMultigrid &compute(const Matrix &matrix)
    {
        if (width_ <= 0 || matrix.rows() != width_ * height_ || matrix.cols() != matrix.rows())
            throw std::invalid_argument("Multigrid matrix size does not match the grid.");
        levels_.clear();
        levels_.emplace_back(width_, height_);
        if (foreground_ &&
            std::find(foreground_->begin(), foreground_->end(), 0) != foreground_->end())
            levels_.front().foreground = *foreground_;
        while (levels_.back().rhs.size() > 64) {
            const std::size_t fineIndex = levels_.size() - 1;
            const int w = levels_.back().width;
            const int h = levels_.back().height;
            levels_.emplace_back(w / 2 + w % 2, h / 2 + h % 2);
            CoarsenMask(levels_[fineIndex], levels_.back());
        }

        // Pin a sample on the unmasked coarsest grid. A masked grid is
        // already grounded by its fixed background samples.
        const Level &coarse = levels_.back();
        const int w = coarse.width, h = coarse.height;
        Eigen::MatrixXd matrix0 = Eigen::MatrixXd::Zero(w * h, w * h);
        const auto free = [&](int i) { return coarse.foreground.empty() ? i != 0 : coarse.Active(i); };
        for (int y = 0; y < h; ++y)
            for (int x = 0; x < w; ++x) {
                const int i = y * w + x;
                if (!free(i)) {
                    matrix0(i, i) = 1;
                    continue;
                }
                matrix0(i, i) = coarse.Degree(x, y);
                if (x + 1 < w && free(i + 1))
                    matrix0(i + 1, i) = -1;
                if (y + 1 < h && free(i + w))
                    matrix0(i + w, i) = -1;
            }
        base_.compute(matrix0);
        return *this;
    }

    /// Return the status of the coarsest factorization after compute().
    Eigen::ComputationInfo info() const { return base_.info(); }

    /// Approximate the inverse with one symmetric V-cycle. The returned
    /// scratch vector remains valid until the next solve() or compute().
    const Eigen::VectorXd &solve(const Eigen::VectorXd &rhs) const
    {
        Level &fine = levels_.front();
        fine.rhs = rhs;
        if (!fine.foreground.empty()) {
            Cycle(0);
            // Fixed rows are independent identities in the fine system.
            for (Eigen::Index i = 0; i < rhs.size(); ++i)
                if (!fine.Active(int(i)))
                    fine.value[i] = rhs[i];
            return fine.value;
        }
        // Transfer the pinned problem to a zero-sum free-boundary problem.
        // On return, subtract the value at the pinned node. These maps are
        // adjoints, and together they leave the pinned equation unchanged.
        fine.rhs[0] = -rhs.tail(rhs.size() - 1).sum();
        Cycle(0);
        const double reference = fine.value[0];
        fine.value.array() -= reference;
        fine.value[0] = rhs[0];
        return fine.value;
    }

private:
    struct Level
    {
        int width, height;
        Eigen::VectorXd rhs, value;
        std::vector<unsigned char> foreground;

        // Allocate row-major scratch arrays for this grid.
        Level(int w, int h) : width(w), height(h), rhs(w * h), value(w * h) {}

        // Test whether a sample participates in the correction on this level.
        bool Active(int i) const { return foreground.empty() || foreground[i] != 0; }

        // Count edges incident to a sample, omitting neighbors outside the grid.
        int Degree(int x, int y) const
        {
            return (x > 0) + (x + 1 < width) + (y > 0) + (y + 1 < height);
        }

        // Sum the current correction at the in-bounds neighbors.
        double NeighborSum(int x, int y, int i) const
        {
            return (x > 0 ? value[i - 1] : 0) + (x + 1 < width ? value[i + 1] : 0)
                 + (y > 0 ? value[i - width] : 0) + (y + 1 < height ? value[i + width] : 0);
        }
    };

    // Dispatch regularly spaced rows in independent ranges. Small levels
    // run inline to avoid dispatching work finer than the requested grain.
    template <class Apply>
    void ForRows(const Level &level, int first, int step, Apply apply) const
    {
        if (first >= level.height)
            return;
        const int count = 1 + (level.height - 1 - first) / step;
        const int grain = 1 + (64 * 1024 - 1) / level.width;
        const auto range = [&](int begin, int end) {
            for (int row = begin; row < end; ++row)
                apply(first + step * row);
        };
        if (executor_ && count > grain)
            executor_(count, grain, range);
        else
            range(0, count);
    }

    // One red-black Gauss-Seidel sweep. Samples of a color are independent;
    // all updates complete before the next color reads them. Reversing the
    // colors on the post-sweep makes it the adjoint of the pre-sweep.
    void Smooth(Level &level, bool reverse) const
    {
        for (int pass = 0; pass < 2; ++pass) {
            const int color = reverse ? 1 - pass : pass;
            ForRows(level, 0, 1, [&](int y) {
                for (int x = (y + color) % 2; x < level.width; x += 2) {
                    const int i = y * level.width + x;
                    if (level.Active(i))
                        level.value[i] = (level.rhs[i] + level.NeighborSum(x, y, i))
                                       / level.Degree(x, y);
                }
            });
        }
    }

    // A coarse cell is free only if every fine sample in its 2x2 block
    // is free. This preserves holes and cuts as constraints on the coarse
    // correction; narrow components still receive fine-grid smoothing.
    static void CoarsenMask(const Level &fine, Level &coarse)
    {
        if (fine.foreground.empty())
            return;
        coarse.foreground.assign(std::size_t(coarse.width) * coarse.height, 1);
        for (int y = 0; y < fine.height; ++y)
            for (int x = 0; x < fine.width; ++x)
                if (!fine.Active(y * fine.width + x))
                    coarse.foreground[(y / 2) * coarse.width + x / 2] = 0;
    }

    // Apply the 2D bilinear transfer or its transpose using the same weights
    // in both directions. Each coarse sample corresponds to an even fine index.
    // Clamp the last half-step to the nearest sample at an even-sized boundary.
    // Fixed fine samples are excluded. Rows are visited from first, by step;
    // callers must choose a subset whose writes are independent.
    template <class Apply>
    void Transfer(const Level &fine, const Level &coarse, int first, int step, Apply apply) const
    {
        ForRows(fine, first, step, [&](int y) {
            const int y0 = y / 2;
            const int y1 = std::min(y0 + (y % 2), coarse.height - 1);
            const double wy = y0 == y1 ? 0 : 0.5;
            for (int x = 0; x < fine.width; ++x) {
                const int i = y * fine.width + x;
                if (!fine.Active(i))
                    continue;
                const int x0 = x / 2;
                const int x1 = std::min(x0 + (x % 2), coarse.width - 1);
                const double wx = x0 == x1 ? 0 : 0.5;
                apply(x, y, i, y0 * coarse.width + x0,
                      y1 * coarse.width + x0, x1 - x0, wx, wy);
            }
        });
    }

    // Starting from zero, smooth, restrict the residual, solve the coarser
    // correction and prolong it back, then apply the reverse smooth.
    void Cycle(std::size_t level) const
    {
        Level &fine = levels_[level];
        if (level + 1 == levels_.size()) {
            if (fine.foreground.empty())
                fine.rhs[0] = 0;
            else
                for (Eigen::Index i = 0; i < fine.rhs.size(); ++i)
                    if (!fine.Active(int(i)))
                        fine.rhs[i] = 0;
            fine.value = base_.solve(fine.rhs);
            return;
        }
        fine.value.setZero();
        Smooth(fine, false);

        Level &coarse = levels_[level + 1];
        coarse.rhs.setZero();
        const auto restrictRow = [&](int x, int y, int i, int j0, int j1, int dx, double wx, double wy) {
            const double r = fine.rhs[i] - fine.Degree(x, y) * fine.value[i] + fine.NeighborSum(x, y, i);
            coarse.rhs[j0] += (1 - wx) * (1 - wy) * r;
            if (dx) coarse.rhs[j0 + dx] += wx * (1 - wy) * r;
            if (wy) {
                coarse.rhs[j1] += (1 - wx) * wy * r;
                if (dx) coarse.rhs[j1 + dx] += wx * wy * r;
            }
        };
        // Even fine rows write to one distinct coarse row each. Odd rows
        // write to two, so split them into two colors of disjoint row pairs.
        // Keep this order for both serial and parallel floating-point sums.
        Transfer(fine, coarse, 0, 2, restrictRow);
        Transfer(fine, coarse, 1, 4, restrictRow);
        Transfer(fine, coarse, 3, 4, restrictRow);
        Cycle(level + 1);
        Transfer(fine, coarse, 0, 1, [&](int, int, int i, int j0, int j1, int dx, double wx, double wy) {
            const auto &v = coarse.value;
            fine.value[i] += (1 - wy) * ((1 - wx) * v[j0] + wx * v[j0 + dx])
                           + wy * ((1 - wx) * v[j1] + wx * v[j1 + dx]);
        });

        Smooth(fine, true);
    }

    RowExecutor executor_ = nullptr;
    int width_ = 0, height_ = 0;
    const std::vector<unsigned char> *foreground_ = nullptr;
    mutable std::vector<Level> levels_;
    Eigen::LDLT<Eigen::MatrixXd> base_;
};

} // namespace vcg
#endif
