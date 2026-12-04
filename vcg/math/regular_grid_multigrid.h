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
#include <limits>
#include <stdexcept>
#include <vector>

#include <Eigen/Cholesky>
#include <Eigen/Core>

namespace vcg {

/// Geometric V-cycle preconditioner for the unit-weight 2D grid graph
/// Laplacian with free outer boundaries and sample zero fixed. Vectors are
/// double precision and row-major. Use one instance per concurrent solve.
class RegularGridMultigrid
{
public:
    /// Set the dimensions before calling compute(). Both counts must be positive
    /// and their product must fit in an int.
    void SetGrid(int width, int height)
    {
        if (width <= 0 || height <= 0 || 1LL * width * height > std::numeric_limits<int>::max())
            throw std::invalid_argument("Invalid multigrid dimensions.");
        width_ = width;
        height_ = height;
    }

    /// Build the hierarchy for the configured grid. matrix must be its pinned
    /// Laplacian, with an identity row/column for sample zero.
    template <class Matrix>
    RegularGridMultigrid &compute(const Matrix &matrix)
    {
        if (width_ <= 0 || matrix.rows() != width_ * height_ || matrix.cols() != matrix.rows())
            throw std::invalid_argument("Multigrid matrix size does not match the grid.");
        levels_.clear();
        int w = width_, h = height_;
        for (;;) {
            levels_.emplace_back(w, h);
            if (w * h <= 64)
                break;
            w = w / 2 + w % 2;
            h = h / 2 + h % 2;
        }

        // Pin one coarse sample for a direct solve on the quotient by constants.
        const Level &coarse = levels_.back();
        Eigen::MatrixXd matrix0 = Eigen::MatrixXd::Zero(w * h, w * h);
        matrix0(0, 0) = 1;
        for (int y = 0; y < h; ++y)
            for (int x = 0; x < w; ++x) {
                const int i = y * w + x;
                if (i == 0)
                    continue;
                matrix0(i, i) = coarse.Degree(x, y);
                if (x + 1 < w)
                    matrix0(i + 1, i) = -1;
                if (y + 1 < h)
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

        // Allocate row-major scratch arrays for this grid.
        Level(int w, int h) : width(w), height(h), rhs(w * h), value(w * h) {}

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

        // One red-black Gauss-Seidel sweep. Reversing the colors on the
        // post-sweep makes it the adjoint of the pre-sweep.
        void Smooth(bool reverse)
        {
            for (int pass = 0; pass < 2; ++pass) {
                const int color = reverse ? 1 - pass : pass;
                for (int y = 0; y < height; ++y)
                    for (int x = (y + color) % 2; x < width; x += 2) {
                        const int i = y * width + x;
                        value[i] = (rhs[i] + NeighborSum(x, y, i)) / Degree(x, y);
                    }
            }
        }
    };

    // Apply the 2D bilinear transfer or its transpose using the same weights
    // in both directions. Each coarse sample corresponds to an even fine index.
    // Clamp the last half-step to the nearest sample at an even-sized boundary.
    template <class Apply>
    static void Transfer(const Level &fine, const Level &coarse, Apply apply)
    {
        for (int y = 0; y < fine.height; ++y) {
            const int y0 = y / 2;
            const int y1 = std::min(y0 + (y % 2), coarse.height - 1);
            const double wy = y0 == y1 ? 0 : 0.5;
            for (int x = 0; x < fine.width; ++x) {
                const int x0 = x / 2;
                const int x1 = std::min(x0 + (x % 2), coarse.width - 1);
                const double wx = x0 == x1 ? 0 : 0.5;
                apply(x, y, y * fine.width + x, y0 * coarse.width + x0,
                      y1 * coarse.width + x0, x1 - x0, wx, wy);
            }
        }
    }

    // Starting from zero, smooth, restrict the residual, solve the coarser
    // correction and prolong it back, then apply the reverse smooth.
    void Cycle(std::size_t level) const
    {
        Level &fine = levels_[level];
        if (level + 1 == levels_.size()) {
            fine.rhs[0] = 0;
            fine.value = base_.solve(fine.rhs);
            return;
        }
        fine.value.setZero();
        fine.Smooth(false);

        Level &coarse = levels_[level + 1];
        coarse.rhs.setZero();
        Transfer(fine, coarse, [&](int x, int y, int i, int j0, int j1, int dx, double wx, double wy) {
            const double r = fine.rhs[i] - fine.Degree(x, y) * fine.value[i] + fine.NeighborSum(x, y, i);
            coarse.rhs[j0] += (1 - wx) * (1 - wy) * r;
            if (dx) coarse.rhs[j0 + dx] += wx * (1 - wy) * r;
            if (wy) {
                coarse.rhs[j1] += (1 - wx) * wy * r;
                if (dx) coarse.rhs[j1 + dx] += wx * wy * r;
            }
        });
        Cycle(level + 1);
        Transfer(fine, coarse, [&](int, int, int i, int j0, int j1, int dx, double wx, double wy) {
            const auto &v = coarse.value;
            fine.value[i] += (1 - wy) * ((1 - wx) * v[j0] + wx * v[j0 + dx])
                           + wy * ((1 - wx) * v[j1] + wx * v[j1 + dx]);
        });

        fine.Smooth(true);
    }

    int width_ = 0, height_ = 0;
    mutable std::vector<Level> levels_;
    Eigen::LDLT<Eigen::MatrixXd> base_;
};

} // namespace vcg
#endif
