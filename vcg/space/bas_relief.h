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

#ifndef VCG_BAS_RELIEF_H
#define VCG_BAS_RELIEF_H

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

#include <Eigen/IterativeLinearSolvers>
#include <vcg/math/regular_grid_multigrid.h>
#include <wrap/callback.h>

namespace vcg {

/// Height-field compression for bas-relief.
/// Input samples increase towards the viewer, lie in [0, 1], and use zero for
/// the background. Fields and masks are row-major. A nonzero mask entry marks
/// foreground. The compression methods return an unscaled field and throw on
/// invalid inputs, cancellation, or failure of a required Poisson solve.
class BasRelief
{
public:
    using Field = std::vector<float>;
    using Mask = std::vector<unsigned char>;

    /// Dimensions of a regular sample grid with rows ordered from bottom to top.
    struct Grid {
        int width, height;

        /// Return the number of samples in a validated grid.
        int size() const { return width * height; }
        /// Return the next sample in the row, or i at the right boundary.
        int right(int i) const { return i % width + 1 < width ? i + 1 : i; }
        /// Return the sample in the row above, or i at the top boundary.
        int up(int i) const { return i / width + 1 < height ? i + width : i; }
    };

    /// Fit a finite, nonempty field in place to the positive physical height.
    /// If supplied, foreground must match the field size. Its background
    /// samples are reset to zero as in the Kerber methods. A constant field
    /// yields zero relief. Invalid dimensions or heights throw std::invalid_argument.
    static void FitHeight(Field &field, float height, const Mask *foreground = nullptr)
    {
        if (field.empty() || (foreground && foreground->size() != field.size()) ||
            !std::isfinite(height) || height <= 0 ||
            !std::all_of(field.begin(), field.end(), [](float v) { return std::isfinite(v); }))
            throw std::invalid_argument("Invalid bas-relief height field.");

        const float lo = *std::min_element(field.begin(), field.end());
        float hi = lo;
        for (std::size_t i = 0; i < field.size(); ++i)
            if (!foreground || (*foreground)[i])
                hi = std::max(hi, field[i]);
        const double range = double(hi) - lo;
        for (std::size_t i = 0; i < field.size(); ++i)
            field[i] = range > 0 && (!foreground || (*foreground)[i])
                ? float(height * ((double(field[i]) - lo) / range)) : 0;
    }

    /// Compress and integrate the gradients as in Weyrich et al. (2007), §§3.2–3.4.
    /// Each slope keeps its direction. Zero compression preserves its magnitude.
    /// The threshold and replacement step are slopes in normalized height per
    /// long side. flatBackground fixes uncovered samples during the solve.
    /// detailGain scales the detail band isolated by diffusionIterations.
    /// The optional callback reports progress and can cancel the calculation.
    static Field Weyrich(Grid grid, const Field &input, const Mask &foreground,
                         float compression, float threshold, float step,
                         bool flatBackground, float detailGain, int diffusionIterations,
                         CallBackPos *cb = nullptr)
    {
        Validate(grid, input, foreground);
        if (!(std::isfinite(compression) && compression >= 0 &&
              std::isfinite(threshold) && threshold > 0 &&
              std::isfinite(step) && step >= 0 &&
              std::isfinite(detailGain) && detailGain >= 0 && diffusionIterations >= 0))
            throw std::invalid_argument("Invalid Weyrich compression parameters.");
        Progress(cb, 22, "Compressing bas-relief gradients");
        Gradient g = Differences(grid, input);
        Mask smooth(grid.size(), 1);
        // The compression acts on slopes over a plate whose longer side is
        // one unit, so doubling the sample resolution leaves smooth slopes
        // approximately unchanged. Apply the attenuation to differences, which
        // are the quantities integrated by the discrete solver.
        const float samplesPerUnit = float(std::max(grid.width, grid.height) - 1);
        for (int i = 0; i < grid.size(); ++i) {
            if (i % 65536 == 0)
                Progress(cb, 22 + int(43LL * i / grid.size()), "Compressing bas-relief gradients");
            const float length = samplesPerUnit * std::hypot(g[0][i], g[1][i]);
            const bool silhouette = length >= threshold ||
                foreground[i] != foreground[grid.right(i)] ||
                foreground[i] != foreground[grid.up(i)];
            smooth[i] = !silhouette;
            const float scale = length == 0 ? 0 : silhouette ? step / length :
                compression == 0 ? 1 : std::log1p(compression * length) / (compression * length);
            g[0][i] *= scale;
            g[1][i] *= scale;
        }

        if (detailGain != 1 && diffusionIterations > 0) {
            for (int axis = 0; axis < 2; ++axis) {
                Field &component = g[axis];
                const Field low = Diffuse(grid, component, smooth, diffusionIterations,
                                          false, cb, 65 + 5 * axis, 5);
                for (int i = 0; i < grid.size(); ++i)
                    if (smooth[i])
                        component[i] = low[i] + detailGain * (component[i] - low[i]);
            }
        }
        return Integrate(grid, g, flatBackground ? &foreground : nullptr, cb);
    }

    /// Decompose and recombine heights as in Kerber et al. (2010), §2.
    /// spatialSigma is in samples and rangeSigma is in normalized height.
    /// iterations sets the diffusion used to separate coarse and fine detail.
    /// baseCompression divides the base band and fineGain scales the fine band.
    /// The optional callback reports progress and can cancel the calculation.
    static Field KerberRange(Grid grid, const Field &input, const Mask &foreground,
                             float spatialSigma, float rangeSigma, int iterations,
                             float baseCompression, float fineGain, CallBackPos *cb = nullptr)
    {
        Validate(grid, input, foreground);
        if (!(std::isfinite(baseCompression) && baseCompression >= 1 &&
              std::isfinite(fineGain) && fineGain >= 0 && iterations >= 0))
            throw std::invalid_argument("Invalid Kerber range compression parameters.");
        const Field base = Bilateral(grid, input, foreground, spatialSigma, rangeSigma, cb, 25, 40);
        Field detail(grid.size());
        for (int i = 0; i < grid.size(); ++i)
            detail[i] = input[i] - base[i];
        const Field coarse = Diffuse(grid, detail, foreground, iterations, true, cb, 65, 10);
        for (int i = 0; i < grid.size(); ++i)
            detail[i] = base[i] / baseCompression + coarse[i] + fineGain * (detail[i] - coarse[i]);
        return detail;
    }

    /// Decompose and integrate gradients as in Kerber et al. (2010), §3.
    /// spatialSigma is in samples and rangeSigma is in height difference per
    /// sample. outlierTolerance is in standard deviations of each component.
    /// An outlier on either axis is excluded from both bilateral filters.
    /// coarseCompression divides the coarse gradient band before recombination.
    /// The optional callback reports progress and can cancel the calculation.
    static Field KerberGradient(Grid grid, const Field &input, const Mask &foreground,
                                float spatialSigma, float rangeSigma, float outlierTolerance,
                                float coarseCompression, CallBackPos *cb = nullptr)
    {
        Validate(grid, input, foreground);
        if (!(std::isfinite(outlierTolerance) && outlierTolerance > 0 &&
              std::isfinite(coarseCompression) && coarseCompression >= 1))
            throw std::invalid_argument("Invalid Kerber gradient compression parameters.");
        Progress(cb, 22, "Detecting bas-relief gradient outliers");
        Gradient g = Differences(grid, input);
        const std::array<Mask, 2> valid = {{
            EdgeMask(grid, foreground, true), EdgeMask(grid, foreground, false)
        }};
        Mask inlier = foreground;
        for (int axis = 0; axis < 2; ++axis) {
            double sum = 0, sumSquares = 0;
            int count = 0;
            for (int i = 0; i < grid.size(); ++i) {
                if (!valid[axis][i])
                    continue;
                const double value = g[axis][i];
                sum += value;
                sumSquares += value * value;
                ++count;
            }
            if (count == 0)
                continue;
            const double mean = sum / count;
            const double deviation = std::sqrt(std::max(0.0, sumSquares / count - mean * mean));
            const double limit = outlierTolerance * deviation + std::numeric_limits<float>::epsilon();
            for (int i = 0; i < grid.size(); ++i)
                if (valid[axis][i] && std::abs(g[axis][i] - mean) > limit)
                    inlier[i] = 0;
        }
        for (int axis = 0; axis < 2; ++axis) {
            Mask mask = valid[axis];
            for (int i = 0; i < grid.size(); ++i) {
                mask[i] = mask[i] && inlier[i];
                if (!mask[i])
                    g[axis][i] = 0;
            }
            const Field coarse = Bilateral(grid, g[axis], mask, spatialSigma, rangeSigma, cb, 25 + 20 * axis, 20);
            for (int i = 0; i < grid.size(); ++i)
                g[axis][i] -= (1 - 1 / coarseCompression) * coarse[i];
        }
        return Integrate(grid, g, nullptr, cb, true);
    }

private:
    using Gradient = std::array<Field, 2>;

    // Validate buffer dimensions and the normalized interval before computing
    // linear indices or allocating derivative and solver storage.
    static void Validate(Grid grid, const Field &input, const Mask &foreground)
    {
        const auto count = static_cast<long long>(grid.width) * grid.height;
        if (grid.width < 2 || grid.height < 2 || count > std::numeric_limits<int>::max() / 5 ||
            input.size() != std::size_t(count) || foreground.size() != input.size() ||
            !std::all_of(input.begin(), input.end(), [](float v) { return v >= 0 && v <= 1; }))
            throw std::invalid_argument("Invalid bas-relief grid.");
    }

    // Turn a cancellation from the optional progress callback into an exception
    // so callers never receive a partially processed field.
    static void Progress(CallBackPos *cb, int percent, const char *message)
    {
        if (cb && !cb(percent, message))
            throw std::runtime_error("Bas-relief creation canceled.");
    }

    // Compute horizontal and vertical forward differences. Missing neighbors
    // have zero difference, which leaves the outer boundary free in the solve.
    static Gradient Differences(Grid grid, const Field &input)
    {
        Gradient g = {{Field(grid.size()), Field(grid.size())}};
        for (int i = 0; i < grid.size(); ++i) {
            g[0][i] = input[grid.right(i)] - input[i];
            g[1][i] = input[grid.up(i)] - input[i];
        }
        return g;
    }

    // Keep forward differences only where both endpoints are in the foreground.
    static Mask EdgeMask(Grid grid, const Mask &foreground, bool horizontal)
    {
        Mask mask(grid.size());
        for (int i = 0; i < grid.size(); ++i) {
            const int j = horizontal ? grid.right(i) : grid.up(i);
            mask[i] = i != j && foreground[i] && foreground[j];
        }
        return mask;
    }

    // Apply a Gaussian bilateral filter through a mask, using a radius of
    // three spatial standard deviations. Masked samples contribute no weight
    // and stay zero in the result. Report row progress in [start, start + span).
    static Field Bilateral(Grid grid, const Field &field, const Mask &mask,
                           float spatialSigma, float rangeSigma, CallBackPos *cb, int start, int span)
    {
        if (!(spatialSigma > 0 && spatialSigma <= 64 && rangeSigma > 0 &&
              std::isfinite(rangeSigma)))
            throw std::invalid_argument("Invalid bilateral filter width.");

        // Precompute the spatial Gaussian once. Ignore masked neighbors even
        // when their values happen to be close to the center sample.
        const int radius = int(std::ceil(3 * spatialSigma));
        const int side = 2 * radius + 1;
        Field spatial(side * side);
        for (int dy = -radius; dy <= radius; ++dy)
            for (int dx = -radius; dx <= radius; ++dx)
                spatial[(dy + radius) * side + dx + radius] =
                    std::exp(-(dx * dx + dy * dy) / (2 * spatialSigma * spatialSigma));

        Field result(grid.size());
        for (int y = 0; y < grid.height; ++y) {
            Progress(cb, start + int(1LL * span * y / grid.height), "Filtering bas-relief detail");
            for (int x = 0; x < grid.width; ++x) {
                const int i = y * grid.width + x;
                if (!mask[i])
                    continue;
                double sum = 0, weights = 0;
                for (int ny = std::max(0, y - radius); ny <= std::min(grid.height - 1, y + radius); ++ny) {
                    for (int nx = std::max(0, x - radius); nx <= std::min(grid.width - 1, x + radius); ++nx) {
                        const int j = ny * grid.width + nx;
                        if (!mask[j])
                            continue;
                        const float delta = (field[i] - field[j]) / rangeSigma;
                        const float weight = spatial[(ny - y + radius) * side + nx - x + radius] *
                                             std::exp(-0.5f * delta * delta);
                        sum += weight * field[j];
                        weights += weight;
                    }
                }
                result[i] = float(sum / weights); // The active center always has weight one.
            }
        }
        return result;
    }

    // Diffuse through the four active neighbors using the previous iteration's
    // values. Masked samples stay fixed. With restrictEdges, steep central
    // differences slow diffusion according to Kerber's modified Laplacian.
    // Report row progress across iterations in [start, start + span).
    static Field Diffuse(Grid grid, Field field, const Mask &mask, int iterations,
                         bool restrictEdges, CallBackPos *cb, int start, int span)
    {
        Field next = field;
        for (int t = 0; t < iterations; ++t) {
            for (int i = 0; i < grid.size(); ++i) {
                if (cb && i % (16LL * grid.width) == 0) {
                    const auto row = static_cast<long long>(t) * grid.height + i / grid.width;
                    Progress(cb, start + int(span * row / (static_cast<long long>(iterations) * grid.height)),
                             "Diffusing bas-relief detail");
                }
                if (!mask[i])
                    continue;
                const int x = i % grid.width, y = i / grid.width;
                const auto difference = [&](int j) { return mask[j] ? field[j] - field[i] : 0; };
                const float right = x + 1 < grid.width ? difference(i + 1) : 0;
                const float left = x > 0 ? difference(i - 1) : 0;
                const float up = y + 1 < grid.height ? difference(i + grid.width) : 0;
                const float down = y > 0 ? difference(i - grid.width) : 0;
                const float dx = (right - left) * 0.5f * grid.width;
                const float dy = (up - down) * 0.5f * grid.height;
                const float denominator = restrictEdges ? 1 + dx * dx + dy * dy : 1;
                next[i] = field[i] + 0.24f * (right + left + up + down) / denominator;
            }
            field.swap(next);
        }
        return field;
    }

    // Forward preconditioner applications unchanged, with a cancellation
    // checkpoint on each conjugate-gradient iteration.
    template <class Preconditioner>
    class ReportingPreconditioner : public Preconditioner
    {
    public:
        CallBackPos *callback = nullptr;
        int iterationLimit = 1;

        /// Apply the preconditioner to rhs and report progress through the solve.
        /// Cancellation aborts the solve by propagating Progress's exception.
        template <class Rhs>
        decltype(auto) solve(const Eigen::MatrixBase<Rhs> &rhs) const
        {
            if (callback) {
                Progress(callback, 82 + int(11LL * iteration / (iterationLimit + 1)),
                         "Solving bas-relief Poisson system");
                ++iteration;
            }
            return Preconditioner::solve(rhs.derived());
        }

    private:
        mutable int iteration = 0;
    };

    // Recover heights by minimizing squared error against the forward
    // differences. Fix background heights when the mask is supplied, otherwise
    // choose one zero reference height. The rectangular multigrid option is
    // for the latter system only. Throw on cancellation or solver failure.
    static Field Integrate(Grid grid, const Gradient &g, const Mask *foreground,
                           CallBackPos *cb, bool multigrid = false)
    {
        Progress(cb, 76, "Assembling bas-relief Poisson system");
        const int n = grid.size();
        // D^T D is the grid graph Laplacian. Every discrete difference contributes
        // even at a suppressed silhouette, where its target is zero.
        const bool hasBackground = foreground &&
            std::find(foreground->begin(), foreground->end(), 0) != foreground->end();
        const auto free = [&](int i) { return hasBackground ? (*foreground)[i] != 0 : i != 0; };
        Eigen::VectorXd rhs = Eigen::VectorXd::Zero(n);
        Eigen::SparseMatrix<double> matrix(n, n);
        // Insert each column in order, avoiding a second full-size triplet array.
        matrix.reserve(Eigen::Index(n) * 3);
        for (int i = 0; i < n; ++i) {
            if (i % 65536 == 0)
                Progress(cb, 76 + int(4LL * i / n), "Assembling bas-relief Poisson system");
            matrix.startVec(i);
            if (!free(i)) {
                matrix.insertBack(i, i) = 1;
                continue;
            }
            const int x = i % grid.width, y = i / grid.width;
            const bool right = x + 1 < grid.width;
            const bool up = y + 1 < grid.height;
            if (right) rhs[i] -= g[0][i];
            if (x > 0) rhs[i] += g[0][i - 1];
            if (up) rhs[i] -= g[1][i];
            if (y > 0) rhs[i] += g[1][i - grid.width];
            matrix.insertBack(i, i) = right + (x > 0) + up + (y > 0);
            if (right && free(i + 1))
                matrix.insertBack(i + 1, i) = -1;
            if (up && free(i + grid.width))
                matrix.insertBack(i + grid.width, i) = -1;
        }
        matrix.finalize();

        using Matrix = Eigen::SparseMatrix<double>;
        if (multigrid) {
            Eigen::ConjugateGradient<Matrix, Eigen::Lower,
                                     ReportingPreconditioner<RegularGridMultigrid>> solver;
            solver.preconditioner().SetGrid(grid.width, grid.height);
            return SolvePoisson(solver, grid, matrix, rhs, cb);
        }
        Eigen::ConjugateGradient<Matrix, Eigen::Lower,
                                 ReportingPreconditioner<Eigen::IncompleteCholesky<double>>> solver;
        return SolvePoisson(solver, grid, matrix, rhs, cb);
    }

    // Build the selected preconditioner and solve the assembled system to
    // a relative residual tolerance of 1e-7. The same iteration limit and
    // cancellation semantics apply to either preconditioner.
    template <class Solver>
    static Field SolvePoisson(Solver &solver, Grid grid, const Eigen::SparseMatrix<double> &matrix,
                              const Eigen::VectorXd &rhs, CallBackPos *cb)
    {
        Progress(cb, 80, "Preparing bas-relief Poisson preconditioner");
        // Longer grids can need more iterations to reach the same tolerance.
        const int iterationLimit = 2500 * (1 + (std::max(grid.width, grid.height) - 1) / 1024);
        solver.setTolerance(1e-7);
        solver.setMaxIterations(iterationLimit);
        solver.compute(matrix);
        if (solver.info() != Eigen::Success)
            throw std::runtime_error("Could not prepare the bas-relief Poisson preconditioner.");

        solver.preconditioner().callback = cb;
        solver.preconditioner().iterationLimit = iterationLimit;
        Progress(cb, 82, "Solving bas-relief Poisson system");
        const Eigen::VectorXd result = solver.solve(rhs);
        if (solver.info() != Eigen::Success || !result.allFinite())
            throw std::runtime_error("The bas-relief Poisson solve did not converge.");
        Progress(cb, 94, "Finishing bas-relief height field");
        return Field(result.data(), result.data() + result.size());
    }
};

} // namespace vcg
#endif
