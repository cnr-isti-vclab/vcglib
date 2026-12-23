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

#ifndef __VCG_TRI_FAST_WINDING_NUMBER
#define __VCG_TRI_FAST_WINDING_NUMBER

#include <vcg/space/index/aabb_binary_tree/aabb_binary_tree.h>
#include <cmath>
#include <cstring>
#include <vector>
#include <algorithm>

namespace vcg {
namespace tri {

/**
 * Data stored at each node of the hierarchy: the moments of the area-weighted
 * normal field of the triangles below the node, about their area centroid.
 * With d = x - averageP for a surface point x, n the unit normal and dA the area element:
 *   N         = integral of n dA
 *   Nij[i][j] = integral of n_i d_j dA                (used from order 1)
 *   Nijk[i][j][k] = integral of n_i d_j d_k dA         (used from order 2, symmetric in j,k)
 * These are the coefficients of the Taylor expansion of the solid angle
 * (Barill et al., "Fast Winding Numbers for Soups and Clouds", SIGGRAPH 2018).
 * Plain arrays, so that clear() can zero the whole struct.
 */
template<typename T, typename S, int order = 2>
struct BoxData
{
    /// Zeroes every field.
    void clear()
    {
        memset(this, 0, sizeof(*this));
    }

    S maxPDist2;            ///< Upper bound on the squared distance from averageP to any point of the node's box
    Point3<T> averageP;     ///< Area centroid of the triangles in the node
    Point3<T> N;            ///< Sum of the area-weighted normals
    T Nij[3][3];            ///< First moments, see above
    T Nijk[3][3][3];        ///< Second moments, see above
    T area;                 ///< Total area
    Point3<T> areaP;        ///< Area-weighted sum of triangle barycenters
};

/**
 * Fast Winding Number class
 * Implements hierarchical evaluation of the generalized winding number
 * using a BVH tree with Taylor series approximations.
 * The template parameter order (0, 1 or 2) is the order of the expansion used for
 * far clusters of triangles: the error of an approximated node falls as (R/r)^(order+1)
 * relative to its solid angle, with R the node's radius and r the query's distance.
 */
template<typename MeshType, const int order = 2>
class FastWindingNumber
{
public:
    typedef typename MeshType::ScalarType ScalarType;
    typedef typename MeshType::CoordType CoordType;
    typedef typename MeshType::FaceType FaceType;
    typedef typename MeshType::FacePointer FacePointer;
    typedef BoxData<ScalarType, ScalarType, order> BoxDataType;
    typedef AABBBinaryTree<FaceType, ScalarType, BoxDataType> TreeType;
    typedef typename TreeType::NodeType NodeType;

    FastWindingNumber();
    ~FastWindingNumber();

    /// Builds the hierarchy over the faces of a compact mesh; faces with area below epsilon are ignored.
    void init(const MeshType &mesh, const ScalarType epsilon = 1e-10);

    /**
     * Returns the solid angle the mesh subtends at queryPoint: 4*pi times the generalized
     * winding number (about 4*pi inside a closed, outward-oriented mesh, about 0 outside).
     *
     * accuracyScale bounds which clusters are approximated: a cluster of radius R is replaced
     * by its Taylor expansion only when it lies farther than R / accuracyScale from the query.
     * Smaller is more accurate and slower; 0 sums every triangle exactly. With the default,
     * 0.5 (clusters farther than twice their radius, the criterion of the paper's reference
     * code), the order 2 expansion keeps the error within a few thousandths of a winding unit on
     * smooth closed meshes, at a small fraction of the exact sum's cost.
     */
    ScalarType computeSolidAngle(const CoordType &queryPoint, const ScalarType accuracyScale = 0.5) const;

    /// Releases the hierarchy.
    void clear();

private:
    TreeType tree;
    const MeshType *pMesh;
    int nTriangles;
    ScalarType epsilon;

    /// Fills data with the moments of the parts (triangles or child nodes) about their common
    /// area centroid, shifting each part's moments from its own centroid.
    static void combine(BoxDataType &data, const std::vector<const BoxDataType *> &parts, ScalarType epsilon);

    /// Computes the moments of every node bottom up (post-order).
    void precomputeNode(NodeType *node);

    /// Exact solid angle of one triangle seen from queryPoint (Van Oosterom & Strackee); 0 if the
    /// query sits on a vertex.
    ScalarType computeTriangleSolidAngle(const CoordType &queryPoint, const FaceType *face) const;

    /// Solid angle of the node's triangles from their Taylor expansion about the node's centroid.
    ScalarType evaluateApproximation(const CoordType &queryPoint, const NodeType *node) const;

    /// Sums the solid angle of the subtree, approximating each internal node closer than
    /// sqrt(accuracyScale2) times the query distance relative to its radius.
    ScalarType traverseTree(const CoordType &queryPoint, const NodeType *node, const ScalarType accuracyScale2) const;
};


// ============================================================================
// Implementation
// ============================================================================

template<typename MeshType, const int order>
FastWindingNumber<MeshType, order>::FastWindingNumber()
    : pMesh(nullptr)
    , nTriangles(0)
    , epsilon(1e-10)
{
}

template<typename MeshType, const int order>
FastWindingNumber<MeshType, order>::~FastWindingNumber()
{
}

template<typename MeshType, const int order>
void FastWindingNumber<MeshType, order>::clear()
{
    tree.Clear();
    pMesh = nullptr;
    nTriangles = 0;
    epsilon = 1e-10;
}

// Compute solid angle of a single triangle using Van Oosterom & Strackee formula
template<typename MeshType, const int order>
typename FastWindingNumber<MeshType, order>::ScalarType 
FastWindingNumber<MeshType, order>::computeTriangleSolidAngle(const CoordType &queryPoint, const FaceType *face) const
{
    CoordType a = face->cP(0) - queryPoint;
    CoordType b = face->cP(1) - queryPoint;
    CoordType c = face->cP(2) - queryPoint;

    ScalarType la = a.Norm();
    ScalarType lb = b.Norm();
    ScalarType lc = c.Norm();

    if (la < epsilon || lb < epsilon || lc < epsilon)
        return 0.0;

    ScalarType det = a * (b ^ c);
    ScalarType dp_bc = b * c;
    ScalarType dp_ca = c * a;
    ScalarType dp_ab = a * b;

    ScalarType denominator = la * lb * lc + la * dp_bc + lb * dp_ca + lc * dp_ab;
    ScalarType solidAngle = 2.0 * atan2(det, denominator);

    return solidAngle;
}

// Moments about the common centroid P from the parts' moments about their own centroids c:
// with delta = c - P, every d = x - P is (x - c) + delta, so
//   Nij  += Nij_c + N_c,i delta_j
//   Nijk += Nijk_c + Nij_c[i][j] delta_k + Nij_c[i][k] delta_j + N_c,i delta_j delta_k
template<typename MeshType, const int order>
void FastWindingNumber<MeshType, order>::combine(BoxDataType &data, const std::vector<const BoxDataType *> &parts, ScalarType epsilon)
{
    for (const BoxDataType *p : parts)
    {
        data.N += p->N;
        data.area += p->area;
        data.areaP += p->areaP;
    }
    if (data.area > epsilon)
        data.averageP = data.areaP / data.area;

    for (const BoxDataType *p : parts)
    {
        const CoordType delta = p->averageP - data.averageP;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
            {
                if constexpr (order >= 1)
                    data.Nij[i][j] += p->Nij[i][j] + p->N[i] * delta[j];
                if constexpr (order >= 2)
                    for (int k = 0; k < 3; ++k)
                        data.Nijk[i][j][k] += p->Nijk[i][j][k] + p->Nij[i][j] * delta[k]
                                            + p->Nij[i][k] * delta[j] + p->N[i] * delta[j] * delta[k];
            }
    }
}

// A triangle enters its leaf as a part with N = area-weighted normal, Nij = 0 (its first moment
// about its own barycenter vanishes) and Nijk[i] = N_i times its covariance, the integral of
// (x - c)(x - c)^T over the triangle divided by its area: (1/12) sum over vertices of e e^T, e = v - c.
template<typename MeshType, const int order>
void FastWindingNumber<MeshType, order>::precomputeNode(NodeType *node)
{
    if (!node)
        return;

    BoxDataType &data = node->auxData;
    data.clear();

    std::vector<BoxDataType> triangles;
    std::vector<const BoxDataType *> parts;
    if (node->IsLeaf())
    {
        triangles.reserve(node->oEnd - node->oBegin);
        for (auto it = node->oBegin; it != node->oEnd; ++it)
        {
            const FaceType *face = *it;
            const ScalarType area = DoubleArea(*face) * 0.5;
            if (area < epsilon)
                continue;
            BoxDataType t;
            t.clear();
            t.area = area;
            t.N = TriangleNormal(*face) * 0.5;
            t.averageP = Barycenter(*face);
            t.areaP = t.averageP * area;
            if constexpr (order >= 2)
                for (int v = 0; v < 3; ++v)
                {
                    const CoordType e = face->cP(v) - t.averageP;
                    for (int i = 0; i < 3; ++i)
                        for (int j = 0; j < 3; ++j)
                            for (int k = 0; k < 3; ++k)
                                t.Nijk[i][j][k] += t.N[i] * e[j] * e[k] / 12;
                }
            triangles.push_back(t);
        }
        for (const BoxDataType &t : triangles)
            parts.push_back(&t);
    }
    else
    {
        for (int i = 0; i < 2; ++i)
            if (node->children[i])
            {
                precomputeNode(node->children[i]);
                parts.push_back(&node->children[i]->auxData);
            }
    }
    combine(data, parts, epsilon);

    // The farthest corner of the node's box bounds the distance to any of its triangles.
    ScalarType maxDist2 = 0.0;
    for (int corner = 0; corner < 8; ++corner)
    {
        CoordType p;
        for (int i = 0; i < 3; ++i)
            p[i] = node->boxCenter[i] + ((corner >> i) & 1 ? node->boxHalfDims[i] : -node->boxHalfDims[i]);
        maxDist2 = std::max(maxDist2, (p - data.averageP).SquaredNorm());
    }
    data.maxPDist2 = maxDist2;
}

// Each triangle contributes about n.(x - q) dA / |x - q|^3, the solid angle of a small patch,
// positive when its normal points away from the query q (the sign of the exact formula).
// Writing x - q = r + d with r = averageP - q and expanding f(r) = r / |r|^3 to second order:
//   Omega0 = N.r / |r|^3
//   Omega1 = sum_ij Nij d_j f_i = tr(Nij) / |r|^3 - 3 r^T Nij r / |r|^5
//   Omega2 = 1/2 sum_ijk Nijk d_j d_k f_i
//          = -3/2 (2 sum_ik Nijk[i][i][k] r_k + sum_ij Nijk[i][j][j] r_i) / |r|^5
//            + 15/2 sum_ijk Nijk[i][j][k] r_i r_j r_k / |r|^7
// The code uses the unit vector u = r / |r|, which leaves only |r|^2, |r|^3 and |r|^4 to divide by:
// with |r|^7 a float overflows on meshes a few hundred thousand units wide.
template<typename MeshType, const int order>
typename FastWindingNumber<MeshType, order>::ScalarType 
FastWindingNumber<MeshType, order>::evaluateApproximation(const CoordType &queryPoint, const NodeType *node) const
{
    const BoxDataType &data = node->auxData;
    CoordType u = data.averageP - queryPoint;
    const ScalarType r2 = u.SquaredNorm();
    if (r2 < epsilon)
        return 0.0;

    const ScalarType r = std::sqrt(r2);
    u /= r;
    ScalarType omega = (data.N * u) / r2;

    if constexpr (order >= 1)
    {
        ScalarType trace = 0, uNu = 0;
        for (int i = 0; i < 3; ++i)
        {
            trace += data.Nij[i][i];
            for (int j = 0; j < 3; ++j)
                uNu += u[i] * data.Nij[i][j] * u[j];
        }
        omega += (trace - 3 * uNu) / (r2 * r);

        if constexpr (order >= 2)
        {
            ScalarType contracted = 0, cubic = 0;
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j)
                {
                    contracted += 2 * data.Nijk[i][i][j] * u[j] + data.Nijk[i][j][j] * u[i];
                    for (int k = 0; k < 3; ++k)
                        cubic += data.Nijk[i][j][k] * u[i] * u[j] * u[k];
                }
            omega += (ScalarType(-1.5) * contracted + ScalarType(7.5) * cubic) / (r2 * r2);
        }
    }
    return omega;
}

// Traverse the tree and accumulate solid angles
template<typename MeshType, const int order>
typename FastWindingNumber<MeshType, order>::ScalarType 
FastWindingNumber<MeshType, order>::traverseTree(const CoordType &queryPoint, const NodeType *node, const ScalarType accuracyScale2) const
{
    if (!node)
        return 0.0;

    const BoxDataType &data = node->auxData;

    // Check if we can use approximation
    CoordType r = data.averageP - queryPoint;
    ScalarType r2 = r.SquaredNorm();

    // Approximate when R / r < accuracyScale, R bounding the node's extent from its centroid
    // and r the query's distance from it
    bool useApproximation = (data.maxPDist2 / r2) < accuracyScale2;

    if (useApproximation && !node->IsLeaf())
    {
        // Use Taylor series approximation
        return evaluateApproximation(queryPoint, node);
    }
    else if (node->IsLeaf())
    {
        // Leaf node - compute exact solid angles for all triangles
        ScalarType sum = 0.0;
        for (auto it = node->oBegin; it != node->oEnd; ++it)
        {
            sum += computeTriangleSolidAngle(queryPoint, *it);
        }
        return sum;
    }
    else
    {
        // Recurse to children
        ScalarType sum = 0.0;
        for (int i = 0; i < 2; ++i)
        {
            if (node->children[i])
                sum += traverseTree(queryPoint, node->children[i], accuracyScale2);
        }
        return sum;
    }
}

// Initialize the fast winding number structure
template<typename MeshType, const int order>
void FastWindingNumber<MeshType, order>::init(const MeshType &mesh, const ScalarType epsilon)
{
    RequireCompactness(mesh);
    
    clear();

    this->epsilon = epsilon;
    pMesh = &mesh;
    nTriangles = mesh.FN();

    // Build the AABB tree
    std::vector<FacePointer> facePtrs;
    facePtrs.reserve(nTriangles);
    for (size_t i = 0; i < mesh.face.size(); ++i)
    {
        facePtrs.push_back(const_cast<FacePointer>(&mesh.face[i]));
    }

    // Define functors required by AABBBinaryTree::Set
    struct GetPointerFunctor {
        FacePointer operator()(FacePointer fp) const { return fp; }
    };
    
    struct GetBoxFunctor {
        void operator()(const FaceType &f, Box3<ScalarType> &box) const {
            box.SetNull();
            box.Add(f.cP(0));
            box.Add(f.cP(1));
            box.Add(f.cP(2));
        }
    };
    
    struct GetBarycenterFunctor {
        void operator()(const FaceType &f, CoordType &barycenter) const {
            barycenter = (f.cP(0) + f.cP(1) + f.cP(2)) / 3.0;
        }
    };

    GetPointerFunctor getPtr;
    GetBoxFunctor getBox;
    GetBarycenterFunctor getBarycenter;

    const unsigned int maxObjectsPerLeaf = 1;
    const ScalarType leafBoxMaxVolume = (ScalarType)0;
    const bool useVariance = true;

    tree.Set(facePtrs.begin(), facePtrs.end(), getPtr, getBox, getBarycenter, 
             maxObjectsPerLeaf, leafBoxMaxVolume, useVariance);

    // Precompute all node data
    precomputeNode(tree.pRoot);
}

// Compute solid angle (winding number contribution) for a query point
template<typename MeshType, const int order>
typename FastWindingNumber<MeshType, order>::ScalarType 
FastWindingNumber<MeshType, order>::computeSolidAngle(const CoordType &queryPoint, const ScalarType accuracyScale) const
{
    ScalarType accuracyScale2 = accuracyScale * accuracyScale;
    ScalarType windingNumber = traverseTree(queryPoint, tree.pRoot, accuracyScale2);
    return windingNumber;
}

} // namespace tri
} // namespace vcg

#endif // __VCG_TRI_FAST_WINDING_NUMBER
