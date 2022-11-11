#include "SkeletonRigFactory.h"
#include "SkeletonRig.h"
#include "FloatMath.h"
#include "RaycastMesh.h"

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <assert.h>
#include <float.h>
#include <math.h>
#include <vector>
#include <algorithm>

#ifdef _MSC_VER
#pragma warning(disable:4100)
#endif

namespace skeletonrig
{

typedef std::vector< Constraint > ConstraintVector;

class ConvexHull
{
public:
    ConvexHull(void)
    {
    }

    ~ConvexHull(void)
    {
        release();
    }

    void release(void)
    {
        if ( mRaycastMesh )
        {
            mRaycastMesh->release();
            mRaycastMesh = nullptr;
        }
        delete[]mVertices;
        delete[]mIndices;
        mVertices = nullptr;
        mIndices = nullptr;
        mVertexCount = 0;
        mTriangeCount = 0;
    }


    void init(const SimpleMesh &m)
    {
        release();
        mVertexCount = m.mVertexCount;
        mTriangeCount = m.mTriangeCount;
        mVertices = new double[mVertexCount*3];
        memcpy(mVertices,m.mVertices,sizeof(double)*mVertexCount*3);
        mIndices = new uint32_t[mTriangeCount*3];
        memcpy(mIndices,m.mIndices,sizeof(uint32_t)*mTriangeCount*3);
        // Compute the volume of the mesh
        mVolume = FLOAT_MATH::fm_computeMeshVolume(mVertices,mTriangeCount,mIndices);
        // Compute the centroid of the mesh
        FLOAT_MATH::fm_computeCentroid(mVertexCount, mVertices, mTriangeCount, mIndices, mCenter);
        // compute the bounding box for the mesh
        FLOAT_MATH::fm_initMinMax(mMin,mMax);
        for (uint32_t i=0; i<mVertexCount; i++)
        {
            FLOAT_MATH::fm_minmax(&mVertices[i*3],mMin,mMax);
        }
        mDiagonalLength = FLOAT_MATH::fm_distance(mMin,mMax);
        mRaycastMesh = raycastmesh::RaycastMesh::createRaycastMesh(mVertexCount,mVertices,mTriangeCount,mIndices);
    }



    double          mMin[3];
    double          mMax[3];
    double          mVolume{0};         // volume of the convex hull
    double          mCenter[3];
    uint32_t        mVertexCount{ 0 }; // number of vertices in the triangle mesh
    uint32_t        mTriangeCount{ 0 }; // number of triangles in the mesh
    double          *mVertices{ nullptr }; // the vertices of the triangle mesh as a double precision floats (x1,y1,z1,x2,y2,z2...)
    uint32_t        *mIndices{ nullptr }; // indices for the triangle mesh
    raycastmesh::RaycastMesh    *mRaycastMesh{nullptr};
    double				mDiagonalLength;
};

class SkeletonRigImpl : public SkeletonRig
{
public:
    SkeletonRigImpl(uint32_t convexHullCount,const SimpleMesh *convexHulls)
    {
        mConvexHullCount = convexHullCount;
        if ( mConvexHullCount )
        {
            mConvexHulls = new ConvexHull[mConvexHullCount];
            for (uint32_t i=0; i<mConvexHullCount; i++)
            {
                mConvexHulls[i].init(convexHulls[i]);
            }
        }
    }

    virtual ~SkeletonRigImpl(void)
    {
        releaseData();
    }

    void releaseData(void)
    {
        delete []mConvexHulls;
        mConvexHulls = nullptr;
        mConvexHullCount = 0;
    }

    // Will compute the center of mass of the convex hull decomposition results and return it
    // in 'centerOfMass'.  Returns false if the center of mass could not be computed.
    virtual bool computeCenterOfMass(double centerOfMass[3]) const final
    {
        bool ret = false;

        centerOfMass[0] = 0;
        centerOfMass[1] = 0;
        centerOfMass[2] = 0;
        if ( mConvexHullCount ) // if we have results
        {
            ret = true;
            double totalVolume = 0;
            // Initialize the center of mass to zero
            centerOfMass[0] = 0;
            centerOfMass[1] = 0;
            centerOfMass[2] = 0;
            // Compute the total volume of all convex hulls
            for (uint32_t i = 0; i < mConvexHullCount; i++)
            {
                totalVolume += mConvexHulls[i].mVolume;
            }
            // compute the reciprocal of the total volume
            double recipVolume = 1.0 / totalVolume;
            // Add in the weighted by volume average of the center point of each convex hull
            for (uint32_t i = 0; i < mConvexHullCount; i++)
            {
                const ConvexHull &ch = mConvexHulls[i];
                double ratio = ch.mVolume*recipVolume;
                centerOfMass[0] += ch.mCenter[0] * ratio;
                centerOfMass[1] += ch.mCenter[1] * ratio;
                centerOfMass[2] += ch.mCenter[2] * ratio;
            }
        }
        return ret;

    }

    // Will analyze the HACD results and compute the constraints solutions.
    // It will analyze the point at which any two convex hulls touch each other and 
    // return the total number of constraint pairs found
    virtual uint32_t computeConstraints(uint32_t forwardAxis = 1) final
    {
        mConstraints.clear(); // erase any previous constraint results
        mExclusionList.clear(); // erase any previous collision filter pairs

        if ( mConvexHullCount == 0 )
        {
            return 0;
        }

        // We voxelize the convex hull
        class HullData
        {
        public:
            HullData(void)
            {
            }

            ~HullData(void)
            {
                FLOAT_MATH::fm_releaseVertexIndex(mVertexIndex);
                FLOAT_MATH::fm_releaseTesselate(mTesselate);
                delete[]mIndices;
            }

            void computeResolution(void)
            {
                mDiagonalDistance = FLOAT_MATH::fm_distance(mBmin, mBmax);
                mTessellateDistance = mDiagonalDistance / 20;
                mNearestPointDistance = mDiagonalDistance / 3.0f;
                mPointResolution = mDiagonalDistance / 10000;
                mVertexIndex = FLOAT_MATH::fm_createVertexIndex(mPointResolution, false);
                mTesselate = FLOAT_MATH::fm_createTesselate();
            }

            void computeTesselation(void)
            {
                mTesselationIndices = mTesselate->tesselate(mVertexIndex, mSourceTriangleCount, mIndices, float(mTessellateDistance), 6, mTessellateTriangleCount);
            }

            bool getNearestVert(const double sourcePoint[3],
                double nearest[3],
                const HullData &other,
                double nearestThreshold)
            {
                bool ret = false;

                double nt2 = nearestThreshold * nearestThreshold;
                uint32_t vcount = other.mVertexIndex->getVcount();
                for (uint32_t i = 0; i < vcount; i++)
                {
                    const double *p = other.mVertexIndex->getVertexDouble(i);
                    double d2 = FLOAT_MATH::fm_distanceSquared(sourcePoint, p);
                    if (d2 < nt2)
                    {
                        nearest[0] = p[0];
                        nearest[1] = p[1];
                        nearest[2] = p[2];
                        nt2 = d2;
                        ret = true;
                    }
                }

                return ret;
            }
            bool findMatchingPoints(const HullData &other, double constraintPos[3], double constraintRotation[4], double planeEquation[4], uint32_t forwardAxis)
            {
                bool ret = false;
                class Vec3
                {
                public:
                    Vec3(const double *p)
                    {
                        mPos[0] = p[0];
                        mPos[1] = p[1];
                        mPos[2] = p[2];
                    }
                    double	mPos[3];
                };
                std::vector< Vec3 > points;
                std::vector< double > weights;

                uint32_t vcount = mVertexIndex->getVcount();
                for (uint32_t i = 0; i < vcount; i++)
                {
                    const double *sourcePoint = mVertexIndex->getVertexDouble(i);
                    double nearestPoint[3];
                    if (getNearestVert(sourcePoint, nearestPoint, other, mNearestPointDistance))
                    {
                        Vec3 p1(sourcePoint);
                        Vec3 p2(nearestPoint);
                        double distance = FLOAT_MATH::fm_distance(sourcePoint, nearestPoint);

                        points.push_back(p1);
                        points.push_back(p2);
                        weights.push_back(distance);
                        weights.push_back(distance);

                    }
                }
                uint32_t count = uint32_t(points.size());
                if (count)
                {
                    double plane[4];
                    double center[3];
                    bool found = FLOAT_MATH::fm_computeBestFitPlane(count, points[0].mPos, sizeof(Vec3), &weights[0], sizeof(double), plane, center);
                    if (found)
                    {

                        double quat[4];
                        double ref[3] = { 0, 0, 0 };
                        if (forwardAxis > 2)
                        {
                            forwardAxis = 2;
                        }
                        ref[forwardAxis] = 1;
                        FLOAT_MATH::fm_rotationArc(ref, plane, quat);

                        planeEquation[0] = plane[0];
                        planeEquation[1] = plane[1];
                        planeEquation[2] = plane[2];
                        planeEquation[3] = plane[3];

                        constraintPos[0] = center[0];
                        constraintPos[1] = center[1];
                        constraintPos[2] = center[2];

                        constraintRotation[0] = quat[0];
                        constraintRotation[1] = quat[1];
                        constraintRotation[2] = quat[2];
                        constraintRotation[3] = quat[3];

                        ret = true;

                    }
                }
                return ret;
            }

            void init(const ConvexHull &ch)
            {
                memcpy(mBmin,ch.mMin,sizeof(mBmin));
                memcpy(mBmax,ch.mMax,sizeof(mBmax));
            }

            double						mBmin[3];
            double						mBmax[3];
            double						mDiagonalDistance;
            double						mTessellateDistance;
            double						mPointResolution;
            double						mNearestPointDistance;
            uint32_t					mSourceTriangleCount{ 0 };
            uint32_t					mTessellateTriangleCount{ 0 };
            uint32_t					*mIndices{ nullptr };
            FLOAT_MATH::fm_VertexIndex	*mVertexIndex{ nullptr };
            FLOAT_MATH::fm_Tesselate	*mTesselate{ nullptr };
            const uint32_t				*mTesselationIndices{ nullptr };
        };

        HullData *hullData = new HullData[mConvexHullCount];
        for (uint32_t i = 0; i < mConvexHullCount; i++)
        {
            HullData &hd = hullData[i];
            ConvexHull &ch = mConvexHulls[i];
            hd.init(ch);
            hd.computeResolution();	// Compute the tessellation resolution
            uint32_t tcount = ch.mTriangeCount;
            hd.mSourceTriangleCount = tcount;
            hd.mIndices = new uint32_t[tcount * 3];
            for (uint32_t j = 0; j < tcount; j++)
            {
                uint32_t i1 = ch.mIndices[j * 3 + 0];
                uint32_t i2 = ch.mIndices[j * 3 + 1];
                uint32_t i3 = ch.mIndices[j * 3 + 2];
                const double *p1 = &ch.mVertices[i1 * 3];
                const double *p2 = &ch.mVertices[i2 * 3];
                const double *p3 = &ch.mVertices[i3 * 3];
                bool newPos;
                hd.mIndices[j * 3 + 0] = hd.mVertexIndex->getIndex(p1, newPos);
                hd.mIndices[j * 3 + 1] = hd.mVertexIndex->getIndex(p2, newPos);
                hd.mIndices[j * 3 + 2] = hd.mVertexIndex->getIndex(p3, newPos);
            }
            hd.computeTesselation();
        }

        for (uint32_t i = 0; i < mConvexHullCount; i++)
        {
            HullData &hd = hullData[i];
            // Slightly inflate the bounding box around each convex hull for intersection tests
            // during the constraint building phase
            FLOAT_MATH::fm_inflateMinMax(hd.mBmin, hd.mBmax, 0.2f);
        }

        // Look for every possible pair of convex hulls as possible constraints
        for (uint32_t i = 0; i < mConvexHullCount; i++)
        {
            HullData &hd1 = hullData[i];
            for (uint32_t j = i + 1; j < mConvexHullCount; j++)
            {
                HullData &hd2 = hullData[j];

                if (FLOAT_MATH::fm_intersectAABB(hd1.mBmin, hd1.mBmax, hd2.mBmin, hd2.mBmax))
                {
                    // ok. if two convex hulls intersect, we are going to find the <n> number of nearest
                    // matching points between them.
                    Constraint c;
                    c.mHullA = i;
                    c.mHullB = j;
                    if (hd1.findMatchingPoints(hd2, c.mConstraintPoint, c.mConstraintOrientation, c.mPlaneEquation, forwardAxis))
                    {
                        mConstraints.push_back(c);
                    }
                    else // if the bounding boxes overlap but there is not a constraint between them; add this pair to the exclusion list
                    {
                        mExclusionList.push_back(i);
                        mExclusionList.push_back(j);
                    }
                }
            }
        }

        return uint32_t(mConstraints.size());
    }

    // Set the default forward axis for constraints.  For hinge joints using the y-axis
    // as the forward axis generally produces the best results. 
    virtual void	setConstraintForwardAxis(uint32_t forwardAxis = 1) final
    {
        if (forwardAxis > 2)
        {
            forwardAxis = 2;
        }
        for (size_t i = 0; i < mConstraints.size(); i++)
        {
            Constraint &c = mConstraints[i];
            double ref[3] = { 0, 0, 0 };
            ref[forwardAxis] = 1;
            FLOAT_MATH::fm_rotationArc(ref, c.mPlaneEquation, c.mConstraintOrientation);
        }
    }

    // Returns a pointer to the list of constraints generated and the 'constraintCount'
    // Returns a null pointer if 'ComputeConstraints' has not yet been called or
    // no constraints were found.
    virtual const Constraint *getConstraints(uint32_t &constraintCount) const final
    {
        const Constraint *ret = nullptr;

        if ( !mConstraints.empty() )
        {
            constraintCount = uint32_t(mConstraints.size());
            ret = &mConstraints[0];
        }

        return ret;
    }

    // For skeletal mesh deformation, given this input position we find the four
    // nearest constraints and assign a 'weighting' value to each based on the
    // exponential distance.  Default exponent is 1, which is a linear falloff.
    // 2 is quadratic, etc.
    virtual bool getBoneWeightings(const double *position,
        double boneWeightFalloff,	// Exponential falloff distance factor 1=linear 2=quadratic, etc.
        double boneWeightPercentage, // Percentage distance to include neighboring hulls 0-100
        uint32_t boneIndices[4], // 4 nearest constraints.
        double	 boneWeighting[4]) final	// 4 bone weights, sum is always equal to 1
    {
        // Default values
        boneIndices[0] = 0;
        boneIndices[1] = 0;
        boneIndices[2] = 0;
        boneIndices[3] = 0;

        boneWeighting[0] = 1;
        boneWeighting[1] = 0;
        boneWeighting[2] = 0;
        boneWeighting[3] = 0;

        class BoneWeightPair
        {
        public:
            BoneWeightPair(void)
            {

            }
            BoneWeightPair(uint32_t bone, double weight) : mBone(bone), mWeigth(weight)
            {

            }

            bool operator<(BoneWeightPair other) const
            {
                return mWeigth > other.mWeigth;
            }
            uint32_t	mBone;
            double		mWeigth;
        };

        typedef std::vector< BoneWeightPair > BoneWeightPairVector;

        BoneWeightPairVector weights;
        double nearestHullDistance = FLT_MAX;
        uint32_t nearestHull = 0xFFFFFFFF;
        // Must be at least one percent
        if (boneWeightPercentage < 1)
        {
            boneWeightPercentage = 1;
        }
        double epsilonRatio = boneWeightPercentage / 100;
        double maxWeight = 0;
        while (nearestHull == 0xFFFFFFFF)
        {
            for (uint32_t i = 0; i < mConvexHullCount; i++)
            {
                const ConvexHull &h = mConvexHulls[i];
                double epsilon = h.mDiagonalLength * epsilonRatio;
                double falloffWeight = pow(epsilon, boneWeightFalloff);
                if (falloffWeight > maxWeight)
                {
                    maxWeight = falloffWeight;
                }
                double closestPoint[3];
                bool hit = h.mRaycastMesh->getClosestPointWithinDistance(position,epsilon,closestPoint);
                if (hit)
                {
                    // unsigned distance from the nearest plane
                    double distance = FLOAT_MATH::fm_distance(position,closestPoint);
                    if (distance < nearestHullDistance)
                    {
                        nearestHullDistance = distance;
                        nearestHull = i;
                    }
                    double weight = pow(distance, boneWeightFalloff);
                    BoneWeightPair bp(i, weight);
                    weights.push_back(bp);
                }

            }
            if (nearestHull == 0xFFFFFFFF)
            {
                // Increase the epsilon ration by 5 percent
                epsilonRatio = epsilonRatio * 1.05;
            }
        }
        if (weights.size() <= 1)
        {
            boneIndices[0] = nearestHull;
        }
        else
        {
            size_t wcount = weights.size();

            for (size_t i = 0; i < wcount; i++)
            {
                weights[i].mWeigth = maxWeight - weights[i].mWeigth;
            }

            // Sort the bone weightings!
            std::sort(weights.begin(), weights.end());

            if (wcount > 4)
            {
                wcount = 4;
            }
            double totalWeight = 0;
            for (size_t i = 0; i < wcount; i++)
            {
                totalWeight += weights[i].mWeigth;
            }
            totalWeight = 1 / totalWeight;
            for (size_t i = 0; i < wcount; i++)
            {
                boneIndices[i] = weights[i].mBone;
                boneWeighting[i] = weights[i].mWeigth*totalWeight;
            }
        }
        return mConvexHullCount ? true : false;
    }

    // Returns the number of collision pairs which need to be filtered.
    // These are convex hulls that overlap in their rest pose but are not constrained
    // to each other.  These will generate potentially bad collision contacts which 
    // prevent the objects from coming to rest.
    // Use these pairs to exclude those collisions
    // If it returns a null pointer, then no collision pair filters are required (or constraints haven't been generated yet)
    // collisionFilterPairCount will be assigned the number of pairs to filter.
    // The return value will be pairs of integer; example 3,4 meaning body 3 and body 4 should not collide
    virtual const uint32_t *getCollisionFilterPairs(uint32_t &collisionPairFilterCount) const final
    {
        const uint32_t *ret = nullptr;

        collisionPairFilterCount = 0;
        if (!mExclusionList.empty())
        {
            collisionPairFilterCount = (uint32_t)mExclusionList.size() / 2;
            ret = &mExclusionList[0];
        }

        return ret;
    }

    virtual void release(void) final
    {
        delete this;
    }

    uint32_t            mConvexHullCount{0};
    ConvexHull          *mConvexHulls{nullptr};
    ConstraintVector    mConstraints;
    std::vector<uint32_t>	mExclusionList;
};

SkeletonRigFactory *gSkeletonRigFactory=nullptr;

class SkeletonRigFactoryImpl : public SkeletonRigFactory
{
public:
    SkeletonRigFactoryImpl(void)
    {
        assert( gSkeletonRigFactory == nullptr );
        gSkeletonRigFactory = this;
    }

    virtual SkeletonRig *create(uint32_t convexHullCount,const SimpleMesh *convexHulls) final
    {
        auto ret = new SkeletonRigImpl(convexHullCount,convexHulls);
        return static_cast< SkeletonRig *>(ret);
    }

    virtual void release(void) final
    {
        delete this;
    }

protected:
    virtual ~SkeletonRigFactoryImpl(void)
    {
        assert( gSkeletonRigFactory == this );
        gSkeletonRigFactory = nullptr;
    }
};

SkeletonRigFactory *createSkeletonRigFactory(void)
{
    auto ret = new SkeletonRigFactoryImpl;
    return static_cast< SkeletonRigFactory *>(ret);
}


}
