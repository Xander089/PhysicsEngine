#pragma once

#include "phys/math/transform.hpp"

namespace phys
{

    enum class ShapeType
    {
        Sphere,
        Box
    };

    struct Collider
    {

        ShapeType type{ShapeType::Sphere};

        Vec3 halfExtents{};
        Real radius{1};

        // Static friction coefficient
        Real uS{0};

        // Kinetic friction coefficient
        Real uK{0};

        // Restitution coefficient. 0 inelastic - 1 elastic.
        Real e{0};

        static constexpr Collider Sphere(Real radius)
        {
            Collider c;
            c.type = ShapeType::Sphere;
            c.radius = radius;
            return c;
        }

        static constexpr Collider Box(const Vec3 &halfExtents)
        {
            Collider c;
            c.type = ShapeType::Box;
            c.halfExtents = halfExtents;
            return c;
        }
    };

    /**
     * axis-aligned bounding box
     */
    struct AABB
    {

        // Bounding box minimum corner
        Vec3 min;

        // Bounding box maximum corner
        Vec3 max;
    };

    constexpr bool Overlaps(
        const AABB &a,
        const AABB &b)
    {
        return a.min.x <= b.max.x && b.min.x <= a.max.x && a.min.y <= b.max.y && b.min.y <= a.max.y && a.min.z <= b.max.z && b.min.z <= a.max.z;
    }

    /**
     * Computes the surrounding AABB of a given Box
     * @param t the body transform
     * @param h the body half extents
     */
    inline AABB ComputeBoxAabb(
        const Transform &t,
        const Vec3 &h)
    {

        const Mat3 R = t.rot.ToMat3();
        const Vec3 e{
            std::abs(R.cols[0].x) * h.x + std::abs(R.cols[1].x) * h.y + std::abs(R.cols[2].x) * h.z,
            std::abs(R.cols[0].y) * h.x + std::abs(R.cols[1].y) * h.y + std::abs(R.cols[2].y) * h.z,
            std::abs(R.cols[0].z) * h.x + std::abs(R.cols[1].z) * h.y + std::abs(R.cols[2].z) * h.z};
        return {t.pos - e, t.pos + e};
    }

    /**
     * Computes the surrounding AABB of a given Sphere
     * @param t the sphere transform
     * @param radius the sphere radius
     */
    inline AABB ComputeSphereAabb(const Transform &t, const Real radius)
    {
        Vec3 r{radius, radius, radius};
        return {t.pos - r, t.pos + r};
    }

    inline AABB ComputeAabb(const Collider &c, const Transform &t)
    {
        return c.type == ShapeType::Box
                   ? ComputeBoxAabb(t, c.halfExtents)
                   : ComputeSphereAabb(t, c.radius);
    }

    /** ==== SAT - Separating Axis Theorem ==== */
    enum class AxisKind
    {
        FaceA,
        FaceB,
        Edge
    };

    struct Contact
    {
        Vec3 point;       // world space
        Real penetration; // >= 0
    };

    struct Manifold
    {
        Vec3 normal; // aligned along A --> B
        std::array<Contact, 8> contacts{};
        std::size_t count = 0;
    };

    struct SatResult
    {
        Vec3 normal; // A --> B
        Real penetration = MAX;
        AxisKind kind = AxisKind::FaceA;
        std::size_t i = 0; // Face: i = axis. Edge: i = A's axis
        std::size_t j = 0; // Edge: j = B's axis
    };

    struct Polygon
    {
        std::array<Vec3, 8> vertex{}; // max 8 vertex
        std::size_t count = 0;
        void push(const Vec3 &p)
        {
            if (count < 8)
                vertex[count++] = p;
        }
    };


    // Sutherland-Hodgman: keeps the part with dot(n, p) <= offset.
    constexpr Polygon Clip(const Polygon& in, const Vec3& n, Real offset) {
        Polygon out;
        for (std::size_t k = 0; k < in.count; ++k) {
            const Vec3& p = in.vertex[k];
            const Vec3& q = in.vertex[(k + 1) % in.count];
            const Real dp = Dot(n, p) - offset;
            const Real dq = Dot(n, q) - offset;
            if (dp <= Real(0.0)) out.push(p);
            if ((dp < Real(0.0) && dq > Real(0.0)) || (dp > Real(0.0) && dq < Real(0.0)))
                out.push(p + (q - p) * (dp / (dp - dq)));
        }
        return out;
    }

    /* Projects a box objext onto a specified axis */
    inline Real ProjectedRadius(
        const Mat3 &R,
        const Collider &C,
        const Vec3 &N)
    {
        // Dot(rotation axis, n) is the cosin between the 2 axes
        return C.halfExtents.x * std::abs(Dot(R.cols[0], N)) +
               C.halfExtents.y * std::abs(Dot(R.cols[1], N)) +
               C.halfExtents.z * std::abs(Dot(R.cols[2], N));
    }

    // Ritorna false se l'asse separa i due box.
    constexpr bool Test(
        const Mat3 &aRot,
        const Mat3 &bRot,
        const Collider &aColl,
        const Collider &bColl,
        Vec3 axis,
        Vec3 offset,
        AxisKind kind,
        std::size_t i, std::size_t j,
        SatResult &best)
    {
        auto len2 = axis.LenSq();
        if (len2 < Real(1e-6f))
            return true; // parallel edges: skip

        axis = axis * (Real(1.0) / std::sqrt(len2));
        const Real dist = Dot(offset, axis);
        Real aProjRadius = ProjectedRadius(aRot, aColl, axis);
        Real bProjRadius = ProjectedRadius(bRot, bColl, axis);
        const Real pn = aProjRadius + bProjRadius - std::abs(dist);

        if (pn < Real(0.0))
        {
            return false;
        }
        if (pn < best.penetration)
        {
            best = {dist < Real(0.0) ? -axis : axis, pn, kind, i, j};
        }
        return true;
    }

    constexpr bool Sat(
        const Transform &aTr,
        const Transform &bTr,
        const Collider &aColl,
        const Collider &bColl,
        const Mat3 &aRot,
        const Mat3 &bRot,
        SatResult &best)
    {
        const Vec3 centerOffset = bTr.pos - aTr.pos;

        SatResult faceA;
        SatResult faceB;
        SatResult edge;

        // SAT
        for (std::size_t i = 0; i < 3; ++i)
        {
            if (!Test(aRot, bRot, aColl, bColl, aRot.cols[i], centerOffset, AxisKind::FaceA, i, 0, faceA))
                return false;
        }

        for (std::size_t i = 0; i < 3; ++i)
        {
            if (!Test(aRot, bRot, aColl, bColl, bRot.cols[i], centerOffset, AxisKind::FaceA, i, 0, faceB))
                return false;
        }

        for (std::size_t i = 0; i < 3; ++i)
        {
            for (std::size_t j = 0; j < 3; ++j)
            {
                if (!Test(aRot, bRot, aColl, bColl, Cross(aRot.cols[i], bRot.cols[j]), centerOffset, AxisKind::Edge, i, j, edge))
                    return false;
            }
        }

        // Bias: a parita' (quasi) di penetrazione preferisci faccia ad edge, e A a B.
        // Evita che il tipo di contatto cambi da un frame all'altro (jitter).
        constexpr Real kRel = Real(0.95);
        constexpr Real kAbs = Real(0.001); // kAbs in unita' del mondo (meters)

        best = faceA;
        if (faceB.penetration < kRel * best.penetration - kAbs)
            best = faceB;
        if (edge.penetration < kRel * best.penetration - kAbs)
            best = edge;
        return true;
    }

    inline void FaceContacts(
        const Transform &refTr, // reference
        const Transform &incTr, // incident
        const Collider &refColl,
        const Collider &incColl,
        const Mat3 &refRot,
        const Mat3 &incRot,
        std::size_t refAxis, 
        const Vec3& refNormal, // refNormal: normal axis from the reference face, towards the incident box.
        Manifold& m) {
        
        // Finding the Incident Face means finding is the face whose normal maximizes the dot product (i.e the. cosine) with refNormal.
        std::size_t  incNormalAxis = 0;
        Real maxDotProduct = Real(-1.0);
        
        for (std::size_t k = 0; k < 3; ++k) {    
            const Real current = std::abs(Dot(incRot.cols[k], refNormal));
            if (current > maxDotProduct) { 
                maxDotProduct = current; 
                incNormalAxis = k; 
            }
        }
        const Real sign  = Dot(incRot.cols[incNormalAxis], refNormal) > Real(0.0) ? Real(-1.0) : Real(1.0);
        const Vec3  fc = incTr.pos + incRot.cols[incNormalAxis] * (sign * incColl.halfExtents[incNormalAxis]);
        std::size_t   u = (incNormalAxis + 1) % 3;
        std::size_t   w = (incNormalAxis + 2) % 3;
        const Vec3  eu = incRot.cols[u] * incColl.halfExtents[u];
        const Vec3  ew = incRot.cols[w] * incColl.halfExtents[w];

        Polygon poly;
        poly.push(fc + eu + ew);
        poly.push(fc - eu + ew);
        poly.push(fc - eu - ew);
        poly.push(fc + eu - ew);

        // Taglia contro i 4 piani laterali della faccia di riferimento.
        for (std::size_t k = 1; k <= 2; ++k) {
            std::size_t  t = (refAxis + k) % 3;
            const Vec3& n = refRot.cols[t];
            const Real c = Dot(n, refTr.pos);
            poly = Clip(poly, n, c + refColl.halfExtents[t]);
            poly = Clip(poly, -n, -c + refColl.halfExtents[t]);
        }

        // Only keeps the contacts related to the ref face
        const Real refOffset = Dot(refNormal, refTr.pos) + refColl.halfExtents[refAxis];
        for (std::size_t k = 0; k < poly.count; ++k) {
            const Real depth = refOffset - Dot(refNormal, poly.vertex[k]);
            if (depth >= Real(0.0))
                m.contacts[m.count++] = {poly.vertex[k] + refNormal * (Real(0.5) * depth), depth}; // a meta' tra le superfici
        }
    }

    // The farthest center of the edge parallel to axis[edgeAxis] along dir
    constexpr Vec3 SupportEdgeCenter(
        const Transform& b, 
        const Collider& bColl, 
        const Mat3& Rot, 
        std::size_t edgeAxis, 
        const Vec3& dir) {
        
        Vec3 p = b.pos;

        for (std::size_t k = 0; k < 3; ++k){
            if (k != edgeAxis){
                Real dot = Dot(Rot.cols[k], dir);
                Real offset = (dot > Real(0.0) ? bColl.halfExtents[k] : - bColl.halfExtents[k]);
                p+= Rot.cols[k] * offset;
            }
        }
        return p;
    }

    inline void EdgeContact(
        const Transform& aTr, 
        const Collider& aColl, 
        const Transform& bTr, 
        const Collider& bColl,
        const Mat3& aRot,
        const Mat3& bRot,
        const SatResult& r, 
        Manifold& m) {
        
        const Vec3 sec1 = SupportEdgeCenter(aTr, aColl, aRot, r.i, r.normal);
        const Vec3 sec2 = SupportEdgeCenter(bTr, bColl, bRot, r.j, -r.normal);
        
        const Vec3 &dir1 = aRot.cols[r.i];
        const Vec3 &dir2 = bRot.cols[r.j];

        // Punti piu' vicini tra due rette. denom != 0: gli assi paralleli sono gia' scartati dal SAT.
        const Vec3 q = sec1 - sec2;
        const Real bb = Dot(dir1, dir2);
        const Real c = Dot(dir1, q);
        const Real f = Dot(dir2, q);
        const Real s = (bb * f - c) / (Real(1.0) - bb * bb);
        const Real t = bb * s + f;
        Vec3 contactPoint{(sec1 + dir1 * s + sec2 + dir2 * t) * Real(0.5)};
        m.contacts[m.count++] = { contactPoint ,r.penetration };
    }

    inline bool Collide(
        const Transform &aTr,
        const Transform &bTr,
        const Collider &aColl,
        const Collider &bColl,
        Manifold &m)
    {
        SatResult satRes;
        
        Mat3 aMat3Rot = aTr.rot.ToMat3();
        Mat3 bMat3Rot = bTr.rot.ToMat3();
        
        if (!Sat(aTr, bTr, aColl, bColl, aMat3Rot, bMat3Rot, satRes))
        {
            return false;
        }

        m.normal = satRes.normal;

        switch (satRes.kind)
        {
        case AxisKind::FaceA:
            FaceContacts(aTr, bTr, aColl, bColl, aMat3Rot, bMat3Rot, satRes.i, satRes.normal, m);
            break;
        case AxisKind::FaceB:
            FaceContacts(bTr, aTr, bColl, aColl, bMat3Rot, aMat3Rot, satRes.i, -satRes.normal, m);
            break;
        case AxisKind::Edge:
            EdgeContact(aTr, aColl, bTr, bColl, aMat3Rot, bMat3Rot, satRes, m);
            break;
        }

        if (m.count == 0)
        {
            return false;
        }

        return true;
    }

}