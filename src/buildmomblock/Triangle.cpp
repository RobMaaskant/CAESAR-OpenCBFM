#include "Triangle.h"

Triangle::Triangle(const unsigned int n1, const unsigned int n2, const unsigned int n3,
                   const Complex Zsurf, NodeList &List) {
    r[0] = &List[n1];
    r[1] = &List[n2];
    r[2] = &List[n3];
    Zs = Zsurf;
}

PosVector Triangle::Normal() const {
    PosVector NormalVec = (*r[1] - *r[0]) * (*r[2] - *r[0]); // (r2-r1)*(r3-r1)
    return (NormalVec / NormalVec.VectorNorm());
}

double Triangle::Area() const {
    PosVector NormalVec = (*r[1] - *r[0]) * (*r[2] - *r[0]); // (r2-r1)*(r3-r1)
    return (0.5 * NormalVec.VectorNorm());
}

PosVector Triangle::r1() const {
    return *r[0];
}

PosVector Triangle::r2() const {
    return *r[1];
}

PosVector Triangle::r3() const {
    return *r[2];
}

PosVector Triangle::rc() const {
    return (*r[0] + *r[1] + *r[2]) / 3;
}

Complex Triangle::Zibc(const PosVector &rm, const double lm, const PosVector &rn,
                       const double ln) const {
    if (Zs == 0.0)
        return Complex(0, 0);
    else {
        PosVector rcTri(rc());
        PosVector r1Tri(r1());
        PosVector r2Tri(r2());
        PosVector r3Tri(r3());
        double rcNorm(rcTri.VectorNorm());
        return (Zs * ln * lm / Area() *
                (0.375 * rcNorm * rcNorm -
                 ((r1Tri, r2Tri) + (r1Tri, r3Tri) + (r2Tri, r3Tri)) / 24.0 - 0.25 * (rn, rcTri) -
                 0.25 * (rm, rcTri) + 0.25 * (rn, rm)));
    }
}
