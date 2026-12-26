#include "EMfunc.h"
#include "OpenMoM.h"

extern bool reciprocalQuadrature;

RWG::RWG(const unsigned int n1, const unsigned int n2, const unsigned int n3, const unsigned int n4,
         const unsigned int Tp, const unsigned int Tm, NodeList &List, TriList &TList) {
    TPlus = Tp;
    TMinus = Tm;
    Tri[0] = &TList[Tp];
    Tri[1] = &TList[Tm];
    r[0] = &List[n1];
    r[1] = &List[n2];
    r[2] = &List[n3];
    r[3] = &List[n4];
}

PosVector RWG::rCommonEdge() const {
    return (*r[1] + *r[3]) / 2;
}

double RWG::LengthCommonEdge() const {
    return (*r[3] - *r[1]).VectorNorm();
}

unsigned RWG::Tplus() const {
    return TPlus;
}

Triangle RWG::TriPlus() const {
    return *Tri[0];
}

unsigned RWG::Tminus() const {
    return TMinus;
}

Triangle RWG::TriMinus() const {
    return *Tri[1];
}

PosVector RWG::RhoPlus() const {
    return ((*Tri[0]).rc() - *r[0]);
}

PosVector RWG::RhoMinus() const {
    return (*r[2] - (*Tri[1]).rc());
}

PosVector RWG::operator[](unsigned int n) const {
    return *r[n];
}

// Preserve the mesh ordering and the free vertex of each signed RWG support.
static Support support(const Triangle &triangle, const PosVector &freeVertex) {
    Support s = {};
    const PosVector points[] = {triangle.r1(), triangle.r2(), triangle.r3()};
    const PosVector centre = triangle.rc();
    for (int d = 0; d < 3; ++d) {
        s.centre[d] = centre[d];
        s.freeVertex[d] = freeVertex[d];
    }
    for (int i = 0; i < 3; ++i) {
        const double radius = (points[i] - centre).VectorNorm();
        if (radius > s.radius)
            s.radius = radius;
        for (int d = 0; d < 3; ++d)
            s.vertex[i][d] = points[i][d];
    }
    return s;
}

Matrix<Complex> operator*(const RWG &ObservationRWG, const RWG &SourceRWG) {
    double lm(ObservationRWG.LengthCommonEdge());
    double ln(SourceRWG.LengthCommonEdge());
    Triangle SourceTriPlus(SourceRWG.TriPlus());
    Triangle ObservationTriPlus(ObservationRWG.TriPlus());
    Triangle SourceTriMinus(SourceRWG.TriMinus());
    Triangle ObservationTriMinus(ObservationRWG.TriMinus());

    const Support test[] = {support(ObservationTriPlus, ObservationRWG[0]),
                            support(ObservationTriMinus, ObservationRWG[2])};
    const Support source[] = {support(SourceTriPlus, SourceRWG[0]),
                              support(SourceTriMinus, SourceRWG[2])};
    const Reaction z = openMomEFIE(test, source, lm, ln, k, Omega * Mu / k, InfGND, reciprocalQuadrature);
    Complex Zmn(z.re, z.im);

    // Surface impedance is local to the physical triangles and follows the EFIE reaction.
    Complex ZIBC(0, 0);
    if (ObservationRWG.Tplus() ==
        SourceRWG.Tplus()) //T+ of observation RWG overlaps with T+ of source RWG?
        ZIBC = +ObservationTriPlus.Zibc(ObservationRWG[0], lm, SourceRWG[0], ln);
    else if (ObservationRWG.Tplus() ==
             SourceRWG.Tminus()) //T+ of observation RWG overlaps with T- of source RWG?
        ZIBC = -ObservationTriPlus.Zibc(ObservationRWG[0], lm, SourceRWG[2], ln);
    if (ObservationRWG.Tminus() ==
        SourceRWG.Tminus()) //T- of observation RWG overlaps with T- of source RWG?
        ZIBC += ObservationTriMinus.Zibc(ObservationRWG[2], lm, SourceRWG[2], ln);
    else if (ObservationRWG.Tminus() ==
             SourceRWG.Tplus()) //T- of observation RWG overlaps with T+ of source RWG?
        ZIBC -= ObservationTriMinus.Zibc(ObservationRWG[2], lm, SourceRWG[0], ln);
    Matrix<Complex> Z(1, 2);
    Z(0, 0) = Zmn;
    Z(0, 1) = ZIBC;
    return Z;
}
