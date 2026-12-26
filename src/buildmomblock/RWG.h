#ifndef _RWG_H_
#define _RWG_H_

#include "EMvector.h"
#include "Triangle.h"
#include "NodeList.h"
#include "TriList.h"
#include "RWG.h"
#include "Complex.h"
#include "Matrix.h"

extern const Complex j;

class RWG {
    unsigned int TPlus;
    unsigned int TMinus;
    const PosVector *r[4];
    const Triangle *Tri[2];

  public:
    RWG(const unsigned int, const unsigned int, const unsigned int, const unsigned int,
        const unsigned int, const unsigned int, NodeList &, TriList &);
    PosVector rCommonEdge() const;
    double LengthCommonEdge() const;
    unsigned int Tplus() const;
    Triangle TriPlus() const;
    unsigned int Tminus() const;
    Triangle TriMinus() const;
    PosVector RhoPlus() const;
    PosVector RhoMinus() const;
    PosVector operator[](unsigned int) const;
    friend Matrix<Complex> operator*(const RWG &, const RWG &);
};

#endif // _RWG_H_
