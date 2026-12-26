#ifndef _Triangle_H_
#define _Triangle_H_

#include "EMvector.h"
#include "NodeList.h"
#include "Complex.h"

class Triangle {
    const PosVector *r[3];
    Complex Zs;

  public:
    Triangle(const unsigned int, const unsigned int, const unsigned int, const Complex, NodeList &);
    PosVector Normal() const;
    double Area() const;
    PosVector r1() const;
    PosVector r2() const;
    PosVector r3() const;
    PosVector rc() const;
    Complex Zibc(const PosVector &, const double, const PosVector &, const double) const;
};

#endif // _Triangle_H_
