#ifndef _TriList_H_
#define _TriList_H_

#include "Triangle.h"
#include <vector>

typedef vector<Triangle> TriNodeList;

class TriList {
    TriNodeList Tri;

  public:
    TriList() {};
    void AddTri(const Triangle &);
    const Triangle &operator[](unsigned int) const;
};

#endif // _TriList_H_
