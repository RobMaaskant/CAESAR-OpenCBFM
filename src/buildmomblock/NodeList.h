#ifndef _NodeList_H_
#define _NodeList_H_

#include <vector>
#include "EMvector.h"

typedef vector<PosVector> PosVecList;

class NodeList {
    PosVecList Nodes;

  public:
    NodeList() {};
    void AddNode(const PosVector &);
    const PosVector &operator[](unsigned int) const;
};

#endif // _NodeList_H_
