#ifndef _RWGList_H_
#define _RWGList_H_

#include "RWG.h"
#include <vector>

typedef vector<RWG> RWGIndexList;

class RWGList {
    RWGIndexList RWGs;

  public:
    RWGList() {};
    void AddRWG(const RWG &);
    const RWG &operator[](unsigned int) const;
};

#endif // _RWGList_H_
