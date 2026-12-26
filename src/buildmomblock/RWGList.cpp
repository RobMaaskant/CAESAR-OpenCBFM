#include "RWGList.h"

void RWGList::AddRWG(const RWG &RWG1) {
    RWGs.push_back(RWG1);
}

const RWG &RWGList::operator[](unsigned int n) const {
    return RWGs[n];
}
