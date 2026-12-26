#include "TriList.h"

void TriList::AddTri(const Triangle &T) {
    Tri.push_back(T);
}

const Triangle &TriList::operator[](unsigned int n) const {
    return Tri[n];
}
