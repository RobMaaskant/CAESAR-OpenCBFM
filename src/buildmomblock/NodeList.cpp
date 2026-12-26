#include "NodeList.h"

void NodeList::AddNode(const PosVector &Vec) {
    Nodes.push_back(Vec);
}

const PosVector &NodeList::operator[](unsigned int n) const {
    return Nodes[n];
}
