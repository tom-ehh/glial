#ifndef INNOVATION_TRACKER_H
#define INNOVATION_TRACKER_H

#include <unordered_map>
#include <utility>
#include <glial/utils.h>
#include <glial/genome/topology.h>

class InnovationTracker {
public:
    int innovationFor(std::pair<int, int> pair) {
        if (isNew(pair)) {
            innovationMap[pair] = nextInnovation();
        } 
        
        return innovationMap[pair];
    }

    int newNodeId(Topology topology) {
        return topology.firstHidden() + nextNode();
    }
    
    bool isNew(std::pair<int, int> pair) const { return !innovationMap.contains(pair); }

private:
    int innovationCounter = 0;
    int nodeCounter = 0;

    std::unordered_map<std::pair<int, int>, int, utils::PairHash> innovationMap;

    int nextInnovation() { return innovationCounter++; }
    int nextNode() { return nodeCounter++; }
};

#endif
