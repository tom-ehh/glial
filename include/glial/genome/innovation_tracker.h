#ifndef INNOVATION_TRACKER_H
#define INNOVATION_TRACKER_H

#include <unordered_map>
#include <utility>
#include <glial/utils.h>

class InnovationTracker {
public:
    int innovationFor(std::pair<int, int> pair) {
        if (isNew(pair)) {
            innovationMap[pair] = next();
        } 
        
        return innovationMap[pair];
    }
    
    bool isNew(std::pair<int, int> pair) const { return !innovationMap.contains(pair); }

private:
    int innovationCounter = 0;

    std::unordered_map<std::pair<int, int>, int, utils::PairHash> innovationMap;

    int next() { return innovationCounter++; }
};

#endif
