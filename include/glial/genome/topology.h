#ifndef TOPOLOGY_H
#define TOPOLOGY_H

#include <vector>
#include <glial/genome/synapse.h>

struct Topology { 
    int inputs, outputs;
    static constexpr int bias = 0;

    bool isInput(int id) const { return id >= 1 && id <= inputs; }
    bool isOutput(int id) const { return id > inputs && id <= inputs + outputs; }
    bool isHidden(int id) const { return id > inputs + outputs; }
    bool isBias(int id) const { return id == bias; }

    int firstHidden() const { return inputs + outputs + 1; }

    bool operator==(const Topology& other) const { return inputs == other.inputs && outputs == other.outputs; }
    bool operator!=(const Topology& other) const { return inputs != other.inputs || outputs != other.outputs; }
};

std::vector<int> topologicalOrder(const std::vector<Synapse>& synapses, const Topology &topology);

#endif