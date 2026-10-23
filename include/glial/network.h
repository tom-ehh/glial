#ifndef NETWORK_H
#define NETWORK_H

#include <glial/genome/synapse.h>
#include <glial/genome/topology.h>

#include <vector>

class Network {
public:
    Network(const std::vector<Synapse>& genotype, const Topology& topology);
    std::vector<double> run(const std::vector<double>& input) const;

private:
    std::vector<int> order_;     // dense indices of nodes to compute, in topological order
    std::vector<int> edgeBegin_; // size order_.size() + 1
    std::vector<int> src_;
    std::vector<double> weight_;
    Topology topology_;
    int nodeCount_;
};

#endif
