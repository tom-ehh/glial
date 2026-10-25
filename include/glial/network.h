#ifndef NETWORK_H
#define NETWORK_H

#include <glial/genome/synapse.h>
#include <glial/genome/topology.h>

#include <utility>
#include <vector>

struct CompiledNetwork {
    Topology topology{};
    int nodeCount = 0;
    std::vector<int> order;     // dense indices of nodes to compute, in topological order
    std::vector<int> edgeBegin; // order[k]'s edges are [edgeBegin[k], edgeBegin[k+1]); size order.size() + 1
    std::vector<int> src;       // dense index of each edge's source
    std::vector<double> weight;
};

CompiledNetwork compile(const std::vector<Synapse>& genotype, const Topology& topology);

class Network {
public:
    Network(const std::vector<Synapse>& genotype, const Topology& topology) : net_(compile(genotype, topology)) {}
    explicit Network(CompiledNetwork net) : net_(std::move(net)) {}

    std::vector<double> run(const std::vector<double>& input) const;

private:
    CompiledNetwork net_;
};

#endif
