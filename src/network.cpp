#include <glial/network.h>
#include <glial/genome/topology.h>

#include <unordered_map>
#include <utility>
#include <vector>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace {
    using IndexMap = std::unordered_map<int, int>;                                 // node ID -> dense index
    using IncomingMap = std::unordered_map<int, std::vector<std::pair<int, double>>>; // dense end -> (dense start, weight)

    IndexMap denseIndex(const std::vector<int>& orderedNodeIds, const Topology& topology);
    IncomingMap incomingEdges(const std::vector<Synapse>& genotype, const IndexMap& indexMap);
    std::vector<int> computeOrder(const std::vector<int>& orderedNodeIds, const IndexMap& indexMap,
                                  const IncomingMap& incoming, const Topology& topology);
}

CompiledNetwork compile(const std::vector<Synapse>& genotype, const Topology& topology) {
    const auto orderedNodeIds = topologicalOrder(genotype, topology);

    const auto indexMap = denseIndex(orderedNodeIds, topology);
    const auto incoming = incomingEdges(genotype, indexMap);

    CompiledNetwork net;
    net.topology = topology;
    net.nodeCount = static_cast<int>(indexMap.size());
    net.order = computeOrder(orderedNodeIds, indexMap, incoming, topology);

    for (const auto nodeIndex : net.order) {
        net.edgeBegin.push_back(static_cast<int>(net.src.size()));

        for (const auto [start, weight] : incoming.at(nodeIndex)) {
            net.src.push_back(start);
            net.weight.push_back(weight);
        }
    }
    net.edgeBegin.push_back(static_cast<int>(net.src.size()));

    return net;
}

std::vector<double> Network::run(const std::vector<double>& inputs) const {
    std::vector<double> values(net_.nodeCount);

    if (inputs.size() != static_cast<std::size_t>(net_.topology.inputs)) {
        throw std::invalid_argument("Network::run: expected " + std::to_string(net_.topology.inputs) +
                                    " inputs, got " + std::to_string(inputs.size()));
    }

    values[Topology::bias] = 1;
    std::ranges::copy(inputs, values.begin() + 1);

    for (std::size_t i = 0; i < net_.order.size(); ++i) {
        int outIndex = net_.order[i];
        double sum{};
        for (int j = net_.edgeBegin[i]; j < net_.edgeBegin[i+1]; ++j) {
            sum += net_.weight[j] * values[net_.src[j]];
        }
        values[outIndex] = 1.0 / (1.0 + std::exp(-sum));
    }

    const auto first = values.begin() + net_.topology.inputs + 1;
    return std::vector<double>(first, first + net_.topology.outputs);
}

namespace {
    // Bias and IO keep their IDs as indices; hidden nodes are packed right after them
    IndexMap denseIndex(const std::vector<int>& orderedNodeIds, const Topology& topology) {
        IndexMap indexMap;
        int nextHidden = topology.firstHidden();

        for (const auto nodeId : orderedNodeIds) {
            indexMap[nodeId] = topology.isHidden(nodeId) ? nextHidden++ : nodeId;
        }

        return indexMap;
    }

    IncomingMap incomingEdges(const std::vector<Synapse>& genotype, const IndexMap& indexMap) {
        IncomingMap incoming;

        for (const auto& synapse : genotype) {
            if (!synapse.isEnabled) continue;

            incoming[indexMap.at(synapse.end)].emplace_back(indexMap.at(synapse.start), synapse.weight);
        }

        return incoming;
    }

    // Nodes to compute in run(), in topological order; bias and inputs are set directly.
    // Nodes without enabled incoming edges are skipped.
    std::vector<int> computeOrder(const std::vector<int>& orderedNodeIds, const IndexMap& indexMap,
                                  const IncomingMap& incoming, const Topology& topology) {
        std::vector<int> order;

        for (const auto nodeId : orderedNodeIds) {
            if (topology.isInput(nodeId) || topology.isBias(nodeId)) continue;

            const int nodeIndex = indexMap.at(nodeId);
            if (!incoming.contains(nodeIndex)) continue;

            order.push_back(nodeIndex);
        }

        return order;
    }
}
