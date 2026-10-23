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

Network::Network(const std::vector<Synapse>& genotype, const Topology& topology) : topology_(topology) {
    const auto orderedNodeIds = topologicalOrder(genotype, topology);

    const auto indexMap = denseIndex(orderedNodeIds, topology);
    const auto incoming = incomingEdges(genotype, indexMap);
    order_ = computeOrder(orderedNodeIds, indexMap, incoming, topology);

    // order_[k]'s incoming edges live in src_/weight_ at [edgeBegin_[k], edgeBegin_[k+1])
    for (const auto nodeIndex : order_) {
        edgeBegin_.push_back(static_cast<int>(src_.size()));

        for (const auto [start, weight] : incoming.at(nodeIndex)) {
            src_.push_back(start);
            weight_.push_back(weight);
        }
    }
    edgeBegin_.push_back(static_cast<int>(src_.size()));
    nodeCount_ = static_cast<int>(indexMap.size());
}

std::vector<double> Network::run(const std::vector<double>& inputs) const {
    std::vector<double> values(nodeCount_); // values is [bias, *inputs, *outputs, *hidden], because of how denseIndex works

    if (inputs.size() != static_cast<std::size_t>(topology_.inputs)) {
        throw std::invalid_argument("Network::run: expected " + std::to_string(topology_.inputs) +
                                    " inputs, got " + std::to_string(inputs.size()));
    }

    values[Topology::bias] = 1;
    std::ranges::copy(inputs, values.begin() + 1);

    for (std::size_t i = 0; i < order_.size(); ++i) {
        int outIndex = order_[i];
        double sum{};
        for (int j = edgeBegin_[i]; j < edgeBegin_[i+1]; ++j) {
            sum += weight_[j] * values[src_[j]];
        }
        values[outIndex] = 1.0 / (1.0 + std::exp(-sum));
    }

    const auto first = values.begin() + topology_.inputs + 1;   // first output slot
    return std::vector<double>(first, first + topology_.outputs);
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
