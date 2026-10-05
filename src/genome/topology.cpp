#include <glial/genome/topology.h>

#include <vector>
#include <unordered_map>
#include <queue>
#include <functional>
#include <stdexcept>


namespace {
    // Min-heap: always pops the smallest node id, so the order is deterministic
    using NodeQueue = std::priority_queue<int, std::vector<int>, std::greater<int>>;

    struct Graph {
        std::unordered_map<int, std::vector<int>> adjacency;
        std::unordered_map<int, int> inDegree;   // every node id appears here, even with 0
    };
    Graph buildGraph(const std::vector<Synapse>&, const Topology&);

    NodeQueue buildQueue(const std::unordered_map<int, int>&);
}

/*
Function to order Synapses into topological order for mutations & building Network

It's  Kahn's algorithm (pseudocode below) modified to fit in with this lib's
representation format.

L ← Empty list that will contain the sorted elements
S ← Set of all nodes with no incoming edge

while S is not empty do
    remove a node n from S
    add n to L
    for each node m with an edge e from n to m do
        remove edge e from the graph
        if m has no other incoming edges then
            insert m into S

if graph has edges then
    return error   (graph has at least one cycle)
else
    return L   (a topologically sorted order)

*/
std::vector<int> topologicalOrder(const std::vector<Synapse>& synapses, const Topology& topology) {
    auto [adjacency, inDegree] = buildGraph(synapses, topology);

    std::vector<int> orderedNodeIds;
    NodeQueue S = buildQueue(inDegree);

    while (!S.empty()) {
        const int n = S.top();
        S.pop();
        orderedNodeIds.push_back(n);

        // "Removing" edge n -> m is just decrementing m's in-degree
        for (const int m : adjacency[n]) {
            if (--inDegree[m] == 0) S.push(m);
        }
    }

    // Nodes stuck with in-degree > 0 are part of (or behind) a cycle
    if (orderedNodeIds.size() != inDegree.size()) {
        throw std::logic_error("topologicalOrder: synapses contain a cycle");
    }

    return orderedNodeIds;
}

namespace {
    Graph buildGraph(const std::vector<Synapse>& synapses, const Topology& topology) {
        std::unordered_map<int, std::vector<int>> adjacency;
        std::unordered_map<int, int> inDegree;

        // Bias, inputs and outputs exist even when no synapse touches them
        for (int id = Topology::bias; id < topology.firstHidden(); id++) {
            inDegree[id] = 0;
        }

        for (const auto& s : synapses) {
            adjacency[s.start].push_back(s.end);
            ++inDegree[s.end];
            inDegree.try_emplace(s.start, 0);
        }

        return Graph{ std::move(adjacency), std::move(inDegree) };
    }

    NodeQueue buildQueue(const std::unordered_map<int, int>& inDegree) {
        NodeQueue out;

        for (const auto& [n, d] : inDegree) {
            if (d != 0) continue;

            out.push(n);
        }

        return out;
    }
}
