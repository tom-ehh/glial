#include <gtest/gtest.h>
#include <glial/genome/topology.h>

#include <stdexcept>
#include <vector>

TEST(TopologyTests, Simple) {
    Synapse disabledEdge(2, 4, 0.1, 2);
    disabledEdge.disable();
    const std::vector<Synapse> genes{
        {1, 4, 0.5, 1}, {5, 4, -1, 5}, disabledEdge, {1, 5, 1, 8}, {3, 4, 0.3, 3}, {2, 5, 0.4, 4},
    };

    EXPECT_EQ(topologicalOrder(genes, {3, 1}), (std::vector<int>{0, 1, 2, 3, 5, 4}));
}

TEST(TopologyTests, Hard) {
    const std::vector<Synapse> genes{
        {1, 8, -0.2, 1}, {1, 6, 1.4, 2},  {1, 7, 1, 3},   {2, 6, -1, 4},  {2, 9, -0.1, 5},
        {4, 10, -3, 6},  {6, 8, -1, 7},   {6, 5, 0.2, 8}, {6, 9, 0.4, 9}, {7, 9, -0.2, 10},
        {7, 10, 1, 11},  {8, 5, 100, 12}, {9, 5, -1, 13}, {10, 5, 1, 14},
    };

    EXPECT_EQ(topologicalOrder(genes, {4, 1}), (std::vector<int>{0, 1, 2, 3, 4, 6, 7, 8, 9, 10, 5}));
}

TEST(TopologyTests, IncludesUnconnectedIoNodes) {
    EXPECT_EQ(topologicalOrder({}, {2, 1}), (std::vector<int>{0, 1, 2, 3}));
}

TEST(TopologyTests, ThrowsOnCycle) {
    const std::vector<Synapse> genes{{1, 3, 1, 1}, {3, 4, 1, 2}, {4, 3, 1, 3}};

    EXPECT_THROW(topologicalOrder(genes, {1, 1}), std::logic_error);
}
