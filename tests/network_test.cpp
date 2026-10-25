#include <gtest/gtest.h>
#include <glial/network.h>

#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
    double sigmoid(double x) { return 1.0 / (1.0 + std::exp(-x)); }

    Synapse disabled(Synapse s) {
        s.disable();
        return s;
    }
}

// compile(): genome -> flat layout. Replaces the old Node translation tests.

// 4 -> 1, one hidden node (6): 1->5, 2->6, 6->5
TEST(CompileTests, Simple) {
    const std::vector<Synapse> genes{{1, 5, 0.5, 1}, {2, 6, 0.2, 2}, {6, 5, 0.1, 3}};
    const auto net = compile(genes, {4, 1});

    EXPECT_EQ(net.nodeCount, 7);
    EXPECT_EQ(net.order, (std::vector<int>{6, 5}));
    EXPECT_EQ(net.edgeBegin, (std::vector<int>{0, 1, 3}));
    EXPECT_EQ(net.src, (std::vector<int>{2, 1, 6}));
    EXPECT_EQ(net.weight, (std::vector<double>{0.2, 0.5, 0.1}));
}

class HarderCompileTests : public ::testing::Test {
protected:
    // 4 -> 1, hidden 6..9, includes a negative weight (4->8)
    std::vector<Synapse> genes{
        {1, 6, 0.5, 1}, {2, 6, 0.1, 2}, {6, 9, 0.4, 3}, {2, 9, 0.3, 4}, {3, 7, 1, 5},
        {4, 8, -2, 6},  {7, 5, -1, 7},  {8, 9, 3, 8},   {9, 5, 2, 9},
    };
    Topology topology{4, 1};
};

TEST_F(HarderCompileTests, Layout) {
    const auto net = compile(genes, topology);

    EXPECT_EQ(net.nodeCount, 10);
    EXPECT_EQ(net.order, (std::vector<int>{6, 7, 8, 9, 5}));
    EXPECT_EQ(net.edgeBegin, (std::vector<int>{0, 2, 3, 4, 7, 9}));
    EXPECT_EQ(net.src, (std::vector<int>{1, 2, 3, 4, 6, 2, 8, 7, 9}));
    EXPECT_EQ(net.weight, (std::vector<double>{0.5, 0.1, 1, -2, 0.4, 0.3, 3, -1, 2}));
}

// Disabling 4->8 leaves hidden 8 without inputs: it's not computed, but 8->9 still reads it (as 0)
TEST_F(HarderCompileTests, DisabledEdgeDropsDeadNode) {
    genes[5] = disabled(genes[5]);
    const auto net = compile(genes, topology);

    EXPECT_EQ(net.nodeCount, 10);
    EXPECT_EQ(net.order, (std::vector<int>{6, 7, 9, 5}));
    EXPECT_EQ(net.edgeBegin, (std::vector<int>{0, 2, 3, 6, 8}));
    EXPECT_EQ(net.src, (std::vector<int>{1, 2, 3, 6, 2, 8, 7, 9}));
}

// Sparse hidden IDs (from the global tracker) are packed right after the IO nodes
TEST(CompileTests, RemapsSparseHiddenIds) {
    const std::vector<Synapse> genes{{1, 57, 0.5, 1}, {57, 203, 1, 2}, {203, 2, 2, 3}};
    const auto net = compile(genes, {1, 1});

    EXPECT_EQ(net.nodeCount, 5);
    EXPECT_EQ(net.order, (std::vector<int>{3, 4, 2}));
    EXPECT_EQ(net.src, (std::vector<int>{1, 3, 4}));
}

TEST(CompileTests, EmptyGenome) {
    const auto net = compile({}, {2, 1});

    EXPECT_EQ(net.nodeCount, 4);
    EXPECT_TRUE(net.order.empty());
    EXPECT_EQ(net.edgeBegin, (std::vector<int>{0}));
}

// run(): hand-built layouts, independent of compile(). Values are [bias, inputs, outputs, hidden].

TEST(RunTests, SingleEdge) {
    const Network net(CompiledNetwork{
        .topology = {1, 1}, .nodeCount = 3, .order = {2}, .edgeBegin = {0, 1}, .src = {1}, .weight = {0.5}});

    EXPECT_DOUBLE_EQ(net.run({5.0})[0], sigmoid(2.5));
}

TEST(RunTests, BiasIsOne) {
    const Network net(CompiledNetwork{
        .topology = {1, 1}, .nodeCount = 3, .order = {2}, .edgeBegin = {0, 1}, .src = {0}, .weight = {-1.5}});

    EXPECT_DOUBLE_EQ(net.run({123.0})[0], sigmoid(-1.5));
}

TEST(RunTests, SumsIncomingEdges) {
    const Network net(CompiledNetwork{
        .topology = {2, 1}, .nodeCount = 4, .order = {3}, .edgeBegin = {0, 2}, .src = {1, 2}, .weight = {1.5, -1}});

    EXPECT_DOUBLE_EQ(net.run({1.0, 2.0})[0], sigmoid(1.5 * 1.0 - 1 * 2.0));
}

TEST(RunTests, HiddenFeedsOutput) {
    const Network net(CompiledNetwork{
        .topology = {1, 1}, .nodeCount = 4, .order = {3, 2}, .edgeBegin = {0, 1, 2}, .src = {1, 3}, .weight = {2, -1}});

    EXPECT_DOUBLE_EQ(net.run({0.7})[0], sigmoid(-sigmoid(2 * 0.7)));
}

TEST(RunTests, MultipleOutputsInOrder) {
    const Network net(CompiledNetwork{
        .topology = {1, 2}, .nodeCount = 4, .order = {2, 3}, .edgeBegin = {0, 1, 2}, .src = {1, 1}, .weight = {1.5, 5}});

    const auto out = net.run({1.0});
    ASSERT_EQ(out.size(), 2u);
    EXPECT_DOUBLE_EQ(out[0], sigmoid(1.5));
    EXPECT_DOUBLE_EQ(out[1], sigmoid(5));
}

TEST(RunTests, UncomputedNodeIsZero) {
    // Output 3 isn't in order, so it keeps its initial 0
    const Network net(CompiledNetwork{
        .topology = {1, 2}, .nodeCount = 4, .order = {2}, .edgeBegin = {0, 1}, .src = {1}, .weight = {1}});

    EXPECT_EQ(net.run({1.0})[1], 0.0);
}

TEST(RunTests, IsStatelessAcrossCalls) {
    const Network net(CompiledNetwork{
        .topology = {1, 1}, .nodeCount = 4, .order = {3, 2}, .edgeBegin = {0, 1, 2}, .src = {1, 3}, .weight = {2, -1}});

    const auto first = net.run({0.3});
    net.run({-4.0});
    EXPECT_EQ(net.run({0.3}), first);
}

TEST(RunTests, WrongInputSizeThrows) {
    const Network net(CompiledNetwork{
        .topology = {1, 1}, .nodeCount = 3, .order = {2}, .edgeBegin = {0, 1}, .src = {1}, .weight = {0.5}});

    EXPECT_THROW(net.run({1.0, 2.0}), std::invalid_argument);
    EXPECT_THROW(net.run({}), std::invalid_argument);
}

// End to end: the old OutputTests setups, through Network(synapses, topology)

struct OutputCase {
    std::string name;
    Topology topology;
    std::vector<Synapse> synapses;
    std::vector<std::vector<double>> inputs; // several queries on one network
    std::vector<std::vector<double>> expected;
};

class OutputTests : public ::testing::TestWithParam<OutputCase> {};

TEST_P(OutputTests, MatchesExpected) {
    const auto& c = GetParam();
    const Network net(c.synapses, c.topology);

    for (std::size_t q = 0; q < c.inputs.size(); ++q) {
        const auto out = net.run(c.inputs[q]);
        ASSERT_EQ(out.size(), c.expected[q].size());
        for (std::size_t i = 0; i < out.size(); ++i) {
            EXPECT_NEAR(out[i], c.expected[q][i], 0.01) << "query " << q << ", output " << i;
        }
    }
}

namespace {
    const std::vector<Synapse> finalBoss{
        {1, 8, -0.2, 1}, {1, 6, 1.4, 2},  {1, 7, 1, 3},     {2, 6, -1, 4},  {2, 9, -0.1, 5},
        {4, 10, -3, 6},  {6, 8, -1, 7},   {6, 5, 0.2, 8},   {6, 9, 0.4, 9}, {7, 9, -0.2, 10},
        {7, 10, 1, 11},  {8, 5, 100, 12}, {9, 5, -1, 13},   {10, 5, 1, 14},
    };
}

INSTANTIATE_TEST_SUITE_P(
    EndToEnd, OutputTests,
    ::testing::Values(
        OutputCase{"Empty", {2, 1}, {}, {{1, 2}}, {{0}}},
        OutputCase{"Simple", {1, 1}, {{1, 2, 0.5, 1}}, {{5}}, {{0.92}}},
        OutputCase{"MultiInput", {2, 1}, {{1, 3, 1.5, 1}, {2, 3, -1, 2}}, {{1, 1}}, {{0.62}}},
        OutputCase{"MultiOutput", {1, 2}, {{1, 2, 1.5, 1}, {1, 3, 5, 2}}, {{1}}, {{0.81, 0.99}}},
        OutputCase{"Medium",
                   {2, 1},
                   {{1, 3, -1, 1}, {1, 4, -1, 2}, {2, 4, 2, 3}, {2, 3, -1.4, 4}, {4, 3, 2, 5}},
                   {{0.5, 1}},
                   {{0.43}}},
        OutputCase{"Disabled",
                   {3, 1},
                   {{1, 4, 0.5, 1}, {5, 4, -1, 5}, disabled({2, 4, 0.1, 2}), {1, 5, 1, 8}, {3, 4, 0.3, 3},
                    {2, 5, 0.4, 4}},
                   {{-1, 5, 10}},
                   {{0.85}}},
        OutputCase{"FinalBoss", {4, 1}, finalBoss, {{5, 2, 100, 1}, {100, -1, 1, 3}}, {{0.99}, {0.40}}}),
    [](const auto& info) { return info.param.name; });
