#include <gtest/gtest.h>
#include <glial/genome.h>
#include <glial/utils.h>

#include <algorithm>
#include <cmath>
#include <set>
#include <utility>
#include <vector>

namespace {
    // Parents shared by the crossover and compare tests: same topology, matching/disjoint/excess genes
    Genome firstParent() {
        Genome genome(3, 1);
        std::vector<Synapse> genes{{1, 4, 0.5, 1}, {5, 4, -1, 5}, {2, 4, 0.1, 2},
                                   {1, 5, 1, 8},   {3, 4, 0.3, 3}, {2, 5, 0.4, 4}};
        genes[2].disable();
        for (auto& s : genes) genome.addConnection(s);
        return genome;
    }

    Genome secondParent() {
        Genome genome(3, 1);
        std::vector<Synapse> genes{{1, 4, -0.5, 1}, {2, 4, -0.1, 2}, {3, 4, -0.3, 3}, {2, 5, -0.4, 4}, {5, 4, -2, 5},
                                   {5, 6, 1.7, 6},  {6, 4, -1.3, 7}, {3, 5, -0.2, 9}, {1, 6, -1.3, 10}};
        genes[1].disable();
        for (auto& s : genes) genome.addConnection(s);
        return genome;
    }

    bool sameGene(const Synapse& a, const Synapse& b) {
        return a.start == b.start && a.end == b.end && a.weight == b.weight && a.innovation == b.innovation &&
               a.isEnabled == b.isEnabled;
    }

    bool sameGenes(const std::vector<Synapse>& a, const std::vector<Synapse>& b) {
        return std::equal(a.begin(), a.end(), b.begin(), b.end(), sameGene);
    }

    const MutationConfig noMutation{
        .probAddNode = 0,
        .probAddConnection = 0,
        .probMutateWeight = 0,
        .probEnableConnection = 0,
        .probDisableConnection = 0,
    };

    // Exactly one kind of mutation fires on every call
    MutationConfig only(double MutationConfig::*prob) {
        MutationConfig cfg = noMutation;
        cfg.*prob = 1;
        return cfg;
    }
}

// Crossover

class CrossoverTests : public ::testing::Test {
protected:
    void SetUp() override { utils::seed(1234); }

    Genome first = firstParent();
    Genome second = secondParent();
    InnovationTracker tracker;
    CrossoverConfig crossover;
};

TEST_F(CrossoverTests, SortsGenesByInnovation) {
    EXPECT_EQ(first.getConnectionGenes()[5].innovation, 8);
}

TEST_F(CrossoverTests, ChildTakesFitterParentsLength) {
    EXPECT_EQ(Genome(first, second, tracker, crossover, noMutation).getConnections().size(), 6u);
    EXPECT_EQ(Genome(second, first, tracker, crossover, noMutation).getConnections().size(), 9u);
}

TEST_F(CrossoverTests, MatchingGenesComeFromEitherParent) {
    for (unsigned s = 0; s < 50; ++s) {
        utils::seed(s);
        const auto child = Genome(first, second, tracker, crossover, noMutation).getConnections();

        for (std::size_t i = 0; i < 5; ++i) { // innovations 1..5 match
            const double w = child[i].weight;
            EXPECT_TRUE(w == first.getConnectionGenes()[i].weight || w == second.getConnectionGenes()[i].weight)
                << "gene " << i << ", seed " << s;
        }
    }
}

TEST_F(CrossoverTests, DisjointAndExcessFromFitterParentOnly) {
    const auto child = Genome(first, second, tracker, crossover, noMutation).getConnections();
    EXPECT_EQ(child[5].innovation, 8);

    const auto swapped = Genome(second, first, tracker, crossover, noMutation).getConnections();
    std::vector<int> innovations;
    for (const auto& s : swapped) innovations.push_back(s.innovation);
    EXPECT_EQ(innovations, (std::vector<int>{1, 2, 3, 4, 5, 6, 7, 9, 10}));
}

TEST_F(CrossoverTests, DisabledInBothParentsStaysDisabled) {
    for (unsigned s = 0; s < 20; ++s) {
        utils::seed(s);
        EXPECT_FALSE(Genome(first, second, tracker, crossover, noMutation).getConnections()[1].isEnabled);
    }
}

TEST_F(CrossoverTests, SameSeedSameChild) {
    utils::seed(7);
    const auto a = Genome(first, second, tracker, crossover, MutationConfig{}).getConnections();
    utils::seed(7);
    const auto b = Genome(first, second, tracker, crossover, MutationConfig{}).getConnections();

    EXPECT_TRUE(sameGenes(a, b));
}

// Compatibility distance

class CompareTests : public ::testing::Test {
protected:
    Genome first = firstParent();
    Genome second = secondParent();
    SpeciationConfig speciation;
};

TEST_F(CompareTests, KnownDistance) {
    // 3 disjoint + 2 excess (N = 1, under minGenesToNormalize) + 0.4 * mean weight diff (3.6 / 5)
    EXPECT_EQ(std::round(first.compareSimilarity(second, speciation) * 1000), 5288);
}

TEST_F(CompareTests, Symmetric) {
    EXPECT_EQ(first.compareSimilarity(second, speciation), second.compareSimilarity(first, speciation));
}

TEST_F(CompareTests, ZeroToItself) {
    EXPECT_EQ(first.compareSimilarity(first, speciation), 0);
}

TEST_F(CompareTests, EmptyGenomesAreIdentical) {
    Genome a(5, 1), b(5, 1);
    EXPECT_EQ(a.compareSimilarity(b, speciation), 0);
}

// Mutations: one kind at a time, checked by invariants over many seeds

class MutationTests : public ::testing::Test {
protected:
    // The old "harder" genome: 4 -> 1, hidden 6..9.
    // Hidden IDs are hand-written, so mark them as issued or newNodeId() would hand out 6 again.
    Genome makeGenome(InnovationTracker& tracker) {
        for (int id = 6; id <= 9; ++id) tracker.newNodeId(Topology{4, 1});
        return makeGenome();
    }

    Genome makeGenome() {
        Genome genome(4, 1);
        std::vector<Synapse> genes{
            {1, 6, 0.5, 1}, {2, 6, 0.1, 2}, {6, 9, 0.4, 3}, {2, 9, 0.3, 4}, {3, 7, 1, 5},
            {4, 8, -2, 6},  {7, 5, -1, 7},  {8, 9, 3, 8},   {9, 5, 2, 9},
        };
        for (auto& s : genes) genome.addConnection(s);
        return genome;
    }

    static constexpr unsigned seeds = 100;
};

TEST_F(MutationTests, AddNodeSplitsAnEnabledConnection) {
    for (unsigned s = 0; s < seeds; ++s) {
        utils::seed(s);
        InnovationTracker tracker;
        auto genome = makeGenome(tracker);
        const auto before = genome.getConnections();

        genome.runMutate(tracker, only(&MutationConfig::probAddNode));
        const auto& after = genome.getConnections();
        ASSERT_EQ(after.size(), before.size() + 2) << "seed " << s;

        // Exactly one old gene got disabled, and it was enabled and not from the bias
        int split = -1;
        for (std::size_t i = 0; i < before.size(); ++i) {
            if (before[i].isEnabled && !after[i].isEnabled) {
                EXPECT_EQ(split, -1) << "more than one gene disabled, seed " << s;
                split = static_cast<int>(i);
            }
        }
        ASSERT_NE(split, -1) << "seed " << s;
        EXPECT_NE(before[split].start, Topology::bias);

        // start -> new (weight 1), new -> end (old weight)
        const auto& in = after[before.size()];
        const auto& out = after[before.size() + 1];
        EXPECT_EQ(in.start, before[split].start);
        EXPECT_EQ(in.weight, 1);
        EXPECT_EQ(out.end, before[split].end);
        EXPECT_EQ(out.weight, before[split].weight);
        EXPECT_EQ(in.end, out.start);
        EXPECT_TRUE(genome.topology().isHidden(in.end));

        EXPECT_NO_THROW(topologicalOrder(after, genome.topology()));
    }
}

TEST_F(MutationTests, AddNodeIgnoresBiasConnections) {
    InnovationTracker tracker;
    Genome genome(1, 1);
    Synapse fromBias(Topology::bias, 2, 0.5, 1);
    genome.addConnection(fromBias);

    genome.runMutate(tracker, only(&MutationConfig::probAddNode));

    ASSERT_EQ(genome.getConnections().size(), 1u);
    EXPECT_TRUE(genome.getConnections()[0].isEnabled);
}

TEST_F(MutationTests, AddConnectionKeepsGenomeValid) {
    for (unsigned s = 0; s < seeds; ++s) {
        utils::seed(s);
        InnovationTracker tracker;
        Genome genome(3, 2);
        const auto topology = genome.topology();

        for (int round = 0; round < 30; ++round) {
            genome.runMutate(tracker, only(&MutationConfig::probAddConnection));
        }

        std::set<std::pair<int, int>> pairs;
        for (const auto& g : genome.getConnections()) {
            EXPECT_TRUE(pairs.insert({g.start, g.end}).second) << "duplicate connection, seed " << s;
            EXPECT_FALSE(topology.isOutput(g.start)) << "seed " << s;
            EXPECT_FALSE(topology.isInput(g.end) || topology.isBias(g.end)) << "seed " << s;
        }
        EXPECT_FALSE(genome.getConnections().empty()) << "seed " << s;
        EXPECT_NO_THROW(topologicalOrder(genome.getConnections(), topology));
    }
}

TEST_F(MutationTests, MutateWeightChangesOneWeightOnly) {
    for (unsigned s = 0; s < seeds; ++s) {
        utils::seed(s);
        InnovationTracker tracker;
        auto genome = makeGenome();
        const auto before = genome.getConnections();

        genome.runMutate(tracker, only(&MutationConfig::probMutateWeight));
        const auto& after = genome.getConnections();
        ASSERT_EQ(after.size(), before.size());

        int changed = 0;
        for (std::size_t i = 0; i < before.size(); ++i) {
            EXPECT_EQ(after[i].start, before[i].start);
            EXPECT_EQ(after[i].end, before[i].end);
            EXPECT_EQ(after[i].isEnabled, before[i].isEnabled);
            changed += after[i].weight != before[i].weight;
        }
        EXPECT_LE(changed, 1) << "seed " << s;
    }
}

TEST_F(MutationTests, RandomWeightStaysInRange) {
    auto cfg = only(&MutationConfig::probMutateWeight);
    cfg.probPerturbOverRandom = 0; // always assign a fresh weight

    for (unsigned s = 0; s < seeds; ++s) {
        utils::seed(s);
        InnovationTracker tracker;
        auto genome = makeGenome();
        const auto before = genome.getConnections();
        genome.runMutate(tracker, cfg);

        const auto& after = genome.getConnections();
        for (std::size_t i = 0; i < before.size(); ++i) {
            if (after[i].weight == before[i].weight) continue;
            EXPECT_GE(after[i].weight, cfg.weightMin) << "seed " << s;
            EXPECT_LT(after[i].weight, cfg.weightMax) << "seed " << s;
        }
    }
}

TEST_F(MutationTests, DisableThenEnableFlipOneGene) {
    for (unsigned s = 0; s < seeds; ++s) {
        utils::seed(s);
        InnovationTracker tracker;
        auto genome = makeGenome();

        genome.runMutate(tracker, only(&MutationConfig::probDisableConnection));
        int disabledCount = 0;
        for (const auto& g : genome.getConnections()) disabledCount += !g.isEnabled;
        EXPECT_EQ(disabledCount, 1) << "seed " << s;

        genome.runMutate(tracker, only(&MutationConfig::probEnableConnection));
        for (const auto& g : genome.getConnections()) EXPECT_TRUE(g.isEnabled) << "seed " << s;
    }
}

TEST_F(MutationTests, SameSeedSameMutations) {
    auto evolve = [this](unsigned s) {
        utils::seed(s);
        InnovationTracker tracker;
        auto genome = makeGenome(tracker);
        for (int round = 0; round < 50; ++round) genome.runMutate(tracker, MutationConfig{});
        return genome.getConnections();
    };

    EXPECT_TRUE(sameGenes(evolve(42), evolve(42)));
}
