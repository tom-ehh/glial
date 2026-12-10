#include <gtest/gtest.h>
#include <glial/population.h>
#include <glial/utils.h>

#include <cstddef>
#include <ranges>
#include <vector>

namespace {
    std::size_t countAgents(Population& pop) {
        return static_cast<std::size_t>(std::ranges::distance(pop.agents()));
    }

    // One round of "play": score every agent by its single output
    void scoreByOutput(Population& pop) {
        for (Agent& agent : pop.agents()) {
            agent.setFitness(agent.act({0.1, 0.2, 0.3})[0]);
        }
    }
}

TEST(PopulationTests, StartsWithRequestedSize) {
    Population pop(3, 1, 50);
    EXPECT_EQ(countAgents(pop), 50u);
}

TEST(PopulationTests, KeepsSizeAcrossGenerations) {
    utils::seed(1);
    Population pop(3, 1, 50);
    for (int gen = 0; gen < 20; ++gen) {
        scoreByOutput(pop);
        pop.nextGeneration();
        ASSERT_EQ(countAgents(pop), 50u) << "after generation " << gen;
    }
}

TEST(PopulationTests, KeepsSizeWhenEveryFitnessIsZero) {
    utils::seed(2);
    Population pop(3, 1, 30);
    for (int gen = 0; gen < 10; ++gen) {
        for (Agent& agent : pop.agents()) agent.setFitness(0.0);
        pop.nextGeneration();
        ASSERT_EQ(countAgents(pop), 30u) << "after generation " << gen;
    }
}

// Elites + mutate-only would exceed the population without the cap in nextGeneration
TEST(PopulationTests, KeepsSizeWhenElitesAndMutateOnlyOverflow) {
    utils::seed(3);
    EvolutionConfig cfg;
    cfg.reproduction.minSpeciesSizeForElite = 1;
    cfg.reproduction.mutateOnlyFraction = 0.9;

    Population pop(3, 1, 20, cfg);
    for (int gen = 0; gen < 30; ++gen) {
        scoreByOutput(pop);
        pop.nextGeneration();
        ASSERT_EQ(countAgents(pop), 20u) << "after generation " << gen;
    }
}

TEST(PopulationTests, NewGenerationStartsWithZeroFitness) {
    utils::seed(4);
    Population pop(3, 1, 20);
    scoreByOutput(pop);
    pop.nextGeneration();
    for (Agent& agent : pop.agents()) EXPECT_EQ(agent.fitness(), 0.0);
}
