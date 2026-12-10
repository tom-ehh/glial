#ifndef EVOLUTION_CONFIG_H
#define EVOLUTION_CONFIG_H

struct MutationConfig {
    double probAddNode = 0.03;
    double probAddConnection = 0.05;
    double probMutateWeight = 0.8;
    double probEnableConnection = 0.1;
    double probDisableConnection = 0.2;

    // Weight mutation: perturb (multiply) vs. assign a new random weight
    double probPerturbOverRandom = 0.9;
    double perturbMin = 0.0;
    double perturbMax = 2.0;

    // Range for new random weights (new connections, randomWeight)
    double weightMin = -2.0;
    double weightMax = 2.0;
};

struct CrossoverConfig {
    // "if disabled in either parent, 75% it is disabled"
    double probInheritDisabled = 0.75;
};

struct SpeciationConfig {
    double excessCoeff = 1.0;      // c1
    double disjointCoeff = 1.0;    // c2
    double weightDiffCoeff = 0.4;  // c3
    // Genomes smaller than this aren't normalised by size (N = 1)
    int minGenesToNormalize = 20;
    double compatibilityThreshold = 3.0;
};

struct ReproductionConfig {
    // Species with at least this many members pass their best genome on unchanged
    int minSpeciesSizeForElite = 6;
    // Share of each generation made by mutating a copy of one parent (no crossover)
    double mutateOnlyFraction = 0.25;
    // Chance that a crossover picks its two parents from (possibly) different species
    double probInterspecies = 0.001;
};

struct EvolutionConfig {
    MutationConfig mutation;
    CrossoverConfig crossover;
    SpeciationConfig speciation;
    ReproductionConfig reproduction;
};

#endif //EVOLUTION_CONFIG_H
