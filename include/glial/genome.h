#ifndef GENOME_H
#define GENOME_H

#include <glial/evolution_config.h>
#include <glial/genome/synapse.h>
#include <glial/genome/topology.h>

#include <vector>

class InnovationTracker;

class Genome {
  public:
    Genome(int inputs, int outputs) : topology_(inputs, outputs) {}
    Genome(Topology topology, std::vector<Synapse> genes);

    Topology topology() const { return topology_; }

    const std::vector<Synapse>& genes() const { return genes_; }

    double distance(const Genome& other, const SpeciationConfig& cfg) const;
    void mutate(InnovationTracker& tracker, const MutationConfig& cfg);

  private:
    std::vector<Synapse> genes_;

    Topology topology_;

    void addGene(int start, int end, double weight, InnovationTracker& tracker);

    // Mutation functions
    void mutateConnection(InnovationTracker& tracker, const MutationConfig& cfg); // Add connection
    void mutateNode(InnovationTracker& tracker); // Add node in existing connection
    void mutateWeight(const MutationConfig& cfg);
    // Multiply by a random factor in [cfg.perturbMin, cfg.perturbMax]
    void perturbWeight(const MutationConfig& cfg); 
    void randomWeight(const MutationConfig& cfg); // New weight in [cfg.weightMin, cfg.weightMax]
    void enableConnection();
    void disableConnection();
};

// Child of two parents with the same topology: matching genes come from either parent at random,
// disjoint and excess genes only from the fitter one. Mutating the child is up to the caller.
Genome crossover(const Genome& fitter, const Genome& other, const CrossoverConfig& cfg);

#endif // GENOME_H
