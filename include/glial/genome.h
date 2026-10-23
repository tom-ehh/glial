#ifndef GENOME_H
#define GENOME_H

#include <glial/genome/synapse.h>
#include <glial/genome/topology.h>
#include <glial/genome/innovation_tracker.h>
#include <glial/evolution_config.h>

#include <algorithm>
#include <vector>


class Genome {
public:

    Genome(int inputs, int outputs) : topology_(inputs, outputs) {}
    // Constructor used for Crossover:
    Genome(Genome& fitterParent, Genome& otherParent, InnovationTracker& tracker,
           const CrossoverConfig& crossoverCfg, const MutationConfig& mutationCfg);
    ~Genome() = default;

    Topology topology() const { return topology_; }

    std::vector<Synapse>& getConnectionGenes() {std::sort(connectionGenes.begin(), connectionGenes.end(), compareInnovation); return connectionGenes;};
    void setupNewNode(int start, int end, double weight, InnovationTracker& tracker);

    double compareSimilarity(Genome& genome, const SpeciationConfig& cfg);

    void runMutate(InnovationTracker& tracker, const MutationConfig& cfg) {mutate(tracker, cfg);};

    // Functions for testing
    void addConnection(Synapse& synapse) {connectionGenes.push_back(synapse);};
    std::vector<Synapse>& getConnections() {return connectionGenes;};
    std::vector<int> runTopSort() { return topologicalOrder(connectionGenes, topology_); };

private:
    std::vector<Synapse> connectionGenes;

    Topology topology_;

    // Crossover functions
    static bool compareInnovation(Synapse& synapse1, Synapse& synapse2);

    // Mutation functions
    void mutate(InnovationTracker& tracker, const MutationConfig& cfg); // Mutation wrapper
    void mutateConnection(InnovationTracker& tracker, const MutationConfig& cfg); // Add connection
    void mutateNode(InnovationTracker& tracker); // Add node in existing connection
    // mutateEnabled handled by crossover constructor
    void mutateWeight(const MutationConfig& cfg);
    void perturbWeight(const MutationConfig& cfg); // Multiply by a random factor in [cfg.perturbMin, cfg.perturbMax]
    void randomWeight(const MutationConfig& cfg); // New weight in [cfg.weightMin, cfg.weightMax]
    void enableConnection();
    void disableConnection();
};



#endif //GENOME_H
