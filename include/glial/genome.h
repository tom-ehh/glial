#ifndef GENOME_H
#define GENOME_H

#include <glial/network/node.h>
#include <glial/genome/synapse.h>
#include <glial/genome/innovation_tracker.h>

#include <optional>
#include <unordered_map>
#include <unordered_set>
#include <deque>
#include <memory>
#include <algorithm>
#include <utility>


class Genome {
public:

    Genome(int inputNumber, int outputNumber);
    // Constructor used for Crossover:
    Genome(Genome& fitterParent, Genome& otherParent, InnovationTracker& tracker);
    ~Genome() = default;

    // Computing network
    std::vector<double> getOutput(const std::vector<double> &input);

    inline static int hiddenNodeNumber = 1;
    static int getNodeNumber() {return hiddenNodeNumber++;}

    inline static int INodes;
    inline static int ONodes;
    static int getIONodes() {return INodes+ONodes;}
    static void setIONodes(int inputs, int outputs) {INodes=inputs; ONodes=outputs;};

    std::vector<Synapse>& getConnectionGenes() {std::sort(connectionGenes.begin(), connectionGenes.end(), compareInnovation); return connectionGenes;};
    void setupNewNode(int start, int end, double weight, InnovationTracker& tracker);

    double compareSimilarity(Genome& genome);

    void runMutate(InnovationTracker& tracker) {mutate(tracker);};

    // Functions for testing
    void addConnection(Synapse& synapse) {connectionGenes.push_back(synapse);};
    void runInferNetwork() {inferNetwork();}
    std::unordered_map<int, std::shared_ptr<Node>> getNodes() {return nodes;};
    std::vector<Synapse>& getConnections() {return connectionGenes;};
    void runSetInputs(const std::vector<double> &inputs) {setInputs(inputs);}
    std::vector<std::shared_ptr<Node>>& getInputNodes() {return inputNodes;};
    std::vector<std::shared_ptr<Node>>& getOutputNodes() {return outputNodes;};
    std::vector<int> runTopSort() {return topSort();};

private:
    std::unordered_map<int, std::shared_ptr<Node>> nodes;
    std::vector<Synapse> connectionGenes;

    std::vector<std::shared_ptr<Node>> inputNodes;
    std::vector<std::shared_ptr<Node>> outputNodes;


    // Crossover functions
    static bool compareInnovation(Synapse& synapse1, Synapse& synapse2);

    // Speciation functions
    const double c1 = 1.0;
    const double c2 = 1.0;
    const double c3 = 0.4;

    // Topological sort
    std::vector<int> topSort();

    // Mutation functions
    void mutate(InnovationTracker& tracker); // Mutation wrapper
    void mutateConnection(InnovationTracker& tracker); // Add connection
    void mutateNode(InnovationTracker& tracker); // Add node in existing connection
    // mutateEnabled handled by crossover constructor
    void mutateWeight();
    void perturbeWeight(); // Multiply between [0,2]
    void randomWeight(); // In the name
    void enableConnection();
    void disableConnection();

    // Computing a Network
    void inferNetwork();
    void resetNetwork();
    void setInputs(const std::vector<double> &input) const;

};



#endif //GENOME_H
