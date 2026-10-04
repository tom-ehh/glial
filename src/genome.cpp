#include <glial/genome.h>
#include <random>
#include <glial/utils.h>

#include <iostream>

Genome::Genome(int inputNumber, int outputNumber) {
    nodes[0] = std::make_shared<Node>(NodeType::BIAS, 0);

    for (int i = 1; i <= inputNumber; i++) {
        auto newInputNode = std::make_shared<Node>(NodeType::INPUT, i);
        inputNodes.push_back(newInputNode);
        nodes[i] = newInputNode;
    }
    for (int i = 1; i <= outputNumber; i++) {
        auto newOutputNode = std::make_shared<Node>(NodeType::OUTPUT, i+inputNumber);
        outputNodes.push_back(newOutputNode);
        nodes[i+inputNumber] = newOutputNode;
    }
    setIONodes(inputNumber, outputNumber);
}

Genome::Genome(Genome &fitterParent, Genome &otherParent, InnovationTracker& tracker,
               const CrossoverConfig& crossoverCfg, const MutationConfig& mutationCfg) {
    // Insert bias Node
    nodes[0] = std::make_shared<Node>(NodeType::BIAS, 0);

    // Handle IO nodes
    for (int i = 1; i <= INodes; i++) {
        auto newInputNode = std::make_shared<Node>(NodeType::INPUT, i);
        inputNodes.push_back(newInputNode);
        nodes[i] = newInputNode;
    }
    for (int i = 1; i <= ONodes; i++) {
        auto newOutputNode = std::make_shared<Node>(NodeType::OUTPUT, i+INodes);
        outputNodes.push_back(newOutputNode);
        nodes[i+INodes] = newOutputNode;
    }

    // Handle Crossover
    const auto fitGenes = fitterParent.getConnectionGenes();
    const auto otherGenes = otherParent.getConnectionGenes();

    int i = 0, j = 0;

    while (i < fitGenes.size() && j < otherGenes.size()) {
        // Matching pair(handle mutateEnabled)
        if (fitGenes[i].innovation == otherGenes[j].innovation) {
            // Choose random version
            if (static_cast<int>(utils::getRandom(0,2)) == 1)
                connectionGenes.push_back(fitGenes[i]);
            else connectionGenes.push_back(otherGenes[j]);

            // Handle mutation("if disabled in either parent, 75% it is disabled")
            if (!fitGenes[i].isEnabled || !otherGenes[j].isEnabled) {
                if (utils::getRandom(0,1) < crossoverCfg.probInheritDisabled) {connectionGenes.back().disable();}
            }
            i++; j++;
        }
        // Disjoint in fitter parent
        else if (fitGenes[i].innovation < otherGenes[j].innovation) {
            connectionGenes.push_back(fitGenes[i]);
            i++;
        }
        // Disjoint in other parent
        else j++;
    }

    // Handles excess genes in fitter parent
    while (i < fitGenes.size()) {
        connectionGenes.push_back(fitGenes.at(i));
        i++;
    }

    // Mutation
    mutate(tracker, mutationCfg);

    // Prepares network for computation
    inferNetwork();
}


std::vector<double> Genome::getOutput(const std::vector<double> &input) {
    setInputs(input);
    std::vector<double> output;
    for (const auto& nodeGene : outputNodes) {
        output.push_back(nodeGene->getOutput());
    }
    resetNetwork();
    return output;
}

void Genome::setInputs(const std::vector<double> &input) const {
    for (int i = 0; i < inputNodes.size(); i++) {
        inputNodes[i]->setOutput(input[i]);
    }
}


void Genome::resetNetwork() {
    for (auto& [number, node] : nodes) {
        node->reset();
    }
}

void Genome::inferNetwork() {
    // Go through connections, check if start and end exist(add if not), setup previous and weights
    for (auto& synapse : connectionGenes) {
        if (!synapse.isEnabled) continue;

        if (!nodes.contains(synapse._start)) {
            nodes.insert({synapse._start, std::make_shared<Node>(NodeType::HIDDEN, synapse._start)});
        }
        if (!nodes.contains(synapse._end)) {
            nodes.insert({synapse._end, std::make_shared<Node>(NodeType::HIDDEN, synapse._end)});
        }

        nodes[synapse._end]->addPrevious(nodes[synapse._start], synapse._weight);
    }
}

bool Genome::compareInnovation(Synapse& synapse1, Synapse& synapse2) {
    return synapse1.innovation < synapse2.innovation;
}

double Genome::compareSimilarity(Genome &genome, const SpeciationConfig& cfg) {
    const auto selfGenome = getConnectionGenes();
    const auto otherGenome = genome.getConnectionGenes();



    // Genomes without connections are always the same(edge case)
    if (selfGenome.size() == 0 && otherGenome.size() == 0) {return 0;}

    int excess = 0, disjoint = 0, equal = 0;
    double weightDifference = 0.0;


    auto N = static_cast<int>(std::max(selfGenome.size(), otherGenome.size()));

    if (N < cfg.minGenesToNormalize) N = 1;

    int i = 0, j = 0;

    while (i < selfGenome.size() && j < otherGenome.size()) {
        if (selfGenome[i].innovation == otherGenome[j].innovation) {
            weightDifference += std::abs(selfGenome[i]._weight - otherGenome[j]._weight);
            i++; j++; equal++;
            continue;
        }
        if (selfGenome[i].innovation < otherGenome[j].innovation) i++;
        else {j++;}
        disjoint++;
    }

    while (i < selfGenome.size()) {excess++; i++;};
    while (j < otherGenome.size()) {excess++; j++;}

    auto output = cfg.excessCoeff*excess/N+cfg.disjointCoeff*disjoint/N;

    if (std::min(selfGenome.size(), otherGenome.size()) > 0) {
        output += cfg.weightDiffCoeff*weightDifference/equal;
    }

    return output;
}





void Genome::mutateWeight(const MutationConfig& cfg) {
    if (utils::getRandom(0, 1) < cfg.probPerturbOverRandom) {
        perturbWeight(cfg);
    }
    else randomWeight(cfg);
}

void Genome::randomWeight(const MutationConfig& cfg) {
    const auto id = static_cast<int>(utils::getRandom(0,connectionGenes.size()));

    connectionGenes[id]._weight = utils::getRandom(cfg.weightMin, cfg.weightMax);
}

void Genome::perturbWeight(const MutationConfig& cfg) {
    const auto id = static_cast<int>(utils::getRandom(0,connectionGenes.size()));

    auto &synapse = connectionGenes[id];
    auto mult = utils::getRandom(cfg.perturbMin, cfg.perturbMax);
    
    synapse._weight *= mult;
}

void Genome::mutateNode(InnovationTracker& tracker) {
    // Create a vector of viable connections
    std::vector<Synapse*> viableConnections;

    for (auto& synapse : connectionGenes) {
        if (synapse.isEnabled && synapse._start != 0)
            viableConnections.push_back(&synapse);
    }

    if (viableConnections.empty()) {return;}

    const auto synapseId = static_cast<int>(utils::getRandom(0,viableConnections.size()));

    const auto start = viableConnections[synapseId]->_start;
    const auto end = viableConnections[synapseId]->_end;
    const auto weight = viableConnections[synapseId]->_weight;
    viableConnections[synapseId]->disable();

    const int newNodeNumber = getNodeNumber() + getIONodes();

    setupNewNode(start, newNodeNumber, 1, tracker);
    setupNewNode(newNodeNumber, end, weight, tracker);
}

void Genome::setupNewNode(int start, int end, double weight, InnovationTracker& tracker) {
    auto pair = std::make_pair(start,end);
    int innovation = tracker.innovationFor(pair);

    connectionGenes.emplace_back(start, end, weight, innovation);
}

void Genome::mutateConnection(InnovationTracker& tracker, const MutationConfig& cfg) {
    auto sortedNodes = topSort();

    const int startNodeId = static_cast<int>(utils::getRandom(0,sortedNodes.size()-ONodes));
    const int endNodeId = static_cast<int>(utils::getRandom(std::max(INodes+1, startNodeId+1),sortedNodes.size()));

    auto newPair = std::make_pair(sortedNodes[startNodeId], sortedNodes[endNodeId]);

    if (tracker.isNew(newPair)) {
        const int innovation = tracker.innovationFor(newPair);

        connectionGenes.emplace_back(newPair.first, newPair.second, utils::getRandom(cfg.weightMin, cfg.weightMax), innovation);
    } else {
        const int innovation = tracker.innovationFor(newPair);
        auto it = std::ranges::find_if(
            connectionGenes,
            [&](const Synapse& s) { return s.innovation == innovation; }
        );

        // If genome already has it, enable and give up on adding
        if (it != connectionGenes.end()) {it->enable(); return;}

        connectionGenes.emplace_back(newPair.first, newPair.second, utils::getRandom(cfg.weightMin, cfg.weightMax), innovation);
    }
}

void Genome::enableConnection() {
    // Choose a random disabled connection and enable it
    std::vector<Synapse*> disabledConnections;
    for (auto& synapse : connectionGenes) {
        if (!synapse.isEnabled) {disabledConnections.push_back(&synapse);}
    }

    if (disabledConnections.empty()) {return;}

    auto connectionToDisable = static_cast<int>(utils::getRandom(0,disabledConnections.size()));
    disabledConnections[connectionToDisable]->enable();
}

void Genome::disableConnection() {
    // Choose a random enabled connection and disable it
    std::vector<Synapse*> enabledConnections;
    for (auto& synapse : connectionGenes) {
        if (synapse.isEnabled) {enabledConnections.push_back(&synapse);}
    }

    if (enabledConnections.empty()) {return;}

    auto connectionToDisable = static_cast<int>(utils::getRandom(0,enabledConnections.size()));
    enabledConnections[connectionToDisable]->disable();
}

void Genome::mutate(InnovationTracker& tracker, const MutationConfig& cfg) {

    if (!connectionGenes.empty()) {
        if (utils::getRandom(0,1) < cfg.probAddNode) mutateNode(tracker);
        if (utils::getRandom(0,1) < cfg.probMutateWeight) mutateWeight(cfg);
        if (utils::getRandom(0,1) < cfg.probEnableConnection) enableConnection();
        if (utils::getRandom(0,1) < cfg.probDisableConnection) disableConnection();
    }

    if (utils::getRandom(0,1) < cfg.probAddConnection) mutateConnection(tracker, cfg);

}

// Thought-up implementation, normally it's DFS(postorder)
std::vector<int> Genome::topSort() {
    std::unordered_set<int> seen;
    std::vector<int> helper;
    std::deque<std::shared_ptr<Node>> queue;
    std::vector<int> result;

    // setup BFS
    for (auto& node : outputNodes) {
        queue.push_back(node);
        helper.push_back(node->getNumber());
    }

    // BFS through nodes
    while (!queue.empty()) {
        const auto node = queue.front();
        queue.pop_front();
        for (auto& previous : node->getPrevious()) {
            queue.push_back(previous);
            helper.push_back(previous->getNumber());
        }
    }

    // Make sure inputs and bias are always included
    for (int i = INodes; i >= 0; i--) {
        helper.push_back(i);
    }

    // Create output vector
    for (int i = helper.size() - 1; i >= 0; i--) {
        if (!seen.contains(helper[i])) {
            seen.insert(helper[i]);
            result.push_back(helper[i]);
        }
    }

    return result;
}