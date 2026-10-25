#include <glial/genome.h>
#include <glial/genome/innovation_tracker.h>
#include <glial/utils.h>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <utility>

Genome::Genome(Topology topology, std::vector<Synapse> genes)
    : genes_(std::move(genes)), topology_(topology) {
    std::ranges::sort(genes_, {}, &Synapse::innovation);
}

Genome crossover(const Genome& fitter, const Genome& other, const CrossoverConfig& cfg) {
    assert(fitter.topology() == other.topology());

    const auto& fitGenes = fitter.genes();
    const auto& otherGenes = other.genes();
    std::vector<Synapse> childGenes;

    std::size_t i = 0, j = 0;

    while (i < fitGenes.size() && j < otherGenes.size()) {
        // Matching pair: take either version
        if (fitGenes[i].innovation == otherGenes[j].innovation) {
            childGenes.push_back(utils::randomIndex(2) == 1 ? fitGenes[i] : otherGenes[j]);

            // "If disabled in either parent, with `probInheritDisabled` it is disabled"
            if (!fitGenes[i].isEnabled || !otherGenes[j].isEnabled) {
                if (utils::getRandom(0, 1) < cfg.probInheritDisabled) childGenes.back().disable();
            }
            i++;
            j++;
        }
        // Disjoint in fitter parent
        else if (fitGenes[i].innovation < otherGenes[j].innovation) {
            childGenes.push_back(fitGenes[i]);
            i++;
        }
        // Disjoint in other parent
        else
            j++;
    }

    // Excess genes in fitter parent
    childGenes.insert(childGenes.end(), fitGenes.begin() + static_cast<std::ptrdiff_t>(i), fitGenes.end());

    return Genome(fitter.topology(), std::move(childGenes));
}

double Genome::distance(const Genome& other, const SpeciationConfig& cfg) const {
    const auto& selfGenome = genes();
    const auto& otherGenome = other.genes();

    // Genomes without connections are always the same(edge case)
    if (selfGenome.size() == 0 && otherGenome.size() == 0) {
        return 0;
    }

    int excess = 0, disjoint = 0, equal = 0;
    double weightDifference = 0.0;

    auto N = static_cast<int>(std::max(selfGenome.size(), otherGenome.size()));

    if (N < cfg.minGenesToNormalize) N = 1;

    std::size_t i = 0, j = 0;

    while (i < selfGenome.size() && j < otherGenome.size()) {
        if (selfGenome[i].innovation == otherGenome[j].innovation) {
            weightDifference += std::abs(selfGenome[i].weight - otherGenome[j].weight);
            i++;
            j++;
            equal++;
            continue;
        }
        if (selfGenome[i].innovation < otherGenome[j].innovation)
            i++;
        else {
            j++;
        }
        disjoint++;
    }

    while (i < selfGenome.size()) {
        excess++;
        i++;
    }
    while (j < otherGenome.size()) {
        excess++;
        j++;
    }

    auto output = cfg.excessCoeff * excess / N + cfg.disjointCoeff * disjoint / N;

    if (equal > 0) {
        output += cfg.weightDiffCoeff * weightDifference / equal;
    }

    return output;
}

void Genome::mutateWeight(const MutationConfig& cfg) {
    if (utils::getRandom(0, 1) < cfg.probPerturbOverRandom) {
        perturbWeight(cfg);
    } else
        randomWeight(cfg);
}

void Genome::randomWeight(const MutationConfig& cfg) {
    const auto id = utils::randomIndex(genes_.size());

    genes_[id].weight = utils::getRandom(cfg.weightMin, cfg.weightMax);
}

void Genome::perturbWeight(const MutationConfig& cfg) {
    const auto id = utils::randomIndex(genes_.size());

    auto& synapse = genes_[id];
    auto mult = utils::getRandom(cfg.perturbMin, cfg.perturbMax);

    synapse.weight *= mult;
}

void Genome::mutateNode(InnovationTracker& tracker) {
    // Create a vector of viable connections
    std::vector<Synapse*> viableConnections;

    for (auto& synapse : genes_) {
        if (synapse.isEnabled && synapse.start != Topology::bias) viableConnections.push_back(&synapse);
    }

    if (viableConnections.empty()) {
        return;
    }

    const auto synapseId = utils::randomIndex(viableConnections.size());

    const auto start = viableConnections[synapseId]->start;
    const auto end = viableConnections[synapseId]->end;
    const auto weight = viableConnections[synapseId]->weight;
    viableConnections[synapseId]->disable();

    const int newNodeNumber = tracker.newNodeId(topology_);

    addGene(start, newNodeNumber, 1, tracker);
    addGene(newNodeNumber, end, weight, tracker);
}

void Genome::addGene(int start, int end, double weight, InnovationTracker& tracker) {
    auto pair = std::make_pair(start, end);
    int innovation = tracker.innovationFor(pair);

    genes_.emplace_back(start, end, weight, innovation);
}

void Genome::mutateConnection(InnovationTracker& tracker, const MutationConfig& cfg) {
    auto sortedNodes = topologicalOrder(genes_, topology_);

    const std::size_t startPos = utils::randomIndex(sortedNodes.size());

    if (topology_.isOutput(sortedNodes[startPos]) || startPos >= sortedNodes.size() - 1) return;

    const std::size_t endPos = startPos + 1 + utils::randomIndex(sortedNodes.size() - startPos - 1);

    if (topology_.isInput(sortedNodes[endPos]) || topology_.isBias(sortedNodes[endPos])) return;

    auto newPair = std::make_pair(sortedNodes[startPos], sortedNodes[endPos]);

    if (tracker.isNew(newPair)) {
        const int innovation = tracker.innovationFor(newPair);

        genes_.emplace_back(newPair.first, newPair.second, utils::getRandom(cfg.weightMin, cfg.weightMax),
                            innovation);
    } else {
        const int innovation = tracker.innovationFor(newPair);
        auto it = std::ranges::find_if(genes_, [&](const Synapse& s) { return s.innovation == innovation; });

        // If genome already has it, enable and give up on adding
        if (it != genes_.end()) {
            it->enable();
            return;
        }

        genes_.emplace_back(newPair.first, newPair.second, utils::getRandom(cfg.weightMin, cfg.weightMax),
                            innovation);
    }
}

void Genome::enableConnection() {
    // Choose a random disabled connection and enable it
    std::vector<Synapse*> disabledConnections;
    for (auto& synapse : genes_) {
        if (!synapse.isEnabled) {
            disabledConnections.push_back(&synapse);
        }
    }

    if (disabledConnections.empty()) {
        return;
    }

    auto connectionToEnable = utils::randomIndex(disabledConnections.size());
    disabledConnections[connectionToEnable]->enable();
}

void Genome::disableConnection() {
    // Choose a random enabled connection and disable it
    std::vector<Synapse*> enabledConnections;
    for (auto& synapse : genes_) {
        if (synapse.isEnabled) {
            enabledConnections.push_back(&synapse);
        }
    }

    if (enabledConnections.empty()) {
        return;
    }

    auto connectionToDisable = utils::randomIndex(enabledConnections.size());
    enabledConnections[connectionToDisable]->disable();
}

void Genome::mutate(InnovationTracker& tracker, const MutationConfig& cfg) {
    if (!genes_.empty()) {
        if (utils::getRandom(0, 1) < cfg.probAddNode) mutateNode(tracker);
        if (utils::getRandom(0, 1) < cfg.probMutateWeight) mutateWeight(cfg);
        if (utils::getRandom(0, 1) < cfg.probEnableConnection) enableConnection();
        if (utils::getRandom(0, 1) < cfg.probDisableConnection) disableConnection();
    }

    if (utils::getRandom(0, 1) < cfg.probAddConnection) mutateConnection(tracker, cfg);
    // Convention: genes_ are stored sorted by innovation
    std::ranges::sort(genes_, {}, &Synapse::innovation); 
}