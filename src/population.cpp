#include <glial/population.h>
#include <glial/genome.h>
#include <glial/utils.h>

#include <algorithm>
#include <cassert>
#include <cstdio>

namespace {

    std::size_t pickWeighted(const std::vector<double>& cumulative) {
        if (cumulative.back() <= 0) return utils::randomIndex(cumulative.size() - 1);
        
        const double r = utils::getRandom(0, cumulative.back());
        auto it = std::upper_bound(cumulative.begin(), cumulative.end(), r);

        if (it == cumulative.end()) --it;
        return static_cast<std::size_t>(it - cumulative.begin()) - 1;
    }
}

Population::Specimen::Specimen(Genome g)
    : genome(std::move(g)), agent(Network(genome.genes(), genome.topology())) {}

Population::Population(int inputs, int outputs, std::size_t size, EvolutionConfig cfg) :
    cfg_(cfg)
{
    for (std::size_t i = 0; i < size; ++i) {
        specimens_.emplace_back(Genome(inputs, outputs));
    }
}

Population::SpeciesMap Population::speciate() {
    SpeciesMap speciesMap;

    for (std::size_t i = 0; i < specimens_.size(); ++i) {
        bool inserted = false;

        for (auto& [num, species] : speciesMap) {
            if (specimens_[i].genome.distance(specimens_[species[0]].genome, cfg_.speciation) < cfg_.speciation.compatibilityThreshold) {
                species.push_back(i);
                inserted = true;
                break;
            }
        }
        if (!inserted) {
            speciesCount_++;
            speciesMap[speciesCount_].push_back(i);
        }
    }

    for (auto& [num, species] : speciesMap) {
        std::sort(species.begin(), species.end(), [this](std::size_t a, std::size_t b) {
            return specimens_[a].agent.fitness() > specimens_[b].agent.fitness();
        });
    }
    return speciesMap;
}

std::pair<std::vector<double>, std::vector<int>> Population::flattenSpecies(const SpeciesMap& speciesMap) const {
    std::vector<double> cumulativeAdjustedFitness;
    std::vector<int> keys;

    cumulativeAdjustedFitness.push_back(0);
    keys.push_back(-1);

    for (const auto& [key, species] : speciesMap) {
        keys.push_back(key);

        double total = 0;
        for (auto i : species) total += adjusted_[i];
        cumulativeAdjustedFitness.push_back(total + cumulativeAdjustedFitness.back());
    }

    return {cumulativeAdjustedFitness, keys};
}

std::size_t Population::chooseFromSpecies(const std::vector<std::size_t>& species) const {
    std::vector<double> cumulativeFitness;
    cumulativeFitness.push_back(0);

    for (auto i : species) {
        cumulativeFitness.push_back(adjusted_[i] + cumulativeFitness.back());
    }

    return species[pickWeighted(cumulativeFitness)];
}

int Population::chooseSpecies(const std::vector<double>& cumulativeFitness, const std::vector<int>& keys) const {
    // keys[0] is the -1 sentinel matching the leading 0 in cumulativeFitness
    return keys[pickWeighted(cumulativeFitness) + 1];
}

void Population::crossover(std::vector<Genome>& children, const SpeciesMap& speciesMap, int number) {
    auto [cumulativeFitness, keys] = flattenSpecies(speciesMap);

    for (int i = 0; i < number; i++) {
        std::size_t p1, p2;
        if (utils::getRandom(0, 1) >= cfg_.reproduction.probInterspecies) {
            auto key = chooseSpecies(cumulativeFitness, keys);
            p1 = chooseFromSpecies(speciesMap.at(key));
            p2 = chooseFromSpecies(speciesMap.at(key));
        }
        else {
            auto firstKey = chooseSpecies(cumulativeFitness, keys);
            auto secondKey = chooseSpecies(cumulativeFitness, keys);
            p1 = chooseFromSpecies(speciesMap.at(firstKey));
            p2 = chooseFromSpecies(speciesMap.at(secondKey));
        }

        if (adjusted_[p1] <= adjusted_[p2]) std::swap(p1, p2);

        // The old Genome crossover constructor mutated the child; ::crossover no longer does
        Genome child = ::crossover(specimens_[p1].genome, specimens_[p2].genome, cfg_.crossover);
        child.mutate(tracker_, cfg_.mutation);
        children.push_back(std::move(child));
    }
}

void Population::mutate(std::vector<Genome>& children, const SpeciesMap& speciesMap, int number) {
    auto [cumulativeFitness, keys] = flattenSpecies(speciesMap);

    for (int i = 0; i < number; i++) {
        auto key = chooseSpecies(cumulativeFitness, keys);
        auto parent = chooseFromSpecies(speciesMap.at(key));

        Genome child = specimens_[parent].genome;
        child.mutate(tracker_, cfg_.mutation);
        children.push_back(std::move(child));
    }
}

double Population::getMaxFitness(const SpeciesMap& speciesMap) const {
    double maxFitness = 0;
    for (const auto& [key, species] : speciesMap) {
        maxFitness = std::max(maxFitness, specimens_[species[0]].agent.fitness());
    }
    return maxFitness;
}

void Population::nextGeneration() {
    const int size = static_cast<int>(specimens_.size());

    speciesCount_ = 0;
    generation_++;

    std::vector<Genome> children;
    children.reserve(size);

    // Divide into species
    auto speciesMap = speciate();
    speciesCount_ = static_cast<int>(speciesMap.size());

    std::printf("Generation %d: # of species %d; Max fitness score: %.2f\n",
                generation_, speciesCount_, getMaxFitness(speciesMap));

    // Fitness sharing
    adjusted_.assign(specimens_.size(), 0.0);
    for (const auto& [num, species] : speciesMap) {
        for (auto i : species) {
            adjusted_[i] = specimens_[i].agent.fitness() / static_cast<double>(species.size());
        }
    }

    // Move fittest
    int counter = 0;
    for (const auto& [num, species] : speciesMap) {
        if (species.size() >= static_cast<std::size_t>(cfg_.reproduction.minSpeciesSizeForElite) && counter < size) {
            children.push_back(specimens_[species[0]].genome);
            counter++;
        }
    }

    // Fill in priority order (elites, mutate-only, crossover), each capped by the room left
    const int withoutCrossover = std::min(static_cast<int>(cfg_.reproduction.mutateOnlyFraction * size), size - counter);
    const int withCrossover = size - counter - withoutCrossover;

    mutate(children, speciesMap, withoutCrossover);
    crossover(children, speciesMap, withCrossover);
    assert(static_cast<int>(children.size()) == size);

    std::vector<Specimen> next;
    next.reserve(children.size());
    for (auto& genome : children) next.emplace_back(std::move(genome));
    specimens_ = std::move(next);
}
