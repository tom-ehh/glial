#ifndef POPULATION_H
#define POPULATION_H

#include <vector>
#include <ranges>
#include <cstddef>
#include <unordered_map>
#include <utility>

#include <glial/evolution_config.h>
#include <glial/genome.h>
#include <glial/agent.h>
#include <glial/genome/innovation_tracker.h>

class Population {
public:
    Population(int inputs, int outputs, std::size_t size, EvolutionConfig cfg = {});
    void nextGeneration();

    auto agents() { return std::views::transform(specimens_, [](Specimen& s) -> Agent& { return s.agent; }); }
private:
    struct Specimen {
        Genome genome;
        Agent agent;

        explicit Specimen(Genome g);
    };
    using SpeciesMap = std::unordered_map<int, std::vector<std::size_t>>;

    SpeciesMap speciate();
    std::pair<std::vector<double>, std::vector<int>> flattenSpecies(const SpeciesMap& speciesMap) const;
    std::size_t chooseFromSpecies(const std::vector<std::size_t>& species) const;
    int chooseSpecies(const std::vector<double>& cumulativeFitness, const std::vector<int>& keys) const;
    void mutate(std::vector<Genome>& children, const SpeciesMap& speciesMap, int number);
    void crossover(std::vector<Genome>& children, const SpeciesMap& speciesMap, int number);
    double getMaxFitness(const SpeciesMap& speciesMap) const;

    std::vector<Specimen> specimens_;
    EvolutionConfig cfg_;
    InnovationTracker tracker_;

    // Fitness after sharing (raw / species size), indexed like specimens_; only valid during nextGeneration
    std::vector<double> adjusted_;
    int speciesCount_ = 0;
    int generation_ = 0;
};

#endif //POPULATION_H
