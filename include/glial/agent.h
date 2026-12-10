#ifndef AGENT_H
#define AGENT_H

#include <vector>

#include <glial/network.h>

class Population;

class Agent {
public:
    std::vector<double> act(const std::vector<double>& inputs) const { return network_.run(inputs); }
    void setFitness(double fitness) { fitness_ = fitness; }
    double fitness() const { return fitness_; }

    Agent(const Agent&) = delete;
    Agent& operator=(const Agent&) = delete;
    Agent(Agent&&) = default;
    Agent& operator=(Agent&&) = default;
private:
    friend class Population;
    explicit Agent(Network network) : network_(std::move(network)) {}

    Network network_;
    double fitness_ = 0.0;
};

#endif //AGENT_H
