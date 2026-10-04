#ifndef SYNAPSE_H
#define SYNAPSE_H

#include <glial/network/node.h>

class Synapse {
public:
    Synapse(int start, int end, double weight, int innovation): _start(start), _end(end), _weight(weight), innovation(innovation) {};
    ~Synapse() = default;
    void changeEnable() {isEnabled = !isEnabled;}
    void enable() {isEnabled = true;}
    void disable() {isEnabled = false;}
    void changeWeight(double newWeight) {_weight = newWeight;}
    void perturbeWeight(double multiplier) {_weight *= multiplier;}

    bool isEnabled = true;
    int _start;
    int _end;
    double _weight;
    int innovation;
};

#endif //SYNAPSE_H
