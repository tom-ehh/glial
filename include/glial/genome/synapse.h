#ifndef SYNAPSE_H
#define SYNAPSE_H

class Synapse {
public:
    Synapse(int start, int end, double weight, int innovation): start(start), end(end), weight(weight), innovation(innovation) {};
    ~Synapse() = default;
    void changeEnable() {isEnabled = !isEnabled;}
    void enable() {isEnabled = true;}
    void disable() {isEnabled = false;}

    bool isEnabled = true;
    int start;
    int end;
    double weight;
    int innovation;
};

#endif //SYNAPSE_H
