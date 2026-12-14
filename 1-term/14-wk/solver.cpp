#include "../abstract-solver/abstract-solver.hpp"

#include <cmath>

class Pendulum : public Model {
    Real a;
    Real nu;
    Real g;
    Real l;
public:
    Pendulum(const json& data):
    a(data.at("a").get<Real>()),
    nu(data.at("nu").get<Real>()),
    g(data.at("g").get<Real>()),
    l(data.at("l").get<Real>()) {}

    void force(State& F, Real t, const State& Y) const override {
        Real x = Y[0];
        Real dx = Y[1];
        F[0] = dx;
        F[1] = -(a * nu * nu * std::cos(nu * t) + g) * std::sin(x)/l;
    }
};

int main(int argc, char *argv[]) {
    if (argc != 2)
            throw std::invalid_argument(
                    "Expected ./prog \"settings.json\""
            );
    Solver solver = Solver::create<Pendulum>(argv[1]);
    solver.solve();
    return 0;
}