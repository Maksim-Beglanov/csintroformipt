#include "../abstract-solver/abstract-solver.hpp"

#include <cmath>

class DoublePendulumField : public Model {
        const Real m1;
        const Real m2;
        const Real l1;
        const Real l2;
        const Real g;
public:
        explicit DoublePendulumField(const json& data) :
        m1(data.at("m1").get<Real>()), 
        m2(data.at("m2").get<Real>()), 
        l1(data.at("l1").get<Real>()), 
        l2(data.at("l2").get<Real>()), 
        g(data.at("g").get<Real>()) {}

        void force(State& F, Real /*t*/, const State& Y) const override {
                double q1 = Y[0];
                double q2 = Y[1];
                double w1 = Y[2];
                double w2 = Y[3];
                double x0 = -q2;
                double x1 = q1 + x0;
                double x2 = 1.0/(m1 - m2*std::pow(std::cos(x1), 2) + m2);
                double x3 = g*std::sin(q1);
                double x4 = (1.0/2.0)*m2;
                double x5 = -2*q2;
                double x6 = g*x4;
                double x7 = std::sin(x1);
                double x8 = m2*x7;
                double x9 = l2*w2*w2;
                double x10 = l1*w1*w1;
                double x11 = 2*q1;
                double x12 = x4*std::sin(x11 + x5);
                double x13 = std::sin(q2);
                double x14 = (1.0/2.0)*g*m1;
                double x15 = std::sin(x0 + x11);
                double dw1_dt = x2*(-m1*x3 - x10*x12 - x3*x4 - x6*std::sin(q1 + x5) - x8*x9)/l1;
                double dw2_dt = x2*(m1*x10*x7 + x10*x8 + x12*x9 - x13*x14 - x13*x6 + x14*x15 + x15*x6)/l2;
                F[0] = w1;
                F[1] = w2;
                F[2] = dw1_dt;
                F[3] = dw2_dt;
        }
};

int main(int argc, char *argv[]) {
        if (argc != 2)
                throw std::invalid_argument(
                        "Expected ./prog \"settings.json\""
                );
        Solver solver = Solver::create<DoublePendulumField>(argv[1]);
        solver.solve();
}
