#include "abstract-solver.hpp"

#include <stdexcept>
#include <fstream>
#include <iomanip>
#include <limits>

namespace {
constexpr const char* sizemismatch = "State opreation: size mismatch";
constexpr const char* unknownparameter = "Unkown parameter: ";
}

State State::operator+(const State& s) const {
    std::size_t n = data_.size();
    if (n != s.size())
        throw std::invalid_argument(sizemismatch);
    
    State res{n};
    for (std::size_t i = 0; i < n; ++i) 
        res[i] = data_[i] + s[i];
    return res;
}
State& State::operator+=(const State& s) {
    std::size_t n = data_.size();
    if (n != s.size())
        throw std::invalid_argument(sizemismatch);
    
    for (std::size_t i = 0; i < n; ++i)
        data_[i] += s[i];
    return *this;
}
State& State::operator-=(const State& s) {
    std::size_t n = data_.size();
    if (n != s.size())
        throw std::invalid_argument(sizemismatch);
    
    for (std::size_t i = 0; i < n; ++i)
        data_[i] -= s[i];
    return *this;
}
State State::operator-(const State& s) const {
    std::size_t n = data_.size();
    if (n != s.size())
        throw std::invalid_argument(sizemismatch);
    
    State res{n};
    for (std::size_t i = 0; i < n; ++i) 
        res[i] = data_[i] - s[i];
    return res;
}
State State::operator-() const {
    State res{data_};
    for (std::size_t i = 0; i < data_.size(); ++i) 
        res[i] = -res[i];
    return res;
}
State State::operator*(Real r) const {
    State res{data_};
    for (std::size_t i = 0; i < data_.size(); ++i) 
        res[i] = r * res[i];
    return res;
}
std::ostream& operator<<(std::ostream& os, const State& s) {
    std::size_t n = s.size();
    if (n == 0) {
        os << "()";
        return os;
    }
    else if (n == 1) {
        os << "(" << s[0] << ")";
        return os;
    }
    os << "(" << s[0];
    for (std::size_t i = 1; i < n; ++i)
        os << ", " << s[i];
    os << ")";
    return os;
}

void SchemeEuler::step(Real t, const State& Y, State& dY, const Model& M, Real dt) {
    M.force(dY, t, Y);
    dY *= dt;
}
void SchemeHeun::step(Real t, const State& Y, State& dY, const Model& M, Real dt) {
    M.force(k1, t, Y);

    // buf = Y + dt * k1
    buf = k1;
    buf *= dt;
    buf += Y;
    M.force(k2, t + dt, buf);

    // dY = 0.5 * dt * (k1 + k2)
    dY = k1;
    dY += k2;
    dY *= 0.5 * dt;
}
void SchemeRk4::step(Real t, const State& Y, State& dY, const Model& M, Real dt) {
    M.force(k1, t, Y);

    // buf = Y + 0.5 * dt * k1
    buf = k1;
    buf *= 0.5 * dt;
    buf += Y;
    M.force(k2, t + 0.5 * dt, buf);

    // buf = Y + 0.5 * dt * k2
    buf = k2;
    buf *= 0.5 * dt;
    buf += Y;
    M.force(k3, t + 0.5 * dt, buf);

    // buf = Y + dt * k3
    buf = k3;
    buf *= dt;
    buf += Y;
    M.force(k4, t + dt, buf);

    // dY = dt * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    dY = k2;
    dY += k3;
    dY *= 2.0;
    dY += k1;
    dY += k4;
    dY *= dt / 6.0;
}

void SummatorNaive::add(State& Y, const State& dY) {
    Y += dY;
}
void SummatorKahan::add(State& Y, const State& dY) {
    // d = dY - C
    d = dY;
    d -= C;

    buf = Y;

    Y += d;
    // C = (Y - buf) - d
    C = Y;
    C -= buf;
    C -= d;
}

Solver::Solver(std::unique_ptr<Model> m, const json& data) : 
m(std::move(m)), Y(data.at("n").get<std::size_t>()), dY(Y.size()) {
    auto n = Y.size();

    auto scheme_name = data.at("scheme").get<std::string>();
    if (scheme_name == "euler")
            sch = std::make_unique<SchemeEuler>();
    else if (scheme_name == "heun")
            sch = std::make_unique<SchemeHeun>(n);
    else if (scheme_name == "rk4")
            sch = std::make_unique<SchemeRk4>(n);
    else
        throw std::invalid_argument(unknownparameter);

    auto summation_name = data.at("summation").get<std::string>();
    if (summation_name == "simple")
            smt = std::make_unique<SummatorNaive>();
    else if (summation_name == "kahan")
            smt = std::make_unique<SummatorKahan>(n);
    else
        throw std::invalid_argument(unknownparameter);
    
    output_name = data.at("output").get<std::string>();
    bin_flag = data.at("binary").get<bool>();

    bound = data.at("bound").get<Real>();
    count = data.at("count").get<std::size_t>();

    for (std::size_t i = 1; i < Y.size() + 1; ++i) {
        Y[i - 1] = data.at("y" + std::to_string(i)).get<Real>();
    }
}

void Solver::solve() {
    std::ofstream output(output_name,
        bin_flag ? std::ios::binary : std::ios::out);
    output << std::setprecision(std::numeric_limits<Real>::max_digits10);

    Real dt = bound / count;
    for (std::size_t i = 0; i < count; ++i) {
        Real t = i * dt;

        if (bin_flag) {
            output.write(reinterpret_cast<const char*>(&t), sizeof(Real));
            output.write(reinterpret_cast<const char*>(Y.data().data()), Y.size() * sizeof(Real));
        }
        else {
            output << t;
            for (Real value : Y.data())
                output << ' ' << value;
            output << '\n';
        }

        sch->step(t, Y, dY, *m, dt);
        smt->add(Y, dY);
    }
}