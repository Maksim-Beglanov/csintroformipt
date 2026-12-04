#pragma once

#include <memory>
#include <vector>
#include <cstddef>
#include <stdexcept>
#include <ostream>
#include <fstream>
#include <string>

#include <nlohmann/json.hpp>
using json = nlohmann::json;

using Real = double;

namespace {
constexpr const char* cannotopenfile = "Cannot open settings file: ";
constexpr const char* nosuchfile = "No such file existst: ";
}

class State {
    std::vector<Real> data_;

public:
    explicit State(std::vector<Real> data) : data_(std::move(data)) {}
    explicit State(std::size_t n) : data_(n, 0.0) {}
    std::size_t size() const { return data_.size(); };
    const std::vector<Real>& data() const { return data_; };

    State operator+(const State& s) const;
    State operator-() const;
    State operator-(const State& s) const;
    State operator*(Real r) const;
    State operator/(Real r) const { return *this * (1.0/r); };

    State& operator+=(const State& s);
    State& operator-=(const State& s);
    State& operator*=(Real r) {
        for (Real& x : data_)
            x *= r;
        return *this;
    };
    State& operator/=(Real r) {
        for (Real& x : data_)
            x /= r;
        return *this;
    }

    Real& operator[](std::size_t i) { return data_[i]; };
    Real operator[](std::size_t i) const { return data_[i]; };
};

inline State operator*(Real r, const State& s) {
    return s * r;
}
std::ostream& operator<<(std::ostream& os, const State& s);

class Model {
public:
    virtual ~Model() = default;
    virtual void force(State& F, Real t, const State& Y) const = 0;
};

class Scheme {
public:
    virtual ~Scheme() = default;
    virtual void step(Real t, const State& Y, State& dY, const Model& M, Real dt) = 0;
};

class SchemeEuler : public Scheme {
public:
    void step(Real t, const State& Y, State& dY, const Model& M, Real dt) override;
};
class SchemeHeun : public Scheme {
    State k1;
    State k2;
    State buf;
public:
    explicit SchemeHeun(std::size_t n) : k1(n), k2(n), buf(n) {}
    void step(Real t, const State& Y, State& dY, const Model& M, Real dt) override;
};
class SchemeRk4 : public Scheme {
    State k1;
    State k2;
    State k3;
    State k4;
    State buf;
public:
    explicit SchemeRk4(std::size_t n) : k1(n), k2(n), k3(n), k4(n), buf(n) {}
    void step(Real t, const State& Y, State& dY, const Model& M, Real dt) override;
};

class Summator {
public:
    virtual ~Summator() = default;
    virtual void add(State& Y, const State& dY) = 0;
};

class SummatorNaive : public Summator {
public:
    void add(State& Y, const State& dY) override;
};
class SummatorKahan : public Summator {
    State C;
    State d;
    State buf;
public:
    SummatorKahan(std::size_t n) : C(n), d(n), buf(n) {}
    void add(State& Y, const State& dY) override;
};

class Solver {
    std::unique_ptr<Model> m;
    std::unique_ptr<Scheme> sch;
    std::unique_ptr<Summator> smt;

    State Y;
    State dY;

    std::string output_name;
    bool bin_flag;

    Real bound;
    std::size_t count;

    Solver(std::unique_ptr<Model> m, const json& data);
public:
    template <typename ModelT>
    static Solver create(const std::string& settings_name) {
        std::ifstream settings;
        try {
            settings.open(settings_name);
        } catch (const std::ios_base::failure&) {
            throw std::runtime_error(cannotopenfile + settings_name);
        } if (!settings) {
            throw std::runtime_error(nosuchfile + settings_name);
        }

        json data = json::parse(settings);
        settings.close();

        return Solver(std::make_unique<ModelT>(data), data);
    }
    void solve();
};