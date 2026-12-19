#pragma once
#include "sparse.hpp"
#include <memory>
#include <string>
#include <vector>

// ==========================================================================
// OPTIONAL SOLVER BACKEND PLUGIN BOUNDARY
// ==========================================================================

namespace solver_backend {

struct Info {
    std::string name;
    std::string license;
    std::string determinism;
    bool threaded = false;
};

class Factor {
public:
    virtual ~Factor() = default;
    virtual void factor(const CSRMatrix& K) = 0;
    virtual std::vector<double> solve(const std::vector<double>& b) = 0;
};

using Factory = std::unique_ptr<Factor> (*)();

void register_backend(const Info& info, Factory factory);
bool unregister_backend(const std::string& name);
std::vector<Info> list();
bool available(const std::string& name);
std::unique_ptr<Factor> create(const std::string& name);

}  // namespace solver_backend
