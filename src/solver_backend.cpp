#include "solver_backend.hpp"
#include <algorithm>
#include <stdexcept>

#ifdef CRUCIBLE_HAS_CHOLMOD
void register_cholmod_backend();
#endif
#ifdef CRUCIBLE_HAS_MUMPS
void register_mumps_backend();
#endif

namespace solver_backend {

namespace {

struct Entry {
    Info info;
    Factory factory = nullptr;
};

std::vector<Entry>& registry() {
    static std::vector<Entry> entries;
    return entries;
}

void ensure_registered() {
    static bool done = false;
    if (done) return;
    done = true;
#ifdef CRUCIBLE_HAS_CHOLMOD
    register_cholmod_backend();
#endif
#ifdef CRUCIBLE_HAS_MUMPS
    register_mumps_backend();
#endif
}

}  // namespace

void register_backend(const Info& info, Factory factory) {
    if (info.name.empty() || factory == nullptr) return;
    for (auto& e : registry()) {
        if (e.info.name == info.name) {
            e.info = info;
            e.factory = factory;
            return;
        }
    }
    registry().push_back({info, factory});
}

bool unregister_backend(const std::string& name) {
    auto& r = registry();
    auto it = std::remove_if(r.begin(), r.end(),
                             [&](const Entry& e) { return e.info.name == name; });
    if (it == r.end()) return false;
    r.erase(it, r.end());
    return true;
}

std::vector<Info> list() {
    ensure_registered();
    std::vector<Info> out;
    for (const auto& e : registry()) out.push_back(e.info);
    return out;
}

bool available(const std::string& name) {
    ensure_registered();
    for (const auto& e : registry()) {
        if (e.info.name == name) return true;
    }
    return false;
}

std::unique_ptr<Factor> create(const std::string& name) {
    ensure_registered();
    for (const auto& e : registry()) {
        if (e.info.name == name) return e.factory();
    }
    std::string avail = "builtin";
    for (const auto& e : registry()) avail += ", " + e.info.name;
    throw std::runtime_error("solver backend '" + name +
                             "' is not available in this build; available: " + avail);
}

}  // namespace solver_backend
