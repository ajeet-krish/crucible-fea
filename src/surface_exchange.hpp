#pragma once
#include "fea_types.hpp"
#include "hash.hpp"
#include "json.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// ==========================================================================
// FSI / CHT SURFACE EXCHANGE LOADER & SPATIAL MAPPER (fsi-cht-exchange-v1)
// Loads neutral surface exchange bundles and interpolates scalar/vector
// boundary fields onto target FEA nodes, face centroids, or Gauss points.
// ==========================================================================

namespace surface_exchange {

struct ExchangeBundle {
    std::string path;
    std::string source_solver;
    std::string source_run_id;
    std::string surface_name;
    std::string fields_hash;
    std::string computed_hash;
    int dimension = 3;
    std::vector<std::array<double, 3>> points;
    std::vector<double> pressure_pa;
    std::vector<std::array<double, 3>> traction_pa;
    std::vector<double> temperature_k;
    std::vector<double> heat_flux_w_m2;
    std::vector<double> htc_w_m2k;
    std::vector<double> t_ref_k;
};

struct SampleResult {
    double value = 0.0;
    double min_dist = 0.0;
};

struct Vec3SampleResult {
    std::array<double, 3> value{0.0, 0.0, 0.0};
    double min_dist = 0.0;
};

struct MappingStats {
    int targets = 0;
    double max_dist_m = 0.0;
    double mean_dist_m = 0.0;
};

inline std::string resolve_manifest_path(const std::string& path) {
    namespace fs = std::filesystem;
    std::error_code ec;
    fs::path p(path);
    if (fs::is_directory(p, ec)) {
        return (p / "manifest.json").string();
    }
    return path;
}

inline std::string read_raw_bytes(const std::string& path) {
    std::ifstream ifs(path, std::ios::binary);
    if (!ifs) {
        throw std::runtime_error("cannot open exchange manifest: " + path);
    }
    std::ostringstream oss;
    oss << ifs.rdbuf();
    return oss.str();
}

inline void parse_scalar_field(
    const json::Value& fields,
    const char* key,
    size_t expected_len,
    std::vector<double>& out)
{
    const json::Value* v = fields.find(key);
    if (!v) return;
    if (!v->is_array()) {
        throw std::runtime_error(std::string("exchange fields.") + key + " must be an array");
    }
    if (v->arr_val.size() != expected_len) {
        throw std::runtime_error(
            std::string("exchange fields.") + key + " length (" +
            std::to_string(v->arr_val.size()) + ") does not match points length (" +
            std::to_string(expected_len) + ")");
    }
    out.reserve(expected_len);
    for (size_t i = 0; i < expected_len; ++i) {
        const auto& item = v->arr_val[i];
        if (!item.is_number() || !std::isfinite(item.num_val)) {
            throw std::runtime_error(
                std::string("exchange fields.") + key + "[" + std::to_string(i) +
                "] must be a finite number");
        }
        out.push_back(item.num_val);
    }
}

inline void parse_vec3_field(
    const json::Value& fields,
    const char* key,
    size_t expected_len,
    std::vector<std::array<double, 3>>& out)
{
    const json::Value* v = fields.find(key);
    if (!v) return;
    if (!v->is_array()) {
        throw std::runtime_error(std::string("exchange fields.") + key + " must be an array");
    }
    if (v->arr_val.size() != expected_len) {
        throw std::runtime_error(
            std::string("exchange fields.") + key + " length (" +
            std::to_string(v->arr_val.size()) + ") does not match points length (" +
            std::to_string(expected_len) + ")");
    }
    out.reserve(expected_len);
    for (size_t i = 0; i < expected_len; ++i) {
        const auto& item = v->arr_val[i];
        if (!item.is_array() || item.arr_val.size() != 3) {
            throw std::runtime_error(
                std::string("exchange fields.") + key + "[" + std::to_string(i) +
                "] must be a 3-element vector");
        }
        std::array<double, 3> vec{};
        for (int d = 0; d < 3; ++d) {
            const auto& c = item.arr_val[static_cast<size_t>(d)];
            if (!c.is_number() || !std::isfinite(c.num_val)) {
                throw std::runtime_error(
                    std::string("exchange fields.") + key + "[" + std::to_string(i) +
                    "] contains non-finite component");
            }
            vec[static_cast<size_t>(d)] = c.num_val;
        }
        out.push_back(vec);
    }
}

inline ExchangeBundle load_bundle(const std::string& path) {
    const std::string manifest = resolve_manifest_path(path);
    const std::string raw = read_raw_bytes(manifest);
    json::Value root = json::Value::parse(raw);
    if (!root.is_object()) {
        throw std::runtime_error("exchange manifest root must be a JSON object");
    }

    const json::Value* sv = root.find("schema_version");
    if (!sv || !sv->is_number() || std::floor(sv->num_val) != sv->num_val ||
        static_cast<int>(sv->num_val) != 1) {
        throw std::runtime_error("exchange manifest schema_version must be integer 1");
    }
    const json::Value* contract = root.find("contract");
    if (!contract || !contract->is_string() || contract->str_val != "fsi-cht-exchange-v1") {
        throw std::runtime_error("exchange manifest contract must be 'fsi-cht-exchange-v1'");
    }
    const json::Value* units = root.find("units");
    if (!units || !units->is_string() || units->str_val != "SI") {
        throw std::runtime_error("exchange manifest units must be 'SI'");
    }

    auto req_str = [&](const char* key) -> std::string {
        const json::Value* v = root.find(key);
        if (!v || !v->is_string() || v->str_val.empty()) {
            throw std::runtime_error(std::string("exchange manifest missing non-empty '") + key + "'");
        }
        return v->str_val;
    };

    ExchangeBundle b;
    b.path = manifest;
    b.source_solver = req_str("source_solver");
    b.source_run_id = req_str("source_run_id");
    b.surface_name = req_str("surface_name");

    const json::Value* dim = root.find("dimension");
    if (!dim || !dim->is_number() || std::floor(dim->num_val) != dim->num_val ||
        (static_cast<int>(dim->num_val) != 2 && static_cast<int>(dim->num_val) != 3)) {
        throw std::runtime_error("exchange manifest dimension must be 2 or 3");
    }
    b.dimension = static_cast<int>(dim->num_val);

    if (const json::Value* fh = root.find("fields_hash")) {
        if (!fh->is_string()) {
            throw std::runtime_error("exchange manifest fields_hash must be a string");
        }
        b.fields_hash = fh->str_val;
    }

    const json::Value* pts = root.find("points");
    if (!pts || !pts->is_array() || pts->arr_val.empty()) {
        throw std::runtime_error("exchange manifest points must be a non-empty array");
    }
    b.points.reserve(pts->arr_val.size());
    for (size_t i = 0; i < pts->arr_val.size(); ++i) {
        const auto& pt = pts->arr_val[i];
        if (!pt.is_array() || (pt.arr_val.size() != 2 && pt.arr_val.size() != 3)) {
            throw std::runtime_error("exchange point[" + std::to_string(i) + "] must have 2 or 3 coordinates");
        }
        std::array<double, 3> p{0.0, 0.0, 0.0};
        for (size_t d = 0; d < pt.arr_val.size(); ++d) {
            if (!pt.arr_val[d].is_number() || !std::isfinite(pt.arr_val[d].num_val)) {
                throw std::runtime_error("exchange point[" + std::to_string(i) + "] has non-finite coordinate");
            }
            p[d] = pt.arr_val[d].num_val;
        }
        b.points.push_back(p);
    }

    const json::Value* fields = root.find("fields");
    if (!fields || !fields->is_object()) {
        throw std::runtime_error("exchange manifest missing 'fields' object");
    }

    const size_t npts = b.points.size();
    parse_scalar_field(*fields, "pressure_pa", npts, b.pressure_pa);
    parse_vec3_field(*fields, "traction_pa", npts, b.traction_pa);
    parse_scalar_field(*fields, "temperature_k", npts, b.temperature_k);
    parse_scalar_field(*fields, "heat_flux_w_m2", npts, b.heat_flux_w_m2);
    parse_scalar_field(*fields, "htc_w_m2k", npts, b.htc_w_m2k);
    parse_scalar_field(*fields, "t_ref_k", npts, b.t_ref_k);

    hashutil::Sha256 h;
    h.update(raw);
    b.computed_hash = h.hex();
    return b;
}

inline std::vector<std::pair<double, size_t>> k_nearest_dist2(
    const ExchangeBundle& b,
    const Node& pt,
    int k)
{
    const size_t n = b.points.size();
    const size_t k_use = std::min(n, static_cast<size_t>(std::max(1, k)));
    std::vector<std::pair<double, size_t>> dists;
    dists.reserve(n);
    for (size_t i = 0; i < n; ++i) {
        const double dx = pt.x - b.points[i][0];
        const double dy = pt.y - b.points[i][1];
        const double dz = pt.z - b.points[i][2];
        dists.emplace_back(dx * dx + dy * dy + dz * dz, i);
    }
    if (k_use < n) {
        std::partial_sort(
            dists.begin(),
            dists.begin() + static_cast<std::ptrdiff_t>(k_use),
            dists.end(),
            [](const auto& a, const auto& c) { return a.first < c.first; });
        dists.resize(k_use);
    } else {
        std::sort(
            dists.begin(),
            dists.end(),
            [](const auto& a, const auto& c) { return a.first < c.first; });
    }
    return dists;
}

inline SampleResult sample_scalar(
    const ExchangeBundle& b,
    const std::vector<double>& field,
    const Node& pt,
    int k = 4)
{
    if (field.size() != b.points.size() || field.empty()) {
        throw std::runtime_error("exchange scalar field is empty or size-mismatched");
    }
    auto knn = k_nearest_dist2(b, pt, k);
    const double min_dist = std::sqrt(knn[0].first);
    if (min_dist < 1e-12) {
        return {field[knn[0].second], min_dist};
    }
    double w_sum = 0.0;
    double val_sum = 0.0;
    for (const auto& entry : knn) {
        const double w = 1.0 / entry.first;
        w_sum += w;
        val_sum += w * field[entry.second];
    }
    return {val_sum / w_sum, min_dist};
}

inline Vec3SampleResult sample_vec3(
    const ExchangeBundle& b,
    const std::vector<std::array<double, 3>>& field,
    const Node& pt,
    int k = 4)
{
    if (field.size() != b.points.size() || field.empty()) {
        throw std::runtime_error("exchange vector field is empty or size-mismatched");
    }
    auto knn = k_nearest_dist2(b, pt, k);
    const double min_dist = std::sqrt(knn[0].first);
    if (min_dist < 1e-12) {
        return {field[knn[0].second], min_dist};
    }
    double w_sum = 0.0;
    std::array<double, 3> val_sum{0.0, 0.0, 0.0};
    for (const auto& entry : knn) {
        const double w = 1.0 / entry.first;
        w_sum += w;
        const auto& v = field[entry.second];
        val_sum[0] += w * v[0];
        val_sum[1] += w * v[1];
        val_sum[2] += w * v[2];
    }
    return {{val_sum[0] / w_sum, val_sum[1] / w_sum, val_sum[2] / w_sum}, min_dist};
}

inline Node face_centroid(const Mesh& m, const std::vector<int>& face) {
    Node c{0.0, 0.0, 0.0};
    if (face.empty()) return c;
    for (int nid : face) {
        const auto& p = m.nodes[static_cast<size_t>(nid)];
        c.x += p.x;
        c.y += p.y;
        c.z += p.z;
    }
    const double inv = 1.0 / static_cast<double>(face.size());
    c.x *= inv;
    c.y *= inv;
    c.z *= inv;
    return c;
}

inline MappingStats measure_mapping_to_points(
    const ExchangeBundle& b,
    const std::vector<Node>& targets)
{
    MappingStats stats;
    stats.targets = static_cast<int>(targets.size());
    if (targets.empty() || b.points.empty()) return stats;
    double sum_d = 0.0;
    for (const auto& t : targets) {
        double best_d2 = 1e300;
        for (const auto& sp : b.points) {
            const double dx = t.x - sp[0];
            const double dy = t.y - sp[1];
            const double dz = t.z - sp[2];
            const double d2 = dx * dx + dy * dy + dz * dz;
            if (d2 < best_d2) best_d2 = d2;
        }
        const double d = std::sqrt(best_d2);
        if (d > stats.max_dist_m) stats.max_dist_m = d;
        sum_d += d;
    }
    stats.mean_dist_m = sum_d / static_cast<double>(targets.size());
    return stats;
}

}  // namespace surface_exchange
