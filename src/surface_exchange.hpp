#pragma once
#include "fea_types.hpp"
#include "hash.hpp"
#include "json.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

// ==========================================================================
// FSI / CHT SURFACE EXCHANGE LOADER & SPATIAL MAPPER (fsi-cht-exchange-v1)
// Loads neutral surface exchange bundles and interpolates scalar/vector
// boundary fields onto target FEA nodes, face centroids, or Gauss points.
// ==========================================================================

namespace surface_exchange {

struct SpatialGrid {
    bool enabled = false;
    double h = 1.0;
    double inv_h = 1.0;
    std::unordered_map<uint64_t, std::vector<size_t>> buckets;

    static uint64_t pack_key(int64_t ix, int64_t iy, int64_t iz) {
        const uint64_t ux = static_cast<uint64_t>(ix + (1LL << 20)) & 0x1FFFFFULL;
        const uint64_t uy = static_cast<uint64_t>(iy + (1LL << 20)) & 0x1FFFFFULL;
        const uint64_t uz = static_cast<uint64_t>(iz + (1LL << 20)) & 0x1FFFFFULL;
        return (ux << 42) | (uy << 21) | uz;
    }

    std::array<int64_t, 3> cell_of(double x, double y, double z) const {
        return {
            static_cast<int64_t>(std::floor(x * inv_h)),
            static_cast<int64_t>(std::floor(y * inv_h)),
            static_cast<int64_t>(std::floor(z * inv_h))
        };
    }

    void build(const std::vector<std::array<double, 3>>& pts) {
        buckets.clear();
        enabled = false;
        if (pts.size() <= 64) return;
        std::array<double, 3> pmin = pts[0], pmax = pts[0];
        for (const auto& p : pts) {
            for (int d = 0; d < 3; ++d) {
                if (p[d] < pmin[d]) pmin[d] = p[d];
                if (p[d] > pmax[d]) pmax[d] = p[d];
            }
        }
        const double dx = pmax[0] - pmin[0];
        const double dy = pmax[1] - pmin[1];
        const double dz = pmax[2] - pmin[2];
        const double diag = std::sqrt(dx * dx + dy * dy + dz * dz);
        h = std::max(diag / std::cbrt(static_cast<double>(pts.size())), 1e-6);
        inv_h = 1.0 / h;
        buckets.reserve(pts.size());
        for (size_t i = 0; i < pts.size(); ++i) {
            auto c = cell_of(pts[i][0], pts[i][1], pts[i][2]);
            buckets[pack_key(c[0], c[1], c[2])].push_back(i);
        }
        enabled = true;
    }
};

struct ExchangeBundle {
    std::string path;
    std::string source_solver;
    std::string source_run_id;
    std::string surface_name;
    std::string fields_hash;
    std::string computed_hash;
    int dimension = 3;
    std::vector<std::array<double, 3>> points;
    SpatialGrid grid;
    std::vector<double> pressure_pa;
    std::vector<std::array<double, 3>> traction_pa;
    std::vector<double> temperature_k;
    std::vector<double> heat_flux_w_m2;
    std::vector<double> htc_w_m2k;
    std::vector<double> t_ref_k;
    std::vector<std::array<double, 3>> displacement_m;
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
    parse_vec3_field(*fields, "displacement_m", npts, b.displacement_m);

    hashutil::Sha256 h;
    h.update(raw);
    b.computed_hash = h.hex();
    b.grid.build(b.points);
    return b;
}

inline std::vector<std::pair<double, size_t>> k_nearest_dist2(
    const ExchangeBundle& b,
    const Node& pt,
    int k)
{
    const size_t n = b.points.size();
    const size_t k_use = std::min(n, static_cast<size_t>(std::max(1, k)));
    if (b.grid.enabled && n > 64) {
        auto center = b.grid.cell_of(pt.x, pt.y, pt.z);
        std::vector<std::pair<double, size_t>> cand;
        for (int r = 0; r <= 8; ++r) {
            for (int64_t dz = -r; dz <= r; ++dz) {
                for (int64_t dy = -r; dy <= r; ++dy) {
                    for (int64_t dx = -r; dx <= r; ++dx) {
                        if (std::abs(dx) != r && std::abs(dy) != r && std::abs(dz) != r) continue;
                        auto it = b.grid.buckets.find(
                            SpatialGrid::pack_key(center[0] + dx, center[1] + dy, center[2] + dz));
                        if (it == b.grid.buckets.end()) continue;
                        for (size_t idx : it->second) {
                            const double ex = pt.x - b.points[idx][0];
                            const double ey = pt.y - b.points[idx][1];
                            const double ez = pt.z - b.points[idx][2];
                            cand.emplace_back(ex * ex + ey * ey + ez * ez, idx);
                        }
                    }
                }
            }
            if (cand.size() >= k_use) {
                std::partial_sort(
                    cand.begin(),
                    cand.begin() + static_cast<std::ptrdiff_t>(k_use),
                    cand.end(),
                    [](const auto& a, const auto& c) {
                        return (a.first != c.first) ? (a.first < c.first) : (a.second < c.second);
                    });
                const double min_ring_d = std::max(0, r - 1) * b.grid.h;
                if (cand[k_use - 1].first < min_ring_d * min_ring_d) {
                    cand.resize(k_use);
                    return cand;
                }
            }
        }
    }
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
            [](const auto& a, const auto& c) {
                return (a.first != c.first) ? (a.first < c.first) : (a.second < c.second);
            });
        dists.resize(k_use);
    } else {
        std::sort(
            dists.begin(),
            dists.end(),
            [](const auto& a, const auto& c) {
                return (a.first != c.first) ? (a.first < c.first) : (a.second < c.second);
            });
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
        if (b.grid.enabled) {
            auto nn = k_nearest_dist2(b, t, 1);
            if (!nn.empty()) best_d2 = nn[0].first;
        } else {
            for (const auto& sp : b.points) {
                const double dx = t.x - sp[0];
                const double dy = t.y - sp[1];
                const double dz = t.z - sp[2];
                const double d2 = dx * dx + dy * dy + dz * dz;
                if (d2 < best_d2) best_d2 = d2;
            }
        }
        const double d = std::sqrt(best_d2);
        if (d > stats.max_dist_m) stats.max_dist_m = d;
        sum_d += d;
    }
    stats.mean_dist_m = sum_d / static_cast<double>(targets.size());
    return stats;
}

inline std::string write_bundle(
    const std::string& out_dir,
    const std::string& source_run_id,
    const std::string& surface_name,
    int dimension,
    const std::vector<std::array<double, 3>>& points,
    const std::vector<std::array<double, 3>>& displacement_m,
    const std::vector<double>& temperature_k,
    const std::string& analysis)
{
    namespace fs = std::filesystem;
    if (points.empty()) {
        throw std::runtime_error("cannot write exchange bundle with 0 points");
    }
    if (!displacement_m.empty() && displacement_m.size() != points.size()) {
        throw std::runtime_error("displacement_m length does not match points length");
    }
    if (!temperature_k.empty() && temperature_k.size() != points.size()) {
        throw std::runtime_error("temperature_k length does not match points length");
    }

    json::Value pts_json = json::Value::array();
    for (const auto& p : points) {
        json::Value pt = json::Value::array();
        pt.push(json::Value::number(p[0]));
        pt.push(json::Value::number(p[1]));
        pt.push(json::Value::number(p[2]));
        pts_json.push(std::move(pt));
    }

    json::Value fields = json::Value::object();
    if (!displacement_m.empty()) {
        json::Value d_arr = json::Value::array();
        for (const auto& d : displacement_m) {
            json::Value v = json::Value::array();
            v.push(json::Value::number(d[0]));
            v.push(json::Value::number(d[1]));
            v.push(json::Value::number(d[2]));
            d_arr.push(std::move(v));
        }
        fields.set("displacement_m", std::move(d_arr));
    }
    if (!temperature_k.empty()) {
        json::Value t_arr = json::Value::array();
        for (double t : temperature_k) {
            t_arr.push(json::Value::number(t));
        }
        fields.set("temperature_k", std::move(t_arr));
    }

    json::Value hash_obj = json::Value::object();
    hash_obj.set("points", pts_json);
    hash_obj.set("fields", fields);
    hashutil::Sha256 h;
    h.update(hash_obj.dump(false));
    const std::string fields_hash = h.hex();

    json::Value meta = json::Value::object();
    meta.set("analysis", json::Value::string(analysis));

    json::Value manifest = json::Value::object();
    manifest.set("schema_version", json::Value::number(1));
    manifest.set("contract", json::Value::string("fsi-cht-exchange-v1"));
    manifest.set("units", json::Value::string("SI"));
    manifest.set("source_solver", json::Value::string("crucible-fea"));
    manifest.set("source_run_id", json::Value::string(source_run_id));
    manifest.set("surface_name", json::Value::string(surface_name));
    manifest.set("dimension", json::Value::number(dimension));
    manifest.set("points", std::move(pts_json));
    manifest.set("faces", json::Value::array());
    manifest.set("fields", std::move(fields));
    manifest.set("fields_hash", json::Value::string(fields_hash));
    manifest.set("metadata", std::move(meta));

    fs::path dir(out_dir);
    fs::create_directories(dir);
    fs::path dst = dir / "manifest.json";
    fs::path tmp = dir / "manifest.json.tmp";
    {
        std::ofstream ofs(tmp, std::ios::binary);
        if (!ofs) throw std::runtime_error("cannot write " + tmp.string());
        ofs << manifest.dump(true) << "\n";
        if (!ofs.good()) throw std::runtime_error("failed writing " + tmp.string());
    }
    fs::rename(tmp, dst);
    return fields_hash;
}

}  // namespace surface_exchange
