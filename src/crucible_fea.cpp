#include "fea.hpp"
#include "vtk_export.hpp"
#include "gmsh_io.hpp"
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <map>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <vector>

#ifdef CRUCIBLE_HAS_EIGEN
#include <Eigen/Sparse>
#include <Eigen/SparseCholesky>
#endif

// ==========================================================================
// CRUCIBLE_FEA COMPILED LIBRARY -- Eigen3 Sparse Direct & VTK Export
// ==========================================================================

bool has_eigen_backend() {
#ifdef CRUCIBLE_HAS_EIGEN
    return true;
#else
    return false;
#endif
}

std::vector<double> solve_eigen_ldlt(const CSRMatrix& K, const std::vector<double>& b) {
#ifdef CRUCIBLE_HAS_EIGEN
    int n = K.nrows;
    if (static_cast<int>(b.size()) != n) {
        throw std::runtime_error("solve_eigen_ldlt: dimension mismatch");
    }

    std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(K.values.size());
    for (int i = 0; i < n; ++i) {
        for (int k = K.row_ptr[i]; k < K.row_ptr[i + 1]; ++k) {
            triplets.emplace_back(i, K.col_ind[k], K.values[k]);
        }
    }

    Eigen::SparseMatrix<double> A(n, n);
    A.setFromTriplets(triplets.begin(), triplets.end());
    A.makeCompressed();

    Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> solver;
    solver.compute(A);
    if (solver.info() != Eigen::Success) {
        throw std::runtime_error("solve_eigen_ldlt: factorization failed");
    }
    {
        const auto& D = solver.vectorD();
        double dmax = 0.0, dmin = 1e300;
        for (Eigen::Index i = 0; i < D.size(); ++i) {
            double di = std::abs(D[i]);
            dmax = std::max(dmax, di);
            dmin = std::min(dmin, di);
        }
        if (!(dmax > 0.0) || dmin <= 1e-12 * dmax) {
            throw std::runtime_error("solve_eigen_ldlt: matrix is singular or not SPD (near-zero LDLT pivot)");
        }
    }

    Eigen::VectorXd rhs(n);
    for (int i = 0; i < n; ++i) rhs[i] = b[i];

    Eigen::VectorXd sol = solver.solve(rhs);
    if (solver.info() != Eigen::Success) {
        throw std::runtime_error("solve_eigen_ldlt: back-substitution failed");
    }

    std::vector<double> x(n);
    for (int i = 0; i < n; ++i) x[i] = sol[i];
    return x;
#else
    (void)K;
    (void)b;
    throw std::runtime_error("Eigen3 backend not enabled (rebuild with CRUCIBLE_ENABLE_EIGEN=ON)");
#endif
}

struct EigenLDLTFactor::Impl {
#ifdef CRUCIBLE_HAS_EIGEN
    Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> solver;
    int n = 0;
#endif
};

EigenLDLTFactor::EigenLDLTFactor() : impl_(std::make_unique<Impl>()) {}
EigenLDLTFactor::~EigenLDLTFactor() = default;
EigenLDLTFactor::EigenLDLTFactor(EigenLDLTFactor&&) noexcept = default;
EigenLDLTFactor& EigenLDLTFactor::operator=(EigenLDLTFactor&&) noexcept = default;

void EigenLDLTFactor::factor(const CSRMatrix& K) {
#ifdef CRUCIBLE_HAS_EIGEN
    int n = K.nrows;
    impl_->n = n;
    std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(K.values.size());
    for (int i = 0; i < n; ++i) {
        for (int k = K.row_ptr[i]; k < K.row_ptr[i + 1]; ++k) {
            triplets.emplace_back(i, K.col_ind[k], K.values[k]);
        }
    }
    Eigen::SparseMatrix<double> A(n, n);
    A.setFromTriplets(triplets.begin(), triplets.end());
    A.makeCompressed();

    impl_->solver.compute(A);
    if (impl_->solver.info() != Eigen::Success) {
        throw std::runtime_error("EigenLDLTFactor::factor: factorization failed");
    }
    {
        const auto& D = impl_->solver.vectorD();
        double dmax = 0.0, dmin = 1e300;
        for (Eigen::Index i = 0; i < D.size(); ++i) {
            double di = std::abs(D[i]);
            dmax = std::max(dmax, di);
            dmin = std::min(dmin, di);
        }
        if (!(dmax > 0.0) || dmin <= 1e-12 * dmax) {
            throw std::runtime_error("EigenLDLTFactor::factor: matrix is singular or not SPD (near-zero LDLT pivot)");
        }
    }
#else
    (void)K;
    throw std::runtime_error("Eigen3 backend not enabled (rebuild with CRUCIBLE_ENABLE_EIGEN=ON)");
#endif
}

std::vector<double> EigenLDLTFactor::solve(const std::vector<double>& b) const {
#ifdef CRUCIBLE_HAS_EIGEN
    if (static_cast<int>(b.size()) != impl_->n) {
        throw std::runtime_error("EigenLDLTFactor::solve: dimension mismatch");
    }
    Eigen::VectorXd rhs(impl_->n);
    for (int i = 0; i < impl_->n; ++i) rhs[i] = b[i];
    Eigen::VectorXd sol = impl_->solver.solve(rhs);
    if (impl_->solver.info() != Eigen::Success) {
        throw std::runtime_error("EigenLDLTFactor::solve: back-substitution failed");
    }
    std::vector<double> x(impl_->n);
    for (int i = 0; i < impl_->n; ++i) x[i] = sol[i];
    return x;
#else
    (void)b;
    throw std::runtime_error("Eigen3 backend not enabled (rebuild with CRUCIBLE_ENABLE_EIGEN=ON)");
#endif
}

namespace vtk_export {

void write_vtu(
    const std::string& filepath,
    const Mesh& m,
    const std::vector<double>& u,
    const std::vector<postprocess::ElementStress>& stresses,
    const std::vector<double>& temperature) {

    std::ofstream f(filepath);
    if (!f.is_open()) {
        throw std::runtime_error("Cannot open VTU file for writing: " + filepath);
    }

    const int n_pts = m.num_nodes();
    const int n_cells = m.num_quads() + m.num_quad8s() + m.num_tris() +
                        m.num_bars() + m.num_hexes() + m.num_tets() + m.num_tet10s();
    const int dim = m.effective_dim();

    f << "<?xml version=\"1.0\"?>\n";
    f << "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n";
    f << "  <UnstructuredGrid>\n";
    f << "    <Piece NumberOfPoints=\"" << n_pts << "\" NumberOfCells=\"" << n_cells << "\">\n";

    // PointData
    bool has_disp = (static_cast<int>(u.size()) == n_pts * dim);
    bool has_temp = (static_cast<int>(temperature.size()) == n_pts);
    if (has_disp || has_temp) {
        f << "      <PointData"
          << (has_disp ? " Vectors=\"Displacement\"" : "")
          << (has_temp ? " Scalars=\"Temperature\"" : "")
          << ">\n";
        if (has_disp) {
            f << "        <DataArray type=\"Float64\" Name=\"Displacement\" NumberOfComponents=\"3\" format=\"ascii\">\n";
            f << std::scientific << std::setprecision(8);
            for (int i = 0; i < n_pts; ++i) {
                double ux = u[m.dof_index(i, 0)];
                double uy = u[m.dof_index(i, 1)];
                double uz = (dim == 3) ? u[m.dof_index(i, 2)] : 0.0;
                f << "          " << ux << " " << uy << " " << uz << "\n";
            }
            f << "        </DataArray>\n";
        }
        if (has_temp) {
            f << "        <DataArray type=\"Float64\" Name=\"Temperature\" format=\"ascii\">\n";
            f << std::fixed << std::setprecision(6);
            for (int i = 0; i < n_pts; ++i) {
                f << "          " << temperature[i] << "\n";
            }
            f << "        </DataArray>\n";
        }
        f << "      </PointData>\n";
    }

    // CellData
    bool has_stresses = (static_cast<int>(stresses.size()) == n_cells && n_cells > 0);
    bool has_mat_ids = (static_cast<int>(m.element_material_ids.size()) == n_cells && n_cells > 0);
    if (has_stresses || has_mat_ids) {
        f << "      <CellData" << (has_stresses ? " Scalars=\"VonMises\"" : " Scalars=\"MaterialID\"") << ">\n";
        if (has_stresses) {
            auto write_scalar = [&](const char* name, auto getter) {
                f << "        <DataArray type=\"Float64\" Name=\"" << name << "\" format=\"ascii\">\n";
                f << std::scientific << std::setprecision(6);
                for (int e = 0; e < n_cells; ++e) {
                    f << "          " << getter(stresses[e]) << "\n";
                }
                f << "        </DataArray>\n";
            };
            write_scalar("VonMises", [](const postprocess::ElementStress& s) { return s.von_mises; });
            write_scalar("SigmaXX", [](const postprocess::ElementStress& s) { return s.sigma_xx; });
            write_scalar("SigmaYY", [](const postprocess::ElementStress& s) { return s.sigma_yy; });
            write_scalar("SigmaZZ", [](const postprocess::ElementStress& s) { return s.sigma_zz; });
            write_scalar("SigmaXY", [](const postprocess::ElementStress& s) { return s.sigma_xy; });
        }
        if (has_mat_ids) {
            f << "        <DataArray type=\"Int32\" Name=\"MaterialID\" format=\"ascii\">\n";
            for (int e = 0; e < n_cells; ++e) {
                f << "          " << m.element_material_ids[e] << "\n";
            }
            f << "        </DataArray>\n";
        }
        f << "      </CellData>\n";
    }

    // Points
    f << "      <Points>\n";
    f << "        <DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n";
    f << std::fixed << std::setprecision(8);
    for (int i = 0; i < n_pts; ++i) {
        f << "          " << m.nodes[i].x << " " << m.nodes[i].y << " " << m.nodes[i].z << "\n";
    }
    f << "        </DataArray>\n";
    f << "      </Points>\n";

    // Cells
    f << "      <Cells>\n";
    f << "        <DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">\n";
    std::vector<int> offsets;
    std::vector<int> types;
    offsets.reserve(n_cells);
    types.reserve(n_cells);
    int off = 0;

    for (const auto& e : m.quad_elements) {
        f << "          " << e[0] << " " << e[1] << " " << e[2] << " " << e[3] << "\n";
        off += 4; offsets.push_back(off); types.push_back(9);   // VTK_QUAD
    }
    for (const auto& e : m.quad8_elements) {
        f << "          " << e[0] << " " << e[1] << " " << e[2] << " " << e[3]
          << " " << e[4] << " " << e[5] << " " << e[6] << " " << e[7] << "\n";
        off += 8; offsets.push_back(off); types.push_back(23);  // VTK_QUADRATIC_QUAD
    }
    for (const auto& e : m.tri_elements) {
        f << "          " << e[0] << " " << e[1] << " " << e[2] << "\n";
        off += 3; offsets.push_back(off); types.push_back(5);   // VTK_TRIANGLE
    }
    for (const auto& e : m.bar_elements) {
        f << "          " << e[0] << " " << e[1] << "\n";
        off += 2; offsets.push_back(off); types.push_back(3);   // VTK_LINE
    }
    for (const auto& e : m.hex_elements) {
        f << "          " << e[0] << " " << e[1] << " " << e[2] << " " << e[3]
          << " " << e[4] << " " << e[5] << " " << e[6] << " " << e[7] << "\n";
        off += 8; offsets.push_back(off); types.push_back(12);  // VTK_HEXAHEDRON
    }
    for (const auto& e : m.tet_elements) {
        f << "          " << e[0] << " " << e[1] << " " << e[2] << " " << e[3] << "\n";
        off += 4; offsets.push_back(off); types.push_back(10);  // VTK_TETRA
    }
    for (const auto& e : m.tet10_elements) {
        f << "          " << e[0] << " " << e[1] << " " << e[2] << " " << e[3]
          << " " << e[4] << " " << e[5] << " " << e[6] << " " << e[7]
          << " " << e[8] << " " << e[9] << "\n";
        off += 10; offsets.push_back(off); types.push_back(24);  // VTK_QUADRATIC_TETRA
    }
    f << "        </DataArray>\n";

    f << "        <DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">\n          ";
    for (int v : offsets) f << v << " ";
    f << "\n        </DataArray>\n";

    f << "        <DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">\n          ";
    for (int t : types) f << t << " ";
    f << "\n        </DataArray>\n";

    f << "      </Cells>\n";
    f << "    </Piece>\n";
    f << "  </UnstructuredGrid>\n";
    f << "</VTKFile>\n";
}

}  // namespace vtk_export

namespace gmsh_io {

namespace {
constexpr size_t MAX_GMSH_NODES = 5000000;
constexpr size_t MAX_GMSH_ELEMENTS = 10000000;
constexpr size_t MAX_GMSH_ENTITIES = 2000000;
constexpr size_t MAX_GMSH_BLOCKS = 1000000;
}

Mesh load_msh(const std::string& filepath) {
    std::ifstream in(filepath);
    if (!in.is_open()) {
        throw std::runtime_error("gmsh_io::load_msh: cannot open " + filepath);
    }

    Mesh m;
    m.dim = 3;
    std::vector<std::array<int, 3>> all_tris;
    std::unordered_map<int, long long> type_counts;

    // (dim, physicalTag) -> physicalName
    std::map<std::pair<int, int>, std::string> phys_names;
    // (dim, entityTag) -> list of physicalTags
    std::map<std::pair<int, int>, std::vector<int>> entity_phys;
    // Gmsh node tag -> 0-based index in m.nodes
    std::unordered_map<size_t, int> node_map;

    std::string line;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();

        if (line == "$MeshFormat") {
            std::string fmt;
            std::getline(in, fmt);
            std::istringstream iss(fmt);
            double ver = 0.0;
            int file_type = 0, data_size = 0;
            iss >> ver >> file_type >> data_size;
            if (ver < 4.0 || file_type != 0) {
                throw std::runtime_error("gmsh_io::load_msh: only ASCII MSH v4.x is supported");
            }
            while (std::getline(in, line) && line.rfind("$EndMeshFormat", 0) != 0) {}
        } else if (line == "$PhysicalNames") {
            int n_names = 0;
            in >> n_names;
            std::getline(in, line);
            for (int i = 0; i < n_names; ++i) {
                std::getline(in, line);
                std::istringstream iss(line);
                int dim = 0, tag = 0;
                iss >> dim >> tag;
                std::string name;
                std::getline(iss, name);
                size_t q1 = name.find('"');
                size_t q2 = name.rfind('"');
                if (q1 != std::string::npos && q2 != std::string::npos && q2 > q1) {
                    name = name.substr(q1 + 1, q2 - q1 - 1);
                }
                phys_names[{dim, tag}] = name;
            }
            while (std::getline(in, line) && line.rfind("$EndPhysicalNames", 0) != 0) {}
        } else if (line == "$Entities") {
            size_t np = 0, nc = 0, ns = 0, nv = 0;
            in >> np >> nc >> ns >> nv;
            if (!in || np > MAX_GMSH_ENTITIES || nc > MAX_GMSH_ENTITIES ||
                ns > MAX_GMSH_ENTITIES || nv > MAX_GMSH_ENTITIES) {
                throw std::runtime_error(
                    "gmsh_io::load_msh: declared entity count exceeds safety limit");
            }

            auto read_entity_block = [&](int dim, size_t count) {
                for (size_t i = 0; i < count; ++i) {
                    int tag = 0;
                    in >> tag;
                    int nbbox = (dim == 0) ? 3 : 6;
                    for (int b = 0; b < nbbox; ++b) {
                        double tmp = 0.0;
                        in >> tmp;
                    }
                    size_t n_phys = 0;
                    in >> n_phys;
                    std::vector<int> ptags(n_phys);
                    for (size_t p = 0; p < n_phys; ++p) in >> ptags[p];
                    if (!ptags.empty()) entity_phys[{dim, tag}] = std::move(ptags);
                    if (dim > 0) {
                        size_t n_bnd = 0;
                        in >> n_bnd;
                        for (size_t b = 0; b < n_bnd; ++b) {
                            int btag = 0;
                            in >> btag;
                        }
                    }
                }
            };

            read_entity_block(0, np);
            read_entity_block(1, nc);
            read_entity_block(2, ns);
            read_entity_block(3, nv);
            while (std::getline(in, line) && line.rfind("$EndEntities", 0) != 0) {}
        } else if (line == "$Nodes") {
            size_t num_blocks = 0, num_nodes = 0, min_tag = 0, max_tag = 0;
            in >> num_blocks >> num_nodes >> min_tag >> max_tag;
            if (!in || num_blocks > MAX_GMSH_BLOCKS || num_nodes > MAX_GMSH_NODES) {
                throw std::runtime_error(
                    "gmsh_io::load_msh: declared node count or block count exceeds safety limit");
            }
            m.nodes.reserve(num_nodes);
            node_map.reserve(num_nodes);

            for (size_t b = 0; b < num_blocks; ++b) {
                int edim = 0, etag = 0, param = 0;
                size_t n_in_block = 0;
                in >> edim >> etag >> param >> n_in_block;
                if (!in || n_in_block > MAX_GMSH_NODES) {
                    throw std::runtime_error(
                        "gmsh_io::load_msh: node block exceeds safety limit");
                }
                std::vector<size_t> tags(n_in_block);
                for (size_t i = 0; i < n_in_block; ++i) in >> tags[i];
                if (!in) {
                    throw std::runtime_error("gmsh_io::load_msh: truncated or malformed node tags");
                }
                for (size_t i = 0; i < n_in_block; ++i) {
                    double x = 0.0, y = 0.0, z = 0.0;
                    in >> x >> y >> z;
                    if (!in) {
                        throw std::runtime_error("gmsh_io::load_msh: truncated or malformed node coordinates");
                    }
                    if (param != 0) {
                        for (int p = 0; p < edim; ++p) {
                            double uv = 0.0;
                            in >> uv;
                            if (!in) {
                                throw std::runtime_error("gmsh_io::load_msh: truncated node parameters");
                            }
                        }
                    }
                    int idx = static_cast<int>(m.nodes.size());
                    m.nodes.push_back({x, y, z});
                    node_map[tags[i]] = idx;
                }
            }
            while (std::getline(in, line) && line.rfind("$EndNodes", 0) != 0) {}
        } else if (line == "$Elements") {
            size_t num_blocks = 0, num_elems = 0, min_tag = 0, max_tag = 0;
            in >> num_blocks >> num_elems >> min_tag >> max_tag;
            if (!in || num_blocks > MAX_GMSH_BLOCKS || num_elems > MAX_GMSH_ELEMENTS) {
                throw std::runtime_error(
                    "gmsh_io::load_msh: declared element count or block count exceeds safety limit");
            }

            auto nodes_per_type = [](int etype) -> int {
                switch (etype) {
                    case 1:  return 2;   // 2-node line
                    case 2:  return 3;   // 3-node triangle
                    case 3:  return 4;   // 4-node quad
                    case 4:  return 4;   // 4-node tetrahedron
                    case 5:  return 8;   // 8-node hexahedron
                    case 8:  return 3;   // 3-node 2nd-order line
                    case 9:  return 6;   // 6-node 2nd-order triangle
                    case 11: return 10;  // 10-node 2nd-order tetrahedron
                    case 15: return 1;   // 1-node point
                    default: return 0;
                }
            };

            for (size_t b = 0; b < num_blocks; ++b) {
                int edim = 0, etag = 0, etype = 0;
                size_t n_in_block = 0;
                in >> edim >> etag >> etype >> n_in_block;
                if (!in || n_in_block > MAX_GMSH_ELEMENTS) {
                    throw std::runtime_error(
                        "gmsh_io::load_msh: element block exceeds safety limit");
                }
                type_counts[etype] += static_cast<long long>(n_in_block);
                int nn = nodes_per_type(etype);

                std::vector<std::string> group_names;
                auto ep_it = entity_phys.find({edim, etag});
                if (ep_it != entity_phys.end()) {
                    for (int ptag : ep_it->second) {
                        auto pn_it = phys_names.find({edim, ptag});
                        if (pn_it != phys_names.end()) {
                            group_names.push_back(pn_it->second);
                        }
                    }
                }

                for (size_t i = 0; i < n_in_block; ++i) {
                    size_t elem_tag = 0;
                    in >> elem_tag;
                    if (!in) {
                        throw std::runtime_error("gmsh_io::load_msh: truncated or malformed element block");
                    }
                    if (nn == 0) {
                        std::string rest;
                        std::getline(in, rest);
                        continue;
                    }
                    std::vector<int> conn(nn);
                    for (int k = 0; k < nn; ++k) {
                        size_t ntag = 0;
                        in >> ntag;
                        if (!in) {
                            throw std::runtime_error("gmsh_io::load_msh: truncated element connectivity");
                        }
                        conn[k] = node_map.at(ntag);
                    }

                    if (etype == 1) {
                        for (const auto& gname : group_names) {
                            m.node_sets[gname].push_back(conn[0]);
                            m.node_sets[gname].push_back(conn[1]);
                        }
                    } else if (etype == 2 || etype == 9) {
                        if (etype == 2) all_tris.push_back({conn[0], conn[1], conn[2]});
                        for (const auto& gname : group_names) {
                            m.surface_sets[gname].push_back(conn);
                            for (int nid : conn) m.node_sets[gname].push_back(nid);
                        }
                    } else if (etype == 4) {
                        int idx = static_cast<int>(m.tet_elements.size());
                        m.tet_elements.push_back({conn[0], conn[1], conn[2], conn[3]});
                        for (const auto& gname : group_names) {
                            m.volume_sets[gname].push_back(idx);
                        }
                    } else if (etype == 11) {
                        // Convert Gmsh T10 ordering (8=(2-3), 9=(1-3)) to VTK/Abaqus (8=(1-3), 9=(2-3))
                        std::swap(conn[8], conn[9]);
                        int idx = static_cast<int>(m.tet10_elements.size());
                        m.tet10_elements.push_back({
                            conn[0], conn[1], conn[2], conn[3], conn[4],
                            conn[5], conn[6], conn[7], conn[8], conn[9]
                        });
                        m.element_entity_tags.push_back(etag);
                        for (const auto& gname : group_names) {
                            m.volume_sets[gname].push_back(idx);
                        }
                    } else if (etype == 5) {
                        int idx = static_cast<int>(m.hex_elements.size());
                        m.hex_elements.push_back({
                            conn[0], conn[1], conn[2], conn[3],
                            conn[4], conn[5], conn[6], conn[7]
                        });
                        for (const auto& gname : group_names) {
                            m.volume_sets[gname].push_back(idx);
                        }
                    }
                }
            }
            while (std::getline(in, line) && line.rfind("$EndElements", 0) != 0) {}
        }
    }

    // Deduplicate node_sets
    for (auto& kv : m.node_sets) {
        auto& vec = kv.second;
        std::sort(vec.begin(), vec.end());
        vec.erase(std::unique(vec.begin(), vec.end()), vec.end());
    }

    const bool has_volume = !m.tet_elements.empty() || !m.tet10_elements.empty() ||
                            !m.hex_elements.empty();
    if (!has_volume && !all_tris.empty()) {
        // A 2D triangular Gmsh mesh: triangles are bulk elements, not just faces.
        m.tri_elements = all_tris;
        m.dim = 2;
    } else if (has_volume) {
        m.dim = 3;
    }

    // Record every element type that was not consumed as supported geometry.
    auto note_skipped = [&](int etype, long long count) {
        if (count <= 0) return;
        m.skipped_element_counts[etype] += count;
    };
    for (const auto& kv : type_counts) {
        const int t = kv.first;
        const long long n = kv.second;
        if (t == 1) continue;                 // physical lines -> node sets
        if (t == 2) {
            if (!has_volume) continue;        // 2D bulk triangles
            // 1D/2D surface triangles in a 3D mesh are boundary faces, not bulk.
            continue;
        }
        if (t == 9 && has_volume) continue;   // 6-node triangular surface faces
        if (t == 4 || t == 5 || t == 11) continue;
        note_skipped(t, n);
    }
    for (const auto& kv : m.skipped_element_counts) {
        m.loader_warnings.push_back(
            "skipped " + std::to_string(kv.second) + " elements of Gmsh type " +
            std::to_string(kv.first) + " (unsupported by CrucibleFEA)");
    }

    return m;
}

}  // namespace gmsh_io
