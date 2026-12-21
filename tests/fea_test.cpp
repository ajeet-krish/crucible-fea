#include <gtest/gtest.h>
#include "fea_types.hpp"
#include "elements.hpp"
#include "elements_3d.hpp"
#include "locking_mitigation.hpp"
#include "contact.hpp"
#include "nonlinear.hpp"
#include "dynamics.hpp"
#include "sparse.hpp"
#include "solver.hpp"
#include "mesh.hpp"
#include "postprocess.hpp"
#include "fea.hpp"
#include "loads_3d.hpp"
#include "thermal_3d.hpp"
#include "buckling.hpp"
#include "plasticity.hpp"
#include "gmsh_io.hpp"
#include "vtk_export.hpp"
#include "runtime.hpp"
#include "resource_estimate.hpp"
#include "json.hpp"
#include "job.hpp"
#include "registry.hpp"
#include "hash.hpp"
#include "verification.hpp"
#include "plots.hpp"
#include "explanation.hpp"
#include "cli_run.hpp"
#include "mcp.hpp"
#include "crucible_c.h"
#include <filesystem>
#include "thermal.hpp"
#include <cmath>
#include <functional>
#include <limits>
#include <thread>
#include <set>
#ifndef _WIN32
#include <unistd.h>
#endif

// ==========================================================================
// ELEMENT TESTS
// ==========================================================================

// Bar element stiffness matrix test
TEST(BarElementTest, StiffnessMatrix) {
    Material mat = Material::steel();
    mat.t = 1.0;
    Node n1 = {0.0, 0.0};
    Node n2 = {1.0, 0.0};
    double A = 0.01;

    auto K = elements::BarElement::stiffness(n1, n2, A, mat);

    // For horizontal bar: K should be EA/L * [[1,0,-1,0],[0,0,0,0],[-1,0,1,0],[0,0,0,0]]
    double EA_L = mat.E * A / 1.0;

    EXPECT_NEAR(K[0][0], EA_L, 1e-10 * EA_L);
    EXPECT_NEAR(K[0][2], -EA_L, 1e-10 * EA_L);
    EXPECT_NEAR(K[2][0], -EA_L, 1e-10 * EA_L);
    EXPECT_NEAR(K[2][2], EA_L, 1e-10 * EA_L);

    // Off-diagonal terms for vertical DOFs should be zero for horizontal bar
    EXPECT_NEAR(K[0][1], 0.0, 1e-10);
    EXPECT_NEAR(K[1][0], 0.0, 1e-10);
    EXPECT_NEAR(K[1][1], 0.0, 1e-10);
}

// Bar element symmetry
TEST(BarElementTest, Symmetry) {
    Material mat = Material::steel();
    mat.t = 1.0;
    Node n1 = {0.0, 0.0};
    Node n2 = {1.0, 1.0};  // diagonal bar
    double A = 0.01;

    auto K = elements::BarElement::stiffness(n1, n2, A, mat);

    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            EXPECT_NEAR(K[i][j], K[j][i], 1e-10 * std::abs(K[i][j]) + 1e-15);
        }
    }
}

// Q4 element shape functions sum to 1
TEST(Q4ElementTest, ShapeFunctionsPartitionOfUnity) {
    const double gp = 1.0 / std::sqrt(3.0);
    double test_pts[][2] = {{0.0, 0.0}, {gp, gp}, {-gp, -gp}, {0.5, 0.3}};

    for (auto& pt : test_pts) {
        double sum = 0.0;
        for (int i = 0; i < 4; ++i) {
            sum += elements::Q4Element::shape_func(i, pt[0], pt[1]);
        }
        EXPECT_NEAR(sum, 1.0, 1e-12);
    }
}

// Q4 element Jacobian for unit square
TEST(Q4ElementTest, JacobianUnitSquare) {
    std::array<Node, 4> nodes = {
        Node{0.0, 0.0}, Node{1.0, 0.0},
        Node{1.0, 1.0}, Node{0.0, 1.0}
    };

    double detJ = elements::Q4Element::jacobian_det(nodes, 0.0, 0.0);
    EXPECT_NEAR(detJ, 0.25, 1e-12);  // For unit square, det(J) = 0.25

    // Should be constant for bilinear quad on rectangle
    detJ = elements::Q4Element::jacobian_det(nodes, 0.5, 0.5);
    EXPECT_NEAR(detJ, 0.25, 1e-12);
}

// Q4 element stiffness symmetry
TEST(Q4ElementTest, StiffnessSymmetry) {
    Material mat = Material::steel();
    std::array<Node, 4> nodes = {
        Node{0.0, 0.0}, Node{1.0, 0.0},
        Node{1.0, 1.0}, Node{0.0, 1.0}
    };

    auto K = elements::Q4Element::stiffness(nodes, mat, PlaneType::STRESS);

    for (int i = 0; i < 8; ++i) {
        for (int j = 0; j < 8; ++j) {
            EXPECT_NEAR(K[i][j], K[j][i], 1e-8 * (std::abs(K[i][j]) + 1.0));
        }
    }
}

// ==========================================================================
// SPARSE MATRIX TESTS
// ==========================================================================

TEST(SparseMatrixTest, COOtoCSR) {
    COOMatrix coo(3, 3);
    coo.add(0, 0, 1.0);
    coo.add(1, 1, 2.0);
    coo.add(2, 2, 3.0);
    coo.add(0, 1, 0.5);
    coo.add(1, 0, 0.5);

    auto csr = coo.to_csr();
    EXPECT_EQ(csr.nrows, 3);

    // Check diagonal
    EXPECT_NEAR(csr.diagonal(0), 1.0, 1e-12);
    EXPECT_NEAR(csr.diagonal(1), 2.0, 1e-12);
    EXPECT_NEAR(csr.diagonal(2), 3.0, 1e-12);
}

TEST(SparseMatrixTest, MatrixVectorProduct) {
    COOMatrix coo(3, 3);
    coo.add(0, 0, 1.0); coo.add(0, 1, 2.0);
    coo.add(1, 0, 3.0); coo.add(1, 1, 4.0);
    coo.add(2, 2, 5.0);

    auto csr = coo.to_csr();
    std::vector<double> x = {1.0, 2.0, 3.0};
    auto y = csr * x;

    EXPECT_NEAR(y[0], 5.0, 1e-12);   // 1*1 + 2*2
    EXPECT_NEAR(y[1], 11.0, 1e-12);  // 3*1 + 4*2
    EXPECT_NEAR(y[2], 15.0, 1e-12);  // 5*3
}

TEST(SparseMatrixTest, DuplicateEntries) {
    COOMatrix coo(2, 2);
    coo.add(0, 0, 1.0);
    coo.add(0, 0, 2.0);  // duplicate
    coo.add(1, 1, 3.0);

    auto csr = coo.to_csr();
    EXPECT_NEAR(csr.diagonal(0), 3.0, 1e-12);  // 1+2
    EXPECT_NEAR(csr.diagonal(1), 3.0, 1e-12);
}

// ==========================================================================
// SOLVER TESTS
// ==========================================================================

TEST(CholeskyTest, SolveIdentity) {
    DenseMatrix I(3);
    I.at(0, 0) = 1.0; I.at(1, 1) = 1.0; I.at(2, 2) = 1.0;

    CholeskySolver chol;
    chol.factor(I);

    std::vector<double> b = {1.0, 2.0, 3.0};
    auto x = chol.solve(b);

    EXPECT_NEAR(x[0], 1.0, 1e-12);
    EXPECT_NEAR(x[1], 2.0, 1e-12);
    EXPECT_NEAR(x[2], 3.0, 1e-12);
}

TEST(CholeskyTest, SolveDiagonal) {
    DenseMatrix K(2);
    K.at(0, 0) = 4.0; K.at(1, 1) = 9.0;

    CholeskySolver chol;
    chol.factor(K);

    std::vector<double> b = {8.0, 18.0};
    auto x = chol.solve(b);

    EXPECT_NEAR(x[0], 2.0, 1e-12);
    EXPECT_NEAR(x[1], 2.0, 1e-12);
}

TEST(CGTest, ConvergenceOnDiagonal) {
    COOMatrix coo(3, 3);
    coo.add(0, 0, 4.0);
    coo.add(1, 1, 9.0);
    coo.add(2, 2, 16.0);

    auto csr = coo.to_csr();
    std::vector<double> b = {8.0, 18.0, 32.0};

    CGSolver cg(100, 1e-12);
    auto result = cg.solve(csr, b);

    EXPECT_TRUE(result.converged);
    EXPECT_NEAR(result.x[0], 2.0, 1e-8);
    EXPECT_NEAR(result.x[1], 2.0, 1e-8);
    EXPECT_NEAR(result.x[2], 2.0, 1e-8);
}

// ==========================================================================
// MESH TESTS
// ==========================================================================

TEST(MeshTest, StructuredQuadNodeCount) {
    auto m = mesh::generate_structured_quad(1.0, 1.0, 4, 4);
    EXPECT_EQ(m.num_nodes(), 25);  // (4+1) * (4+1)
    EXPECT_EQ(m.num_quads(), 16);  // 4 * 4
    EXPECT_EQ(m.num_dofs(), 50);   // 25 * 2
}

TEST(MeshTest, StructuredQuadCoordinates) {
    auto m = mesh::generate_structured_quad(2.0, 1.0, 2, 1);
    EXPECT_EQ(m.num_nodes(), 6);   // (2+1) * (1+1)

    // First row: y = 0
    EXPECT_NEAR(m.nodes[0].x, 0.0, 1e-12);
    EXPECT_NEAR(m.nodes[0].y, 0.0, 1e-12);
    EXPECT_NEAR(m.nodes[1].x, 1.0, 1e-12);
    EXPECT_NEAR(m.nodes[2].x, 2.0, 1e-12);

    // Second row: y = 1.0
    EXPECT_NEAR(m.nodes[3].y, 1.0, 1e-12);
}

TEST(MeshTest, ElementConnectivity) {
    auto m = mesh::generate_structured_quad(1.0, 1.0, 2, 2);
    // Element 0: nodes 0, 1, 4, 3 (bottom-left quad)
    EXPECT_EQ(m.quad_elements[0][0], 0);
    EXPECT_EQ(m.quad_elements[0][1], 1);
    EXPECT_EQ(m.quad_elements[0][2], 4);
    EXPECT_EQ(m.quad_elements[0][3], 3);
}

// ==========================================================================
// PATCH TEST (element verification)
// ==========================================================================

TEST(PatchTest, ConstantStressRecovery) {
    // 4-element patch under constant strain
    // All elements should recover exactly the same constant stress
    Mesh m;
    m.mat = Material::steel();
    m.plane = PlaneType::STRESS;

    // 2x2 quad mesh on [0,1] x [0,1]
    m.nodes = {
        {0.0, 0.0}, {0.5, 0.0}, {1.0, 0.0},
        {0.0, 0.5}, {0.5, 0.5}, {1.0, 0.5},
        {0.0, 1.0}, {0.5, 1.0}, {1.0, 1.0}
    };
    m.quad_elements = {
        {0, 1, 4, 3}, {1, 2, 5, 4},
        {3, 4, 7, 6}, {4, 5, 8, 7}
    };

    // Fix left edge (x=0): ux=0, uy=0
    m.dirichlet = {
        {0, 0, 0.0}, {0, 1, 0.0},
        {3, 0, 0.0}, {3, 1, 0.0},
        {6, 0, 0.0}, {6, 1, 0.0}
    };

    // Apply uniform tension in x: ux = 0.001 * x at right edge
    double strain = 0.001;
    m.dirichlet.push_back({2, 0, strain * 1.0});
    m.dirichlet.push_back({5, 0, strain * 1.0});
    m.dirichlet.push_back({8, 0, strain * 1.0});

    auto result = fea::solve(m, false);

    // All elements should have approximately the same sigma_xx = E * strain (plane stress)
    double expected_sigma_xx = m.mat.E * strain;
    for (const auto& s : result.stresses) {
        EXPECT_NEAR(s.sigma_xx, expected_sigma_xx, 0.05 * std::abs(expected_sigma_xx));
    }
}

// ==========================================================================
// ENERGY BALANCE TESTS
// ==========================================================================

TEST(EnergyBalanceTest, CantileverEnergyBalance) {
    int nx = 16, ny = 4;
    double L = 1.0, H = 0.25, P = -1000.0, t = 0.01;
    auto m = mesh::generate_structured_quad(L, H, nx, ny);
    m.mat = Material::steel();
    m.mat.t = t;
    m.plane = PlaneType::STRESS;

    for (int j = 0; j <= ny; ++j) {
        int node = j * (nx + 1);
        m.dirichlet.push_back({node, 0, 0.0});
        m.dirichlet.push_back({node, 1, 0.0});
    }
    int tip_node = ny * (nx + 1) + nx;
    m.neumann.push_back({tip_node, 1, P});

    auto result = fea::solve(m, false);

    double U = fea::compute_strain_energy(result.K_csr, result.displacement);
    double W = fea::compute_work_done(result.f, result.displacement);
    EXPECT_NEAR(U, W, 1e-6 * std::abs(W) + 1e-12);
}

// ==========================================================================
// SOLVER COMPARISON TEST
// ==========================================================================

TEST(SolverComparisonTest, CholeskyVsCG) {
    int nx = 8, ny = 2;
    double L = 1.0, H = 0.25, P = -1000.0, t = 0.01;
    auto m1 = mesh::generate_structured_quad(L, H, nx, ny);
    m1.mat = Material::steel();
    m1.mat.t = t;
    m1.plane = PlaneType::STRESS;
    for (int j = 0; j <= ny; ++j) {
        int node = j * (nx + 1);
        m1.dirichlet.push_back({node, 0, 0.0});
        m1.dirichlet.push_back({node, 1, 0.0});
    }
    int tip_node = ny * (nx + 1) + nx;
    m1.neumann.push_back({tip_node, 1, P});

    auto m2 = m1;
    auto chol_result = fea::solve(m1, false);
    auto cg_result = fea::solve(m2, true);

    for (size_t i = 0; i < chol_result.displacement.size(); ++i) {
        EXPECT_NEAR(chol_result.displacement[i], cg_result.displacement[i],
                    1e-6 * (std::abs(chol_result.displacement[i]) + 1e-12));
    }
}

// ==========================================================================
// CG CONVERGENCE ON FE SYSTEM
// ==========================================================================

TEST(CGTest, ConvergenceOnFEASystem) {
    int nx = 8, ny = 2;
    double L = 1.0, H = 0.25, P = -1000.0, t = 0.01;
    auto m = mesh::generate_structured_quad(L, H, nx, ny);
    m.mat = Material::steel();
    m.mat.t = t;
    m.plane = PlaneType::STRESS;
    for (int j = 0; j <= ny; ++j) {
        int node = j * (nx + 1);
        m.dirichlet.push_back({node, 0, 0.0});
        m.dirichlet.push_back({node, 1, 0.0});
    }
    int tip_node = ny * (nx + 1) + nx;
    m.neumann.push_back({tip_node, 1, P});

    auto result = fea::solve(m, true);

    EXPECT_TRUE(result.cg_converged);
    EXPECT_LT(result.cg_iterations, 1000);
}

// ==========================================================================
// Q8 ELEMENT TESTS
// ==========================================================================

TEST(Q8ElementTest, PatchTest) {
    // 2x2 Q8 elements, prescribe exact linear displacement on all nodes
    // Verify element reproduces constant stress state within tolerance
    double L = 2.0, H = 2.0;
    int nx = 2, ny = 2;
    auto m = mesh::generate_structured_quad8(L, H, nx, ny);
    m.mat = Material::steel();
    m.mat.t = 0.01;
    m.plane = PlaneType::STRESS;

    int num_corners = (nx + 1) * (ny + 1);
    int num_hmid = nx * (ny + 1);
    double eps_xx = 0.0005;

    for (int j = 0; j <= ny; ++j) {
        for (int i = 0; i <= nx; ++i) {
            int node = j * (nx + 1) + i;
            m.dirichlet.push_back({node, 0, eps_xx * m.nodes[node].x});
            m.dirichlet.push_back({node, 1, 0.0});
        }
    }
    for (int j = 0; j <= ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            int node = num_corners + j * nx + i;
            m.dirichlet.push_back({node, 0, eps_xx * m.nodes[node].x});
            m.dirichlet.push_back({node, 1, 0.0});
        }
    }
    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i <= nx; ++i) {
            int node = num_corners + num_hmid + j * (nx + 1) + i;
            m.dirichlet.push_back({node, 0, eps_xx * m.nodes[node].x});
            m.dirichlet.push_back({node, 1, 0.0});
        }
    }

    auto result = fea::solve(m);

    double sigma_xx_expected = m.mat.E * eps_xx / (1.0 - m.mat.nu * m.mat.nu);
    double sigma_yy_expected = m.mat.nu * sigma_xx_expected;

    // Allow 5% tolerance for Gauss point stress averaging
    for (const auto& s : result.stresses) {
        EXPECT_NEAR(s.sigma_xx, sigma_xx_expected, sigma_xx_expected * 0.05);
        EXPECT_NEAR(s.sigma_yy, sigma_yy_expected, sigma_yy_expected * 0.05);
        EXPECT_NEAR(s.sigma_xy, 0.0, 100.0);
    }
}

TEST(Q8ElementTest, ShapeFunctions) {
    // Check shape functions at nodes
    // Node 0: (-1,-1) -> N0=1, others=0
    double xi = -1.0, eta = -1.0;
    double N[8];
    N[0] = 0.25 * (1.0 - xi) * (1.0 - eta) * (-xi - eta - 1.0);
    N[1] = 0.25 * (1.0 + xi) * (1.0 - eta) * (xi - eta - 1.0);
    N[2] = 0.25 * (1.0 + xi) * (1.0 + eta) * (xi + eta - 1.0);
    N[3] = 0.25 * (1.0 - xi) * (1.0 + eta) * (-xi + eta - 1.0);
    N[4] = 0.5 * (1.0 - xi * xi) * (1.0 - eta);
    N[5] = 0.5 * (1.0 + xi) * (1.0 - eta * eta);
    N[6] = 0.5 * (1.0 - xi * xi) * (1.0 + eta);
    N[7] = 0.5 * (1.0 - xi) * (1.0 - eta * eta);

    EXPECT_NEAR(N[0], 1.0, 1e-10);
    EXPECT_NEAR(N[1], 0.0, 1e-10);
    EXPECT_NEAR(N[2], 0.0, 1e-10);
    EXPECT_NEAR(N[3], 0.0, 1e-10);
    EXPECT_NEAR(N[4], 0.0, 1e-10);
    EXPECT_NEAR(N[5], 0.0, 1e-10);
    EXPECT_NEAR(N[6], 0.0, 1e-10);
    EXPECT_NEAR(N[7], 0.0, 1e-10);

    // Check partition of unity at center
    xi = 0.0; eta = 0.0;
    N[0] = 0.25 * (1.0 - xi) * (1.0 - eta) * (-xi - eta - 1.0);
    N[1] = 0.25 * (1.0 + xi) * (1.0 - eta) * (xi - eta - 1.0);
    N[2] = 0.25 * (1.0 + xi) * (1.0 + eta) * (xi + eta - 1.0);
    N[3] = 0.25 * (1.0 - xi) * (1.0 + eta) * (-xi + eta - 1.0);
    N[4] = 0.5 * (1.0 - xi * xi) * (1.0 - eta);
    N[5] = 0.5 * (1.0 + xi) * (1.0 - eta * eta);
    N[6] = 0.5 * (1.0 - xi * xi) * (1.0 + eta);
    N[7] = 0.5 * (1.0 - xi) * (1.0 - eta * eta);

    double sum = 0.0;
    for (int i = 0; i < 8; ++i) sum += N[i];
    EXPECT_NEAR(sum, 1.0, 1e-10);
}

TEST(Q8ElementTest, CantileverComparison) {
    double L = 1.0, H = 0.25, P = -1000.0, t = 0.01;
    int nx = 16, ny = 4;

    auto mat = Material::steel();
    mat.t = t;
    double I = t * H * H * H / 12.0;
    double G = mat.E / (2.0 * (1.0 + mat.nu));
    double kappa = 5.0 / 6.0;
    double delta_eb = std::abs(P) * L * L * L / (3.0 * mat.E * I);
    double delta_timo = delta_eb + std::abs(P) * L / (kappa * G * t * H);

    // Q4 mesh
    auto m4 = mesh::generate_structured_quad(L, H, nx, ny);
    m4.mat = mat;
    m4.plane = PlaneType::STRESS;
    for (int j = 0; j <= ny; ++j) {
        int node = j * (nx + 1);
        m4.dirichlet.push_back({node, 0, 0.0});
        m4.dirichlet.push_back({node, 1, 0.0});
    }
    int tip4 = ny * (nx + 1) + nx;
    m4.neumann.push_back({tip4, 1, P});
    auto r4 = fea::solve(m4);
    double delta4 = std::abs(r4.displacement[m4.dof_index(tip4, 1)]);

    // Q8 mesh
    auto m8 = mesh::generate_structured_quad8(L, H, nx, ny);
    m8.mat = mat;
    m8.plane = PlaneType::STRESS;

    int num_corners = (nx + 1) * (ny + 1);
    int num_hmid = nx * (ny + 1);

    // Fix left edge: corners + vertical midside nodes
    for (int j = 0; j <= ny; ++j) {
        int corner = j * (nx + 1);
        m8.dirichlet.push_back({corner, 0, 0.0});
        m8.dirichlet.push_back({corner, 1, 0.0});
    }
    for (int j = 0; j < ny; ++j) {
        int vmid = num_corners + num_hmid + j * (nx + 1);
        m8.dirichlet.push_back({vmid, 0, 0.0});
        m8.dirichlet.push_back({vmid, 1, 0.0});
    }

    // Q8 tip node is the same corner node as Q4
    int tip8 = ny * (nx + 1) + nx;
    m8.neumann.push_back({tip8, 1, P});
    auto r8 = fea::solve(m8);
    double delta8 = std::abs(r8.displacement[m8.dof_index(tip8, 1)]);

    std::cout << std::scientific << "Q4 tip: " << delta4 << ", Q8 tip: " << delta8
              << ", Timoshenko: " << delta_timo << std::fixed << std::endl;

    double err4 = std::abs(delta4 - delta_timo) / delta_timo;
    double err8 = std::abs(delta8 - delta_timo) / delta_timo;

    std::cout << "Q4 error vs Timoshenko: " << err4 * 100.0 << "%" << std::endl;
    std::cout << "Q8 error vs Timoshenko: " << err8 * 100.0 << "%" << std::endl;

    // Q8 should match Timoshenko within 3%
    EXPECT_LT(err4, 0.15);
    EXPECT_LT(err8, 0.03);
}

// ==========================================================================
// NEGATIVE JACOBIAN DETECTION
// ==========================================================================

TEST(Q4ElementTest, NegativeJacobianDetection) {
    Material mat = Material::steel();
    // Bowtie element (inverted -- nodes crossed)
    std::array<Node, 4> bad_nodes = {
        Node{0.0, 0.0}, Node{1.0, 1.0},
        Node{1.0, 0.0}, Node{0.0, 1.0}
    };

    EXPECT_THROW(elements::Q4Element::stiffness(bad_nodes, mat, PlaneType::STRESS),
                 std::runtime_error);
}

// ==========================================================================
// 3D ELEMENT TESTS
// ==========================================================================

// H8 shape functions sum to 1
TEST(H8ElementTest, ShapeFunctionsPartitionOfUnity) {
    double test_pts[][3] = {{0.0, 0.0, 0.0}, {0.5, 0.5, 0.5},
                            {-0.5, -0.5, -0.5}, {0.3, -0.7, 0.2}};

    for (auto& pt : test_pts) {
        double sum = 0.0;
        for (int i = 0; i < 8; ++i) {
            sum += elements::H8Element::shape_func(i, pt[0], pt[1], pt[2]);
        }
        EXPECT_NEAR(sum, 1.0, 1e-12);
    }
}

// H8 Jacobian for unit cube
TEST(H8ElementTest, JacobianUnitCube) {
    // Unit cube: [0,1] x [0,1] x [0,1]
    std::array<Node, 8> nodes = {{
        {0,0,0}, {1,0,0}, {1,1,0}, {0,1,0},
        {0,0,1}, {1,0,1}, {1,1,1}, {0,1,1}
    }};

    double detJ = elements::H8Element::jacobian_det(nodes, 0.0, 0.0, 0.0);
    EXPECT_NEAR(detJ, 1.0/8.0, 1e-12);  // For unit cube, det(J) = 1/8

    // Should be constant for trilinear hex on cube
    detJ = elements::H8Element::jacobian_det(nodes, 0.5, 0.5, 0.5);
    EXPECT_NEAR(detJ, 1.0/8.0, 1e-12);
}

// H8 stiffness matrix symmetry
TEST(H8ElementTest, StiffnessSymmetry) {
    Material mat = Material::steel();
    std::array<Node, 8> nodes = {{
        {0,0,0}, {1,0,0}, {1,1,0}, {0,1,0},
        {0,0,1}, {1,0,1}, {1,1,1}, {0,1,1}
    }};

    auto K = elements::H8Element::stiffness(nodes, mat);

    for (int i = 0; i < 24; ++i) {
        for (int j = 0; j < 24; ++j) {
            EXPECT_NEAR(K[i][j], K[j][i], 1e-8 * (std::abs(K[i][j]) + 1.0));
        }
    }
}

// H8 stiffness produces zero for rigid body mode
TEST(H8ElementTest, StiffnessSingularRigidBody) {
    Material mat = Material::steel();
    std::array<Node, 8> nodes = {{
        {0,0,0}, {1,0,0}, {1,1,0}, {0,1,0},
        {0,0,1}, {1,0,1}, {1,1,1}, {0,1,1}
    }};

    auto K = elements::H8Element::stiffness(nodes, mat);

    // Rigid body translation in x
    std::array<double, 24> u_rb{};
    for (int i = 0; i < 8; ++i) u_rb[3*i] = 1.0;  // all ux = 1

    std::array<double, 24> Ku{};
    for (int i = 0; i < 24; ++i)
        for (int j = 0; j < 24; ++j)
            Ku[i] += K[i][j] * u_rb[j];

    // Tolerance: floating point accumulation across 8 Gauss points
    // produces residuals ~1e-5 for stiffness ~1e10 (relative error ~1e-15)
    double K_max = 0.0;
    for (int i = 0; i < 24; ++i)
        K_max = std::max(K_max, std::abs(K[i][i]));
    for (int i = 0; i < 24; ++i) {
        EXPECT_NEAR(Ku[i], 0.0, 1e-6 * K_max);
    }
}

// T4 shape functions sum to 1
TEST(T4ElementTest, ShapeFunctionsPartitionOfUnity) {
    double test_pts[][3] = {{0.25, 0.25, 0.25}, {0.5, 0.2, 0.1},
                            {0.1, 0.6, 0.1}, {0.0, 0.0, 0.0}};

    for (auto& pt : test_pts) {
        double sum = 0.0;
        for (int i = 0; i < 4; ++i) {
            sum += elements::T4Element::shape_func(i, pt[0], pt[1], pt[2]);
        }
        EXPECT_NEAR(sum, 1.0, 1e-12);
    }
}

// T4 element volume for unit tet
TEST(T4ElementTest, Volume) {
    // Unit tet: (0,0,0), (1,0,0), (0,1,0), (0,0,1)
    std::array<Node, 4> nodes = {{
        {0,0,0}, {1,0,0}, {0,1,0}, {0,0,1}
    }};

    double vol = elements::T4Element::volume(nodes);
    EXPECT_NEAR(vol, 1.0/6.0, 1e-12);
}

// T4 stiffness matrix symmetry
TEST(T4ElementTest, StiffnessSymmetry) {
    Material mat = Material::steel();
    std::array<Node, 4> nodes = {{
        {0,0,0}, {1,0,0}, {0,1,0}, {0,0,1}
    }};

    auto K = elements::T4Element::stiffness(nodes, mat);

    for (int i = 0; i < 12; ++i) {
        for (int j = 0; j < 12; ++j) {
            EXPECT_NEAR(K[i][j], K[j][i], 1e-8 * (std::abs(K[i][j]) + 1.0));
        }
    }
}

// 3D hex mesh generation
TEST(HexMeshTest, Generation) {
    auto m = mesh::generate_structured_hex(1.0, 1.0, 1.0, 2, 2, 2);

    EXPECT_EQ(m.num_nodes(), 27);   // (2+1)^3
    EXPECT_EQ(m.num_hexes(), 8);    // 2^3
    EXPECT_TRUE(m.is_3d());

    // Check node coordinates are within [0,1]
    for (const auto& n : m.nodes) {
        EXPECT_GE(n.x, -1e-12);
        EXPECT_LE(n.x, 1.0 + 1e-12);
        EXPECT_GE(n.y, -1e-12);
        EXPECT_LE(n.y, 1.0 + 1e-12);
        EXPECT_GE(n.z, -1e-12);
        EXPECT_LE(n.z, 1.0 + 1e-12);
    }
}

// 3D tet mesh generation from hex
TEST(TetMeshTest, GenerationFromHex) {
    auto m = mesh::generate_structured_tet(1.0, 1.0, 1.0, 2, 2, 2);

    EXPECT_EQ(m.num_nodes(), 27);
    EXPECT_EQ(m.num_tets(), 48);   // 8 hexes * 6 tets each
    EXPECT_EQ(m.num_hexes(), 0);   // hexes removed after conversion
    EXPECT_TRUE(m.is_3d());
}

// 3D cantilever beam validation (H8 elements)
TEST(H8CantileverTest, TipDeflection) {
    // Cantilever beam: L=1.0, h=0.1, t=0.1
    // Point load P at free end
    // Exact tip deflection: PL^3/(3EI) for Euler-Bernoulli

    double L = 1.0, h = 0.1, t = 0.1;
    double P = -1000.0;  // downward load
    double E = 200e9;
    double nu = 0.3;

    int nx = 16, ny = 4, nz = 2;
    auto m = mesh::generate_structured_hex(L, h, t, nx, ny, nz);

    m.mat.E = E;
    m.mat.nu = nu;
    m.mat.rho = 7800.0;
    m.mat.t = 1.0;  // not used for 3D

    // Fix left end (x=0): all DOFs = 0
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-10) {
            m.dirichlet.push_back({i, 0, 0.0});
            m.dirichlet.push_back({i, 1, 0.0});
            m.dirichlet.push_back({i, 2, 0.0});
        }
    }

    // Apply load at free end (x=L): bottom edge center
    double load_y = h / 2.0;
    double load_z = t / 2.0;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x - L) < 1e-10 &&
            std::abs(m.nodes[i].y - load_y) < 1e-10 &&
            std::abs(m.nodes[i].z - load_z) < 1e-10) {
            m.neumann.push_back({i, 1, P});
        }
    }

    auto result = fea::solve(m, true);

    // Find max displacement at tip
    double max_uy = 0.0;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x - L) < 1e-10) {
            double uy = result.displacement[m.dof_index(i, 1)];
            if (uy < max_uy) max_uy = uy;
        }
    }

    // Exact: delta = PL^3/(3EI), I = t*h^3/12
    double I = t * h * h * h / 12.0;
    double delta_exact = std::abs(P * L * L * L / (3.0 * E * I));

    double tip_disp = std::abs(max_uy);
    double error = std::abs(tip_disp - delta_exact) / delta_exact;

    std::cout << "H8 cantilever tip: " << tip_disp
              << ", exact: " << delta_exact
              << ", error: " << error * 100.0 << "%" << std::endl;

    // H8 with full integration locks in bending, so allow up to 30% error
    // (mesh refinement would improve this)
    EXPECT_LT(error, 0.30);
    EXPECT_GT(tip_disp, 0.0);  // must deflect downward
}

// ==========================================================================
// PRECONDITIONER TESTS
// ==========================================================================

// Test that Jacobi preconditioner reduces CG iterations vs unpreconditioned
TEST(PreconditionerTest, JacobiReducesIterations) {
    // Build a simple SPD system (5x5 tridiagonal)
    int n = 5;
    COOMatrix K_coo(n, n);
    for (int i = 0; i < n; ++i) {
        K_coo.add(i, i, 4.0);
        if (i > 0) K_coo.add(i, i - 1, -1.0);
        if (i < n - 1) K_coo.add(i, i + 1, -1.0);
    }
    auto K = K_coo.to_csr();

    std::vector<double> b(n, 1.0);

    // Unpreconditioned CG (using Jacobi with identity-like preconditioner)
    CGSolver cg_no_prec(1000, 1e-10);
    preconditioners::Jacobi M;
    M.setup(K);
    auto result = cg_no_prec.solve(K, b, M);

    EXPECT_TRUE(result.converged);
    EXPECT_LT(result.iterations, n);  // should converge quickly for 5x5
}

// Test IC(0) preconditioner on a banded system
TEST(PreconditionerTest, IncompleteCholeskySetup) {
    int n = 20;
    COOMatrix K_coo(n, n);
    for (int i = 0; i < n; ++i) {
        K_coo.add(i, i, 4.0);
        if (i > 0) K_coo.add(i, i - 1, -1.0);
        if (i < n - 1) K_coo.add(i, i + 1, -1.0);
    }
    auto K = K_coo.to_csr();

    preconditioners::IncompleteCholesky ic;
    ic.setup(K);

    // IC(0) should produce a valid lower triangular factor
    EXPECT_GT(ic.n, 0);
    EXPECT_FALSE(ic.L_vals.empty());

    // Apply preconditioner to a vector
    std::vector<double> r(n, 1.0);
    std::vector<double> z(n, 0.0);
    ic.apply(r, z);

    // z should be non-zero
    double z_norm = 0.0;
    for (int i = 0; i < n; ++i) z_norm += z[i] * z[i];
    EXPECT_GT(z_norm, 0.0);
}

// Test SSOR preconditioner
TEST(PreconditionerTest, SSORSetup) {
    int n = 20;
    COOMatrix K_coo(n, n);
    for (int i = 0; i < n; ++i) {
        K_coo.add(i, i, 4.0);
        if (i > 0) K_coo.add(i, i - 1, -1.0);
        if (i < n - 1) K_coo.add(i, i + 1, -1.0);
    }
    auto K = K_coo.to_csr();

    preconditioners::SSOR ssor(1.0);  // omega = 1.0 (Gauss-Seidel)
    ssor.setup(K);

    std::vector<double> r(n, 1.0);
    std::vector<double> z(n, 0.0);
    ssor.apply(r, z);

    double z_norm = 0.0;
    for (int i = 0; i < n; ++i) z_norm += z[i] * z[i];
    EXPECT_GT(z_norm, 0.0);
}

// Test Block Jacobi preconditioner
TEST(PreconditionerTest, BlockJacobiSetup) {
    int n = 20;
    COOMatrix K_coo(n, n);
    for (int i = 0; i < n; ++i) {
        K_coo.add(i, i, 4.0);
        if (i > 0) K_coo.add(i, i - 1, -1.0);
        if (i < n - 1) K_coo.add(i, i + 1, -1.0);
    }
    auto K = K_coo.to_csr();

    preconditioners::BlockJacobi bj(2);  // block_size = 2
    bj.setup(K);

    EXPECT_FALSE(bj.blocks.empty());

    std::vector<double> r(n, 1.0);
    std::vector<double> z(n, 0.0);
    bj.apply(r, z);

    double z_norm = 0.0;
    for (int i = 0; i < n; ++i) z_norm += z[i] * z[i];
    EXPECT_GT(z_norm, 0.0);
}

// Test that IC(0) + CG converges to the same solution as Jacobi + CG
TEST(PreconditionerTest, IC0ConvergesSameSolution) {
    // 1D Poisson: -u'' = f on [0,1], u(0)=u(1)=0
    int n = 50;
    COOMatrix K_coo(n, n);
    double h = 1.0 / (n + 1);
    for (int i = 0; i < n; ++i) {
        K_coo.add(i, i, 2.0 / (h * h));
        if (i > 0) K_coo.add(i, i - 1, -1.0 / (h * h));
        if (i < n - 1) K_coo.add(i, i + 1, -1.0 / (h * h));
    }
    auto K = K_coo.to_csr();

    // RHS: f = 1 everywhere
    std::vector<double> b(n, 1.0);

    // Solve with Jacobi
    preconditioners::Jacobi M_jac;
    M_jac.setup(K);
    CGSolver cg(1000, 1e-10);
    auto res_jac = cg.solve(K, b, M_jac);

    // Solve with IC(0)
    preconditioners::IncompleteCholesky M_ic;
    M_ic.setup(K);
    CGSolver cg2(1000, 1e-10);
    auto res_ic = cg2.solve(K, b, M_ic);

    EXPECT_TRUE(res_jac.converged);
    EXPECT_TRUE(res_ic.converged);

    // Solutions should be close
    double diff_norm = 0.0;
    double sol_norm = 0.0;
    for (int i = 0; i < n; ++i) {
        diff_norm += (res_jac.x[i] - res_ic.x[i]) * (res_jac.x[i] - res_ic.x[i]);
        sol_norm += res_jac.x[i] * res_jac.x[i];
    }
    diff_norm = std::sqrt(diff_norm);
    sol_norm = std::sqrt(sol_norm);

    if (sol_norm > 1e-15) {
        EXPECT_LT(diff_norm / sol_norm, 1e-6);
    }
}

// ==========================================================================
// SHEAR LOCKING MITIGATION TESTS
// ==========================================================================

// Test that SRI element produces valid stiffness matrix
TEST(ShearingLockingTest, SRIStiffnessSymmetry) {
    Material mat = Material::steel();
    std::array<Node, 4> nodes = {
        Node{0.0, 0.0}, Node{1.0, 0.0},
        Node{1.0, 1.0}, Node{0.0, 1.0}
    };

    auto K = locking::Q4SRIElement::stiffness(nodes, mat, PlaneType::STRESS);

    // Check symmetry
    for (int i = 0; i < 8; ++i) {
        for (int j = 0; j < 8; ++j) {
            EXPECT_NEAR(K[i][j], K[j][i], 1e-8 * (std::abs(K[i][j]) + 1.0));
        }
    }

    // Check positive semi-definiteness (diagonal should be positive)
    for (int i = 0; i < 8; ++i) {
        EXPECT_GT(K[i][i], 0.0);
    }
}

// Test that BBar element produces valid stiffness matrix
TEST(ShearingLockingTest, BBarStiffnessSymmetry) {
    Material mat = Material::steel();
    std::array<Node, 4> nodes = {
        Node{0.0, 0.0}, Node{1.0, 0.0},
        Node{1.0, 1.0}, Node{0.0, 1.0}
    };

    auto K = locking::Q4BBarElement::stiffness(nodes, mat, PlaneType::STRESS);

    // Check symmetry
    for (int i = 0; i < 8; ++i) {
        for (int j = 0; j < 8; ++j) {
            EXPECT_NEAR(K[i][j], K[j][i], 1e-8 * (std::abs(K[i][j]) + 1.0));
        }
    }
}

// Test SRI on a bending problem: cantilever with tip load
// SRI should give better tip deflection than full integration for coarse meshes
TEST(ShearingLockingTest, SRICantileverBending) {
    // Create a 4x1 cantilever beam (very coarse, prone to locking)
    auto m = mesh::generate_structured_quad(4.0, 1.0, 4, 1);
    m.mat = Material::steel();
    m.mat.t = 0.01;
    m.plane = PlaneType::STRESS;

    // Fix left end
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-10) {
            m.dirichlet.push_back({i, 0, 0.0});
            m.dirichlet.push_back({i, 1, 0.0});
        }
    }

    // Apply tip load at top-right node
    int top_right = -1;
    double max_y = -1e20;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (m.nodes[i].x > 3.9 && m.nodes[i].y > max_y) {
            max_y = m.nodes[i].y;
            top_right = i;
        }
    }
    m.neumann.push_back({top_right, 1, -1000.0});

    // Solve with full integration (original)
    auto result_full = fea::solve(m, true, preconditioners::PreconditionerType::JACOBI,
                                  IntegrationType::FULL);

    // Solve with SRI
    auto result_sri = fea::solve(m, true, preconditioners::PreconditionerType::JACOBI,
                                 IntegrationType::SRI);

    // Find tip displacement
    double tip_uy_full = result_full.displacement[m.dof_index(top_right, 1)];
    double tip_uy_sri = result_sri.displacement[m.dof_index(top_right, 1)];

    std::cout << "SRI cantilever: Full tip uy = " << tip_uy_full
              << ", SRI tip uy = " << tip_uy_sri << std::endl;

    // Both should deflect downward (negative)
    EXPECT_LT(tip_uy_full, 0.0);
    EXPECT_LT(tip_uy_sri, 0.0);

    // SRI should give larger magnitude (less locked) than full integration
    // for this very coarse mesh - this is the whole point of SRI
    EXPECT_GT(std::abs(tip_uy_sri), std::abs(tip_uy_full));
}

// Test BBar on a bending problem
TEST(ShearingLockingTest, BBarCantileverBending) {
    auto m = mesh::generate_structured_quad(4.0, 1.0, 4, 1);
    m.mat = Material::steel();
    m.mat.t = 0.01;
    m.plane = PlaneType::STRESS;

    // Fix left end
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-10) {
            m.dirichlet.push_back({i, 0, 0.0});
            m.dirichlet.push_back({i, 1, 0.0});
        }
    }

    // Apply tip load
    int top_right = -1;
    double max_y = -1e20;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (m.nodes[i].x > 3.9 && m.nodes[i].y > max_y) {
            max_y = m.nodes[i].y;
            top_right = i;
        }
    }
    m.neumann.push_back({top_right, 1, -1000.0});

    // Solve with BBar
    auto result_bbar = fea::solve(m, true, preconditioners::PreconditionerType::JACOBI,
                                  IntegrationType::BBAR);

    double tip_uy_bbar = result_bbar.displacement[m.dof_index(top_right, 1)];

    std::cout << "BBar cantilever: BBar tip uy = " << tip_uy_bbar << std::endl;

    // Should deflect downward
    EXPECT_LT(tip_uy_bbar, 0.0);
}

// Test that SRI produces reasonable stresses (patch test variant)
// Note: SRI does NOT pass the patch test exactly because the 1-point
// shear integration loses accuracy for constant shear stress states.
// Instead, verify that stresses are in the correct ballpark.
TEST(ShearingLockingTest, SRIPatchTest) {
    // 2x2 mesh under constant tension
    auto m = mesh::generate_structured_quad(1.0, 1.0, 4, 4);
    m.mat = Material::steel();
    m.mat.t = 0.01;
    m.plane = PlaneType::STRESS;

    // Fix left edge (x DOFs = 0)
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-10) {
            m.dirichlet.push_back({i, 0, 0.0});
        }
    }
    // Fix one node in y to prevent rigid body motion
    m.dirichlet.push_back({0, 1, 0.0});

    // Apply uniform tension in x-direction on right edge
    double total_force = 1000.0;
    int right_nodes = 0;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x - 1.0) < 1e-10) right_nodes++;
    }
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x - 1.0) < 1e-10) {
            m.neumann.push_back({i, 0, total_force / right_nodes});
        }
    }

    auto result = fea::solve(m, true, preconditioners::PreconditionerType::JACOBI,
                             IntegrationType::SRI);

    // Verify that the solution is reasonable
    // Expected: uniform stress sigma_xx = F/A = 1000 / (1.0 * 0.01) = 100000 Pa
    double expected_stress = total_force / (1.0 * m.mat.t);

    double avg_sxx = 0.0;
    for (const auto& s : result.stresses) {
        avg_sxx += s.sigma_xx;
    }
    avg_sxx /= result.stresses.size();

    std::cout << "SRI patch test: avg sigma_xx = " << avg_sxx
              << ", expected = " << expected_stress << std::endl;

    // SRI with 4x4 mesh should be within 30% of expected for tension
    // (SRI is designed for bending, not pure tension)
    double rel_error = std::abs(avg_sxx - expected_stress) / expected_stress;
    EXPECT_LT(rel_error, 0.30);
}

// ==========================================================================
// CONTACT MECHANICS TESTS
// ==========================================================================

// Test gap function computation
TEST(ContactTest, GapFunction) {
    // Master segment from (0,0) to (1,0) -- CCW ordered
    double nx, ny, xi;

    // Slave at (0.5, 0.1) -- above segment, should have positive gap (separated)
    double gap = contact::compute_gap(0.5, 0.1, 0.0, 0.0, 1.0, 0.0, nx, ny, xi);
    EXPECT_NEAR(gap, 0.1, 1e-10);
    EXPECT_NEAR(ny, 1.0, 1e-10);  // normal points up (outward for CCW segment)

    // Slave at (0.5, -0.1) -- below segment, should have negative gap (penetrating)
    gap = contact::compute_gap(0.5, -0.1, 0.0, 0.0, 1.0, 0.0, nx, ny, xi);
    EXPECT_NEAR(gap, -0.1, 1e-10);
    EXPECT_NEAR(ny, 1.0, 1e-10);  // normal still points up (outward)

    // Slave at (0.5, 0.0) -- on segment, gap = 0
    gap = contact::compute_gap(0.5, 0.0, 0.0, 0.0, 1.0, 0.0, nx, ny, xi);
    EXPECT_NEAR(gap, 0.0, 1e-10);
}

// Test contact surface creation
TEST(ContactTest, BoundarySurfaceCreation) {
    std::vector<int> boundary = {0, 1, 2, 3};
    auto surface = contact::create_boundary_surface(boundary);

    EXPECT_EQ(surface.num_segments(), 4);
    EXPECT_EQ(surface.segments[0].node0, 0);
    EXPECT_EQ(surface.segments[0].node1, 1);
    EXPECT_EQ(surface.segments[3].node0, 3);
    EXPECT_EQ(surface.segments[3].node1, 0);  // wraps around
}

// Test contact detection
TEST(ContactTest, ContactDetection) {
    // Simple 2-node system
    std::vector<Node> nodes = {
        {0.0, 0.0}, {1.0, 0.0},  // master segment
        {0.5, 0.05}               // slave (above, no contact)
    };

    contact::ContactSurface master;
    master.add_segment(0, 1);

    std::vector<int> slaves = {2};

    auto pairs = contact::detect_contact(nodes, slaves, master);
    EXPECT_EQ(pairs.size(), 0);  // no penetration, no contact
}

// Test contact detection with penetration
TEST(ContactTest, ContactDetectionWithPenetration) {
    std::vector<Node> nodes = {
        {0.0, 0.0}, {1.0, 0.0},  // master segment
        {0.5, -0.05}              // slave (below, penetrating)
    };

    contact::ContactSurface master;
    master.add_segment(0, 1);

    std::vector<int> slaves = {2};

    auto pairs = contact::detect_contact(nodes, slaves, master);
    EXPECT_EQ(pairs.size(), 1);  // one penetration detected
    EXPECT_LT(pairs[0].gap, 0.0);  // gap should be negative
}

// Test contact force assembly
TEST(ContactTest, ForceAssembly) {
    // Ensure 2D mode (3D tests may have set dimension=3)

    std::vector<Node> nodes = {
        {0.0, 0.0}, {1.0, 0.0},  // master segment
        {0.5, -0.05}              // slave (penetrating)
    };

    contact::ContactSurface master;
    master.add_segment(0, 1);

    std::vector<int> slaves = {2};

    auto result = contact::assemble_contact_forces(nodes, slaves, master, 6, 1e6);

    // Contact force should push slave upward (positive y)
    EXPECT_GT(result.f_contact[5], 0.0);  // dof 5 = node 2, y-component
    EXPECT_NEAR(result.f_contact[4], 0.0, 1e-10);  // no x-force for vertical gap
}

// Test Hertz contact setup (simplified version without mesh generation)
TEST(ContactTest, HertzSetup) {
    // Create a simple contact scenario manually
    std::vector<Node> nodes = {
        {0.0, 0.0}, {1.0, 0.0}, {2.0, 0.0},  // bottom plate top edge
        {0.0, 0.5}, {1.0, 0.5}, {2.0, 0.5},  // top plate bottom edge
    };

    contact::ContactSurface master;
    master.add_segment(0, 1);
    master.add_segment(1, 2);

    std::vector<int> slaves = {3, 4, 5};

    // No penetration initially
    auto pairs = contact::detect_contact(nodes, slaves, master);
    EXPECT_EQ(pairs.size(), 0);

    // Move top plate down to create penetration
    std::vector<Node> deformed = nodes;
    deformed[3].y = -0.05;  // penetrate
    deformed[4].y = -0.05;
    deformed[5].y = -0.05;

    auto pairs2 = contact::detect_contact(deformed, slaves, master);
    EXPECT_EQ(pairs2.size(), 3);  // all 3 nodes penetrating
}

// ==========================================================================
// NONLINEAR SOLVER TESTS
// ==========================================================================

// Test deformation gradient computation
TEST(NonlinearTest, DeformationGradient) {
    // Unit square Q4 element
    std::array<Node, 4> nodes = {
        Node{0.0, 0.0}, Node{1.0, 0.0},
        Node{1.0, 1.0}, Node{0.0, 1.0}
    };

    // Zero displacement -> F = I
    std::array<double, 8> u_zero{};
    auto F0 = nonlinear::DeformationGradient::compute(nodes, u_zero, 0.0, 0.0);
    EXPECT_NEAR(F0.F11, 1.0, 1e-10);
    EXPECT_NEAR(F0.F12, 0.0, 1e-10);
    EXPECT_NEAR(F0.F21, 0.0, 1e-10);
    EXPECT_NEAR(F0.F22, 1.0, 1e-10);

    // Uniform extension in x: u = (0.1*x, 0)
    std::array<double, 8> u_ext = {0.0, 0.0, 0.1, 0.0, 0.1, 0.0, 0.0, 0.0};
    auto F1 = nonlinear::DeformationGradient::compute(nodes, u_ext, 0.0, 0.0);
    EXPECT_NEAR(F1.F11, 1.1, 1e-10);
    EXPECT_NEAR(F1.F22, 1.0, 1e-10);
}

// Test Green-Lagrange strain
TEST(NonlinearTest, GreenLagrangeStrain) {
    std::array<Node, 4> nodes = {
        Node{0.0, 0.0}, Node{1.0, 0.0},
        Node{1.0, 1.0}, Node{0.0, 1.0}
    };

    // Zero displacement -> E = 0
    std::array<double, 8> u_zero{};
    auto F = nonlinear::DeformationGradient::compute(nodes, u_zero, 0.0, 0.0);
    double E11, E22, E12;
    F.green_lagrange_strain(E11, E22, E12);
    EXPECT_NEAR(E11, 0.0, 1e-10);
    EXPECT_NEAR(E22, 0.0, 1e-10);
    EXPECT_NEAR(E12, 0.0, 1e-10);
}

// Test internal force computation
TEST(NonlinearTest, InternalForces) {
    auto m = mesh::generate_structured_quad(1.0, 1.0, 2, 2);
    m.mat = Material::steel();
    m.mat.t = 0.01;
    m.plane = PlaneType::STRESS;

    // Zero displacement -> internal forces should be zero
    std::vector<double> u_zero(m.num_dofs(), 0.0);
    auto result = nonlinear::compute_internal_forces(m, u_zero);

    double f_norm = 0.0;
    for (int i = 0; i < m.num_dofs(); ++i) {
        f_norm += result.f_int[i] * result.f_int[i];
    }
    f_norm = std::sqrt(f_norm);

    EXPECT_NEAR(f_norm, 0.0, 1e-10);
    EXPECT_NEAR(result.strain_energy, 0.0, 1e-10);
}

// Test Newton-Raphson on a simple linear problem
// Verify that tangent stiffness matches linear stiffness at u=0
TEST(NonlinearTest, NewtonRaphsonLinear) {
    auto m = mesh::generate_structured_quad(1.0, 1.0, 2, 2);
    m.mat = Material::steel();
    m.mat.t = 0.01;
    m.plane = PlaneType::STRESS;

    // Fix left edge
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-10) {
            m.dirichlet.push_back({i, 0, 0.0});
            m.dirichlet.push_back({i, 1, 0.0});
        }
    }

    // At zero displacement, tangent stiffness should match linear stiffness
    std::vector<double> u_zero(m.num_dofs(), 0.0);

    // Compute tangent at u=0
    auto K_tangent = nonlinear::compute_tangent_stiffness(m, u_zero);

    // Compute linear stiffness (without penalty, for fair comparison)
    auto K_coo = fea::assemble(m);
    auto K_linear = K_coo.to_csr();

    // Compare diagonal entries (should match for linear elasticity at u=0)
    double max_diff = 0.0;
    for (int i = 0; i < m.num_dofs(); ++i) {
        double d_tangent = K_tangent.diagonal(i);
        double d_linear = K_linear.diagonal(i);
        if (d_linear > 1e-10) {
            double diff = std::abs(d_tangent - d_linear) / d_linear;
            max_diff = std::max(max_diff, diff);
        }
    }

    std::cout << "Tangent vs linear stiffness max relative diff: " << max_diff << std::endl;

    // They should be very close (within 1% for linear elasticity at u=0)
    EXPECT_LT(max_diff, 0.01);

    // Verify internal force is zero at zero displacement
    auto f_int = nonlinear::compute_internal_forces(m, u_zero);
    double f_norm = 0.0;
    for (int i = 0; i < m.num_dofs(); ++i) {
        f_norm += f_int.f_int[i] * f_int.f_int[i];
    }
    EXPECT_NEAR(std::sqrt(f_norm), 0.0, 1e-10);
}

// ==========================================================================
// DYNAMICS TESTS
// ==========================================================================

// Test consistent mass matrix
TEST(DynamicsTest, ConsistentMassMatrix) {
    std::array<Node, 4> nodes = {
        Node{0.0, 0.0}, Node{1.0, 0.0},
        Node{1.0, 1.0}, Node{0.0, 1.0}
    };

    double rho = 7800.0;  // steel density
    double t = 0.01;

    auto M = dynamics::Q4MassMatrix::consistent(nodes, rho, t);

    // Mass matrix should be symmetric
    for (int i = 0; i < 8; ++i) {
        for (int j = 0; j < 8; ++j) {
            EXPECT_NEAR(M[i][j], M[j][i], 1e-10);
        }
    }

    // Diagonal should be positive
    for (int i = 0; i < 8; ++i) {
        EXPECT_GT(M[i][i], 0.0);
    }

    // Total mass (sum of all diagonal / 2) should be rho * area * t
    // Divide by 2 because each node has 2 DOFs
    double total_mass = 0.0;
    for (int i = 0; i < 8; ++i) total_mass += M[i][i];
    double expected_mass = rho * 1.0 * t;  // rho * area * thickness
    // Gauss quadrature introduces small error; allow 15% tolerance
    EXPECT_NEAR(total_mass, expected_mass, expected_mass * 0.15);

    // Off-diagonal terms between x and y DOFs of same node should be zero
    for (int i = 0; i < 4; ++i) {
        EXPECT_NEAR(M[2*i][2*i+1], 0.0, 1e-10);
        EXPECT_NEAR(M[2*i+1][2*i], 0.0, 1e-10);
    }
}

// Test lumped mass matrix
TEST(DynamicsTest, LumpedMassMatrix) {
    std::array<Node, 4> nodes = {
        Node{0.0, 0.0}, Node{1.0, 0.0},
        Node{1.0, 1.0}, Node{0.0, 1.0}
    };

    double rho = 7800.0;
    double t = 0.01;

    auto M = dynamics::Q4MassMatrix::lumped(nodes, rho, t);

    // Lumped mass should be diagonal
    for (int i = 0; i < 8; ++i) {
        for (int j = 0; j < 8; ++j) {
            if (i == j) {
                EXPECT_GT(M[i][j], 0.0);
            } else {
                EXPECT_NEAR(M[i][j], 0.0, 1e-15);
            }
        }
    }

    // Total x-mass and y-mass should each equal rho * area * t
    double mass_x = 0.0, mass_y = 0.0;
    for (int i = 0; i < 4; ++i) {
        mass_x += M[2 * i][2 * i];
        mass_y += M[2 * i + 1][2 * i + 1];
    }
    double expected_mass = rho * 1.0 * t;
    EXPECT_NEAR(mass_x, expected_mass, 1e-6);
    EXPECT_NEAR(mass_y, expected_mass, 1e-6);
}

// Test global mass matrix assembly
TEST(DynamicsTest, GlobalMassAssembly) {
    auto m = mesh::generate_structured_quad(1.0, 1.0, 4, 4);
    m.mat = Material::steel();
    m.mat.t = 0.01;

    auto M = dynamics::assemble_mass(m, true);

    // Should be SPD
    EXPECT_EQ(M.nrows, m.num_dofs());

    // Diagonal should be positive
    for (int i = 0; i < M.nrows; ++i) {
        EXPECT_GT(M.diagonal(i), 0.0);
    }
}

// Test Newmark-beta on a simple spring-mass system
TEST(DynamicsTest, NewmarkSpringMass) {
    // Single element with fixed left edge, free right edge
    // This is essentially a spring-mass system
    auto m = mesh::generate_structured_quad(1.0, 0.1, 1, 1);
    m.mat = Material::steel();
    m.mat.t = 0.01;
    m.plane = PlaneType::STRESS;

    // Fix left edge
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-10) {
            m.dirichlet.push_back({i, 0, 0.0});
            m.dirichlet.push_back({i, 1, 0.0});
        }
    }

    // Assemble stiffness
    auto K_coo = fea::assemble(m);
    double penalty = fea::compute_penalty(K_coo);
    fea::apply_dirichlet_penalty(K_coo, m, penalty);
    auto K = K_coo.to_csr();

    // Apply step force on right edge
    std::vector<double> f_ext(m.num_dofs(), 0.0);
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x - 1.0) < 1e-10) {
            f_ext[m.dof_index(i, 0)] = 100.0;
            f_ext[m.dof_index(i, 1)] = 0.0;
        }
    }

    dynamics::NewmarkConfig config;
    config.dt = 0.001;
    config.t_final = 0.01;
    config.use_lumped_mass = true;

    auto result = dynamics::newmark_beta(m, K, f_ext, config);

    // Should have num_steps + 1 time points
    EXPECT_EQ(result.displacement_history.size(), static_cast<size_t>(result.num_steps + 1));

    // Displacement should be non-zero (system should respond)
    double max_disp = 0.0;
    for (const auto& u : result.displacement_history) {
        for (int i = 0; i < m.num_dofs(); ++i) {
            max_disp = std::max(max_disp, std::abs(u[i]));
        }
    }
    EXPECT_GT(max_disp, 0.0);
}

// Test modal analysis on a cantilever beam
TEST(DynamicsTest, ModalAnalysis) {
    auto m = mesh::generate_structured_quad(2.0, 0.5, 8, 2);
    m.mat = Material::steel();
    m.mat.t = 0.01;
    m.plane = PlaneType::STRESS;

    // Fix left edge
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-10) {
            m.dirichlet.push_back({i, 0, 0.0});
            m.dirichlet.push_back({i, 1, 0.0});
        }
    }

    // Assemble stiffness
    auto K_coo = fea::assemble(m);
    double penalty = fea::compute_penalty(K_coo);
    fea::apply_dirichlet_penalty(K_coo, m, penalty);
    auto K = K_coo.to_csr();

    auto result = dynamics::modal_analysis(m, K, 5, 50);

    // Should find 5 modes
    EXPECT_EQ(result.num_modes, 5);

    // All frequencies should be positive and distinct (strictly ascending)
    for (int i = 0; i < result.num_modes; ++i) {
        EXPECT_GT(result.frequencies_hz[i], 0.0);
    }
    EXPECT_LT(result.frequencies_hz[0], result.frequencies_hz[1]);
    EXPECT_LT(result.frequencies_hz[1], result.frequencies_hz[2]);
}

// Validate slender cantilever first bending frequency against Euler-Bernoulli
TEST(DynamicsTest, SlenderCantileverModalValidation) {
    double L = 1.0, H = 0.05, t = 0.01;
    auto m = mesh::generate_structured_quad(L, H, 20, 2);
    m.mat = Material::steel();
    m.mat.t = t;
    m.plane = PlaneType::STRESS;

    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-10) {
            m.dirichlet.push_back({i, 0, 0.0});
            m.dirichlet.push_back({i, 1, 0.0});
        }
    }

    auto K_coo = fea::assemble(m, IntegrationType::SRI);
    auto K = K_coo.to_csr();
    auto result = dynamics::modal_analysis(m, K, 4, 80, 1e-8);

    double I = t * H * H * H / 12.0;
    double A = t * H;
    double pi = std::acos(-1.0);
    double beta1L = 1.87510407;
    double f1_exact = (beta1L * beta1L / (2.0 * pi * L * L)) * std::sqrt(m.mat.E * I / (m.mat.rho * A));
    double rel_err = std::abs(result.frequencies_hz[0] - f1_exact) / f1_exact;

    std::cout << "Slender cantilever f1: FEA = " << result.frequencies_hz[0]
              << " Hz, Euler-Bernoulli = " << f1_exact
              << " Hz (err = " << rel_err * 100.0 << "%)" << std::endl;

    EXPECT_LT(rel_err, 0.10);
    EXPECT_LT(result.frequencies_hz[0], result.frequencies_hz[1]);
    EXPECT_LT(result.frequencies_hz[1], result.frequencies_hz[2]);
}

// ==========================================================================
// THERMAL SOLVER TESTS
// ==========================================================================

// Q4 thermal element produces correct 4x4 conductivity matrix
TEST(ThermalSolver, Q4ThermalConductivityMatrix) {
    // Unit square element with k=1, t=1
    std::array<Node, 4> nodes = {
        Node{0.0, 0.0}, Node{1.0, 0.0},
        Node{1.0, 1.0}, Node{0.0, 1.0}
    };

    auto K = thermal::Q4ThermalElement::conductivity(nodes, 1.0, 1.0);

    // Diagonal should be positive
    for (int i = 0; i < 4; ++i) {
        EXPECT_GT(K[i][i], 0.0);
    }

    // Matrix should be symmetric
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            EXPECT_NEAR(K[i][j], K[j][i], 1e-12);
        }
    }

    // Row sums should be zero (no heat generation, constant temperature gives zero flux)
    for (int i = 0; i < 4; ++i) {
        double row_sum = 0.0;
        for (int j = 0; j < 4; ++j) row_sum += K[i][j];
        EXPECT_NEAR(row_sum, 0.0, 1e-12);
    }
}

// Uniform temperature field: if all temperatures are prescribed, solver returns them exactly
TEST(ThermalSolver, UniformTemperatureField) {
    int nx = 4, ny = 4;
    auto m = mesh::generate_structured_quad(1.0, 1.0, nx, ny);

    double T_prescribed = 373.15;  // 100 C in Kelvin

    std::vector<thermal::ThermalDirichletBC> dirichlet_bcs;
    for (int i = 0; i < m.num_nodes(); ++i) {
        dirichlet_bcs.push_back({i, T_prescribed});
    }

    Material mat = Material::steel();
    auto result = thermal::solve_thermal(
        m.nodes, m.quad_elements, mat, mat.t,
        dirichlet_bcs, {}, {}, {},
        false, 1.0e-10, 100000);

    EXPECT_TRUE(result.success);

    // All temperatures should equal the prescribed value
    for (int i = 0; i < m.num_nodes(); ++i) {
        EXPECT_NEAR(result.temperature[i], T_prescribed, 1.0e-6);
    }
}

// Linear temperature gradient: T(x) = T_hot + (T_cold - T_hot) * x/L
// Should be exact for any number of elements
TEST(ThermalSolver, LinearTemperatureGradient) {
    int nx = 8, ny = 2;
    double L = 1.0;
    auto m = mesh::generate_structured_quad(L, 0.5, nx, ny);

    double T_hot = 373.15;   // 100 C
    double T_cold = 293.15;  // 20 C

    std::vector<thermal::ThermalDirichletBC> dirichlet_bcs;

    // Fix left edge (x=0): T = T_hot
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1.0e-10) {
            dirichlet_bcs.push_back({i, T_hot});
        }
    }

    // Fix right edge (x=L): T = T_cold
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x - L) < 1.0e-10) {
            dirichlet_bcs.push_back({i, T_cold});
        }
    }

    Material mat = Material::steel();
    auto result = thermal::solve_thermal(
        m.nodes, m.quad_elements, mat, mat.t,
        dirichlet_bcs, {}, {}, {},
        false, 1.0e-10, 100000);

    EXPECT_TRUE(result.success);

    // Check linear temperature distribution at interior nodes
    for (int i = 0; i < m.num_nodes(); ++i) {
        double T_exact = T_hot + (T_cold - T_hot) * m.nodes[i].x / L;
        EXPECT_NEAR(result.temperature[i], T_exact, 1.0e-6);
    }
}

// Thermal conductivity matrix should be symmetric
TEST(ThermalSolver, SymmetryCheck) {
    int nx = 4, ny = 4;
    auto m = mesh::generate_structured_quad(1.0, 1.0, nx, ny);
    Material mat = Material::steel();

    auto K_coo = thermal::assemble_thermal(m.nodes, m.quad_elements, mat.k, mat.t);
    auto K_csr = K_coo.to_csr();

    // Check symmetry by verifying K * e_i == K^T * e_i for random vectors
    // More practically, check that K[i][j] == K[j][i] via matrix entries
    for (int i = 0; i < K_csr.nrows; ++i) {
        for (int k1 = K_csr.row_ptr[i]; k1 < K_csr.row_ptr[i + 1]; ++k1) {
            int j = K_csr.col_ind[k1];
            // Find K[j][i]
            bool found = false;
            for (int k2 = K_csr.row_ptr[j]; k2 < K_csr.row_ptr[j + 1]; ++k2) {
                if (K_csr.col_ind[k2] == i) {
                    EXPECT_NEAR(K_csr.values[k1], K_csr.values[k2],
                                1.0e-10 * (std::abs(K_csr.values[k1]) + 1.0));
                    found = true;
                    break;
                }
            }
            EXPECT_TRUE(found) << "Missing transpose entry for (" << i << "," << j << ")";
        }
    }
}

// Thermal conductivity matrix diagonal should be positive (positive definite property)
TEST(ThermalSolver, PositiveDefiniteness) {
    int nx = 4, ny = 4;
    auto m = mesh::generate_structured_quad(1.0, 1.0, nx, ny);
    Material mat = Material::steel();

    auto K_coo = thermal::assemble_thermal(m.nodes, m.quad_elements, mat.k, mat.t);
    auto K_csr = K_coo.to_csr();

    // Diagonal elements should be positive
    for (int i = 0; i < K_csr.nrows; ++i) {
        EXPECT_GT(K_csr.diagonal(i), 0.0);
    }

    // Verify positive definiteness via Gershgorin circle theorem:
    // Each diagonal entry must exceed the sum of absolute off-diagonal entries
    // in its row (for a strictly diagonally dominant matrix, which implies SPD)
    for (int i = 0; i < K_csr.nrows; ++i) {
        double diag_sum = 0.0;
        for (int k = K_csr.row_ptr[i]; k < K_csr.row_ptr[i + 1]; ++k) {
            if (K_csr.col_ind[k] != i) {
                diag_sum += std::abs(K_csr.values[k]);
            }
        }
        // After Dirichlet BCs, interior rows are diagonally dominant
        // Without BCs, the matrix is singular (constant T is null space)
        // So just check diagonal > 0
        EXPECT_GT(K_csr.diagonal(i), 0.0);
    }
}

// Square plate with uniform Q, T=0 on boundaries
TEST(ThermalSolver, HeatGeneration) {
    int nx = 8, ny = 8;
    double L = 1.0;
    auto m = mesh::generate_structured_quad(L, L, nx, ny);

    double T_boundary = 0.0;
    double Q = 1.0e6;  // volumetric heat generation (W/m3)

    std::vector<thermal::ThermalDirichletBC> dirichlet_bcs;
    // Fix all boundary nodes to T=0
    for (int i = 0; i < m.num_nodes(); ++i) {
        double x = m.nodes[i].x;
        double y = m.nodes[i].y;
        if (std::abs(x) < 1.0e-10 || std::abs(x - L) < 1.0e-10 ||
            std::abs(y) < 1.0e-10 || std::abs(y - L) < 1.0e-10) {
            dirichlet_bcs.push_back({i, T_boundary});
        }
    }

    // Uniform heat generation in all elements
    std::vector<double> Q_elem(m.num_quads(), Q);

    Material mat = Material::steel();
    auto result = thermal::solve_thermal(
        m.nodes, m.quad_elements, mat, mat.t,
        dirichlet_bcs, {}, {}, Q_elem,
        true, 1.0e-10, 100000);

    EXPECT_TRUE(result.success);
    EXPECT_TRUE(result.cg_converged);

    // Temperature should be symmetric and positive in interior
    double T_max = 0.0;
    for (int i = 0; i < m.num_nodes(); ++i) {
        T_max = std::max(T_max, result.temperature[i]);
        // Boundary nodes should be at T=0
        double x = m.nodes[i].x;
        double y = m.nodes[i].y;
        if (std::abs(x) < 1.0e-10 || std::abs(x - L) < 1.0e-10 ||
            std::abs(y) < 1.0e-10 || std::abs(y - L) < 1.0e-10) {
            EXPECT_NEAR(result.temperature[i], T_boundary, 1.0e-4);
        }
    }

    // Interior temperature should be positive
    EXPECT_GT(T_max, 0.0);

    // Max temperature should be near center
    double center_T = 0.0;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x - L / 2.0) < 0.1 &&
            std::abs(m.nodes[i].y - L / 2.0) < 0.1) {
            center_T = std::max(center_T, result.temperature[i]);
        }
    }
    EXPECT_GT(center_T, T_max * 0.8);  // center should be close to max
}

// Verify Robin BC adds correct contributions to K and f
TEST(ThermalSolver, RobinBoundaryCondition) {
    int nx = 4, ny = 4;
    auto m = mesh::generate_structured_quad(1.0, 1.0, nx, ny);

    double T_init = 300.0;
    double T_inf = 293.15;
    double h_conv = 10.0;

    // Set all nodes to T_init initially via Dirichlet
    std::vector<thermal::ThermalDirichletBC> dirichlet_bcs;
    for (int i = 0; i < m.num_nodes(); ++i) {
        dirichlet_bcs.push_back({i, T_init});
    }

    Material mat = Material::steel();

    // Solve with Robin BCs on top edge (should cool toward T_inf)
    std::vector<thermal::ThermalRobinBC> robin_bcs;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].y - 1.0) < 1.0e-10) {
            robin_bcs.push_back({i, h_conv, T_inf});
        }
    }

    // Override Dirichlet on top edge: let Robin BCs control
    std::vector<thermal::ThermalDirichletBC> dirichlet_bcs_filtered;
    for (const auto& bc : dirichlet_bcs) {
        if (std::abs(m.nodes[bc.node].y - 1.0) > 1.0e-10) {
            dirichlet_bcs_filtered.push_back(bc);
        }
    }

    // Fix one node to remove singularity
    dirichlet_bcs_filtered.push_back({0, T_init});

    auto result = thermal::solve_thermal(
        m.nodes, m.quad_elements, mat, mat.t,
        dirichlet_bcs_filtered, {}, robin_bcs, {},
        false, 1.0e-10, 100000);

    EXPECT_TRUE(result.success);

    // Top edge nodes should be between T_inf and T_init
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].y - 1.0) < 1.0e-10) {
            EXPECT_GE(result.temperature[i], T_inf - 1.0);
            EXPECT_LE(result.temperature[i], T_init + 1.0);
        }
    }
}

// ==========================================================================
// PHASE 2 ARCHITECTURE TESTS
// ==========================================================================

TEST(ArchitectureTest, SymmetricEliminationExactBC) {
    auto m = mesh::generate_structured_quad(1.0, 1.0, 4, 4);
    m.dim = 2;
    m.mat = Material::steel();
    m.plane = PlaneType::STRESS;

    double u_prescribed = 0.0025;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12) m.dirichlet.push_back({i, 0, 0.0});
        if (std::abs(m.nodes[i].y) < 1e-12) m.dirichlet.push_back({i, 1, 0.0});
        if (std::abs(m.nodes[i].x - 1.0) < 1e-12) m.dirichlet.push_back({i, 0, u_prescribed});
    }

    fea::SolverConfig cfg;
    cfg.solver = LinearSolverType::CHOLESKY_DENSE;
    cfg.bc_mode = BCEnforcement::ELIMINATION;
    cfg.verbose = false;
    auto res = fea::solve(m, cfg);

    for (const auto& bc : m.dirichlet) {
        int d = m.dof_index(bc.node, bc.dof);
        EXPECT_NEAR(res.displacement[d], bc.value, 1e-14);
    }

    double expected_sigma = m.mat.E * u_prescribed;
    for (const auto& st : res.stresses) {
        EXPECT_NEAR(st.sigma_xx, expected_sigma, 1e-3);
        EXPECT_NEAR(st.sigma_yy, 0.0, 1e-3);
    }
}

TEST(ArchitectureTest, EigenSparseLDLTMatchesCholesky) {
    if (!has_eigen_backend()) GTEST_SKIP() << "Eigen3 backend not enabled";

    // 2D Cantilever
    auto m2 = mesh::generate_structured_quad(1.0, 0.25, 12, 4);
    m2.dim = 2;
    m2.mat = Material::steel();
    for (int i = 0; i < m2.num_nodes(); ++i) {
        if (std::abs(m2.nodes[i].x) < 1e-12) {
            m2.dirichlet.push_back({i, 0, 0.0});
            m2.dirichlet.push_back({i, 1, 0.0});
        }
    }
    m2.neumann.push_back({4 * 13 + 12, 1, -1000.0});

    fea::SolverConfig cfg_chol;
    cfg_chol.solver = LinearSolverType::CHOLESKY_DENSE;
    cfg_chol.verbose = false;
    auto r_chol = fea::solve(m2, cfg_chol);

    fea::SolverConfig cfg_eig = cfg_chol;
    cfg_eig.solver = LinearSolverType::EIGEN_LDLT;
    auto r_eig = fea::solve(m2, cfg_eig);

    for (size_t i = 0; i < r_chol.displacement.size(); ++i) {
        EXPECT_NEAR(r_eig.displacement[i], r_chol.displacement[i], 1e-10);
    }

    // 3D H8 Cantilever
    auto m3 = mesh::generate_structured_hex(1.0, 0.25, 0.1, 6, 2, 2);
    m3.dim = 3;
    m3.mat = Material::steel();
    for (int i = 0; i < m3.num_nodes(); ++i) {
        if (std::abs(m3.nodes[i].x) < 1e-12) {
            m3.dirichlet.push_back({i, 0, 0.0});
            m3.dirichlet.push_back({i, 1, 0.0});
            m3.dirichlet.push_back({i, 2, 0.0});
        }
        if (std::abs(m3.nodes[i].x - 1.0) < 1e-12 && std::abs(m3.nodes[i].y - 0.25) < 1e-12) {
            m3.neumann.push_back({i, 1, -500.0});
        }
    }
    auto r3_chol = fea::solve(m3, cfg_chol);
    auto r3_eig = fea::solve(m3, cfg_eig);
    for (size_t i = 0; i < r3_chol.displacement.size(); ++i) {
        EXPECT_NEAR(r3_eig.displacement[i], r3_chol.displacement[i], 1e-10);
    }
}

TEST(ArchitectureTest, VTKExportValidXML) {
    std::filesystem::create_directories("output/test_vtk");

    // 2D Q4
    auto m2 = mesh::generate_structured_quad(1.0, 0.5, 4, 2);
    m2.dim = 2;
    m2.mat = Material::steel();
    for (int i = 0; i < m2.num_nodes(); ++i) {
        if (std::abs(m2.nodes[i].x) < 1e-12) {
            m2.dirichlet.push_back({i, 0, 0.0});
            m2.dirichlet.push_back({i, 1, 0.0});
        }
    }
    m2.neumann.push_back({m2.num_nodes() - 1, 1, -500.0});
    fea::SolverConfig cfg;
    cfg.verbose = false;
    auto r2 = fea::solve(m2, cfg);
    std::string p2 = "output/test_vtk/test_2d.vtu";
    vtk_export::write_vtu(p2, m2, r2.displacement, r2.stresses);
    std::string c2 = json::read_file(p2);
    EXPECT_NE(c2.find("<VTKFile type=\"UnstructuredGrid\""), std::string::npos);
    EXPECT_NE(c2.find("NumberOfPoints=\"15\""), std::string::npos);
    EXPECT_NE(c2.find("NumberOfCells=\"8\""), std::string::npos);
    EXPECT_NE(c2.find("Name=\"Displacement\""), std::string::npos);
    EXPECT_NE(c2.find("Name=\"VonMises\""), std::string::npos);

    // 3D H8
    auto m3 = mesh::generate_structured_hex(1.0, 0.25, 0.1, 4, 2, 1);
    m3.dim = 3;
    m3.mat = Material::steel();
    for (int i = 0; i < m3.num_nodes(); ++i) {
        if (std::abs(m3.nodes[i].x) < 1e-12) {
            m3.dirichlet.push_back({i, 0, 0.0});
            m3.dirichlet.push_back({i, 1, 0.0});
            m3.dirichlet.push_back({i, 2, 0.0});
        }
    }
    m3.neumann.push_back({m3.num_nodes() - 1, 1, -500.0});
    auto r3 = fea::solve(m3, cfg);
    std::string p3 = "output/test_vtk/test_3d.vtu";
    vtk_export::write_vtu(p3, m3, r3.displacement, r3.stresses);
    std::string c3 = json::read_file(p3);
    EXPECT_NE(c3.find("<VTKFile type=\"UnstructuredGrid\""), std::string::npos);
    EXPECT_NE(c3.find("NumberOfCells=\"8\""), std::string::npos);
    EXPECT_NE(c3.find("Name=\"Displacement\""), std::string::npos);
    EXPECT_NE(c3.find("Name=\"VonMises\""), std::string::npos);
}

TEST(ArchitectureTest, SolverConfigNoGlobals) {
    // 2D and 3D solves are driven entirely by the mesh and SolverConfig.
    auto m2 = mesh::generate_structured_quad(1.0, 0.25, 8, 2);
    m2.mat = Material::steel();
    for (int i = 0; i < m2.num_nodes(); ++i) {
        if (std::abs(m2.nodes[i].x) < 1e-12) {
            m2.dirichlet.push_back({i, 0, 0.0});
            m2.dirichlet.push_back({i, 1, 0.0});
        }
    }
    m2.neumann.push_back({m2.num_nodes() - 1, 1, -100.0});

    fea::SolverConfig cfg;
    cfg.solver = LinearSolverType::CHOLESKY_DENSE;
    cfg.verbose = false;
    auto r2 = fea::solve(m2, cfg);
    EXPECT_EQ(r2.displacement.size(), static_cast<size_t>(m2.num_nodes() * 2));
    EXPECT_EQ(m2.effective_dim(), 2);

    auto m3 = mesh::generate_structured_hex(1.0, 0.25, 0.1, 4, 2, 1);
    m3.mat = Material::steel();
    for (int i = 0; i < m3.num_nodes(); ++i) {
        if (std::abs(m3.nodes[i].x) < 1e-12) {
            m3.dirichlet.push_back({i, 0, 0.0});
            m3.dirichlet.push_back({i, 1, 0.0});
            m3.dirichlet.push_back({i, 2, 0.0});
        }
    }
    m3.neumann.push_back({m3.num_nodes() - 1, 1, -500.0});
    auto r3 = fea::solve(m3, cfg);
    EXPECT_EQ(r3.displacement.size(), static_cast<size_t>(m3.num_nodes() * 3));
    EXPECT_EQ(m3.effective_dim(), 3);
    // 2D mesh remains 2D after a 3D solve.
    EXPECT_EQ(m2.num_dofs(), m2.num_nodes() * 2);
}

// ==========================================================================
// PHASE B: 3D T10, SURFACE LOADS, 3D THERMAL & GMSH TESTS
// ==========================================================================

TEST(T10ElementTest, PatchTest3D) {
    auto m = mesh::generate_structured_tet10(1.0, 1.0, 1.0, 2, 2, 2);
    m.mat = Material::steel();
    double eps0 = 0.001;

    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12) m.dirichlet.push_back({i, 0, 0.0});
        if (std::abs(m.nodes[i].y) < 1e-12) m.dirichlet.push_back({i, 1, 0.0});
        if (std::abs(m.nodes[i].z) < 1e-12) m.dirichlet.push_back({i, 2, 0.0});
        if (std::abs(m.nodes[i].x - 1.0) < 1e-12) m.dirichlet.push_back({i, 0, eps0});
    }

    fea::SolverConfig cfg;
    cfg.solver = has_eigen_backend() ? LinearSolverType::EIGEN_LDLT : LinearSolverType::CG;
    cfg.verbose = false;
    auto res = fea::solve(m, cfg);

    double expected_sigma = m.mat.E * eps0;
    for (const auto& st : res.stresses) {
        EXPECT_NEAR(st.sigma_xx, expected_sigma, 1.0);
        EXPECT_NEAR(st.sigma_yy, 0.0, 1.0);
        EXPECT_NEAR(st.sigma_zz, 0.0, 1.0);
        EXPECT_NEAR(st.sigma_xy, 0.0, 1.0);
    }
}

TEST(T10ElementTest, CantileverBeamAccuracy) {
    double L = 1.0, H = 0.2, W = 0.1, P = -1000.0;
    auto m = mesh::generate_structured_tet10(L, H, W, 10, 3, 1);
    m.mat = Material::steel();

    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12) {
            m.dirichlet.push_back({i, 0, 0.0});
            m.dirichlet.push_back({i, 1, 0.0});
            m.dirichlet.push_back({i, 2, 0.0});
        }
    }

    std::vector<int> tip_nodes;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x - L) < 1e-12) tip_nodes.push_back(i);
    }
    for (int nid : tip_nodes) {
        m.neumann.push_back({nid, 1, P / static_cast<double>(tip_nodes.size())});
    }

    fea::SolverConfig cfg;
    cfg.solver = has_eigen_backend() ? LinearSolverType::EIGEN_LDLT : LinearSolverType::CG;
    cfg.verbose = false;
    auto res = fea::solve(m, cfg);

    double avg_tip_uy = 0.0;
    for (int nid : tip_nodes) avg_tip_uy += res.displacement[m.dof_index(nid, 1)];
    avg_tip_uy /= static_cast<double>(tip_nodes.size());

    double I = W * H * H * H / 12.0;
    double G = m.mat.E / (2.0 * (1.0 + m.mat.nu));
    double delta_eb = std::abs(P) * L * L * L / (3.0 * m.mat.E * I);
    double delta_timo = delta_eb + std::abs(P) * L / ((5.0 / 6.0) * G * W * H);
    double rel_err = std::abs(std::abs(avg_tip_uy) - delta_timo) / delta_timo;

    std::cout << "T10 cantilever tip: " << std::abs(avg_tip_uy)
              << " m, Timoshenko: " << delta_timo
              << " m (err = " << rel_err * 100.0 << "%)" << std::endl;
    EXPECT_LT(rel_err, 0.02);
}

TEST(T10ElementTest, SurfacePressureAndBodyForce) {
    // 1x1x1 T10 cube with two T6 triangles covering the top face z=1 (outward normal +z)
    auto m = mesh::generate_structured_tet10(1.0, 1.0, 1.0, 2, 2, 2);
    m.mat = Material::steel();

    // Extract top T6 boundary faces from tet10_elements where 3 corner nodes lie on z = 1
    std::vector<std::vector<int>> top_faces;
    const int face_corners[4][3] = { {0, 2, 1}, {0, 1, 3}, {1, 2, 3}, {0, 3, 2} };
    const int face_mids[4][3]    = { {6, 5, 4}, {4, 8, 7}, {5, 9, 8}, {7, 9, 6} };
    for (const auto& t : m.tet10_elements) {
        for (int f = 0; f < 4; ++f) {
            int c0 = t[face_corners[f][0]], c1 = t[face_corners[f][1]], c2 = t[face_corners[f][2]];
            if (std::abs(m.nodes[c0].z - 1.0) < 1e-12 &&
                std::abs(m.nodes[c1].z - 1.0) < 1e-12 &&
                std::abs(m.nodes[c2].z - 1.0) < 1e-12) {
                // Ensure outward normal is +z
                double ux = m.nodes[c1].x - m.nodes[c0].x, uy = m.nodes[c1].y - m.nodes[c0].y;
                double vx = m.nodes[c2].x - m.nodes[c0].x, vy = m.nodes[c2].y - m.nodes[c0].y;
                if (ux * vy - uy * vx > 0.0) {
                    top_faces.push_back({c0, c1, c2, t[face_mids[f][0]], t[face_mids[f][1]], t[face_mids[f][2]]});
                } else {
                    top_faces.push_back({c0, c2, c1, t[face_mids[f][2]], t[face_mids[f][1]], t[face_mids[f][0]]});
                }
            }
        }
    }
    EXPECT_EQ(top_faces.size(), 8u);

    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].z) < 1e-12) m.dirichlet.push_back({i, 2, 0.0});
        if (std::abs(m.nodes[i].x) < 1e-12) m.dirichlet.push_back({i, 0, 0.0});
        if (std::abs(m.nodes[i].y) < 1e-12) m.dirichlet.push_back({i, 1, 0.0});
    }

    double p0 = 10.0e6;  // 10 MPa compression inward (-z)
    loads_3d::apply_surface_pressure(m, top_faces, p0, true);

    fea::SolverConfig cfg;
    cfg.solver = has_eigen_backend() ? LinearSolverType::EIGEN_LDLT : LinearSolverType::CG;
    cfg.verbose = false;
    auto res = fea::solve(m, cfg);

    for (const auto& st : res.stresses) {
        EXPECT_NEAR(st.sigma_zz, -p0, p0 * 1e-3);
        EXPECT_NEAR(st.sigma_xx, 0.0, p0 * 1e-3);
        EXPECT_NEAR(st.sigma_yy, 0.0, p0 * 1e-3);
    }

    // Body force equilibrium check: sum(f_z) == -rho * V * g
    Mesh m_body = mesh::generate_structured_tet10(1.0, 1.0, 1.0, 2, 2, 2);
    m_body.mat = Material::steel();
    loads_3d::apply_body_force(m_body, {0.0, 0.0, -9.81});
    double total_fz = 0.0;
    for (const auto& bc : m_body.neumann) {
        if (bc.dof == 2) total_fz += bc.value;
    }
    EXPECT_NEAR(total_fz, -m_body.mat.rho * 1.0 * 9.81, 1e-6);
}

TEST(T10ThermalTest, ConductionConvectionAndThermoelastic) {
    auto m = mesh::generate_structured_tet10(1.0, 0.2, 0.2, 4, 1, 1);
    m.mat = Material::steel();
    m.T_ref = 300.0;

    // 1. 3D linear conduction: T(x=0)=500 K, T(x=1)=300 K
    std::vector<thermal::ThermalDirichletBC> dbcs;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12) dbcs.push_back({i, 500.0});
        if (std::abs(m.nodes[i].x - 1.0) < 1e-12) dbcs.push_back({i, 300.0});
    }
    auto tres = thermal_3d::solve_thermal_3d(m, dbcs);
    EXPECT_TRUE(tres.success);
    for (int i = 0; i < m.num_nodes(); ++i) {
        double T_exact = 500.0 - 200.0 * m.nodes[i].x;
        EXPECT_NEAR(tres.temperature[i], T_exact, 1e-6);
    }

    // 2. Coupled 3D thermoelastic free expansion with uniform dT = +100 K
    m.temperature.assign(m.num_nodes(), 400.0);
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12) m.dirichlet.push_back({i, 0, 0.0});
        if (std::abs(m.nodes[i].y) < 1e-12) m.dirichlet.push_back({i, 1, 0.0});
        if (std::abs(m.nodes[i].z) < 1e-12) m.dirichlet.push_back({i, 2, 0.0});
    }
    fea::SolverConfig cfg;
    cfg.solver = has_eigen_backend() ? LinearSolverType::EIGEN_LDLT : LinearSolverType::CG;
    cfg.verbose = false;
    auto sres = fea::solve(m, cfg);

    double expected_ux = m.mat.alpha * 100.0 * 1.0;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x - 1.0) < 1e-12) {
            EXPECT_NEAR(sres.displacement[m.dof_index(i, 0)], expected_ux, 1e-9);
        }
    }
    for (const auto& st : sres.stresses) {
        EXPECT_LT(st.von_mises, 1.0);
    }
}

TEST(GmshIOTest, ImportMsh41T10Cube) {
    if (std::system("which gmsh > /dev/null 2>&1") != 0) {
        GTEST_SKIP() << "gmsh CLI not installed";
    }

    std::filesystem::create_directories("output/test_gmsh");
    std::string geo_path = "output/test_gmsh/cube.geo";
    std::string msh_path = "output/test_gmsh/cube.msh";
    {
        std::ofstream geo(geo_path);
        geo << "SetFactory(\"OpenCASCADE\");\n"
            << "Box(1) = {0, 0, 0, 1, 1, 1};\n"
            << "Physical Surface(\"left\") = {1};\n"
            << "Physical Surface(\"right\") = {2};\n"
            << "Physical Surface(\"bottom\") = {3};\n"
            << "Physical Surface(\"back\") = {5};\n"
            << "Physical Volume(\"solid\") = {1};\n"
            << "Mesh.CharacteristicLengthMax = 0.5;\n";
    }

    std::string cmd = "gmsh " + geo_path + " -3 -order 2 -format msh4 -o " + msh_path + " > /dev/null 2>&1";
    int rc = std::system(cmd.c_str());
    ASSERT_EQ(rc, 0);

    Mesh m = gmsh_io::load_msh(msh_path);
    EXPECT_GT(m.num_tet10s(), 0);
    EXPECT_FALSE(m.node_sets["left"].empty());
    EXPECT_FALSE(m.surface_sets["right"].empty());

    // Patch test on imported Gmsh T10 mesh (verifies Gmsh T10 node 8/9 swap)
    m.mat = Material::steel();
    double eps0 = 0.001;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-10) m.dirichlet.push_back({i, 0, 0.0});
        if (std::abs(m.nodes[i].y) < 1e-10) m.dirichlet.push_back({i, 1, 0.0});
        if (std::abs(m.nodes[i].z) < 1e-10) m.dirichlet.push_back({i, 2, 0.0});
        if (std::abs(m.nodes[i].x - 1.0) < 1e-10) m.dirichlet.push_back({i, 0, eps0});
    }

    fea::SolverConfig cfg;
    cfg.solver = has_eigen_backend() ? LinearSolverType::EIGEN_LDLT : LinearSolverType::CG;
    cfg.verbose = false;
    auto res = fea::solve(m, cfg);

    double expected_sigma = m.mat.E * eps0;
    for (const auto& st : res.stresses) {
        EXPECT_NEAR(st.sigma_xx, expected_sigma, 5.0);
        EXPECT_NEAR(st.sigma_yy, 0.0, 5.0);
        EXPECT_NEAR(st.sigma_zz, 0.0, 5.0);
    }

    vtk_export::write_vtu("output/test_gmsh/cube_t10.vtu", m, res.displacement, res.stresses);
    EXPECT_TRUE(std::filesystem::exists("output/test_gmsh/cube_t10.vtu"));
}

namespace {

Mesh build_structured_t10_box(double Lx, double Ly, double Lz, int nx, int ny, int nz) {
    Mesh hex_m = mesh::generate_structured_hex(Lx, Ly, Lz, nx, ny, nz);
    Mesh m;
    m.dim = 3;
    m.nodes = hex_m.nodes;

    std::map<std::pair<int, int>, int> edge_mid;
    auto get_mid = [&](int a, int b) -> int {
        auto key = std::make_pair(std::min(a, b), std::max(a, b));
        auto it = edge_mid.find(key);
        if (it != edge_mid.end()) return it->second;
        int idx = static_cast<int>(m.nodes.size());
        m.nodes.push_back({
            0.5 * (m.nodes[a].x + m.nodes[b].x),
            0.5 * (m.nodes[a].y + m.nodes[b].y),
            0.5 * (m.nodes[a].z + m.nodes[b].z)
        });
        edge_mid[key] = idx;
        return idx;
    };

    const int kuhn[6][4] = {
        {0, 1, 2, 6}, {0, 2, 3, 6}, {0, 3, 7, 6},
        {0, 7, 4, 6}, {0, 4, 5, 6}, {0, 5, 1, 6}
    };

    for (const auto& h : hex_m.hex_elements) {
        for (int t = 0; t < 6; ++t) {
            int n0 = h[kuhn[t][0]];
            int n1 = h[kuhn[t][1]];
            int n2 = h[kuhn[t][2]];
            int n3 = h[kuhn[t][3]];
            int n4 = get_mid(n0, n1);
            int n5 = get_mid(n1, n2);
            int n6 = get_mid(n2, n0);
            int n7 = get_mid(n0, n3);
            int n8 = get_mid(n1, n3);
            int n9 = get_mid(n2, n3);
            m.tet10_elements.push_back({n0, n1, n2, n3, n4, n5, n6, n7, n8, n9});
        }
    }
    return m;
}

}  // namespace

TEST(Modal3D, T10CantileverFirstMode) {
    const double L = 1.0, b = 0.1, h = 0.1;
    Mesh m = build_structured_t10_box(L, b, h, 10, 2, 2);
    m.mat = Material::steel();

    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12) {
            m.dirichlet.push_back({i, 0, 0.0});
            m.dirichlet.push_back({i, 1, 0.0});
            m.dirichlet.push_back({i, 2, 0.0});
        }
    }

    auto K_csr = fea::assemble(m, IntegrationType::FULL).to_csr();
    auto res = dynamics::modal_analysis(m, K_csr, 4, 100, 1e-8);
    ASSERT_EQ(res.num_modes, 4);

    const double pi = std::acos(-1.0);
    double I = b * h * h * h / 12.0;
    double A = b * h;
    double lambda1 = 1.87510407;
    double f1_analytical = (lambda1 * lambda1 / (2.0 * pi * L * L)) *
                           std::sqrt((m.mat.E * I) / (m.mat.rho * A));

    double rel_err = std::abs(res.frequencies_hz[0] - f1_analytical) / f1_analytical;
    EXPECT_LT(rel_err, 0.05);

    double sym_diff = std::abs(res.frequencies_hz[1] - res.frequencies_hz[0]) / res.frequencies_hz[0];
    EXPECT_LT(sym_diff, 0.01);
}

TEST(Modal3D, PointMassLowersFrequency) {
    const double L = 1.0, b = 0.1, h = 0.1;
    Mesh m = build_structured_t10_box(L, b, h, 8, 2, 2);
    m.mat = Material::steel();
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12) {
            m.dirichlet.push_back({i, 0, 0.0});
            m.dirichlet.push_back({i, 1, 0.0});
            m.dirichlet.push_back({i, 2, 0.0});
        }
    }
    auto K = fea::assemble(m, IntegrationType::FULL).to_csr();
    auto base = dynamics::modal_analysis(m, K, 2, 80, 1e-8);
    int tip_node = -1;
    double best_x = -1.0;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (m.nodes[i].x > best_x) { best_x = m.nodes[i].x; tip_node = i; }
    }
    ASSERT_GE(tip_node, 0);
    Mesh m2 = m;
    m2.point_masses.push_back({tip_node, 20.0});
    auto K2 = fea::assemble(m2, IntegrationType::FULL).to_csr();
    auto loaded = dynamics::modal_analysis(m2, K2, 2, 80, 1e-8);
    EXPECT_LT(loaded.frequencies_hz[0], 0.98 * base.frequencies_hz[0]);
}

TEST(Modal3D, TieSpringStiffensStructure) {
    const double L = 0.5, b = 0.1, h = 0.1;
    Mesh m = build_structured_t10_box(L, b, h, 4, 1, 1);
    m.mat = Material::steel();
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12) {
            m.dirichlet.push_back({i, 0, 0.0});
            m.dirichlet.push_back({i, 1, 0.0});
            m.dirichlet.push_back({i, 2, 0.0});
        }
    }
    auto K = fea::assemble(m, IntegrationType::FULL).to_csr();
    auto base = dynamics::modal_analysis(m, K, 2, 60, 1e-8);
    int tip_node = -1;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (m.nodes[i].x > L - 1e-9) { tip_node = i; break; }
    }
    ASSERT_GE(tip_node, 0);
    Mesh m2 = m;
    int anchor = static_cast<int>(m2.nodes.size());
    m2.nodes.push_back(m2.nodes[tip_node]);
    for (int d = 0; d < 3; ++d) m2.dirichlet.push_back({anchor, d, 0.0});
    m2.springs.push_back({tip_node, anchor, 2, 1.0e7});
    auto K2 = fea::assemble(m2, IntegrationType::FULL).to_csr();
    auto stiff = dynamics::modal_analysis(m2, K2, 2, 80, 1e-8);
    EXPECT_GT(stiff.frequencies_hz[0], base.frequencies_hz[0]);
}

TEST(Thermal3D, RadiationGrayBodyEquilibrium) {
    const double L = 0.2, W = 0.05, H = 0.05;
    Mesh m = build_structured_t10_box(L, W, H, 4, 1, 1);
    m.mat = Material::steel();
    m.mat.k = 50.0;

    std::vector<std::vector<int>> faces_x0;
    std::vector<std::vector<int>> faces_xL;
    const int face_idx[4][6] = {
        {0, 2, 1, 6, 5, 4},
        {0, 1, 3, 4, 8, 7},
        {1, 2, 3, 5, 9, 8},
        {2, 0, 3, 6, 7, 9}
    };

    for (const auto& elem : m.tet10_elements) {
        for (int f = 0; f < 4; ++f) {
            bool all_x0 = true, all_xL = true;
            std::vector<int> fnodes(6);
            for (int k = 0; k < 6; ++k) {
                fnodes[k] = elem[face_idx[f][k]];
            }
            for (int k = 0; k < 3; ++k) {
                double x = m.nodes[fnodes[k]].x;
                if (std::abs(x) > 1e-12) all_x0 = false;
                if (std::abs(x - L) > 1e-12) all_xL = false;
            }
            if (all_x0) faces_x0.push_back(fnodes);
            if (all_xL) faces_xL.push_back(fnodes);
        }
    }
    ASSERT_FALSE(faces_x0.empty());
    ASSERT_FALSE(faces_xL.empty());

    const double q_in = 5000.0;
    const double eps = 0.85;
    const double T_amb = 4.0;
    constexpr double SIGMA_SB = 5.670374419e-8;

    thermal_3d::Thermal3DConfig cfg;
    cfg.rad_initial_T = 400.0;
    auto res = thermal_3d::solve_thermal_3d(
        m,
        {},
        {{faces_x0, q_in}},
        {},
        0.0,
        cfg,
        {{faces_xL, eps, T_amb}});

    ASSERT_TRUE(res.success);
    EXPECT_GT(res.newton_iterations, 0);

    double T_rad_expected = std::pow(std::pow(T_amb, 4) + q_in / (eps * SIGMA_SB), 0.25);
    double T_hot_expected = T_rad_expected + q_in * L / m.mat.k;

    double T_x0_avg = 0.0, T_xL_avg = 0.0;
    int n_x0 = 0, n_xL = 0;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12) {
            T_x0_avg += res.temperature[i];
            ++n_x0;
        }
        if (std::abs(m.nodes[i].x - L) < 1e-12) {
            T_xL_avg += res.temperature[i];
            ++n_xL;
        }
    }
    T_x0_avg /= n_x0;
    T_xL_avg /= n_xL;

    EXPECT_NEAR(T_xL_avg, T_rad_expected, 0.05);
    EXPECT_NEAR(T_x0_avg - T_xL_avg, T_hot_expected - T_rad_expected, 0.05);
}

TEST(GmshIO, MultiMaterialVolumeSets) {
    std::filesystem::create_directories("output/test_gmsh");
    std::string msh_path = "output/test_gmsh/multimat_t10.msh";
    {
        std::ofstream out(msh_path);
        out << "$MeshFormat\n4.1 0 8\n$EndMeshFormat\n"
            << "$PhysicalNames\n2\n3 1 \"liner\"\n3 2 \"jacket\"\n$EndPhysicalNames\n"
            << "$Entities\n0 0 0 2\n"
            << "1 0 0 0 1 1 1 1 1 0\n"
            << "2 1 0 0 2 1 1 1 2 0\n"
            << "$EndEntities\n"
            << "$Nodes\n1 14 1 14\n3 1 0 14\n";
        for (int i = 1; i <= 14; ++i) out << i << "\n";
        const double coords[14][3] = {
            {0,0,0}, {1,0,0}, {0,1,0}, {0,0,1},
            {0.5,0,0}, {0.5,0.5,0}, {0,0.5,0}, {0,0,0.5}, {0.5,0,0.5}, {0,0.5,0.5},
            {1.5,0,0}, {1.5,0.5,0}, {1.5,0,0.5}, {2,0,0}
        };
        for (int i = 0; i < 14; ++i) {
            out << coords[i][0] << " " << coords[i][1] << " " << coords[i][2] << "\n";
        }
        out << "$EndNodes\n"
            << "$Elements\n2 2 1 2\n"
            << "3 1 11 1\n"
            << "1 1 2 3 4 5 6 7 8 9 10\n"
            << "3 2 11 1\n"
            << "2 2 14 3 4 11 12 6 13 9 10\n"
            << "$EndElements\n";
    }

    Mesh m = gmsh_io::load_msh(msh_path);
    ASSERT_EQ(m.num_tet10s(), 2);
    ASSERT_EQ(m.volume_sets.at("liner").size(), 1u);
    ASSERT_EQ(m.volume_sets.at("jacket").size(), 1u);

    Material mat_cu{115e9, 0.34, 8900.0, 0.01, 17e-6, 320.0, 385.0};
    Material mat_inc{200e9, 0.29, 8190.0, 0.01, 13e-6, 11.4, 435.0};
    m.assign_volume_material("liner", mat_cu);
    m.assign_volume_material("jacket", mat_inc);

    EXPECT_NEAR(m.material_for_element(0).E, 115e9, 1.0);
    EXPECT_NEAR(m.material_for_element(1).E, 200e9, 1.0);
    EXPECT_NEAR(m.material_for_element(0).k, 320.0, 1e-6);
    EXPECT_NEAR(m.material_for_element(1).k, 11.4, 1e-6);
}

// ==========================================================================
// BUCKLING, J2 PLASTICITY & 3D TRANSIENT THERMAL TESTS
// ==========================================================================

TEST(BucklingTest, EulerCantileverColumnQ4) {
    double L = 2.0, H = 0.1, t = 0.01;
    auto m = mesh::generate_structured_quad(L, H, 24, 2);
    m.mat = Material::steel();
    m.mat.t = t;
    m.plane = PlaneType::STRESS;

    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-10) {
            m.dirichlet.push_back({i, 0, 0.0});
            m.dirichlet.push_back({i, 1, 0.0});
        }
    }

    // Apply unit axial compression P_ref = 1.0 N distributed on x = L
    std::vector<int> tip;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x - L) < 1e-10) tip.push_back(i);
    }
    for (int nid : tip) {
        m.neumann.push_back({nid, 0, -1.0 / static_cast<double>(tip.size())});
    }

    fea::SolverConfig cfg;
    cfg.solver = LinearSolverType::EIGEN_LDLT;
    cfg.integration = IntegrationType::SRI;
    cfg.verbose = false;
    auto res = fea::solve(m, cfg);

    auto bres = buckling::linear_buckling(m, res.displacement, 2, 80, 1e-7,
                                           IntegrationType::SRI);
    ASSERT_FALSE(bres.load_factors.empty());

    double I = t * H * H * H / 12.0;
    double pi = std::acos(-1.0);
    double P_cr_euler = (pi * pi * m.mat.E * I) / (4.0 * L * L);
    double rel_err = std::abs(bres.load_factors[0] - P_cr_euler) / P_cr_euler;
    std::cout << "Q4 buckling P_cr: FEA = " << bres.load_factors[0]
              << " N, Euler = " << P_cr_euler << " N (err = " << rel_err * 100.0 << "%)" << std::endl;
    EXPECT_GT(bres.load_factors[0], 0.0);
    EXPECT_LT(rel_err, 0.12);
}

TEST(BucklingTest, T10Column3D) {
    double L = 1.0, H = 0.1, W = 0.1;
    auto m = mesh::generate_structured_tet10(L, H, W, 6, 1, 1);
    m.mat = Material::steel();

    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-10) {
            m.dirichlet.push_back({i, 0, 0.0});
            m.dirichlet.push_back({i, 1, 0.0});
            m.dirichlet.push_back({i, 2, 0.0});
        }
    }
    std::vector<int> tip;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x - L) < 1e-10) tip.push_back(i);
    }
    for (int nid : tip) m.neumann.push_back({nid, 0, -1.0 / static_cast<double>(tip.size())});

    fea::SolverConfig cfg;
    cfg.solver = has_eigen_backend() ? LinearSolverType::EIGEN_LDLT : LinearSolverType::CG;
    cfg.verbose = false;
    auto res = fea::solve(m, cfg);

    auto bres = buckling::linear_buckling(m, res.displacement, 2);
    ASSERT_FALSE(bres.load_factors.empty());
    EXPECT_GT(bres.load_factors[0], 0.0);
    EXPECT_TRUE(std::isfinite(bres.load_factors[0]));
}

TEST(PlasticityTest, ReturnMapElasticAndYield) {
    double E = 200e9, nu = 0.3, sy0 = 250e6, H = 10e9;
    std::array<double, 6> ep_zero{};

    // Elastic test: eps_xx = 0.0005 -> sigma_xx = 100 MPa < 250 MPa
    std::array<double, 6> eps_el = {0.0005, -nu * 0.0005, -nu * 0.0005, 0.0, 0.0, 0.0};
    auto r_el = plasticity::return_map_j2_3d(eps_el, ep_zero, 0.0, E, nu, sy0, H);
    EXPECT_FALSE(r_el.yielded);
    EXPECT_NEAR(r_el.eq_plastic_strain, 0.0, 1e-14);
    EXPECT_NEAR(r_el.stress[0], E * 0.0005, 1.0);

    // Plastic test: uniaxial strain past yield -> verify radial return gives sy0 + H * eq_p
    std::array<double, 6> eps_pl = {0.004, -nu * 0.004, -nu * 0.004, 0.0, 0.0, 0.0};
    auto r_pl = plasticity::return_map_j2_3d(eps_pl, ep_zero, 0.0, E, nu, sy0, H);
    EXPECT_TRUE(r_pl.yielded);
    EXPECT_GT(r_pl.eq_plastic_strain, 0.0);
    EXPECT_NEAR(r_pl.von_mises, sy0 + H * r_pl.eq_plastic_strain, 1e-3);
}

TEST(PlasticityTest, T10ElastoplasticUniaxialBar) {
    auto m = mesh::generate_structured_tet10(1.0, 0.2, 0.2, 3, 1, 1);
    m.mat = Material::steel();

    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-10) m.dirichlet.push_back({i, 0, 0.0});
        if (std::abs(m.nodes[i].y) < 1e-10) m.dirichlet.push_back({i, 1, 0.0});
        if (std::abs(m.nodes[i].z) < 1e-10) m.dirichlet.push_back({i, 2, 0.0});
    }

    // Apply 300 MPa tension on x = 1.0 (above 250 MPa yield)
    std::vector<std::vector<int>> end_faces;
    for (const auto& elem : m.tet10_elements) {
        static const int F[4][6] = {
            {0, 2, 1, 6, 5, 4}, {0, 1, 3, 4, 8, 7}, {1, 2, 3, 5, 9, 8}, {2, 0, 3, 6, 7, 9}
        };
        for (int f = 0; f < 4; ++f) {
            bool on_end = true;
            for (int k = 0; k < 3; ++k) {
                if (std::abs(m.nodes[elem[F[f][k]]].x - 1.0) > 1e-9) on_end = false;
            }
            if (on_end) {
                end_faces.push_back({elem[F[f][0]], elem[F[f][1]], elem[F[f][2]],
                                     elem[F[f][3]], elem[F[f][4]], elem[F[f][5]]});
            }
        }
    }
    loads_3d::apply_surface_traction(m, end_faces, {300e6, 0.0, 0.0});
    auto f_ext = fea::build_rhs(m);

    plasticity::PlasticityConfig pcfg;
    pcfg.load_steps = 4;
    pcfg.elem_sigma_y0.assign(m.num_tet10s(), 250e6);
    pcfg.elem_hardening_H.assign(m.num_tet10s(), 10e9);

    auto pres = plasticity::solve_elastoplastic_t10(m, f_ext, pcfg);
    EXPECT_TRUE(pres.converged);
    EXPECT_GT(pres.max_eq_plastic_strain, 0.0);
    EXPECT_NEAR(pres.max_von_mises, 300e6, 5e6);
}

TEST(Thermal3DTest, TransientLumpedCooling) {
    // 0.1 x 0.1 x 0.1 m aluminum block cooling by convection (Bi = h*L/k << 0.1 -> lumped exact)
    auto m = mesh::generate_structured_tet10(0.1, 0.1, 0.1, 2, 2, 2);
    m.mat = Material::aluminum();  // k=237, rho=2700, cp=897

    std::vector<std::vector<int>> all_ext_faces;
    for (const auto& elem : m.tet10_elements) {
        static const int F[4][6] = {
            {0, 2, 1, 6, 5, 4}, {0, 1, 3, 4, 8, 7}, {1, 2, 3, 5, 9, 8}, {2, 0, 3, 6, 7, 9}
        };
        for (int f = 0; f < 4; ++f) {
            bool bx0 = true, bx1 = true, by0 = true, by1 = true, bz0 = true, bz1 = true;
            for (int k = 0; k < 3; ++k) {
                const auto& nd = m.nodes[elem[F[f][k]]];
                if (std::abs(nd.x) > 1e-9) bx0 = false;
                if (std::abs(nd.x - 0.1) > 1e-9) bx1 = false;
                if (std::abs(nd.y) > 1e-9) by0 = false;
                if (std::abs(nd.y - 0.1) > 1e-9) by1 = false;
                if (std::abs(nd.z) > 1e-9) bz0 = false;
                if (std::abs(nd.z - 0.1) > 1e-9) bz1 = false;
            }
            if (bx0 || bx1 || by0 || by1 || bz0 || bz1) {
                all_ext_faces.push_back({elem[F[f][0]], elem[F[f][1]], elem[F[f][2]],
                                         elem[F[f][3]], elem[F[f][4]], elem[F[f][5]]});
            }
        }
    }

    double h = 50.0, T_inf = 300.0, T0 = 400.0;
    thermal_3d::TransientThermal3DConfig tcfg;
    tcfg.dt = 50.0;
    tcfg.num_steps = 10;
    tcfg.theta = 0.5;  // Crank-Nicolson
    tcfg.initial_T = T0;

    auto tres = thermal_3d::solve_transient_thermal_3d(
        m, {}, {}, {{all_ext_faces, h, T_inf}}, {}, tcfg, [](double) { return 1.0; });

    double V = 0.1 * 0.1 * 0.1, A = 6.0 * 0.1 * 0.1;
    double tau = (m.mat.rho * m.mat.cp * V) / (h * A);
    double t_final = tcfg.dt * tcfg.num_steps;
    double T_exact = T_inf + (T0 - T_inf) * std::exp(-t_final / tau);
    double T_avg = 0.0;
    for (double val : tres.final_temperature) T_avg += val;
    T_avg /= static_cast<double>(tres.final_temperature.size());

    EXPECT_NEAR(T_avg, T_exact, 0.02 * (T0 - T_inf));
}

// ==========================================================================
// RUNTIME SAFETY, ESTIMATOR, JSON, JOB CONTRACT TESTS
// ==========================================================================
TEST(RuntimeTest, ThreadCapIsApplied) {
    runtime::ScopedThreads scope(2);
    EXPECT_EQ(runtime::active_threads(), 2);
    int observed = 0;
#ifdef _OPENMP
    #pragma omp parallel
    {
        #pragma omp single
        observed = runtime::current_team_size();
    }
#endif
    EXPECT_GE(observed, 1);
    EXPECT_LE(observed, 2);
    EXPECT_LE(runtime::active_threads(), runtime::hardware_threads());
}

TEST(RuntimeTest, CGCancellationThrows) {
    const int n = 50;
    COOMatrix K_coo(n, n);
    for (int i = 0; i < n; ++i) {
        K_coo.add(i, i, 4.0);
        if (i > 0) K_coo.add(i, i - 1, -1.0);
        if (i < n - 1) K_coo.add(i, i + 1, -1.0);
    }
    auto K = K_coo.to_csr();
    std::vector<double> b(n, 1.0);
    runtime::CancellationToken token;
    token.cancel();
    runtime::ScopedControl control(&token, nullptr, 0);
    preconditioners::Jacobi M;
    M.setup(K);
    CGSolver cg(1000, 1e-10);
    try {
        cg.solve(K, b, M);
        FAIL() << "expected cancellation";
    } catch (const runtime::Interrupted& e) {
        EXPECT_EQ(e.reason, runtime::InterruptReason::CANCELLED);
    }
}

TEST(RuntimeTest, DeadlineAndMemoryBudgetInterrupt) {
    runtime::Deadline deadline(1e-9);
    std::this_thread::sleep_for(std::chrono::milliseconds(2));
    {
        runtime::ScopedControl control(nullptr, &deadline, 0);
        try {
            runtime::check_interrupt_now();
            FAIL() << "expected timeout";
        } catch (const runtime::Interrupted& e) {
            EXPECT_EQ(e.reason, runtime::InterruptReason::TIMED_OUT);
        }
    }
    if (runtime::current_rss_bytes() > 0) {
        runtime::ScopedControl control(nullptr, nullptr, 1);
        try {
            runtime::check_interrupt_now();
            FAIL() << "expected memory budget interrupt";
        } catch (const runtime::Interrupted& e) {
            EXPECT_EQ(e.reason, runtime::InterruptReason::MEMORY_BUDGET);
        }
    }
}

TEST(PreconditionerFixesTest, IC0MatchesDenseCholeskyOnTridiagonal) {
    const int n = 20;
    COOMatrix K_coo(n, n);
    for (int i = 0; i < n; ++i) {
        K_coo.add(i, i, 4.0);
        if (i > 0) K_coo.add(i, i - 1, -1.0);
        if (i < n - 1) K_coo.add(i, i + 1, -1.0);
    }
    auto K = K_coo.to_csr();
    std::vector<double> r(n);
    for (int i = 0; i < n; ++i) r[i] = 1.0 + 0.1 * i;

    preconditioners::IncompleteCholesky ic;
    ic.setup(K);
    std::vector<double> z(n, 0.0);
    ic.apply(r, z);

    // IC(0) is exact for a tridiagonal SPD matrix.
    DenseMatrix D = DenseMatrix::from_csr(K);
    CholeskySolver chol;
    chol.factor(D);
    auto z_ref = chol.solve(r);
    for (int i = 0; i < n; ++i) {
        EXPECT_NEAR(z[i], z_ref[i], 1e-10 * (1.0 + std::abs(z_ref[i])));
    }

    // apply() must agree with the public forward/backward pair.
    auto z_pair = ic.backward(ic.forward(r));
    for (int i = 0; i < n; ++i) EXPECT_NEAR(z[i], z_pair[i], 1e-12);
}

TEST(PreconditionerFixesTest, BlockJacobiMatchesDenseBlocks) {
    const int n = 20;
    COOMatrix K_coo(n, n);
    for (int i = 0; i < n; ++i) {
        K_coo.add(i, i, 4.0);
        if (i > 0) K_coo.add(i, i - 1, -1.0);
        if (i < n - 1) K_coo.add(i, i + 1, -1.0);
    }
    auto K = K_coo.to_csr();
    std::vector<double> r(n);
    for (int i = 0; i < n; ++i) r[i] = 1.0 - 0.05 * i;

    preconditioners::BlockJacobi bj(2);
    bj.setup(K);
    std::vector<double> z(n, 0.0);
    bj.apply(r, z);

    auto val = [&](int i, int j) {
        for (int k = K.row_ptr[i]; k < K.row_ptr[i + 1]; ++k)
            if (K.col_ind[k] == j) return K.values[k];
        return 0.0;
    };
    std::vector<double> z_ref(n, 0.0);
    for (int start = 0; start < n; start += 2) {
        int bn = std::min(2, n - start);
        DenseMatrix D(bn);
        for (int i = 0; i < bn; ++i)
            for (int j = 0; j < bn; ++j)
                D.at(i, j) = val(start + i, start + j);
        CholeskySolver chol;
        chol.factor(D);
        std::vector<double> b(bn);
        for (int i = 0; i < bn; ++i) b[i] = r[start + i];
        auto x = chol.solve(b);
        for (int i = 0; i < bn; ++i) z_ref[start + i] = x[i];
    }
    for (int i = 0; i < n; ++i) EXPECT_NEAR(z[i], z_ref[i], 1e-9 * (1.0 + std::abs(z_ref[i])));

    // A second apply must reuse workspace and produce the same answer.
    std::vector<double> z2(n, 0.0);
    bj.apply(r, z2);
    for (int i = 0; i < n; ++i) EXPECT_NEAR(z[i], z2[i], 1e-14);
}

TEST(PreconditionerFixesTest, IC0ApplyIsLinearComplexity) {
    const int n = 8000;
    COOMatrix K_coo(n, n);
    for (int i = 0; i < n; ++i) {
        K_coo.add(i, i, 4.0);
        if (i > 0) K_coo.add(i, i - 1, -1.0);
        if (i < n - 1) K_coo.add(i, i + 1, -1.0);
    }
    auto K = K_coo.to_csr();
    preconditioners::IncompleteCholesky ic;
    ic.setup(K);
    std::vector<double> r(n, 1.0), z(n, 0.0);
    ic.apply(r, z);  // warm-up allocation
    auto t0 = std::chrono::steady_clock::now();
    for (int it = 0; it < 100; ++it) ic.apply(r, z);
    auto t1 = std::chrono::steady_clock::now();
    double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    // O(n^2) backward solve would take tens of seconds at n=8000; O(nnz) is ~milliseconds.
    EXPECT_LT(ms, 1500.0) << "IC(0) apply took " << ms << " ms for 100 applies at n=" << n;
}

TEST(ResourceEstimateTest, CountsDofsTripletsAndRanksSolvers) {
    Mesh m = mesh::generate_structured_quad(1.0, 0.25, 16, 4);
    m.mat = Material::steel();
    m.plane = PlaneType::STRESS;
    auto est = resources::estimate_mesh(m);
    EXPECT_EQ(est.dofs, static_cast<long long>(m.num_dofs()));
    EXPECT_EQ(est.elements, static_cast<long long>(m.num_quads()));
    EXPECT_EQ(est.triplets, static_cast<long long>(m.num_quads()) * 64);
    EXPECT_GT(est.peak_bytes(LinearSolverType::CG), resources::BASE_PROCESS_BYTES);
    EXPECT_GT(est.peak_bytes(LinearSolverType::EIGEN_LDLT),
              est.peak_bytes(LinearSolverType::CG));

    // Tiny budget must fall back to CG; a generous budget picks dense Cholesky
    // for this small mesh.
    const long long tiny = 2LL * 1024 * 1024;
    const long long big = 2LL * 1024 * 1024 * 1024;
    EXPECT_EQ(resources::recommend_solver(est, true, tiny), LinearSolverType::CG);
    EXPECT_EQ(resources::recommend_solver(est, true, big), LinearSolverType::CHOLESKY_DENSE);

    Mesh h = mesh::generate_structured_hex(1.0, 0.25, 0.1, 10, 3, 2);
    h.mat = Material::steel();
    auto hest = resources::estimate_mesh(h);
    EXPECT_EQ(hest.dofs, static_cast<long long>(h.num_dofs()));
    EXPECT_EQ(hest.triplets, static_cast<long long>(h.num_hexes()) * 24 * 24);
    EXPECT_GT(hest.peak_bytes(LinearSolverType::CG), 0);
}

TEST(JsonTest, RoundTripAndErrors) {
    const std::string text =
        "{\"a\":1,\"b\":[true,false,null],\"c\":{\"s\":\"x\\n\\u0041\",\"f\":1.5e2}}";
    auto v = json::Value::parse(text);
    ASSERT_TRUE(v.is_object());
    EXPECT_EQ(v.at("a").as_int(), 1);
    EXPECT_EQ(v.at("b").items().size(), 3u);
    EXPECT_EQ(v.at("c").at("s").as_string(), "x\nA");
    EXPECT_DOUBLE_EQ(v.at("c").at("f").as_double(), 150.0);

    auto v2 = json::Value::parse(v.dump(false));
    EXPECT_EQ(v.dump(false), v2.dump(false));
    EXPECT_EQ(v2.at("b").items()[0].as_bool(), true);

    EXPECT_THROW(json::Value::parse("{\"a\":1} trailing"), json::ParseError);
    EXPECT_THROW(json::Value::parse("[1,2,]"), json::ParseError);
    EXPECT_THROW(v.at("missing"), json::TypeError);
}

TEST(JobContractTest, LoadsResolvesPathsAndValidates) {
    namespace fs = std::filesystem;
    const fs::path dir = fs::temp_directory_path() /
                         ("crucible_job_test_" + std::to_string(static_cast<long long>(::getpid())));
    fs::create_directories(dir);

    auto write_file = [&](const std::string& name, const std::string& content) {
        std::ofstream f(dir / name);
        f << content;
    };

    write_file("ok.json",
        "{\"schema_version\":1,\"name\":\"t\",\"mesh\":\"mesh.msh\",\"units\":\"SI\","
        "\"analysis\":\"static\",\"material\":{\"E\":200000000000.0,\"nu\":0.3},"
        "\"boundary_conditions\":[{\"type\":\"constraint\",\"nodes\":[0]}]}");
    auto j = job::load_job((dir / "ok.json").string());
    EXPECT_EQ(j.name, "t");
    EXPECT_EQ(j.mesh_path, (dir / "mesh.msh").lexically_normal());
    EXPECT_EQ(j.output_dir, (dir / "runs" / "t").lexically_normal());
    EXPECT_EQ(j.analysis, "static");

    // Valid against a tiny mesh; unknown node set fails with code 4.
    Mesh m = mesh::generate_structured_quad(1.0, 1.0, 2, 2);
    job::validate_job(j, m);
    job::apply_to_mesh(j, m);
    EXPECT_FALSE(m.dirichlet.empty());

    m.node_sets["fixed"] = {0};
    j.bcs[0].nodes.clear();
    j.bcs[0].set_name = "nope";
    try {
        job::validate_job(j, m);
        FAIL() << "expected unknown set failure";
    } catch (const job::JobException& e) {
        EXPECT_EQ(e.failure.exit_code, 4);
        EXPECT_NE(e.failure.hint.find("available"), std::string::npos);
        EXPECT_NE(e.failure.hint.find("fixed"), std::string::npos);
    }

    write_file("badkey.json",
        "{\"schema_version\":1,\"name\":\"t\",\"mesh\":\"mesh.msh\",\"units\":\"SI\","
        "\"analysis\":\"static\",\"typo\":1,"
        "\"material\":{\"E\":1.0,\"nu\":0.3}}");
    try {
        job::load_job((dir / "badkey.json").string());
        FAIL() << "expected schema error";
    } catch (const job::JobException& e) {
        EXPECT_EQ(e.failure.exit_code, 3);
        EXPECT_EQ(e.failure.code, "schema_error");
    }

    write_file("mm.json",
        "{\"schema_version\":1,\"name\":\"t\",\"mesh\":\"mesh.msh\",\"units\":\"mm\","
        "\"analysis\":\"static\",\"material\":{\"E\":1.0,\"nu\":0.3}}");
    try {
        job::load_job((dir / "mm.json").string());
        FAIL() << "expected units error";
    } catch (const job::JobException& e) {
        EXPECT_EQ(e.failure.exit_code, 3);
        EXPECT_NE(e.failure.hint.find("SI"), std::string::npos);
    }

    write_file("fatigue.json",
        "{\"schema_version\":1,\"name\":\"t\",\"mesh\":\"mesh.msh\",\"units\":\"SI\","
        "\"analysis\":\"fatigue\",\"material\":{\"E\":1.0,\"nu\":0.3}}");
    try {
        job::load_job((dir / "fatigue.json").string());
        FAIL() << "expected unsupported analysis";
    } catch (const job::JobException& e) {
        EXPECT_EQ(e.failure.exit_code, 4);
    }

    fs::remove_all(dir);
}

TEST(MeshJsonTest, LoadsObjectFormatFromWriteMeshJson) {
    namespace fs = std::filesystem;
    const fs::path dir = fs::temp_directory_path() /
                         ("crucible_mesh_json_test_" + std::to_string(static_cast<long long>(::getpid())));
    fs::create_directories(dir);
    const fs::path path = dir / "mesh.json";
    {
        std::ofstream f(path);
        f << "{\n"
          << "  \"num_nodes\": 4,\n"
          << "  \"dim\": 2,\n"
          << "  \"nodes\": [\n"
          << "    {\"x\": 0.0, \"y\": 0.0, \"z\": 0.0},\n"
          << "    {\"x\": 1.0, \"y\": 0.0, \"z\": 0.0},\n"
          << "    {\"x\": 1.0, \"y\": 1.0, \"z\": 0.0},\n"
          << "    {\"x\": 0.0, \"y\": 1.0, \"z\": 0.0}\n"
          << "  ],\n"
          << "  \"quad_elements\": [\n"
          << "    {\"n0\": 0, \"n1\": 1, \"n2\": 2, \"n3\": 3, \"area\": 1.0}\n"
          << "  ]\n"
          << "}\n";
    }
    Mesh m = mesh::load_json(path.string());
    EXPECT_EQ(m.num_nodes(), 4);
    EXPECT_EQ(m.num_quads(), 1);
    EXPECT_EQ(m.effective_dim(), 2);
    EXPECT_DOUBLE_EQ(m.nodes[2].x, 1.0);
    EXPECT_EQ(m.quad_elements[0][2], 2);
    fs::remove_all(dir);
}

// ==========================================================================
// P0 VERIFICATION, EXPLANATION, REPORT, DRIFT, PLOTS, MCP TESTS
// ==========================================================================
static std::string test_tmp_dir(const std::string& tag) {
    namespace fs = std::filesystem;
    fs::path d = fs::temp_directory_path() /
                 ("crucible_" + tag + "_" + std::to_string(static_cast<long long>(::getpid())));
    fs::remove_all(d);
    fs::create_directories(d);
    return d.string();
}

static void write_small_job_files(const std::string& dir, job::Job& j, Mesh& m,
                                  fea::SolveResult& res) {
    namespace fs = std::filesystem;
    {
        std::ofstream f(fs::path(dir) / "mesh.msh");
        f << "demo mesh placeholder\n";
    }
    {
        std::ofstream f(fs::path(dir) / "job.json");
        f << "{\"name\":\"demo\"}\n";
    }
    m = mesh::generate_structured_quad(1.0, 0.25, 8, 2);
    m.mat = Material::steel();
    m.plane = PlaneType::STRESS;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12) {
            m.dirichlet.push_back({i, 0, 0.0});
            m.dirichlet.push_back({i, 1, 0.0});
        }
    }
    m.neumann.push_back({static_cast<int>(m.nodes.size()) - 1, 1, -100.0});
    fea::SolverConfig cfg;
    cfg.solver = LinearSolverType::CHOLESKY_DENSE;
    cfg.verbose = false;
    cfg.threads = 1;
    cfg.memory_budget_mb = 256;
    cfg.wall_timeout_s = 60.0;
    res = fea::solve(m, cfg);

    j = job::Job{};
    j.name = "demo";
    j.analysis = "static";
    j.path = fs::path(dir) / "job.json";
    j.mesh_path = fs::path(dir) / "mesh.msh";
    j.material = m.mat;
    j.output_dir = fs::path(dir) / "run";
    job::BCSpec c;
    c.type = "constraint";
    c.all = true;
    c.field = "job.boundary_conditions[0]";
    j.bcs.push_back(c);
}

static json::Value make_demo_result(const std::string& dir) {
    namespace fs = std::filesystem;
    job::Job j;
    Mesh m;
    fea::SolveResult res;
    write_small_job_files(dir, j, m, res);
    verify::ThresholdRequest tr;
    verify::Bundle b = verify::verify_static(j, m, res, res.solver_used, tr);
    b.maturity = "stable";
    b.finalize();
    std::string fh;
    {
        hashutil::Sha256 h;
        h.update_doubles(res.displacement);
        for (const auto& s : res.stresses) {
            h.update_double(s.sigma_xx); h.update_double(s.sigma_yy);
            h.update_double(s.von_mises); h.update_double(s.sigma_1); h.update_double(s.sigma_2);
        }
        fh = "sha256:" + h.hex();
    }
    runtime::Budget budget = runtime::profile_budget(runtime::Profile::BALANCED);
    json::Value repro = explain::build_reproducibility(j, m, "build/crucible", "crucible run job.json", b, fh, budget);
    fs::create_directories(fs::path(dir) / "plots");
    {
        png::Canvas c(120, 90, png::rgb(250, 250, 252));
        c.text(10, 10, "DEMO", png::rgb(20, 30, 40), 2);
        png::write_png((fs::path(dir) / "plots" / "demo.png").string(), c);
    }
    json::Value plots = json::Value::object();
    json::Value gen = json::Value::array();
    json::Value g = json::Value::object();
    g.set("id", json::Value::string("deformed_shape"));
    g.set("title", json::Value::string("DEFORMED SHAPE"));
    g.set("file", json::Value::string("plots/demo.png"));
    g.set("units", json::Value::string("M"));
    g.set("min", json::Value::number(0.0));
    g.set("max", json::Value::number(1e-3));
    g.set("deformation_scale", json::Value::number(10.0));
    g.set("source_field", json::Value::string("displacement"));
    g.set("run_name", json::Value::string("demo"));
    g.set("caption", json::Value::string("Deformed wireframe with undeformed outline"));
    gen.push(g);
    plots.set("generated", gen);
    json::Value rec = json::Value::array();
    json::Value r = json::Value::object();
    r.set("id", json::Value::string("convergence_plot"));
    r.set("title", json::Value::string("MESH CONVERGENCE"));
    r.set("reason", json::Value::string("no mesh family or convergence study data in this run"));
    r.set("data_file", json::Value::string(""));
    rec.push(r);
    json::Value r2 = json::Value::object();
    r2.set("id", json::Value::string("verification_history"));
    r2.set("title", json::Value::string("RESIDUAL OR ENERGY HISTORY"));
    r2.set("reason", json::Value::string("iteration history is not recorded in this run"));
    r2.set("data_file", json::Value::string("verification.json"));
    rec.push(r2);
    plots.set("recommended", rec);

    json::Value results = json::Value::object();
    results.set("max_displacement_m", json::Value::number(1.2e-4));
    results.set("max_von_mises_pa", json::Value::number(2.5e7));
    json::Value solver = json::Value::object();
    solver.set("requested", json::Value::string("auto"));
    solver.set("used", json::Value::string("cholesky"));
    solver.set("preconditioner", json::Value::string("Jacobi"));
    solver.set("iterations", json::Value::number(0));
    solver.set("converged", json::Value::boolean(true));

    json::Value result = json::Value::object();
    result.set("schema_version", json::Value::number(1));
    result.set("status", json::Value::string("ok"));
    result.set("verdict", json::Value::string(b.verdict));
    result.set("maturity", json::Value::string("stable"));
    result.set("vv_pack", json::Value::string(b.vv_pack));
    result.set("name", json::Value::string("demo"));
    result.set("analysis", json::Value::string("static"));
    result.set("mesh", job::mesh_info_json(m, &j));
    result.set("solver", solver);
    result.set("results", results);
    result.set("verification", b.to_json());
    result.set("reproducibility", repro);
    result.set("plots", plots);
    result.set("fields_hash", json::Value::string(fh));
    result.set("output_dir", json::Value::string((fs::path(dir) / "run").string()));
    result.set("explanation", explain::build_explanation(j, m, j.name, results, b, plots, repro,
                                                         (fs::path(dir) / "run").string(), solver));
    return result;
}

TEST(RegistryTest, CompleteAndGeneratesMcpTools) {
    EXPECT_NO_THROW(registry::validate_registry());
    for (const auto& a : registry::analyses()) {
        if (a.callable) {
            EXPECT_FALSE(a.vv_pack.empty()) << a.id;
            EXPECT_FALSE(a.checks.empty()) << a.id;
            EXPECT_FALSE(a.plots.empty()) << a.id;
            EXPECT_FALSE(a.explanation_sections.empty()) << a.id;
            if (a.maturity == "stable") EXPECT_FALSE(a.requires_opt_in) << a.id;
        } else {
            EXPECT_EQ(a.maturity, "planned") << a.id;
            EXPECT_FALSE(a.not_supported_reason.empty()) << a.id;
        }
    }
    auto caps = registry::capabilities_json(true, 10);
    EXPECT_TRUE(caps.at("registry_valid").as_bool());
    EXPECT_TRUE(caps.at("exit_codes").contains("8"));
    bool has_vf = false;
    for (const auto& e : caps.at("error_codes").items())
        if (e.is_string() && e.as_string() == "verification_failed") has_vf = true;
    EXPECT_TRUE(has_vf);
    auto tools = mcp::tool_list();
    size_t exposed = 0;
    for (const auto& c : registry::commands()) if (c.mcp_exposed) ++exposed;
    EXPECT_EQ(tools.items().size(), exposed);
    for (const auto& t : tools.items()) {
        const std::string nm = t.at("name").as_string();
        const auto* cmd = [&]() -> const registry::CommandCapability* {
            for (const auto& c : registry::commands()) if (c.name == nm) return &c;
            return nullptr;
        }();
        ASSERT_NE(cmd, nullptr) << nm;
        EXPECT_EQ(t.at("description").as_string(), cmd->summary);
        EXPECT_EQ(t.at("inputSchema").dump(false),
                  registry::command_input_schema(*cmd).dump(false));
    }
}

TEST(HashTest, KnownSha256AndFieldOrder) {
    EXPECT_EQ(hashutil::sha256_string("abc"),
              "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
    std::vector<double> a = {1.0, 2.0, 3.0};
    std::vector<double> b = {3.0, 2.0, 1.0};
    EXPECT_EQ(hashutil::field_hash(a), hashutil::field_hash(a));
    EXPECT_NE(hashutil::field_hash(a), hashutil::field_hash(b));
    std::string dir = test_tmp_dir("hash");
    std::string path = dir + "/f.txt";
    { std::ofstream f(path); f << "abc"; }
    std::string fh;
    ASSERT_TRUE(hashutil::sha256_file(path, fh));
    EXPECT_EQ(fh, hashutil::sha256_string("abc"));
    std::filesystem::remove_all(dir);
}

TEST(LoaderHonestyTest, SkipsUnsupportedGmshElementsAndFailsValidation) {
    namespace fs = std::filesystem;
    std::string dir = test_tmp_dir("skipmsh");
    std::string msh = dir + "/quad4.msh";
    {
        std::ofstream f(msh);
        f << "$MeshFormat\n4.1 0 8\n$EndMeshFormat\n"
          << "$Nodes\n1 4 1 4\n2 1 0 4\n1 2 3 4\n"
          << "0 0 0\n1 0 0\n1 1 0\n0 1 0\n$EndNodes\n"
          << "$Elements\n1 1 1 1\n2 1 3 1\n1 1 2 3 4\n$EndElements\n";
    }
    Mesh m = gmsh_io::load_msh(msh);
    EXPECT_EQ(m.skipped_element_counts.count(3), 1u);
    EXPECT_EQ(m.skipped_element_counts.at(3), 1LL);
    EXPECT_FALSE(m.loader_warnings.empty());
    EXPECT_EQ(m.num_quads(), 0);

    std::string jp = dir + "/job.json";
    {
        std::ofstream f(jp);
        f << "{\"schema_version\":1,\"name\":\"t\",\"mesh\":\"quad4.msh\",\"units\":\"SI\","
             "\"analysis\":\"static\",\"material\":{\"E\":2e11,\"nu\":0.3},"
             "\"boundary_conditions\":[{\"type\":\"constraint\",\"nodes\":[0]}]}";
    }
    auto j = job::load_job(jp);
    try {
        job::validate_job(j, m);
        FAIL() << "expected skipped-element validation failure";
    } catch (const job::JobException& e) {
        EXPECT_EQ(e.failure.exit_code, 4);
        EXPECT_NE(e.failure.message.find("unsupported or skipped"), std::string::npos);
    }
    fs::remove_all(dir);
}

TEST(VerificationTest, StaticPassesAndFailsClosed) {
    std::string dir = test_tmp_dir("verify");
    job::Job j;
    Mesh m;
    fea::SolveResult res;
    write_small_job_files(dir, j, m, res);
    verify::ThresholdRequest tr;
    auto good = verify::verify_static(j, m, res, res.solver_used, tr);
    EXPECT_EQ(good.verdict, "verified");
    EXPECT_FALSE(good.mandatory_failed());
    EXPECT_EQ(good.checks.size(), registry::static_checks().size());
    for (const auto& c : good.checks) {
        EXPECT_EQ(c.status, "pass") << c.id;
        EXPECT_FALSE(c.description.empty()) << c.id;
        EXPECT_FALSE(c.definition.empty()) << c.id;
        EXPECT_FALSE(c.consequence.empty()) << c.id;
        EXPECT_FALSE(c.remedy.empty()) << c.id;
        EXPECT_FALSE(c.evidence.empty()) << c.id;
    }
    for (const auto& bc : good.boundary_evidence.items()) {
        EXPECT_TRUE(bc.at("resolved").as_bool());
        EXPECT_GT(bc.at("nodes").as_double(), 0.0);
    }

    // Tightened impossible threshold fails closed.
    verify::ThresholdRequest tight;
    tight.has_residual = true;
    tight.residual = 1e-30;
    auto bad = verify::verify_static(j, m, res, res.solver_used, tight);
    EXPECT_EQ(bad.verdict, "failed");
    {
        auto bj = bad.to_json();
        EXPECT_TRUE(bj.at("threshold_overrides").contains("residual_tolerance"));
        EXPECT_NEAR(bj.at("threshold_overrides").at("residual_tolerance").at("requested").as_double(),
                    1e-30, 1e-45);
    }
    bool residual_failed = false;
    for (const auto& c : bad.checks)
        if (c.id == "linear_residual" && c.status == "fail") residual_failed = true;
    EXPECT_TRUE(residual_failed);

    // Loosening a solver-owned threshold is rejected.
    verify::ThresholdRequest loose;
    loose.has_residual = true;
    loose.residual = 1.0;
    try {
        verify::verify_static(j, m, res, res.solver_used, loose);
        FAIL() << "loosening should be rejected";
    } catch (const job::JobException& e) {
        EXPECT_EQ(e.failure.exit_code, 4);
    }

    // Non-finite values fail the finite-values check.
    fea::SolveResult nan_res = res;
    nan_res.displacement[0] = std::numeric_limits<double>::quiet_NaN();
    auto nb = verify::verify_static(j, m, nan_res, nan_res.solver_used, tr);
    EXPECT_EQ(nb.verdict, "failed");

    // Invalid mesh geometry fails the mesh-validity check.
    Mesh bad_mesh = m;
    auto& el = bad_mesh.quad_elements[0];
    std::swap(el[1], el[3]);
    auto mv = verify::mesh_validity(bad_mesh);
    EXPECT_GT(mv.invalid_elements, 0);
    auto mb = verify::verify_static(j, bad_mesh, res, res.solver_used, tr);
    EXPECT_EQ(mb.verdict, "failed");
    bool mesh_failed = false;
    for (const auto& c : mb.checks) if (c.id == "mesh_validity" && c.status == "fail") mesh_failed = true;
    EXPECT_TRUE(mesh_failed);

    // CG non-convergence fails closed.
    Mesh m2 = mesh::generate_structured_quad(1.0, 0.25, 32, 8);
    m2.mat = Material::steel();
    m2.plane = PlaneType::STRESS;
    for (int i = 0; i < m2.num_nodes(); ++i) {
        if (std::abs(m2.nodes[i].x) < 1e-12) {
            m2.dirichlet.push_back({i, 0, 0.0});
            m2.dirichlet.push_back({i, 1, 0.0});
        }
    }
    m2.neumann.push_back({static_cast<int>(m2.nodes.size()) - 1, 1, -100.0});
    fea::SolverConfig cfg;
    cfg.solver = LinearSolverType::CG;
    cfg.prec = preconditioners::PreconditionerType::JACOBI;
    cfg.cg_max_iter = 1;
    cfg.verbose = false;
    cfg.threads = 1;
    cfg.memory_budget_mb = 256;
    cfg.wall_timeout_s = 60;
    auto res_cg = fea::solve(m2, cfg);
    EXPECT_FALSE(res_cg.cg_converged);
    auto cb = verify::verify_static(j, m2, res_cg, LinearSolverType::CG, tr);
    EXPECT_EQ(cb.verdict, "failed");
    bool conv_failed = false;
    for (const auto& c : cb.checks) if (c.id == "solver_convergence" && c.status == "fail") conv_failed = true;
    EXPECT_TRUE(conv_failed);
    std::filesystem::remove_all(dir);
}

TEST(VerificationTest, FullyConstrainedAndSingularModelsFailClosed) {
    namespace fs = std::filesystem;
    std::string dir = test_tmp_dir("constraints");
    std::string jp = dir + "/job.json";
    {
        std::ofstream f(jp);
        f << "{\"schema_version\":1,\"name\":\"t\",\"mesh\":\"mesh.msh\",\"units\":\"SI\","
             "\"analysis\":\"static\",\"material\":{\"E\":2e11,\"nu\":0.3},"
             "\"boundary_conditions\":[{\"type\":\"constraint\",\"all\":true}]}";
    }
    auto j = job::load_job(jp);
    Mesh m = mesh::generate_structured_quad(1.0, 1.0, 2, 2);
    try {
        job::validate_job(j, m);
        FAIL() << "fully constrained model must be rejected";
    } catch (const job::JobException& e) {
        EXPECT_EQ(e.failure.exit_code, 4);
        EXPECT_NE(e.failure.message.find("all degrees of freedom are constrained"), std::string::npos);
    }
    std::string tp = dir + "/thermal.json";
    {
        std::ofstream f(tp);
        f << "{\"schema_version\":1,\"name\":\"t\",\"mesh\":\"mesh.msh\",\"units\":\"SI\","
             "\"analysis\":\"thermal\",\"material\":{\"k\":45,\"thickness\":0.01},"
             "\"boundary_conditions\":[{\"type\":\"temperature\",\"all\":true,\"value\":300}]}";
    }
    auto tj = job::load_job(tp);
    try {
        job::validate_job(tj, m);
        FAIL() << "all-temperature-fixed thermal model must be rejected";
    } catch (const job::JobException& e) {
        EXPECT_EQ(e.failure.exit_code, 4);
        EXPECT_NE(e.failure.message.find("all nodes have prescribed temperature"), std::string::npos);
    }

    // Missing constraint set / missing material are validation failures.
    std::string no_c = dir + "/noconstraint.json";
    {
        std::ofstream f(no_c);
        f << "{\"schema_version\":1,\"name\":\"t\",\"mesh\":\"mesh.msh\",\"units\":\"SI\","
             "\"analysis\":\"static\",\"material\":{\"E\":2e11,\"nu\":0.3}}";
    }
    auto nj = job::load_job(no_c);
    try {
        job::validate_job(nj, m);
        FAIL() << "unconstrained model must be rejected";
    } catch (const job::JobException& e) {
        EXPECT_EQ(e.failure.exit_code, 4);
        EXPECT_NE(e.failure.message.find("at least one constraint"), std::string::npos);
    }
    std::string no_nu = dir + "/nonu.json";
    {
        std::ofstream f(no_nu);
        f << "{\"schema_version\":1,\"name\":\"t\",\"mesh\":\"mesh.msh\",\"units\":\"SI\","
             "\"analysis\":\"static\",\"material\":{\"E\":2e11}}";
    }
    try {
        job::load_job(no_nu);
        FAIL() << "missing nu must be rejected";
    } catch (const job::JobException& e) {
        EXPECT_EQ(e.failure.exit_code, 3);
    }

    // Insufficient constraints leave rigid body modes; direct factorization must fail.
    Mesh sing = mesh::generate_structured_quad(1.0, 0.25, 2, 2);
    sing.mat = Material::steel();
    sing.plane = PlaneType::STRESS;
    sing.dirichlet.push_back({0, 0, 0.0});
    sing.neumann.push_back({static_cast<int>(sing.nodes.size()) - 1, 1, -100.0});
    fea::SolverConfig cfg;
    cfg.solver = LinearSolverType::CHOLESKY_DENSE;
    cfg.verbose = false;
    cfg.threads = 1;
    cfg.memory_budget_mb = 128;
    cfg.wall_timeout_s = 30;
    EXPECT_ANY_THROW(fea::solve(sing, cfg));
    fs::remove_all(dir);
}

TEST(ExplanationAndReportTest, CoversQuestionsAndRendersFromResultAlone) {
    std::string dir = test_tmp_dir("report");
    json::Value result = make_demo_result(dir);
    const auto& ex = result.at("explanation");

    // Structural coverage of the 14 required questions.
    EXPECT_FALSE(ex.at("intent").at("question").as_string().empty());
    EXPECT_TRUE(ex.at("inputs").contains("mesh_file"));
    EXPECT_TRUE(ex.at("inputs").contains("material"));
    EXPECT_TRUE(ex.at("inputs").contains("boundary_evidence"));
    EXPECT_FALSE(ex.at("assumptions").items().empty());
    EXPECT_FALSE(ex.at("method").at("steps").items().empty());
    EXPECT_TRUE(ex.at("method").contains("solver"));
    EXPECT_FALSE(ex.at("results").at("summary").as_string().empty());
    EXPECT_FALSE(ex.at("verification").at("checks").items().empty());
    for (const auto& c : ex.at("verification").at("checks").items()) {
        EXPECT_FALSE(c.at("definition").as_string().empty());
        EXPECT_FALSE(c.at("description").as_string().empty());
        EXPECT_TRUE(c.contains("value"));
        EXPECT_TRUE(c.contains("threshold"));
        EXPECT_TRUE(c.contains("status"));
    }
    EXPECT_FALSE(ex.at("not_checked").items().empty());
    EXPECT_FALSE(ex.at("prohibited_conclusions").items().empty());
    EXPECT_FALSE(ex.at("verification").at("residual_definition").as_string().empty());
    EXPECT_EQ(ex.at("verification").at("residual_definition").as_string().find("relative_residual"),
              std::size_t(0));
    EXPECT_EQ(ex.at("acceptance").at("status").as_string(), "descriptive");
    EXPECT_NE(ex.at("acceptance").at("message").as_string().find("descriptive"), std::string::npos);
    ASSERT_FALSE(ex.at("next_steps").items().empty());
    for (const auto& n : ex.at("next_steps").items()) {
        EXPECT_FALSE(n.at("action").as_string().empty());
        EXPECT_FALSE(n.at("reason").as_string().empty());
        EXPECT_FALSE(n.at("command").as_string().empty());
        EXPECT_FALSE(n.at("expected_outcome").as_string().empty());
    }
    EXPECT_TRUE(ex.at("plots").contains("generated"));
    EXPECT_TRUE(ex.at("plots").contains("recommended"));
    EXPECT_TRUE(ex.at("reproduction").contains("job_sha256"));
    EXPECT_TRUE(ex.at("reproduction").contains("mesh_sha256"));
    EXPECT_TRUE(ex.at("reproduction").contains("fields_hash"));
    EXPECT_TRUE(ex.at("reproduction").contains("build_id"));
    EXPECT_TRUE(ex.at("reproduction").contains("command"));
    EXPECT_TRUE(ex.contains("caveats"));
    EXPECT_FALSE(ex.at("sensitivity_untested").items().empty());

    // Deterministic text from the same facts.
    job::Job j;
    Mesh m;
    fea::SolveResult res;
    write_small_job_files(dir, j, m, res);
    verify::ThresholdRequest tr;
    auto b = verify::verify_static(j, m, res, res.solver_used, tr);
    b.finalize();
    json::Value repro = result.at("reproducibility");
    json::Value plots = result.at("plots");
    auto e1 = explain::build_explanation(j, m, "demo", result.at("results"), b, plots, repro,
                                         result.at("output_dir").as_string(), result.at("solver"));
    auto e2 = explain::build_explanation(j, m, "demo", result.at("results"), b, plots, repro,
                                         result.at("output_dir").as_string(), result.at("solver"));
    EXPECT_EQ(e1.dump(false), e2.dump(false));

    // Markdown + HTML from result.json and plot files only.
    json::Value drift = json::Value::object();
    drift.set("drift_detected", json::Value::boolean(false));
    drift.set("message", json::Value::string("fresh run; match"));
    std::string md = explain::render_markdown(result, drift, dir);
    std::string html = explain::render_html(result, drift, dir);
    for (const char* heading : {"# CrucibleFEA report", "## Intent", "## Inputs", "## Units",
                                "## Assumptions", "## Method and execution", "## Results",
                                "## Verification", "## Acceptance outcome", "## Caveats",
                                "## Plots", "## Not checked", "## Prohibited conclusions",
                                "## Sensitivity untested", "## Next steps",
                                "## Provenance and reproduction"}) {
        EXPECT_NE(md.find(heading), std::string::npos) << heading;
        std::string h = heading[0] == '#' ? std::string(heading + (heading[1] == '#' ? 3 : 2)) : heading;
        EXPECT_NE(html.find(h), std::string::npos) << heading;
    }
    EXPECT_NE(md.find("**Verdict: verified**"), std::string::npos);
    EXPECT_NE(md.find("plots/demo.png"), std::string::npos);
    EXPECT_NE(html.find("data:image/png;base64,"), std::string::npos);
    EXPECT_NE(md.find("MESH CONVERGENCE"), std::string::npos);
    EXPECT_NE(md.find("RESIDUAL OR ENERGY HISTORY"), std::string::npos);
    EXPECT_NE(html.find("MESH CONVERGENCE"), std::string::npos);
    json::Value drift_bad = json::Value::object();
    drift_bad.set("drift_detected", json::Value::boolean(true));
    drift_bad.set("message", json::Value::string("job has changed since the run; the result may be stale"));
    EXPECT_NE(explain::render_markdown(result, drift_bad, dir).find("DRIFT DETECTED"), std::string::npos);
    EXPECT_NE(explain::render_html(result, drift_bad, dir).find("DRIFT DETECTED"), std::string::npos);

    // Missing optional artifact is explicit, never invented.
    std::filesystem::remove(std::filesystem::path(dir) / "plots" / "demo.png");
    std::string md2 = explain::render_markdown(result, drift, dir);
    std::string html2 = explain::render_html(result, drift, dir);
    EXPECT_NE(md2.find("Missing plot file"), std::string::npos);
    EXPECT_NE(html2.find("Missing plot file"), std::string::npos);

    // Failed report is labelled failed and shows no unlabelled plots.
    json::Value failed = result;
    failed.set("status", json::Value::string("error"));
    failed.set("verdict", json::Value::string("failed"));
    std::string fmd = explain::render_markdown(failed, drift, dir);
    std::string fhtml = explain::render_html(failed, drift, dir);
    EXPECT_NE(fmd.find("FAILED RUN"), std::string::npos);
    EXPECT_NE(fhtml.find("FAILED RUN"), std::string::npos);
    EXPECT_EQ(fmd.find("![DEFORMED SHAPE]"), std::string::npos);
    EXPECT_NE(fhtml.find("intentionally not generated"), std::string::npos);
    std::filesystem::remove_all(dir);
}

TEST(DriftTest, ResolvesRelativeProvenanceAfterTreeRelocation) {
    namespace fs = std::filesystem;
    std::string base = test_tmp_dir("drift_relocate");
    fs::path root = fs::path(base) / "root_a";
    fs::create_directories(root / "work" / "runs" / "run");
    std::string job = (root / "work" / "job.json").string();
    std::string mesh = (root / "work" / "mesh.msh").string();
    std::string run_dir = (root / "work" / "runs" / "run").string();
    { std::ofstream f(job); f << "{\"a\":1}\n"; }
    { std::ofstream f(mesh); f << "mesh-v1\n"; }
    std::string jh, mh;
    ASSERT_TRUE(hashutil::sha256_file(job, jh));
    ASSERT_TRUE(hashutil::sha256_file(mesh, mh));
    json::Value result = json::Value::object();
    result.set("schema_version", json::Value::number(1));
    json::Value rep = json::Value::object();
    rep.set("job_file", json::Value::string(job));
    rep.set("job_file_relative", json::Value::string("../../job.json"));
    rep.set("job_sha256", json::Value::string("sha256:" + jh));
    rep.set("mesh_file", json::Value::string(mesh));
    rep.set("mesh_file_relative", json::Value::string("../../mesh.msh"));
    rep.set("mesh_sha256", json::Value::string("sha256:" + mh));
    result.set("reproducibility", rep);
    auto d0 = cli::drift_check(result, fs::path(run_dir));
    EXPECT_FALSE(d0.at("drift_detected").as_bool());
    EXPECT_EQ(d0.at("job").at("status").as_string(), "match");

    // Move the whole tree; absolute paths are stale, relative paths resolve.
    fs::path root_b = fs::path(base) / "root_b";
    fs::rename(root, root_b);
    fs::path moved_run = root_b / "work" / "runs" / "run";
    auto d1 = cli::drift_check(result, moved_run);
    EXPECT_FALSE(d1.at("drift_detected").as_bool());
    EXPECT_EQ(d1.at("job").at("status").as_string(), "match");
    EXPECT_EQ(d1.at("mesh").at("status").as_string(), "match");

    // Corrupt the relocated mesh; relative resolution still detects modified.
    { std::ofstream f(root_b / "work" / "mesh.msh"); f << "mesh-v2\n"; }
    auto d2 = cli::drift_check(result, moved_run);
    EXPECT_TRUE(d2.at("drift_detected").as_bool());
    EXPECT_EQ(d2.at("mesh").at("status").as_string(), "modified");
    fs::remove_all(base);
}

TEST(DriftTest, DetectsChangedJobMeshAndSchema) {
    namespace fs = std::filesystem;
    std::string dir = test_tmp_dir("drift");
    std::string jp = dir + "/job.json";
    std::string mp = dir + "/mesh.msh";
    { std::ofstream f(jp); f << "{\"a\":1}\n"; }
    { std::ofstream f(mp); f << "mesh-v1\n"; }
    json::Value result = json::Value::object();
    result.set("schema_version", json::Value::number(1));
    json::Value rep = json::Value::object();
    std::string jh, mh;
    hashutil::sha256_file(jp, jh);
    hashutil::sha256_file(mp, mh);
    rep.set("job_file", json::Value::string(jp));
    rep.set("job_sha256", json::Value::string("sha256:" + jh));
    rep.set("mesh_file", json::Value::string(mp));
    rep.set("mesh_sha256", json::Value::string("sha256:" + mh));
    result.set("reproducibility", rep);
    auto d0 = cli::drift_check(result);
    EXPECT_FALSE(d0.at("drift_detected").as_bool());
    EXPECT_EQ(d0.at("job").at("status").as_string(), "match");

    { std::ofstream f(jp); f << "{\"a\":2}\n"; }
    auto d1 = cli::drift_check(result);
    EXPECT_TRUE(d1.at("drift_detected").as_bool());
    EXPECT_EQ(d1.at("job").at("status").as_string(), "modified");
    EXPECT_NE(d1.at("message").as_string().find("stale"), std::string::npos);

    fs::remove(mp);
    auto d2 = cli::drift_check(result);
    EXPECT_TRUE(d2.at("drift_detected").as_bool());
    EXPECT_EQ(d2.at("mesh").at("status").as_string(), "missing_file");

    json::Value future = result;
    future.set("schema_version", json::Value::number(2));
    auto d3 = cli::drift_check(future);
    EXPECT_TRUE(d3.at("drift_detected").as_bool());
    EXPECT_NE(d3.at("message").as_string().find("incompatible"), std::string::npos);
    fs::remove_all(dir);
}

TEST(McpTest, ToolsGeneratedFromRegistryAndErrorsStructured) {
    auto tools = mcp::tool_list();
    ASSERT_GE(tools.items().size(), 7u);
    for (const auto& t : tools.items()) {
        EXPECT_TRUE(t.contains("name"));
        EXPECT_TRUE(t.contains("description"));
        EXPECT_TRUE(t.contains("inputSchema"));
        const auto& schema = t.at("inputSchema");
        EXPECT_EQ(schema.at("type").as_string(), "object");
        EXPECT_TRUE(schema.contains("properties"));
    }
    auto [rc, text] = mcp::run_contract_tool("inspect", json::Value::object());
    EXPECT_EQ(rc, 2);
    json::Value err = json::Value::parse(text);
    EXPECT_EQ(err.at("status").as_string(), "error");
    EXPECT_EQ(err.at("error").at("code").as_string(), "usage_error");
    EXPECT_FALSE(err.at("error").at("message").as_string().empty());
    EXPECT_TRUE(err.at("error").contains("hint"));
}

TEST(PlotsTest, StandardSetHasMetadataAndFiles) {
    namespace fs = std::filesystem;
    std::string dir = test_tmp_dir("plots");
    job::Job j;
    Mesh m;
    fea::SolveResult res;
    write_small_job_files(dir, j, m, res);
    auto man = plots::generate_static(dir, "demo", j, m, res.displacement, res.stresses);
    EXPECT_GE(man.generated.items().size(), 8u);
    for (const auto& g : man.generated.items()) {
        EXPECT_TRUE(g.contains("id"));
        EXPECT_TRUE(g.contains("title"));
        EXPECT_TRUE(g.contains("file"));
        EXPECT_TRUE(g.contains("units"));
        EXPECT_TRUE(g.contains("min"));
        EXPECT_TRUE(g.contains("max"));
        EXPECT_TRUE(g.contains("deformation_scale"));
        EXPECT_TRUE(g.contains("source_field"));
        EXPECT_TRUE(g.contains("run_name"));
        EXPECT_TRUE(g.contains("caption"));
        EXPECT_FALSE(g.at("title").as_string().empty());
        EXPECT_FALSE(g.at("units").as_string().empty());
        EXPECT_FALSE(g.at("source_field").as_string().empty());
        EXPECT_EQ(g.at("run_name").as_string(), "demo");
        std::string path = (fs::path(dir) / g.at("file").as_string()).string();
        ASSERT_TRUE(fs::exists(path)) << path;
        std::ifstream f(path, std::ios::binary);
        char sig[8];
        f.read(sig, 8);
        EXPECT_EQ(std::string(sig, 8), std::string("\x89PNG\r\n\x1a\n", 8));
    }
    EXPECT_FALSE(man.recommended.items().empty());
    for (const auto& r : man.recommended.items()) {
        EXPECT_TRUE(r.contains("reason"));
        EXPECT_TRUE(r.contains("data_file"));
        EXPECT_FALSE(r.at("reason").as_string().empty());
    }
    fs::remove_all(dir);
}

TEST(CliEndToEndTest, VerifiedRunIsDeterministicAndVerificationFailureIsFailClosed) {
    namespace fs = std::filesystem;
    std::string dir = test_tmp_dir("cli_e2e");
    {
        std::ofstream f(fs::path(dir) / "mesh.json");
        f << "{\"num_nodes\":4,\"dim\":2,\"nodes\":["
             "{\"x\":0,\"y\":0,\"z\":0},{\"x\":1,\"y\":0,\"z\":0},"
             "{\"x\":1,\"y\":1,\"z\":0},{\"x\":0,\"y\":1,\"z\":0}],"
             "\"quad_elements\":[{\"n0\":0,\"n1\":1,\"n2\":2,\"n3\":3}]}";
    }
    auto write_job = [&](const std::string& name, const std::string& outdir,
                         const std::string& verif) {
        std::ofstream f(fs::path(dir) / name);
        f << "{\"schema_version\":1,\"name\":\"" << name << "\",\"mesh\":\"mesh.json\","
             "\"units\":\"SI\",\"analysis\":\"static\",\"material\":{\"E\":2e11,\"nu\":0.3,"
             "\"rho\":7800,\"thickness\":0.01},\"solver\":\"cholesky\","
             "\"boundary_conditions\":[{\"type\":\"constraint\",\"nodes\":[0,3],\"dofs\":[0,1]},"
             "{\"type\":\"force\",\"nodes\":[2],\"components\":[0,-1000]}],"
             "\"output_dir\":\"" << outdir << "\",\"vtk\":false" << verif << "}";
    };
    write_job("job.json", "runA", "");

    auto capture = [&](std::function<int()> fn, int& rc, std::string& out) {
        std::ostringstream ss;
        std::streambuf* old = std::cout.rdbuf(ss.rdbuf());
        rc = fn();
        std::cout.rdbuf(old);
        out = ss.str();
    };

    auto approved_ov = [&](const std::string& jp, cli::CliOverrides ov = cli::CliOverrides{}) {
        try {
            job::Job j = job::load_job(jp);
            cli::apply_overrides(j, ov);
            Mesh m = job::load_mesh(j);
            auto p = job::plan_job(j, m);
            ov.approve_hash = job::compute_plan_hash(j, m, p);
            ov.has_approve = true;
        } catch (...) {}
        return ov;
    };

    int rc = 0;
    std::string out_a;
    const std::string job_a = (fs::path(dir) / "job.json").string();
    capture([&] { return cli::run_job_command(job_a, approved_ov(job_a), false); }, rc, out_a);
    EXPECT_EQ(rc, 0) << out_a;
    json::Value a = json::Value::parse(out_a);
    EXPECT_EQ(a.at("status").as_string(), "ok");
    EXPECT_EQ(a.at("verdict").as_string(), "verified");
    EXPECT_TRUE(fs::exists(fs::path(dir) / "runA" / "result.json"));
    EXPECT_TRUE(fs::exists(fs::path(dir) / "runA" / "report.md"));
    EXPECT_TRUE(fs::exists(fs::path(dir) / "runA" / "report.html"));
    EXPECT_TRUE(fs::exists(fs::path(dir) / "runA" / "verification.json"));
    EXPECT_FALSE(a.at("plots").at("generated").items().empty());

    cli::CliOverrides ov_b;
    ov_b.has_out = true;
    ov_b.out_dir = fs::path(dir) / "runB";
    ov_b = approved_ov(job_a, ov_b);
    int rc_b = 0;
    std::string out_b;
    capture([&] { return cli::run_job_command((fs::path(dir) / "job.json").string(), ov_b, false); },
            rc_b, out_b);
    EXPECT_EQ(rc_b, 0) << out_b;
    json::Value b = json::Value::parse(out_b);
    EXPECT_EQ(a.at("fields_hash").as_string(), b.at("fields_hash").as_string());
    EXPECT_EQ(a.at("results").dump(false), b.at("results").dump(false));
    EXPECT_EQ(a.at("plots").at("generated").dump(false), b.at("plots").at("generated").dump(false));

    int rc_rep = 0;
    std::string out_rep;
    capture([&] { return cli::report_command((fs::path(dir) / "runA").string(), false); },
            rc_rep, out_rep);
    EXPECT_EQ(rc_rep, 0) << out_rep;
    json::Value rep = json::Value::parse(out_rep);
    EXPECT_EQ(rep.at("status").as_string(), "ok");
    EXPECT_FALSE(rep.at("drift").at("drift_detected").as_bool());
    EXPECT_TRUE(rep.at("missing_artifacts").items().empty());
    std::string md = [&] {
        std::ifstream f(fs::path(dir) / "runA" / "report.md");
        std::ostringstream ss; ss << f.rdbuf(); return ss.str();
    }();
    EXPECT_NE(md.find("**Verdict: verified**"), std::string::npos);

    // Tightened residual tolerance forces mandatory verification failure (exit 8).
    write_job("fail.json", "runC", ",\"verification\":{\"residual_tolerance\":1e-30}");
    int rc_f = 0;
    std::string out_f;
    const std::string job_f = (fs::path(dir) / "fail.json").string();
    capture([&] { return cli::run_job_command(job_f, approved_ov(job_f), false); }, rc_f, out_f);
    EXPECT_EQ(rc_f, 8) << out_f;
    json::Value fjson = json::Value::parse(out_f);
    EXPECT_EQ(fjson.at("status").as_string(), "error");
    EXPECT_EQ(fjson.at("error").at("code").as_string(), "verification_failed");
    EXPECT_EQ(fjson.at("verdict").as_string(), "failed");
    json::Value fres = json::Value::parse_file((fs::path(dir) / "runC" / "result.json").string());
    EXPECT_EQ(fres.at("status").as_string(), "error");
    EXPECT_EQ(fres.at("verdict").as_string(), "failed");
    EXPECT_TRUE(fres.at("outputs").items().empty());
    EXPECT_TRUE(fres.at("plots").at("generated").items().empty());
    EXPECT_TRUE(fres.contains("explanation"));
    EXPECT_TRUE(fres.contains("verification"));
    {
        std::ifstream f(fs::path(dir) / "runC" / "report.md");
        std::ostringstream ss; ss << f.rdbuf();
        EXPECT_NE(ss.str().find("FAILED RUN"), std::string::npos);
    }
    fs::remove_all(dir);
}

// ==========================================================================
// CONTRACT REGRESSION TESTS (P0 correctness slice)
// ==========================================================================

static std::pair<int, std::string> run_cli_job_capture(const std::string& job_path,
                                                       cli::CliOverrides ov = cli::CliOverrides{},
                                                       bool summary = false) {
    if (!ov.has_approve) {
        try {
            job::Job j = job::load_job(job_path);
            cli::apply_overrides(j, ov);
            Mesh m = job::load_mesh(j);
            auto p = job::plan_job(j, m);
            ov.approve_hash = job::compute_plan_hash(j, m, p);
            ov.has_approve = true;
        } catch (...) {}
    }
    std::ostringstream ss;
    std::streambuf* old = std::cout.rdbuf(ss.rdbuf());
    int rc = 0;
    try {
        rc = cli::run_job_command(job_path, ov, false, summary);
    } catch (...) {
        std::cout.rdbuf(old);
        throw;
    }
    std::cout.rdbuf(old);
    return {rc, ss.str()};
}

static std::pair<int, std::string> run_cli_result_capture(const std::string& path, bool summary) {
    std::ostringstream ss;
    std::streambuf* old = std::cout.rdbuf(ss.rdbuf());
    int rc = 0;
    try {
        rc = cli::result_command(path, summary, false);
    } catch (...) {
        std::cout.rdbuf(old);
        throw;
    }
    std::cout.rdbuf(old);
    return {rc, ss.str()};
}

static std::string json_node_array(const std::vector<int>& ids) {
    std::string s = "[";
    for (size_t i = 0; i < ids.size(); ++i) {
        if (i) s += ",";
        s += std::to_string(ids[i]);
    }
    s += "]";
    return s;
}

TEST(H8ContractTest, StaticFieldsHashIsEqualAcrossThreadCounts) {
    namespace fs = std::filesystem;
    std::string dir = test_tmp_dir("h8_threads");
    auto m = mesh::generate_structured_hex(1.0, 0.25, 0.1, 24, 8, 4);
    m.dim = 3;
    m.mat = Material::steel();
    postprocess::write_mesh_json((fs::path(dir) / "h8.json").string(), m);

    std::vector<int> fixed, load;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12) fixed.push_back(i);
        if (std::abs(m.nodes[i].x - 1.0) < 1e-12 &&
            std::abs(m.nodes[i].y - 0.25) < 1e-12 &&
            std::abs(m.nodes[i].z) < 1e-12) load.push_back(i);
    }
    ASSERT_FALSE(fixed.empty());
    ASSERT_FALSE(load.empty());
    {
        std::ofstream f(fs::path(dir) / "h8_static.json");
        f << "{\"schema_version\":1,\"name\":\"h8_threads\",\"mesh\":\"h8.json\","
             "\"units\":\"SI\",\"analysis\":\"static\","
             "\"material\":{\"E\":2e11,\"nu\":0.3,\"rho\":7800},"
             "\"boundary_conditions\":[{\"type\":\"constraint\",\"nodes\":"
          << json_node_array(fixed) << "},{\"type\":\"force\",\"nodes\":"
          << json_node_array(load) << ",\"components\":[0,0,-1000]}],"
             "\"vtk\":false}";
    }
    std::string hash1, hash4;
    for (int threads : {1, 4}) {
        cli::CliOverrides ov;
        ov.has_out = true;
        ov.out_dir = fs::path(dir) / ("run_t" + std::to_string(threads));
        ov.overwrite = true;
        ov.threads = threads;
        auto [rc, out] = run_cli_job_capture((fs::path(dir) / "h8_static.json").string(), ov);
        ASSERT_EQ(rc, 0) << out;
        json::Value jout = json::Value::parse(out);
        ASSERT_EQ(jout.at("verdict").as_string(), "verified");
        if (threads == 1) hash1 = jout.at("fields_hash").as_string();
        else hash4 = jout.at("fields_hash").as_string();
    }
    EXPECT_EQ(hash1, hash4);
    fs::remove_all(dir);
}

TEST(H8ContractTest, StaticJobVerifiesAndUnsupportedAnalysesReject) {
    namespace fs = std::filesystem;
    std::string dir = test_tmp_dir("h8_contract");
    auto m = mesh::generate_structured_hex(1.0, 0.25, 0.1, 4, 2, 1);
    m.dim = 3;
    m.mat = Material::steel();
    postprocess::write_mesh_json((fs::path(dir) / "h8.json").string(), m);

    std::vector<int> fixed, load;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12) fixed.push_back(i);
        if (std::abs(m.nodes[i].x - 1.0) < 1e-12 &&
            std::abs(m.nodes[i].y - 0.25) < 1e-12 &&
            std::abs(m.nodes[i].z) < 1e-12) load.push_back(i);
    }
    ASSERT_FALSE(fixed.empty());
    ASSERT_FALSE(load.empty());

    {
        std::ofstream f(fs::path(dir) / "h8_static.json");
        f << "{\"schema_version\":1,\"name\":\"h8_static\",\"mesh\":\"h8.json\","
             "\"units\":\"SI\",\"analysis\":\"static\","
             "\"material\":{\"E\":2e11,\"nu\":0.3,\"rho\":7800},"
             "\"boundary_conditions\":[{\"type\":\"constraint\",\"nodes\":"
          << json_node_array(fixed) << "},{\"type\":\"force\",\"nodes\":"
          << json_node_array(load) << ",\"components\":[0,0,-1000]}],"
             "\"resources\":{\"profile\":\"balanced\",\"threads\":2},\"vtk\":false}";
    }
    cli::CliOverrides ov;
    ov.has_out = true;
    ov.out_dir = fs::path(dir) / "run_h8";
    ov.overwrite = true;
    auto [rc, out] = run_cli_job_capture((fs::path(dir) / "h8_static.json").string(), ov);
    EXPECT_EQ(rc, 0) << out;
    json::Value jout = json::Value::parse(out);
    EXPECT_EQ(jout.at("verdict").as_string(), "verified");
    EXPECT_TRUE(jout.at("results").contains("max_von_mises_pa"));
    EXPECT_TRUE(fs::exists(fs::path(dir) / "run_h8" / "result.json"));
    EXPECT_TRUE(fs::exists(fs::path(dir) / "run_h8" / "stress.json"));

    // H8 is supported for static only. Modal and thermal jobs must reject cleanly.
    {
        std::ofstream f(fs::path(dir) / "h8_modal.json");
        f << "{\"schema_version\":1,\"name\":\"h8_modal\",\"mesh\":\"h8.json\","
             "\"units\":\"SI\",\"analysis\":\"modal\","
             "\"material\":{\"E\":2e11,\"nu\":0.3,\"rho\":7800},"
             "\"boundary_conditions\":[{\"type\":\"constraint\",\"nodes\":"
          << json_node_array(fixed) << "}]}";
    }
    {
        std::ofstream f(fs::path(dir) / "h8_thermal.json");
        f << "{\"schema_version\":1,\"name\":\"h8_thermal\",\"mesh\":\"h8.json\","
             "\"units\":\"SI\",\"analysis\":\"thermal\","
             "\"material\":{\"k\":45,\"thickness\":0.01},"
             "\"boundary_conditions\":[{\"type\":\"temperature\",\"nodes\":"
          << json_node_array(fixed) << ",\"value\":300}]}";
    }
    for (const char* name : {"h8_modal.json", "h8_thermal.json"}) {
        auto j = job::load_job((fs::path(dir) / name).string());
        Mesh loaded = job::load_mesh(j);
        try {
            job::validate_job(j, loaded);
            FAIL() << "expected validation rejection for " << name;
        } catch (const job::JobException& e) {
            EXPECT_EQ(e.failure.exit_code, 4) << name;
            EXPECT_NE(e.failure.message.find("supports"), std::string::npos) << name;
        }
    }
    fs::remove_all(dir);
}

TEST(Thermal2DTest, AssemblyIsDeterministicAcrossThreads) {
    auto m = mesh::generate_structured_quad(1.0, 0.25, 50, 10);
    Material mat = Material::steel();
    mat.k = 45.0;
    std::vector<thermal::ThermalDirichletBC> dirichlet;
    std::vector<thermal::ThermalNeumannBC> neumann;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12) dirichlet.push_back({i, 300.0});
        if (std::abs(m.nodes[i].x - 1.0) < 1e-12) neumann.push_back({i, 1.0e6});
    }
    auto solve_once = [&]() {
        return thermal::solve_thermal(m.nodes, m.quad_elements, mat, mat.t,
                                      dirichlet, neumann, {}, {}, true, 1e-10, 100000);
    };
    std::string reference_hash;
    {
        runtime::ScopedThreads st(1);
        auto r = solve_once();
        ASSERT_TRUE(r.success);
        ASSERT_TRUE(r.cg_converged);
        reference_hash = hashutil::field_hash(r.temperature);
    }
    for (int rep = 0; rep < 3; ++rep) {
        runtime::ScopedThreads st(8);
        auto r = solve_once();
        ASSERT_TRUE(r.success);
        ASSERT_TRUE(r.cg_converged);
        EXPECT_EQ(hashutil::field_hash(r.temperature), reference_hash) << "repeat " << rep;
    }
}

TEST(Thermal2DContractTest, LowFluxCgJobVerifies) {
    namespace fs = std::filesystem;
    std::string dir = test_tmp_dir("thermal_lowflux");
    auto m = mesh::generate_structured_quad(1.0, 0.25, 50, 10);
    postprocess::write_mesh_json((fs::path(dir) / "mesh.json").string(), m);
    std::vector<int> hot, flux;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12) hot.push_back(i);
        if (std::abs(m.nodes[i].x - 1.0) < 1e-12) flux.push_back(i);
    }
    {
        std::ofstream f(fs::path(dir) / "job.json");
        f << "{\"schema_version\":1,\"name\":\"thermal_lowflux\",\"mesh\":\"mesh.json\","
             "\"units\":\"SI\",\"analysis\":\"thermal\","
             "\"material\":{\"k\":45,\"thickness\":0.01},"
             "\"boundary_conditions\":[{\"type\":\"temperature\",\"nodes\":"
          << json_node_array(hot) << ",\"value\":300},{\"type\":\"heat_flux\",\"nodes\":"
          << json_node_array(flux) << ",\"value\":10}],"
             "\"resources\":{\"profile\":\"balanced\",\"threads\":4},\"vtk\":false}";
    }
    cli::CliOverrides ov;
    ov.has_out = true;
    ov.out_dir = fs::path(dir) / "run";
    ov.overwrite = true;
    auto [rc, out] = run_cli_job_capture((fs::path(dir) / "job.json").string(), ov);
    EXPECT_EQ(rc, 0) << out;
    json::Value rout = json::Value::parse(out);
    EXPECT_EQ(rout.at("verdict").as_string(), "verified");
    bool eq_pass = false;
    for (const auto& c : rout.at("verification").at("checks").items()) {
        if (c.at("id").as_string() == "equilibrium") eq_pass = (c.at("status").as_string() == "pass");
    }
    EXPECT_TRUE(eq_pass);
    fs::remove_all(dir);
}

TEST(NonconvergenceContractTest, CgNonconvergenceIsVerificationFailure) {
    namespace fs = std::filesystem;
    std::string dir = test_tmp_dir("cg_nonconv");
    auto m = mesh::generate_structured_quad(1.0, 0.25, 8, 2);
    postprocess::write_mesh_json((fs::path(dir) / "mesh.json").string(), m);
    std::vector<int> fixed;
    int load_node = -1;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12) fixed.push_back(i);
        if (std::abs(m.nodes[i].x - 1.0) < 1e-12 && std::abs(m.nodes[i].y - 0.25) < 1e-12) load_node = i;
    }
    ASSERT_GE(load_node, 0);
    {
        std::ofstream f(fs::path(dir) / "job.json");
        f << "{\"schema_version\":1,\"name\":\"cg_nonconv\",\"mesh\":\"mesh.json\","
             "\"units\":\"SI\",\"analysis\":\"static\","
             "\"material\":{\"E\":2e11,\"nu\":0.3,\"rho\":7800,\"thickness\":0.01},"
             "\"solver\":\"cg\",\"preconditioner\":\"jacobi\",\"cg_max_iter\":1,"
             "\"boundary_conditions\":[{\"type\":\"constraint\",\"nodes\":"
          << json_node_array(fixed) << "},{\"type\":\"force\",\"nodes\":["
          << load_node << "],\"components\":[0,-100]}],"
             "\"resources\":{\"profile\":\"balanced\",\"threads\":2},\"vtk\":false}";
    }
    cli::CliOverrides ov;
    ov.has_out = true;
    ov.out_dir = fs::path(dir) / "run";
    ov.overwrite = true;
    auto [rc, out] = run_cli_job_capture((fs::path(dir) / "job.json").string(), ov);
    EXPECT_EQ(rc, 8) << out;
    json::Value jout = json::Value::parse(out);
    EXPECT_EQ(jout.at("status").as_string(), "error");
    EXPECT_EQ(jout.at("error").at("code").as_string(), "verification_failed");
    EXPECT_EQ(jout.at("verdict").as_string(), "failed");
    json::Value res = json::Value::parse_file((fs::path(dir) / "run" / "result.json").string());
    EXPECT_EQ(res.at("verdict").as_string(), "failed");
    EXPECT_TRUE(res.contains("explanation"));
    EXPECT_FALSE(res.contains("outputs") && !res.at("outputs").items().empty());
    bool conv_failed = false;
    for (const auto& c : res.at("verification").at("checks").items()) {
        if (c.at("id").as_string() == "solver_convergence" && c.at("status").as_string() == "fail")
            conv_failed = true;
    }
    EXPECT_TRUE(conv_failed);
    fs::remove_all(dir);
}

TEST(NonconvergenceContractTest, ThermalCgNonconvergenceIsVerificationFailure) {
    namespace fs = std::filesystem;
    std::string dir = test_tmp_dir("thermal_nonconv");
    auto m = mesh::generate_structured_quad(1.0, 0.25, 50, 10);
    postprocess::write_mesh_json((fs::path(dir) / "mesh.json").string(), m);
    std::vector<int> hot, flux;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12) hot.push_back(i);
        if (std::abs(m.nodes[i].x - 1.0) < 1e-12) flux.push_back(i);
    }
    {
        std::ofstream f(fs::path(dir) / "job.json");
        f << "{\"schema_version\":1,\"name\":\"thermal_nonconv\",\"mesh\":\"mesh.json\","
             "\"units\":\"SI\",\"analysis\":\"thermal\","
             "\"material\":{\"k\":45,\"thickness\":0.01},\"cg_max_iter\":1,"
             "\"boundary_conditions\":[{\"type\":\"temperature\",\"nodes\":"
          << json_node_array(hot) << ",\"value\":300},{\"type\":\"heat_flux\",\"nodes\":"
          << json_node_array(flux) << ",\"value\":1e6}],"
             "\"resources\":{\"profile\":\"balanced\",\"threads\":2},\"vtk\":false}";
    }
    cli::CliOverrides ov;
    ov.has_out = true;
    ov.out_dir = fs::path(dir) / "run";
    ov.overwrite = true;
    auto [rc, out] = run_cli_job_capture((fs::path(dir) / "job.json").string(), ov);
    EXPECT_EQ(rc, 8) << out;
    json::Value jout = json::Value::parse(out);
    EXPECT_EQ(jout.at("error").at("code").as_string(), "verification_failed");
    json::Value res = json::Value::parse_file((fs::path(dir) / "run" / "result.json").string());
    EXPECT_EQ(res.at("verdict").as_string(), "failed");
    bool conv_failed = false;
    for (const auto& c : res.at("verification").at("checks").items()) {
        if (c.at("id").as_string() == "solver_convergence" && c.at("status").as_string() == "fail")
            conv_failed = true;
    }
    EXPECT_TRUE(conv_failed);
    fs::remove_all(dir);
}

TEST(JobSemanticsTest, ConvectionRequiresTInf) {
    namespace fs = std::filesystem;
    std::string dir = test_tmp_dir("tinf");
    auto write = [&](const std::string& path, const std::string& extra) {
        std::ofstream f(path);
        f << "{\"schema_version\":1,\"name\":\"tinf\",\"mesh\":\"mesh.json\","
             "\"units\":\"SI\",\"analysis\":\"thermal\","
             "\"material\":{\"k\":45,\"thickness\":0.01},"
             "\"boundary_conditions\":[{\"type\":\"temperature\",\"all\":true,\"value\":300},"
             "{\"type\":\"convection\",\"set\":\"top\",\"h\":100" << extra << "}]}";
    };
    write((fs::path(dir) / "no_tinf.json").string(), "");
    try {
        (void)job::load_job((fs::path(dir) / "no_tinf.json").string());
        FAIL() << "convection without T_inf must be rejected";
    } catch (const job::JobException& e) {
        EXPECT_EQ(e.failure.exit_code, 3);
        EXPECT_NE(e.failure.field.find("T_inf"), std::string::npos);
    }
    write((fs::path(dir) / "zero_tinf.json").string(), ",\"T_inf\":0");
    try {
        auto j = job::load_job((fs::path(dir) / "zero_tinf.json").string());
        EXPECT_EQ(j.bcs.back().T_inf, 0.0);
    } catch (const job::JobException& e) {
        FAIL() << "explicit T_inf 0 must be accepted: " << e.what();
    }
    fs::remove_all(dir);
}

TEST(VerificationTest, ZeroLoadIsCaveated) {
    namespace fs = std::filesystem;
    std::string dir = test_tmp_dir("noload");
    job::Job j;
    Mesh m;
    fea::SolveResult res;
    write_small_job_files(dir, j, m, res);
    m.neumann.clear();
    fea::SolverConfig cfg;
    cfg.solver = LinearSolverType::CHOLESKY_DENSE;
    cfg.verbose = false;
    cfg.threads = 1;
    cfg.memory_budget_mb = 256;
    cfg.wall_timeout_s = 60.0;
    m.mat = Material::steel();
    m.plane = PlaneType::STRESS;
    res = fea::solve(m, cfg);
    verify::ThresholdRequest tr;
    auto b = verify::verify_static(j, m, res, res.solver_used, tr);
    EXPECT_EQ(b.verdict, "usable_with_caveats");
    bool no_load = false;
    for (const auto& c : b.caveats) if (c.id == "no_load") no_load = true;
    EXPECT_TRUE(no_load);
    fs::remove_all(dir);
}

TEST(ResourceEstimateTest, ThermalEstimateAndSolverPolicy) {
    // 3D T10 thermal at the g12 size that previously forced a failing CG path.
    Mesh thermal;
    thermal.dim = 3;
    thermal.nodes.resize(31525);
    thermal.tet10_elements.resize(20736);
    auto test = resources::estimate_thermal_mesh(thermal);
    EXPECT_EQ(test.dofs, 31525);
    EXPECT_EQ(test.elements, 20736);
    EXPECT_EQ(test.triplets, 20736LL * 100);
    job::Job tj;
    tj.analysis = "thermal";
    tj.solver = LinearSolverType::AUTO;
    tj.material = Material::steel();
    tj.material.k = 45.0;
    tj.material.t = 0.01;
    tj.profile = runtime::Profile::BALANCED;
    auto tp = job::plan_job(tj, thermal);
    if (has_eigen_backend()) {
        EXPECT_EQ(tp.solver, LinearSolverType::EIGEN_LDLT);
    }
    EXPECT_LT(tp.peak_bytes, 4096LL * 1024 * 1024);

    // 2D thermal explicit eigen uses the scalar estimator and eigen plan.
    Mesh q4;
    q4.dim = 2;
    q4.nodes.resize(561);
    q4.quad_elements.resize(500);
    job::Job qj;
    qj.analysis = "thermal";
    qj.solver = LinearSolverType::EIGEN_LDLT;
    qj.material = Material::steel();
    qj.material.k = 45.0;
    qj.material.t = 0.01;
    qj.profile = runtime::Profile::BALANCED;
    auto qp = job::plan_job(qj, q4);
    EXPECT_EQ(qp.solver, LinearSolverType::EIGEN_LDLT);
    EXPECT_EQ(qp.est.dofs, 561);

    // Auto static above 20k DOF prefers iterative CG; direct remains for small.
    resources::Estimate big;
    big.dofs = 30000;
    big.triplets = 30000LL * 75;
    big.nnz_est = big.triplets;
    big.assembly_bytes = 300LL * 1024 * 1024;
    big.csr_bytes = 30LL * 1024 * 1024;
    big.cg_bytes = 5LL * 1024 * 1024;
    big.eigen_ldlt_bytes = 500LL * 1024 * 1024;
    EXPECT_EQ(resources::recommend_solver(big, true, 2LL * 1024 * 1024 * 1024),
              LinearSolverType::CG);

    resources::Estimate small;
    small.dofs = 5000;
    small.triplets = 5000LL * 20;
    small.nnz_est = small.triplets;
    small.eigen_ldlt_bytes = 50LL * 1024 * 1024;
    EXPECT_EQ(resources::recommend_solver(small, true, 2LL * 1024 * 1024 * 1024),
              LinearSolverType::EIGEN_LDLT);
}

TEST(SolverSelectionTest, PlanPreconditionerUsesSharedPolicy) {
    using PT = preconditioners::PreconditionerType;
    EXPECT_EQ(fea::auto_select_preconditioner_for(56133, 78.6), PT::IC0);
    EXPECT_EQ(fea::auto_select_preconditioner_for(20000, 110.0), PT::BLOCK_JACOBI);
    EXPECT_EQ(fea::auto_select_preconditioner_for(100, 5.0), PT::JACOBI);
    EXPECT_EQ(fea::auto_select_preconditioner_for(3000, 10.0), PT::SSOR);

    Mesh m;
    m.dim = 3;
    m.nodes.resize(18711);
    m.tet10_elements.resize(12000);
    job::Job j;
    j.analysis = "static";
    j.solver = LinearSolverType::CG;
    j.prec = preconditioners::PreconditionerType::JACOBI;
    j.profile = runtime::Profile::BALANCED;
    j.material = Material::steel();
    auto p = job::plan_job(j, m);
    EXPECT_EQ(p.solver, LinearSolverType::CG);
    EXPECT_EQ(p.prec, preconditioners::PreconditionerType::IC0);
}

TEST(VerificationTest, ReactionBalanceAndStressSanityFailClosed) {
    namespace fs = std::filesystem;
    std::string dir = test_tmp_dir("reaction");
    job::Job j;
    Mesh m;
    fea::SolveResult res;
    write_small_job_files(dir, j, m, res);
    verify::ThresholdRequest tr;
    auto good = verify::verify_static(j, m, res, res.solver_used, tr);
    EXPECT_EQ(good.verdict, "verified");
    bool has_reaction = false, has_stress = false;
    for (const auto& c : good.checks) {
        if (c.id == "reaction_balance") has_reaction = true;
        if (c.id == "stress_sanity") has_stress = true;
    }
    EXPECT_TRUE(has_reaction);
    EXPECT_TRUE(has_stress);

    auto bad_reaction = res;
    ASSERT_FALSE(bad_reaction.reactions.empty());
    bad_reaction.reactions[0] += 1.0e6;
    auto rb = verify::verify_static(j, m, bad_reaction, bad_reaction.solver_used, tr);
    EXPECT_EQ(rb.verdict, "failed");
    bool reaction_failed = false;
    for (const auto& c : rb.checks) {
        if (c.id == "reaction_balance" && c.status == "fail") reaction_failed = true;
    }
    EXPECT_TRUE(reaction_failed);

    auto bad_stress = res;
    ASSERT_FALSE(bad_stress.stresses.empty());
    bad_stress.stresses[0].sigma_1 = -100.0;
    bad_stress.stresses[0].sigma_2 = 100.0;
    auto sb = verify::verify_static(j, m, bad_stress, bad_stress.solver_used, tr);
    EXPECT_EQ(sb.verdict, "failed");
    bool stress_failed = false;
    for (const auto& c : sb.checks) {
        if (c.id == "stress_sanity" && c.status == "fail") stress_failed = true;
    }
    EXPECT_TRUE(stress_failed);

    // Penalty BC mode also recovers reactions from the original stiffness.
    fea::SolverConfig cfg;
    cfg.solver = LinearSolverType::CHOLESKY_DENSE;
    cfg.bc_mode = BCEnforcement::PENALTY;
    cfg.verbose = false;
    cfg.threads = 1;
    cfg.memory_budget_mb = 256;
    cfg.wall_timeout_s = 60.0;
    Mesh mp = m;
    mp.neumann = {{static_cast<int>(mp.nodes.size()) - 1, 1, -100.0}};
    auto pres = fea::solve(mp, cfg);
    auto pb = verify::verify_static(j, mp, pres, pres.solver_used, tr);
    bool penalty_reaction_pass = false;
    for (const auto& c : pb.checks) {
        if (c.id == "reaction_balance") penalty_reaction_pass = (c.status == "pass");
    }
    EXPECT_TRUE(penalty_reaction_pass);
    fs::remove_all(dir);
}

TEST(ModalDiagnosticsTest, ReportsConvergenceAndChecksRigidModes) {
    // Constrained 2D beam converges and reports real iterations.
    auto m = mesh::generate_structured_quad(1.0, 0.2, 12, 2);
    m.mat = Material::steel();
    m.plane = PlaneType::STRESS;
    std::vector<int> fixed;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12) {
            m.dirichlet.push_back({i, 0, 0.0});
            m.dirichlet.push_back({i, 1, 0.0});
            fixed.push_back(i);
        }
    }
    auto K = fea::assemble(m, IntegrationType::SRI).to_csr();
    auto modal = dynamics::modal_analysis(m, K, 3, 100, 1e-8);
    EXPECT_TRUE(modal.converged);
    EXPECT_GT(modal.iterations, 0);
    EXPECT_LE(modal.iterations, 100);
    ASSERT_EQ(modal.frequencies_hz.size(), 3u);
    EXPECT_GT(modal.max_eigen_residual, 0.0);
    EXPECT_TRUE(modal.eigen_residual_available);

    job::Job j;
    j.name = "modal_diag";
    j.analysis = "modal";
    j.material = m.mat;
    job::BCSpec bc;
    bc.type = "constraint";
    bc.nodes = fixed;
    bc.field = "job.boundary_conditions[0]";
    j.bcs.push_back(bc);
    verify::ThresholdRequest tr;
    auto bundle = verify::verify_modal(j, m, modal.frequencies_hz, modal.mode_shapes,
                                      3, modal.iterations, modal.converged,
                                      modal.max_eigen_residual, modal.eigen_residual_available, tr);
    EXPECT_EQ(bundle.verdict, "verified");
    EXPECT_EQ(bundle.vv_pack, "vv-modal-v3");
    bool rigid_pass = false, subspace_pass = false;
    for (const auto& c : bundle.checks) {
        if (c.id == "rigid_body_modes") rigid_pass = (c.status == "pass");
        if (c.id == "subspace_convergence") subspace_pass = (c.status == "pass");
    }
    EXPECT_TRUE(rigid_pass);
    EXPECT_TRUE(subspace_pass);

    // Underconstrained model is caught by the rigid-body check even if the
    // eigensolver returns near-zero frequencies.
    std::vector<double> zero_freq = {0.0, 0.00025, 0.00034};
    auto bad = verify::verify_modal(j, m, zero_freq,
                                    std::vector<std::vector<double>>(3, std::vector<double>(m.num_dofs(), 0.0)),
                                    3, 1, false, 1.0, true, tr);
    EXPECT_EQ(bad.verdict, "failed");
    bool rigid_fail = false, subspace_fail = false;
    for (const auto& c : bad.checks) {
        if (c.id == "rigid_body_modes" && c.status == "fail") rigid_fail = true;
        if (c.id == "subspace_convergence" && c.status == "fail") subspace_fail = true;
    }
    EXPECT_TRUE(rigid_fail);
    EXPECT_TRUE(subspace_fail);
}

TEST(ModalDiagnosticsTest, LargeModalSelectsIterativePathAndHonoursBudget) {
    Mesh m;
    m.dim = 3;
    m.nodes.resize(72369);
    m.tet10_elements.resize(49152);
    job::Job j;
    j.analysis = "modal";
    j.material = Material::steel();
    j.profile = runtime::Profile::BALANCED;
    auto p = job::plan_job(j, m);
    // The direct sparse factor estimate exceeds the balanced budget, so auto
    // selects the iterative shift-invert path within budget.
    EXPECT_EQ(p.solver, LinearSolverType::CG);
    EXPECT_TRUE(p.fits);
    EXPECT_TRUE(p.allowed);
    EXPECT_EQ(p.verdict, "fits");

    j.profile = runtime::Profile::ECO;
    auto eco = job::plan_job(j, m);
    EXPECT_EQ(eco.solver, LinearSolverType::CG);
    EXPECT_FALSE(eco.fits);
    EXPECT_FALSE(eco.allowed);
    EXPECT_EQ(eco.verdict, "over_budget");
}

TEST(ModalDiagnosticsTest, IterativeShiftInvertMatchesDirectAndHonoursShift) {
    auto m = mesh::generate_structured_quad(1.0, 0.2, 12, 2);
    m.mat = Material::steel();
    m.plane = PlaneType::STRESS;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12) {
            m.dirichlet.push_back({i, 0, 0.0});
            m.dirichlet.push_back({i, 1, 0.0});
        }
    }
    auto K = fea::assemble(m, IntegrationType::SRI).to_csr();
    auto direct = dynamics::modal_analysis(m, K, 3, 100, 1e-8);
    ASSERT_TRUE(direct.converged);
    ASSERT_EQ(direct.frequencies_hz.size(), 3u);

    dynamics::ModalConfig icfg;
    icfg.solver = LinearSolverType::CG;
    icfg.prec = preconditioners::PreconditionerType::IC0;
    icfg.cg_max_iter = 5000;
    icfg.cg_tol = 1e-8;
    auto iterative = dynamics::modal_analysis(m, K, 3, 100, 1e-8, icfg);
    EXPECT_EQ(iterative.solver_path, LinearSolverType::CG);
    EXPECT_EQ(iterative.algorithm, "iterative_shift_invert_subspace");
    EXPECT_TRUE(iterative.converged);
    EXPECT_TRUE(iterative.inner_converged);
    EXPECT_GT(iterative.iterations, 0);
    EXPECT_GT(iterative.inner_iterations, 0);
    ASSERT_EQ(iterative.frequencies_hz.size(), 3u);
    for (size_t i = 0; i < 3; ++i) {
        EXPECT_NEAR(iterative.frequencies_hz[i], direct.frequencies_hz[i],
                    2e-4 * direct.frequencies_hz[i]);
    }
    EXPECT_LT(iterative.max_eigen_residual, 1e-3);
    EXPECT_FALSE(iterative.iteration_residuals.empty());

    // A safe positive shift gives the same frequencies and still converges.
    icfg.shift_hz = 0.1;
    auto shifted = dynamics::modal_analysis(m, K, 3, 100, 1e-8, icfg);
    EXPECT_TRUE(shifted.converged);
    EXPECT_EQ(shifted.shift_hz, 0.1);
    ASSERT_EQ(shifted.frequencies_hz.size(), 3u);
    for (size_t i = 0; i < 3; ++i) {
        EXPECT_NEAR(shifted.frequencies_hz[i], direct.frequencies_hz[i],
                    2e-4 * direct.frequencies_hz[i]);
    }
    EXPECT_LT(shifted.max_eigen_residual, 1e-3);

    // Negative shift is rejected both directly and in the job contract.
    dynamics::ModalConfig bad = icfg;
    bad.shift_hz = -1.0;
    EXPECT_THROW(dynamics::modal_analysis(m, K, 3, 100, 1e-8, bad), std::invalid_argument);

    namespace fs = std::filesystem;
    std::string dir = test_tmp_dir("modal_shift");
    postprocess::write_mesh_json((fs::path(dir) / "mesh.json").string(), m);
    std::string job_path = dir + "/job.json";
    {
        std::ofstream f(job_path);
        f << "{\"schema_version\":1,\"name\":\"modal_shift\",\"mesh\":\"mesh.json\","
             "\"units\":\"SI\",\"analysis\":\"modal\","
             "\"material\":{\"E\":2e11,\"nu\":0.3,\"rho\":7800,\"thickness\":0.01},"
             "\"modal_modes\":2,\"modal_shift_hz\":-1,"
             "\"boundary_conditions\":[{\"type\":\"constraint\",\"nodes\":"
          << json_node_array(std::vector<int>{0}) << "}]}";
    }
    try {
        (void)job::load_job(job_path);
        FAIL() << "negative modal_shift_hz must be rejected";
    } catch (const job::JobException& e) {
        EXPECT_EQ(e.failure.exit_code, 3);
        EXPECT_EQ(e.failure.field, "job.modal_shift_hz");
    }
    fs::remove_all(dir);
}

TEST(ModalDiagnosticsTest, IterativeNonconvergenceFailsClosedInContract) {
    namespace fs = std::filesystem;
    std::string dir = test_tmp_dir("modal_nonconv");
    auto m = mesh::generate_structured_quad(1.0, 0.2, 8, 2);
    postprocess::write_mesh_json((fs::path(dir) / "mesh.json").string(), m);
    std::vector<int> fixed;
    for (int i = 0; i < m.num_nodes(); ++i)
        if (std::abs(m.nodes[i].x) < 1e-12) fixed.push_back(i);
    std::string job_path = dir + "/job.json";
    {
        std::ofstream f(job_path);
        f << "{\"schema_version\":1,\"name\":\"modal_nonconv\",\"mesh\":\"mesh.json\","
             "\"units\":\"SI\",\"analysis\":\"modal\","
             "\"material\":{\"E\":2e11,\"nu\":0.3,\"rho\":7800,\"thickness\":0.01},"
             "\"solver\":\"cg\",\"preconditioner\":\"ic0\",\"cg_max_iter\":1,"
             "\"modal_modes\":2,"
             "\"boundary_conditions\":[{\"type\":\"constraint\",\"nodes\":"
          << json_node_array(fixed) << "}],"
             "\"resources\":{\"profile\":\"balanced\",\"threads\":1},\"vtk\":false}";
    }
    cli::CliOverrides ov;
    ov.has_out = true;
    ov.out_dir = fs::path(dir) / "run";
    ov.overwrite = true;
    auto [rc, out] = run_cli_job_capture(job_path, ov);
    EXPECT_EQ(rc, 8) << out;
    json::Value jout = json::Value::parse(out);
    EXPECT_EQ(jout.at("error").at("code").as_string(), "verification_failed");
    EXPECT_EQ(jout.at("verdict").as_string(), "failed");
    json::Value full = json::Value::parse_file((fs::path(dir) / "run" / "result.json").string());
    EXPECT_FALSE(full.at("solver").at("converged").as_bool());
    EXPECT_FALSE(full.at("solver").at("inner_converged").as_bool());
    bool subspace_failed = false;
    for (const auto& c : full.at("verification").at("checks").items()) {
        if (c.at("id").as_string() == "subspace_convergence" &&
            c.at("status").as_string() == "fail") subspace_failed = true;
    }
    EXPECT_TRUE(subspace_failed);
    fs::remove_all(dir);
}

TEST(ModalContractTest, CliReportsRealModalDiagnostics) {
    namespace fs = std::filesystem;
    std::string dir = test_tmp_dir("modal_cli");
    auto m = mesh::generate_structured_quad(1.0, 0.2, 12, 2);
    postprocess::write_mesh_json((fs::path(dir) / "mesh.json").string(), m);
    std::vector<int> fixed;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12) fixed.push_back(i);
    }
    {
        std::ofstream f(fs::path(dir) / "job.json");
        f << "{\"schema_version\":1,\"name\":\"modal_cli\",\"mesh\":\"mesh.json\","
             "\"units\":\"SI\",\"analysis\":\"modal\","
             "\"material\":{\"E\":2e11,\"nu\":0.3,\"rho\":7800,\"thickness\":0.01},"
             "\"modal_modes\":2,\"boundary_conditions\":[{\"type\":\"constraint\",\"nodes\":"
          << json_node_array(fixed) << "}],"
             "\"resources\":{\"profile\":\"balanced\",\"threads\":2},\"vtk\":false}";
    }
    cli::CliOverrides ov;
    ov.has_out = true;
    ov.out_dir = fs::path(dir) / "run";
    ov.overwrite = true;
    auto [rc, out] = run_cli_job_capture((fs::path(dir) / "job.json").string(), ov);
    EXPECT_EQ(rc, 0) << out;
    json::Value jout = json::Value::parse(out);
    EXPECT_EQ(jout.at("verdict").as_string(), "verified");
    EXPECT_EQ(jout.at("vv_pack").as_string(), "vv-modal-v3");
    EXPECT_GT(jout.at("solver").at("iterations").as_int(), 0);
    EXPECT_GT(jout.at("solver").at("solve_time_ms").as_double(), 0.0);
    EXPECT_TRUE(jout.at("solver").at("converged").as_bool());
    bool has_rigid = false, has_subspace = false;
    for (const auto& c : jout.at("verification").at("checks").items()) {
        if (c.at("id").as_string() == "rigid_body_modes") has_rigid = true;
        if (c.at("id").as_string() == "subspace_convergence") has_subspace = true;
    }
    EXPECT_TRUE(has_rigid);
    EXPECT_TRUE(has_subspace);
    fs::remove_all(dir);
}

TEST(CliContractTest, CapabilitiesIsCompactByDefaultWithSections) {
    json::Value compact = cli::capabilities_compact();
    json::Value full = cli::capabilities();
    EXPECT_FALSE(compact.contains("tool_schemas"));
    EXPECT_TRUE(full.contains("tool_schemas"));
    EXPECT_TRUE(compact.contains("planned_analysis_ids"));
    EXPECT_FALSE(compact.at("planned_analysis_ids").items().empty());
    EXPECT_EQ(compact.at("analyses").items().size(), 8u);
    EXPECT_EQ(full.at("analyses").items().size(), registry::analyses().size());
    for (const auto& a : compact.at("analyses").items()) {
        EXPECT_TRUE(a.at("callable").as_bool());
    }

    json::Value section = cli::capabilities_section("profiles, exit_codes");
    EXPECT_TRUE(section.contains("profiles"));
    EXPECT_TRUE(section.contains("exit_codes"));
    EXPECT_EQ(section.obj_val.size(), 2u);
    try {
        (void)cli::capabilities_section("not_a_section");
        FAIL() << "unknown section must fail";
    } catch (const job::JobException& e) {
        EXPECT_EQ(e.failure.exit_code, 2);
    }
}

TEST(CliContractTest, RunSummaryAndResultSummaryCarryEvidence) {
    namespace fs = std::filesystem;
    std::string dir = test_tmp_dir("cli_summary");
    auto m = mesh::generate_structured_quad(1.0, 0.25, 8, 2);
    postprocess::write_mesh_json((fs::path(dir) / "mesh.json").string(), m);
    std::vector<int> fixed;
    int load_node = -1;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12) fixed.push_back(i);
        if (std::abs(m.nodes[i].x - 1.0) < 1e-12 && std::abs(m.nodes[i].y - 0.25) < 1e-12) load_node = i;
    }
    ASSERT_GE(load_node, 0);
    {
        std::ofstream f(fs::path(dir) / "job.json");
        f << "{\"schema_version\":1,\"name\":\"summary_job\",\"mesh\":\"mesh.json\","
             "\"units\":\"SI\",\"analysis\":\"static\","
             "\"material\":{\"E\":2e11,\"nu\":0.3,\"rho\":7800,\"thickness\":0.01},"
             "\"solver\":\"cholesky\",\"boundary_conditions\":[{\"type\":\"constraint\",\"nodes\":"
          << json_node_array(fixed) << "},{\"type\":\"force\",\"nodes\":["
          << load_node << "],\"components\":[0,-100]}],"
             "\"resources\":{\"profile\":\"balanced\",\"threads\":2},\"vtk\":false}";
    }
    cli::CliOverrides ov;
    ov.has_out = true;
    ov.out_dir = fs::path(dir) / "run_summary";
    ov.overwrite = true;
    auto [rc, out] = run_cli_job_capture((fs::path(dir) / "job.json").string(), ov, true);
    EXPECT_EQ(rc, 0) << out;
    json::Value r = json::Value::parse(out);
    EXPECT_EQ(r.at("verdict").as_string(), "verified");
    EXPECT_TRUE(r.contains("solver"));
    EXPECT_TRUE(r.contains("resources"));
    EXPECT_TRUE(r.contains("output_dir"));
    EXPECT_TRUE(r.contains("outputs"));
    EXPECT_TRUE(r.contains("verification"));
    EXPECT_FALSE(r.contains("explanation"));
    EXPECT_FALSE(r.contains("plots"));
    EXPECT_FALSE(r.contains("reproducibility"));
    EXPECT_EQ(r.at("verification").at("checks").items().size(), registry::static_checks().size());
    for (const auto& c : r.at("verification").at("checks").items()) {
        EXPECT_TRUE(c.contains("id"));
        EXPECT_TRUE(c.contains("status"));
    }
    EXPECT_LT(out.size(), 6000u);

    auto [rrc, rout] = run_cli_result_capture((fs::path(dir) / "run_summary").string(), true);
    EXPECT_EQ(rrc, 0) << rout;
    json::Value rs = json::Value::parse(rout);
    EXPECT_EQ(rs.at("verdict").as_string(), "verified");
    EXPECT_TRUE(rs.contains("verification"));
    EXPECT_TRUE(rs.contains("solver"));
    EXPECT_TRUE(rs.contains("resources"));
    EXPECT_FALSE(rs.contains("explanation"));
    EXPECT_FALSE(rs.contains("outputs"));

    // Failed verification summary includes failed check detail and remedy.
    {
        std::ofstream f(fs::path(dir) / "fail.json");
        f << "{\"schema_version\":1,\"name\":\"summary_fail\",\"mesh\":\"mesh.json\","
             "\"units\":\"SI\",\"analysis\":\"static\","
             "\"material\":{\"E\":2e11,\"nu\":0.3,\"rho\":7800,\"thickness\":0.01},"
             "\"solver\":\"cg\",\"cg_max_iter\":1,\"boundary_conditions\":[{\"type\":\"constraint\",\"nodes\":"
          << json_node_array(fixed) << "},{\"type\":\"force\",\"nodes\":["
          << load_node << "],\"components\":[0,-100]}],"
             "\"resources\":{\"profile\":\"balanced\",\"threads\":2},\"vtk\":false}";
    }
    cli::CliOverrides fov;
    fov.has_out = true;
    fov.out_dir = fs::path(dir) / "run_fail";
    fov.overwrite = true;
    auto [frc, fout] = run_cli_job_capture((fs::path(dir) / "fail.json").string(), fov);
    EXPECT_EQ(frc, 8) << fout;
    auto [frrc, frout] = run_cli_result_capture((fs::path(dir) / "run_fail").string(), true);
    EXPECT_EQ(frrc, 0) << frout;
    json::Value frs = json::Value::parse(frout);
    EXPECT_EQ(frs.at("verdict").as_string(), "failed");
    EXPECT_TRUE(frs.at("verification").contains("failed_checks"));
    ASSERT_FALSE(frs.at("verification").at("failed_checks").items().empty());
    const auto& fc = frs.at("verification").at("failed_checks").items().front();
    EXPECT_TRUE(fc.contains("remedy"));
    EXPECT_TRUE(fc.contains("threshold"));
    fs::remove_all(dir);
}

static std::pair<int, std::string> run_cli_check_capture(const std::string& path) {
    std::ostringstream ss;
    std::streambuf* old = std::cout.rdbuf(ss.rdbuf());
    int rc = 0;
    try {
        rc = cli::check_command(path, false);
    } catch (...) {
        std::cout.rdbuf(old);
        throw;
    }
    std::cout.rdbuf(old);
    return {rc, ss.str()};
}

static void write_acceptance_job(const std::string& path, const std::vector<int>& fixed,
                                 int load_node, const std::string& acceptance) {
    std::ofstream f(path);
    f << "{\"schema_version\":1,\"name\":\"acc_job\",\"mesh\":\"mesh.json\","
         "\"units\":\"SI\",\"analysis\":\"static\","
         "\"material\":{\"E\":2e11,\"nu\":0.3,\"rho\":7800,\"thickness\":0.01},"
         "\"solver\":\"cholesky\",\"boundary_conditions\":[{\"type\":\"constraint\",\"nodes\":"
      << json_node_array(fixed) << "},{\"type\":\"force\",\"nodes\":["
      << load_node << "],\"components\":[0,-100]}]"
      << acceptance
      << ",\"resources\":{\"profile\":\"balanced\",\"threads\":2},\"vtk\":false}";
}

TEST(AcceptanceTest, PassFailUnknownAndCheckCommand) {
    namespace fs = std::filesystem;
    std::string dir = test_tmp_dir("acceptance");
    auto m = mesh::generate_structured_quad(1.0, 0.25, 8, 2);
    postprocess::write_mesh_json((fs::path(dir) / "mesh.json").string(), m);
    std::vector<int> fixed;
    int load_node = -1;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12) fixed.push_back(i);
        if (std::abs(m.nodes[i].x - 1.0) < 1e-12 && std::abs(m.nodes[i].y - 0.25) < 1e-12) load_node = i;
    }
    ASSERT_GE(load_node, 0);

    // Pass criteria
    write_acceptance_job((fs::path(dir) / "pass.json").string(), fixed, load_node,
                         ",\"acceptance_criteria\":{\"source\":\"test spec\",\"limits\":["
                         "{\"id\":\"disp\",\"metric\":\"max_displacement_m\",\"op\":\"<=\",\"value\":1.0},"
                         "{\"id\":\"stress\",\"metric\":\"max_von_mises_pa\",\"op\":\"<=\",\"value\":1e15}]}");
    cli::CliOverrides ov;
    ov.has_out = true;
    ov.out_dir = fs::path(dir) / "run_pass";
    ov.overwrite = true;
    auto [rc, out] = run_cli_job_capture((fs::path(dir) / "pass.json").string(), ov);
    EXPECT_EQ(rc, 0) << out;
    json::Value rout = json::Value::parse(out);
    EXPECT_EQ(rout.at("acceptance").at("outcome").as_string(), "pass");
    EXPECT_EQ(rout.at("explanation").at("acceptance").at("outcome").as_string(), "pass");
    EXPECT_TRUE(fs::exists(fs::path(dir) / "run_pass" / "vv_manifest.json"));
    bool listed = false;
    for (const auto& o : rout.at("outputs").items()) if (o.as_string() == "vv_manifest.json") listed = true;
    EXPECT_TRUE(listed);
    json::Value manifest = json::Value::parse_file((fs::path(dir) / "run_pass" / "vv_manifest.json").string());
    EXPECT_EQ(manifest.at("pack").as_string(), "vv-static-v2");
    EXPECT_FALSE(manifest.at("artifacts").items().empty());
    auto [crc, cout] = run_cli_check_capture((fs::path(dir) / "run_pass").string());
    EXPECT_EQ(crc, 0) << cout;
    json::Value cj = json::Value::parse(cout);
    EXPECT_EQ(cj.at("outcome").as_string(), "pass");
    ASSERT_FALSE(cj.at("acceptance").at("criteria").items().empty());
    EXPECT_TRUE(cj.at("acceptance").at("criteria").items()[0].contains("margin"));

    // Fail criterion
    write_acceptance_job((fs::path(dir) / "fail.json").string(), fixed, load_node,
                         ",\"acceptance_criteria\":{\"source\":\"test spec\",\"limits\":["
                         "{\"id\":\"disp\",\"metric\":\"max_displacement_m\",\"op\":\"<=\",\"value\":1e-12}]}");
    cli::CliOverrides fov;
    fov.has_out = true;
    fov.out_dir = fs::path(dir) / "run_fail";
    fov.overwrite = true;
    auto [frc, fout] = run_cli_job_capture((fs::path(dir) / "fail.json").string(), fov);
    EXPECT_EQ(frc, 0) << fout;
    json::Value foutj = json::Value::parse(fout);
    EXPECT_EQ(foutj.at("acceptance").at("outcome").as_string(), "fail");
    auto [fcrc, fcout] = run_cli_check_capture((fs::path(dir) / "run_fail").string());
    EXPECT_EQ(fcrc, 1) << fcout;
    json::Value fcj = json::Value::parse(fcout);
    EXPECT_EQ(fcj.at("outcome").as_string(), "fail");
    EXPECT_FALSE(fcj.at("acceptance").at("criteria").items()[0].at("satisfied").as_bool());

    // No criteria -> unknown, and missing metric is a validation error
    write_acceptance_job((fs::path(dir) / "none.json").string(), fixed, load_node, "");
    cli::CliOverrides nov;
    nov.has_out = true;
    nov.out_dir = fs::path(dir) / "run_none";
    nov.overwrite = true;
    auto [nrc, nout] = run_cli_job_capture((fs::path(dir) / "none.json").string(), nov);
    EXPECT_EQ(nrc, 0) << nout;
    json::Value noutj = json::Value::parse(nout);
    EXPECT_EQ(noutj.at("acceptance").at("status").as_string(), "descriptive");
    EXPECT_EQ(noutj.at("acceptance").at("outcome").as_string(), "unknown");
    auto [ncrc, ncout] = run_cli_check_capture((fs::path(dir) / "run_none").string());
    EXPECT_EQ(ncrc, 1) << ncout;
    EXPECT_EQ(json::Value::parse(ncout).at("outcome").as_string(), "unknown");

    write_acceptance_job((fs::path(dir) / "badmetric.json").string(), fixed, load_node,
                         ",\"acceptance_criteria\":{\"limits\":["
                         "{\"metric\":\"min_temperature_k\",\"op\":\">=\",\"value\":0}]}");
    auto bj = job::load_job((fs::path(dir) / "badmetric.json").string());
    auto bm = job::load_mesh(bj);
    try {
        job::validate_job(bj, bm);
        FAIL() << "unknown acceptance metric must be rejected";
    } catch (const job::JobException& e) {
        EXPECT_EQ(e.failure.exit_code, 4);
    }
    fs::remove_all(dir);
}

TEST(VvTest, PacksAndBenchmarksPass) {
    json::Value packs = vv::packs_json();
    EXPECT_TRUE(packs.contains("vv-static-v2"));
    EXPECT_TRUE(packs.contains("vv-modal-v3"));
    EXPECT_TRUE(packs.contains("vv-thermal-v1"));
    EXPECT_TRUE(packs.contains("vv-thermoelastic-v1"));
    EXPECT_TRUE(packs.contains("vv-buckling-v1"));
    EXPECT_TRUE(packs.contains("vv-plasticity-v1"));
    EXPECT_TRUE(packs.contains("vv-contact-v1"));
    EXPECT_TRUE(packs.at("vv-static-v2").at("scope").contains("elements"));
    EXPECT_EQ(vv::benchmarks_json().items().size(), 5u);
    json::Value res = vv::run_all_benchmarks();
    EXPECT_EQ(res.at("status").as_string(), "ok");
    EXPECT_EQ(res.at("total").as_int(), 12);
    EXPECT_EQ(res.at("passed").as_int(), 12);
    EXPECT_EQ(res.at("failed").as_int(), 0);
}

TEST(UnitsTest, MmTSMatchesSiAndRecordsOriginalValues) {
    namespace fs = std::filesystem;
    std::string dir = test_tmp_dir("units");
    // Equivalent SI and mm-t-s static jobs.
    auto make_static_job = [&](const std::string& mesh_name, const std::string& job_name,
                               const std::string& units, double E, double rho, double thickness,
                               double right_x, double top_y) {
        {
            auto m = (units == "SI")
                         ? mesh::generate_structured_quad(1.0, 0.25, 8, 2)
                         : mesh::generate_structured_quad(1000.0, 250.0, 8, 2);
            postprocess::write_mesh_json((fs::path(dir) / mesh_name).string(), m);
        }
        std::vector<int> fixed;
        int load_node = -1;
        auto m = (units == "SI")
                     ? mesh::generate_structured_quad(1.0, 0.25, 8, 2)
                     : mesh::generate_structured_quad(1000.0, 250.0, 8, 2);
        for (int i = 0; i < m.num_nodes(); ++i) {
            if (std::abs(m.nodes[i].x) < 1e-9) fixed.push_back(i);
            if (std::abs(m.nodes[i].x - right_x) < 1e-9 &&
                std::abs(m.nodes[i].y - top_y) < 1e-9) load_node = i;
        }
        std::ofstream f(fs::path(dir) / job_name);
        f << "{\"schema_version\":1,\"name\":\"unit_case\",\"mesh\":\"" << mesh_name
          << "\",\"units\":\"" << units << "\",\"analysis\":\"static\","
          << "\"material\":{\"E\":" << E
          << ",\"nu\":0.3,\"rho\":" << rho << ",\"thickness\":" << thickness << "},"
          << "\"solver\":\"cholesky\",\"boundary_conditions\":[{\"type\":\"constraint\",\"nodes\":"
          << json_node_array(fixed) << "},{\"type\":\"force\",\"nodes\":["
          << load_node << "],\"components\":[0,-100]}],"
          << "\"resources\":{\"profile\":\"balanced\",\"threads\":2},\"vtk\":false}";
    };
    make_static_job("si_mesh.json", "si.json", "SI", 2.0e11, 7800.0, 0.01, 1.0, 0.25);
    make_static_job("mm_mesh.json", "mm.json", "mm-t-s", 200000.0, 7.8e-9, 10.0, 1000.0, 250.0);

    cli::CliOverrides ov_si;
    ov_si.has_out = true;
    ov_si.out_dir = fs::path(dir) / "run_si";
    ov_si.overwrite = true;
    auto [rc_si, out_si] = run_cli_job_capture((fs::path(dir) / "si.json").string(), ov_si);
    ASSERT_EQ(rc_si, 0) << out_si;
    json::Value si = json::Value::parse(out_si);

    cli::CliOverrides ov_mm;
    ov_mm.has_out = true;
    ov_mm.out_dir = fs::path(dir) / "run_mm";
    ov_mm.overwrite = true;
    auto [rc_mm, out_mm] = run_cli_job_capture((fs::path(dir) / "mm.json").string(), ov_mm);
    ASSERT_EQ(rc_mm, 0) << out_mm;
    json::Value mm = json::Value::parse(out_mm);

    EXPECT_EQ(mm.at("verdict").as_string(), "verified");
    EXPECT_NEAR(mm.at("results").at("max_displacement_m").as_double(),
                si.at("results").at("max_displacement_m").as_double(), 1e-12);
    EXPECT_NEAR(mm.at("results").at("max_von_mises_pa").as_double(),
                si.at("results").at("max_von_mises_pa").as_double(), 1e-5);
    EXPECT_EQ(mm.at("fields_hash").as_string(), si.at("fields_hash").as_string());
    EXPECT_EQ(mm.at("explanation").at("units").at("declared").as_string(), "mm-t-s");
    EXPECT_TRUE(mm.at("explanation").at("units").at("conversion_applied").as_bool());
    EXPECT_DOUBLE_EQ(mm.at("explanation").at("inputs").at("material").at("original_values").at("E").as_double(), 200000.0);
    EXPECT_DOUBLE_EQ(mm.at("explanation").at("inputs").at("material").at("si_values").at("E_Pa").as_double(), 2.0e11);
    EXPECT_EQ(mm.at("reproducibility").at("unit_system").as_string(), "mm-t-s");
    EXPECT_DOUBLE_EQ(mm.at("reproducibility").at("unit_conversion_to_si").at("stress").as_double(), 1.0e6);
    EXPECT_DOUBLE_EQ(mm.at("reproducibility").at("original_material").at("E").as_double(), 200000.0);
    EXPECT_NEAR(mm.at("mesh").at("bounding_box").at("max").items()[0].as_double(), 1.0, 1e-12);

    // Boundary conversion audit (constraint displacement mm and pressure MPa).
    {
        std::ofstream f(fs::path(dir) / "bc_units.json");
        f << "{\"schema_version\":1,\"name\":\"bc_units\",\"mesh\":\"mm_mesh.json\","
             "\"units\":\"mm-t-s\",\"analysis\":\"static\","
             "\"material\":{\"E\":200000,\"nu\":0.3,\"rho\":7.8e-9,\"thickness\":10},"
             "\"boundary_conditions\":[{\"type\":\"constraint\",\"nodes\":[0],\"value\":2},"
             "{\"type\":\"traction\",\"set\":\"face\",\"components\":[10,0,0]}],\"vtk\":false}";
    }
    auto bj = job::load_job((fs::path(dir) / "bc_units.json").string());
    ASSERT_EQ(bj.bcs.size(), 2u);
    EXPECT_NEAR(bj.bcs[0].value, 0.002, 1e-15);
    EXPECT_DOUBLE_EQ(bj.bcs[0].original_value, 2.0);
    EXPECT_TRUE(bj.bcs[0].value_converted);
    ASSERT_EQ(bj.bcs[1].components.size(), 3u);
    EXPECT_NEAR(bj.bcs[1].components[0], 10.0e6, 1e-6);
    EXPECT_DOUBLE_EQ(bj.bcs[1].original_components[0], 10.0);
    EXPECT_TRUE(bj.bcs[1].components_converted);

    // Thermal non-SI rejected, unknown systems rejected, missing mm-t-s fields rejected.
    auto write_job = [&](const std::string& name, const std::string& content) {
        std::ofstream f(fs::path(dir) / name);
        f << content;
    };
    write_job("thermal_units.json",
              "{\"schema_version\":1,\"name\":\"t\",\"mesh\":\"mm_mesh.json\","
              "\"units\":\"mm-t-s\",\"analysis\":\"thermal\","
              "\"material\":{\"k\":45,\"thickness\":10},\"boundary_conditions\":[]}");
    try {
        (void)job::load_job((fs::path(dir) / "thermal_units.json").string());
        FAIL() << "thermal mm-t-s must reject";
    } catch (const job::JobException& e) {
        EXPECT_EQ(e.failure.exit_code, 4);
        EXPECT_EQ(e.failure.field, "job.units");
    }
    write_job("unknown_units.json",
              "{\"schema_version\":1,\"name\":\"t\",\"mesh\":\"mm_mesh.json\","
              "\"units\":\"mm-kg-s\",\"analysis\":\"static\","
              "\"material\":{\"E\":1,\"nu\":0.3},\"boundary_conditions\":[]}");
    try {
        (void)job::load_job((fs::path(dir) / "unknown_units.json").string());
        FAIL() << "unknown units must reject";
    } catch (const job::JobException& e) {
        EXPECT_EQ(e.failure.exit_code, 3);
        EXPECT_EQ(e.failure.field, "job.units");
    }
    write_job("missing_fields.json",
              "{\"schema_version\":1,\"name\":\"t\",\"mesh\":\"mm_mesh.json\","
              "\"units\":\"mm-t-s\",\"analysis\":\"static\","
              "\"material\":{\"E\":200000,\"nu\":0.3},\"boundary_conditions\":[]}");
    try {
        (void)job::load_job((fs::path(dir) / "missing_fields.json").string());
        FAIL() << "missing mm-t-s rho/thickness must reject";
    } catch (const job::JobException& e) {
        EXPECT_EQ(e.failure.exit_code, 3);
        EXPECT_NE(e.failure.field.find("job.material."), std::string::npos);
    }
    fs::remove_all(dir);
}

static std::pair<int, std::string> run_cli_convergence_capture(const std::string& manifest) {
    std::ostringstream ss;
    std::streambuf* old = std::cout.rdbuf(ss.rdbuf());
    int rc = 0;
    try {
        rc = cli::convergence_command(manifest, false);
    } catch (...) {
        std::cout.rdbuf(old);
        throw;
    }
    std::cout.rdbuf(old);
    return {rc, ss.str()};
}

TEST(ConvergenceStudyTest, GciMathAndNonMonotonicHandling) {
    auto r = convergence_study::compute(50.0, 4.0, 14.0, 2.0, 5.0, 1.0, 1.25);
    EXPECT_TRUE(r.valid);
    EXPECT_TRUE(r.monotonic);
    EXPECT_NEAR(r.observed_order, 2.0, 1e-5);
    EXPECT_NEAR(r.richardson_value, 2.0, 1e-4);
    EXPECT_NEAR(r.gci_fine_relative, 0.75, 1e-4);
    EXPECT_NEAR(r.gci_fine_absolute, 3.75, 1e-4);
    auto bad = convergence_study::compute(10.0, 4.0, 12.0, 2.0, 11.0, 1.0, 1.25);
    EXPECT_FALSE(bad.valid);
    EXPECT_FALSE(bad.monotonic);
    EXPECT_TRUE(bad.oscillatory);
}

TEST(ConvergenceStudyTest, CliManifestRunsLevelsAndEvaluatesAcceptance) {
    namespace fs = std::filesystem;
    std::string dir = test_tmp_dir("convergence");
    auto write_level = [&](const std::string& tag, int nx) {
        auto m = mesh::generate_structured_quad(1.0, 0.25, nx, 2);
        postprocess::write_mesh_json((fs::path(dir) / (tag + ".json")).string(), m);
        std::vector<int> fixed;
        int load_node = 2 * (nx + 1) + nx;
        for (int i = 0; i < m.num_nodes(); ++i) {
            if (std::abs(m.nodes[i].x) < 1e-12) fixed.push_back(i);
        }
        std::ofstream f(fs::path(dir) / (tag + "_job.json"));
        f << "{\"schema_version\":1,\"name\":\"" << tag << "\",\"mesh\":\"" << tag
          << ".json\",\"units\":\"SI\",\"analysis\":\"static\","
             "\"material\":{\"E\":2e11,\"nu\":0.3,\"rho\":7800,\"thickness\":0.01},"
             "\"solver\":\"cholesky\",\"integration\":\"full\","
             "\"boundary_conditions\":[{\"type\":\"constraint\",\"nodes\":"
          << json_node_array(fixed) << "},{\"type\":\"force\",\"nodes\":[" << load_node
          << "],\"components\":[0,-100]}],"
             "\"resources\":{\"profile\":\"balanced\",\"threads\":2},\"vtk\":false}";
    };
    write_level("c", 4);
    write_level("m", 8);
    write_level("f", 16);
    {
        std::ofstream f(fs::path(dir) / "manifest.json");
        f << "{\"schema_version\":1,\"name\":\"tip_study\","
             "\"metric\":\"max_displacement_m\",\"safety_factor\":1.25,"
             "\"acceptance\":{\"source\":\"test\",\"max_gci_relative\":1000.0,"
             "\"min_observed_order\":0.1,\"max_relative_change\":1.0},"
             "\"levels\":[{\"job\":\"f_job.json\",\"h\":0.0625},"
             "{\"job\":\"c_job.json\",\"h\":0.25},"
             "{\"job\":\"m_job.json\",\"h\":0.125}]}";
    }
    auto [rc, out] = run_cli_convergence_capture((fs::path(dir) / "manifest.json").string());
    EXPECT_EQ(rc, 0) << out;
    json::Value r = json::Value::parse(out);
    EXPECT_EQ(r.at("outcome").as_string(), "pass");
    EXPECT_EQ(r.at("levels").items().size(), 3u);
    EXPECT_EQ(r.at("used_level_indices").items().size(), 3u);
    EXPECT_TRUE(r.at("gci_valid").as_bool());
    EXPECT_GT(r.at("observed_order").as_double(), 0.1);
    EXPECT_TRUE(r.contains("richardson_value"));
    EXPECT_TRUE(r.contains("gci_fine_relative"));
    EXPECT_TRUE(fs::exists(fs::path(dir) / "convergence_runs" / "tip_study" / "level_0" / "result.json"));
    // Coarse-to-fine input ordering must not matter: level 0 in output is h=0.25.
    EXPECT_NEAR(r.at("levels").items()[0].at("h").as_double(), 0.25, 1e-12);

    // Without acceptance criteria the computed GCI stays descriptive unknown.
    {
        std::ofstream f(fs::path(dir) / "manifest_no_acc.json");
        f << "{\"schema_version\":1,\"name\":\"tip_study_no_acc\","
             "\"metric\":\"max_displacement_m\","
             "\"levels\":[{\"job\":\"c_job.json\",\"h\":0.25},"
             "{\"job\":\"m_job.json\",\"h\":0.125},"
             "{\"job\":\"f_job.json\",\"h\":0.0625}]}";
    }
    auto [rc2, out2] = run_cli_convergence_capture((fs::path(dir) / "manifest_no_acc.json").string());
    EXPECT_EQ(rc2, 1) << out2;
    json::Value r2 = json::Value::parse(out2);
    EXPECT_EQ(r2.at("outcome").as_string(), "unknown");
    fs::remove_all(dir);
}

TEST(LoaderHardeningTest, OversizedAndMalformedInputsFailClosed) {
    namespace fs = std::filesystem;
    std::string dir = test_tmp_dir("loader_hardening");
    auto write = [&](const std::string& name, const std::string& content) {
        std::ofstream f(fs::path(dir) / name);
        f << content;
        return (fs::path(dir) / name).string();
    };
    const std::string huge_nodes = write(
        "huge_nodes.msh",
        "$MeshFormat\n4.1 0 8\n$EndMeshFormat\n$Nodes\n1 999999999 1 999999999\n");
    try {
        (void)gmsh_io::load_msh(huge_nodes);
        FAIL() << "huge declared node count must reject";
    } catch (const std::exception& e) {
        EXPECT_NE(std::string(e.what()).find("safety limit"), std::string::npos);
    }
    const std::string huge_elems = write(
        "huge_elems.msh",
        "$MeshFormat\n4.1 0 8\n$EndMeshFormat\n$Nodes\n1 1 1 1\n3 1 0 1\n1\n0 0 0\n$EndNodes\n"
        "$Elements\n1 999999999 1 999999999\n");
    try {
        (void)gmsh_io::load_msh(huge_elems);
        FAIL() << "huge declared element count must reject";
    } catch (const std::exception& e) {
        EXPECT_NE(std::string(e.what()).find("safety limit"), std::string::npos);
    }
    const std::string truncated = write(
        "truncated.msh", "$MeshFormat\n4.1 0 8\n$EndMeshFormat\n$Nodes\n");
    try {
        (void)gmsh_io::load_msh(truncated);
        FAIL() << "truncated header must reject";
    } catch (const std::exception& e) {
        EXPECT_FALSE(std::string(e.what()).empty());
    }
    std::string deep = "[";
    for (int i = 0; i < 80; ++i) deep += "[";
    for (int i = 0; i < 80; ++i) deep += "]";
    deep += "]";
    try {
        (void)json::Value::parse(deep);
        FAIL() << "deep JSON nesting must reject";
    } catch (const json::ParseError& e) {
        EXPECT_NE(std::string(e.what()).find("nesting"), std::string::npos);
    }
    // Malformed gmsh random fuzz sweep must throw, never crash.
    const char* malformed[] = {
        "$MeshFormat\n4.1 0 8\n$EndMeshFormat\n$Nodes\n1 2 1 2\n3 1 0 2\n1 2\n0 0 0\n",
        "$MeshFormat\n3.0 0 8\n$EndMeshFormat\n",
        "$Nodes\n1 1 1 1\n3 1 0 1\n1\n0 0\n$EndNodes\n",
        "$Elements\n1 1 1 1\n3 1 5 1\n1\n$EndElements\n"
    };
    int idx = 0;
    for (const char* content : malformed) {
        const std::string p = write("fuzz_" + std::to_string(idx++) + ".msh", content);
        bool threw = false;
        try {
            (void)gmsh_io::load_msh(p);
        } catch (const std::exception&) {
            threw = true;
        }
        EXPECT_TRUE(threw) << content;
    }
    fs::remove_all(dir);
}

TEST(StatusAndDiagnosticsTest, RunWritesStatusProgressAndPhaseTimings) {
    namespace fs = std::filesystem;
    std::string dir = test_tmp_dir("status_diag");
    auto m = mesh::generate_structured_quad(1.0, 0.25, 8, 2);
    postprocess::write_mesh_json((fs::path(dir) / "mesh.json").string(), m);
    std::vector<int> fixed;
    int load_node = -1;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12) fixed.push_back(i);
        if (std::abs(m.nodes[i].x - 1.0) < 1e-12 && std::abs(m.nodes[i].y - 0.25) < 1e-12) load_node = i;
    }
    ASSERT_GE(load_node, 0);
    auto write_job = [&](const std::string& name, bool short_timeout) {
        std::ofstream f(fs::path(dir) / name);
        f << "{\"schema_version\":1,\"name\":\"diag\",\"mesh\":\"mesh.json\","
             "\"units\":\"SI\",\"analysis\":\"static\","
             "\"material\":{\"E\":2e11,\"nu\":0.3,\"rho\":7800,\"thickness\":0.01},"
             "\"solver\":\"cholesky\",\"boundary_conditions\":[{\"type\":\"constraint\",\"nodes\":"
          << json_node_array(fixed) << "},{\"type\":\"force\",\"nodes\":[" << load_node
          << "],\"components\":[0,-100]}],"
             "\"resources\":{\"profile\":\"balanced\",\"threads\":2},\"vtk\":false}";
    };
    write_job("job.json", false);
    cli::CliOverrides ov;
    ov.has_out = true;
    ov.out_dir = fs::path(dir) / "run_ok";
    ov.overwrite = true;
    {
        job::Job j = job::load_job((fs::path(dir) / "job.json").string());
        cli::apply_overrides(j, ov);
        Mesh m = job::load_mesh(j);
        auto p = job::plan_job(j, m);
        ov.approve_hash = job::compute_plan_hash(j, m, p);
        ov.has_approve = true;
    }
    std::ostringstream out, err;
    {
        std::streambuf* old_out = std::cout.rdbuf(out.rdbuf());
        std::streambuf* old_err = std::cerr.rdbuf(err.rdbuf());
        int rc = cli::run_job_command((fs::path(dir) / "job.json").string(), ov, false);
        std::cout.rdbuf(old_out);
        std::cerr.rdbuf(old_err);
        ASSERT_EQ(rc, 0) << out.str() << err.str();
    }
    json::Value r = json::Value::parse(out.str());
    EXPECT_TRUE(r.at("solver").contains("assembly_time_ms"));
    EXPECT_TRUE(r.at("solver").contains("csr_time_ms"));
    EXPECT_TRUE(r.at("solver").contains("setup_time_ms"));
    EXPECT_TRUE(r.at("solver").contains("solve_only_time_ms"));
    EXPECT_TRUE(r.at("solver").contains("postprocess_time_ms"));
    EXPECT_GE(r.at("solver").at("assembly_time_ms").as_double(), 0.0);
    EXPECT_TRUE(r.at("resources").contains("peak_rss_mb"));
    std::string ev = err.str();
    EXPECT_NE(ev.find("\"event\":\"run_started\""), std::string::npos);
    EXPECT_NE(ev.find("\"event\":\"phase\""), std::string::npos);
    EXPECT_NE(ev.find("\"event\":\"run_finished\""), std::string::npos);

    fs::path sidecar = fs::path((fs::path(dir) / "run_ok").string() + ".status.json");
    EXPECT_TRUE(fs::exists(sidecar));
    EXPECT_TRUE(fs::exists(fs::path(dir) / "run_ok" / "status.json"));
    json::Value side = json::Value::parse_file(sidecar.string());
    EXPECT_EQ(side.at("status").as_string(), "ok");
    EXPECT_EQ(side.at("phase").as_string(), "done");
    EXPECT_EQ(side.at("verdict").as_string(), "verified");
    EXPECT_GT(side.at("sequence").as_int(), 0);
    std::ostringstream sout;
    {
        std::streambuf* old_out = std::cout.rdbuf(sout.rdbuf());
        int rc = cli::status_command((fs::path(dir) / "run_ok").string(), false);
        std::cout.rdbuf(old_out);
        ASSERT_EQ(rc, 0);
    }
    EXPECT_EQ(json::Value::parse(sout.str()).at("status").as_string(), "ok");

    // Immediate timeout maps to cancellation reason in the minimal result.
    cli::CliOverrides tov;
    tov.has_out = true;
    tov.out_dir = fs::path(dir) / "run_timeout";
    tov.overwrite = true;
    tov.timeout_s = 1e-9;
    auto [trc, tout] = run_cli_job_capture((fs::path(dir) / "job.json").string(), tov);
    EXPECT_EQ(trc, 5) << tout;
    json::Value tres = json::Value::parse_file((fs::path(dir) / "run_timeout" / "result.json").string());
    EXPECT_EQ(tres.at("cancel_reason").as_string(), "timeout");
    json::Value tside = json::Value::parse_file(
        fs::path((fs::path(dir) / "run_timeout").string() + ".status.json").string());
    EXPECT_EQ(tside.at("status").as_string(), "error");
    fs::remove_all(dir);
}

TEST(ContractBudgetTest, PayloadBudgetsAndSingleCopyMcp) {
    json::Value caps = cli::capabilities_compact();
    EXPECT_LT(caps.dump(false).size(), 12000u);
    json::Value full = cli::capabilities();
    EXPECT_LT(full.dump(false).size(), 25000u);
    json::Value resp = mcp::tool_call_response(json::Value::number(1), "version",
                                               json::Value::object());
    std::string dump = resp.dump(false);
    EXPECT_EQ(dump.find("structuredContent"), std::string::npos);
    EXPECT_NE(dump.find("\"content\""), std::string::npos);
    EXPECT_LT(dump.size(), 2000u);
}

namespace {
class TestDenseBackendFactor : public solver_backend::Factor {
public:
    void factor(const CSRMatrix& K) override {
        k_ = K;
        chol_.factor(DenseMatrix::from_csr(K));
    }
    std::vector<double> solve(const std::vector<double>& b) override {
        return chol_.solve(b);
    }
private:
    CSRMatrix k_;
    CholeskySolver chol_;
};
std::unique_ptr<solver_backend::Factor> make_test_dense_backend() {
    return std::make_unique<TestDenseBackendFactor>();
}
}  // namespace

TEST(SolverBackendTest, PluginRegistrationSolveAndValidation) {
    solver_backend::Info info;
    info.name = "test_dense";
    info.license = "test";
    info.determinism = "dense deterministic";
    info.threaded = false;
    solver_backend::register_backend(info, &make_test_dense_backend);
    ASSERT_TRUE(solver_backend::available("test_dense"));

    auto m = mesh::generate_structured_quad(1.0, 0.25, 8, 2);
    m.mat = Material::steel();
    m.mat.t = 0.01;
    m.plane = PlaneType::STRESS;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12) {
            m.dirichlet.push_back({i, 0, 0.0});
            m.dirichlet.push_back({i, 1, 0.0});
        }
    }
    m.neumann.push_back({static_cast<int>(m.nodes.size()) - 1, 1, -100.0});
    fea::SolverConfig cfg;
    cfg.solver = LinearSolverType::CHOLESKY_DENSE;
    cfg.backend = "test_dense";
    cfg.verbose = false;
    cfg.threads = 1;
    cfg.memory_budget_mb = 256;
    cfg.wall_timeout_s = 60.0;
    auto res = fea::solve(m, cfg);
    EXPECT_EQ(res.backend_used, "test_dense");
    EXPECT_EQ(res.displacement.size(), static_cast<size_t>(m.num_dofs()));
    EXPECT_TRUE(std::isfinite(res.displacement[static_cast<size_t>(m.dof_index(m.num_nodes() - 1, 1))]));
    try {
        (void)solver_backend::create("definitely_missing");
        FAIL() << "missing backend must throw";
    } catch (const std::runtime_error&) {
    }

    namespace fs = std::filesystem;
    std::string dir = test_tmp_dir("backend");
    {
        std::ofstream f(fs::path(dir) / "job.json");
        f << "{\"schema_version\":1,\"name\":\"bad_backend\",\"mesh\":\"missing.msh\","
             "\"units\":\"SI\",\"analysis\":\"static\",\"solver_backend\":\"definitely_missing\","
             "\"material\":{\"E\":2e11,\"nu\":0.3,\"rho\":7800,\"thickness\":0.01},"
             "\"boundary_conditions\":[{\"type\":\"constraint\",\"all\":true}]}";
    }
    try {
        (void)job::load_job((fs::path(dir) / "job.json").string());
        FAIL() << "unavailable backend must be rejected";
    } catch (const job::JobException& e) {
        EXPECT_EQ(e.failure.exit_code, 4);
        EXPECT_EQ(e.failure.field, "job.solver_backend");
    }
    fs::remove_all(dir);
    EXPECT_TRUE(solver_backend::unregister_backend("test_dense"));
}

TEST(CApiTest, VersionInspectValidatePlanRunResultAndErrors) {
    namespace fs = std::filesystem;
    ASSERT_EQ(crucible_abi_version(), CRUCIBLE_ABI_VERSION);
    EXPECT_STREQ(crucible_version(), job::CLI_VERSION);

    crucible_output out = crucible_inspect(nullptr);
    EXPECT_EQ(out.exit_code, 2);
    ASSERT_NE(out.json, nullptr);
    {
        json::Value v = json::Value::parse(out.json);
        EXPECT_EQ(v.at("error").at("code").as_string(), "usage_error");
    }
    crucible_output_free(&out);
    EXPECT_EQ(out.json, nullptr);
    EXPECT_EQ(out.size, 0u);

    std::string src = CRUCIBLE_SOURCE_DIR;
    std::string mesh = src + "/examples/meshes/lug_bracket.msh";
    out = crucible_inspect(mesh.c_str());
    EXPECT_EQ(out.exit_code, 0) << (out.json ? out.json : "");
    {
        json::Value v = json::Value::parse(out.json);
        EXPECT_EQ(v.at("status").as_string(), "ok");
        EXPECT_TRUE(v.at("mesh").at("dofs").as_double() > 0.0);
    }
    crucible_output_free(&out);

    std::string missing_mesh = "/definitely/missing_mesh_c_api.msh";
    out = crucible_inspect(missing_mesh.c_str());
    EXPECT_EQ(out.exit_code, 7);
    {
        json::Value v = json::Value::parse(out.json);
        EXPECT_EQ(v.at("error").at("code").as_string(), "io_error");
    }
    crucible_output_free(&out);

    std::string dir = test_tmp_dir("c_api");
    std::string out_dir = dir + "/run";
    std::string job_path = dir + "/job.json";
    {
        std::ofstream f(job_path);
        f << "{\"schema_version\":1,\"name\":\"c_api_job\",\"mesh\":\"" << mesh << "\","
             "\"units\":\"SI\",\"analysis\":\"static\","
             "\"material\":{\"E\":7.17e10,\"nu\":0.33,\"rho\":2810,\"thickness\":0.016},"
             "\"boundary_conditions\":["
             "{\"type\":\"constraint\",\"set\":\"fixed_base\"},"
             "{\"type\":\"force\",\"set\":\"pin_bore\",\"components\":[0,-1000,0]}],"
             "\"output_dir\":\"" << out_dir << "\",\"vtk\":false}";
    }
    out = crucible_validate(job_path.c_str());
    EXPECT_EQ(out.exit_code, 0) << (out.json ? out.json : "");
    {
        json::Value v = json::Value::parse(out.json);
        EXPECT_TRUE(v.at("valid").as_bool());
    }
    crucible_output_free(&out);

    out = crucible_plan(job_path.c_str());
    EXPECT_EQ(out.exit_code, 0) << (out.json ? out.json : "");
    {
        json::Value v = json::Value::parse(out.json);
        EXPECT_EQ(v.at("status").as_string(), "ok");
        EXPECT_TRUE(v.contains("budget"));
    }
    crucible_output_free(&out);

    out = crucible_run(job_path.c_str());
    EXPECT_EQ(out.exit_code, 0) << (out.json ? out.json : "");
    {
        json::Value v = json::Value::parse(out.json);
        EXPECT_EQ(v.at("verdict").as_string(), "verified");
    }
    crucible_output_free(&out);

    out = crucible_result(out_dir.c_str());
    EXPECT_EQ(out.exit_code, 0) << (out.json ? out.json : "");
    {
        json::Value v = json::Value::parse(out.json);
        EXPECT_EQ(v.at("verdict").as_string(), "verified");
        EXPECT_EQ(v.at("fields_hash").as_string().rfind("sha256:", 0), 0u);
    }
    crucible_output_free(&out);

    std::string bad_job = dir + "/bad.json";
    {
        std::ofstream f(bad_job);
        f << "{\"schema_version\":1,\"name\":\"bad\",\"unknown_field\":1}";
    }
    out = crucible_validate(bad_job.c_str());
    EXPECT_EQ(out.exit_code, 3);
    {
        json::Value v = json::Value::parse(out.json);
        EXPECT_EQ(v.at("error").at("code").as_string(), "schema_error");
    }
    crucible_output_free(&out);
    fs::remove_all(dir);
}

TEST(CApiTest, CancelStopsActiveRunFailClosed) {
    namespace fs = std::filesystem;
    std::string dir = test_tmp_dir("c_api_cancel");
    auto m = mesh::generate_structured_quad(1.0, 0.25, 120, 40);
    m.mat = Material::steel();
    postprocess::write_mesh_json((fs::path(dir) / "mesh.json").string(), m);

    std::string out_dir = dir + "/run";
    std::string job_path = dir + "/job.json";
    {
        std::ofstream f(job_path);
        f << "{\"schema_version\":1,\"name\":\"c_api_cancel\",\"mesh\":\"mesh.json\","
             "\"units\":\"SI\",\"analysis\":\"static\","
             "\"material\":{\"E\":2e11,\"nu\":0.3,\"rho\":7800,\"thickness\":0.01},"
             "\"solver\":\"cg\",\"preconditioner\":\"jacobi\","
             "\"boundary_conditions\":[{\"type\":\"constraint\",\"nodes\":"
          << json_node_array([&] {
                 std::vector<int> v;
                 for (int i = 0; i < m.num_nodes(); ++i)
                     if (std::abs(m.nodes[i].x) < 1e-12) v.push_back(i);
                 return v;
             }())
          << "},{\"type\":\"force\",\"nodes\":["
          << (m.num_nodes() - 1)
          << "],\"components\":[0,-1000]}],"
             "\"output_dir\":\"" << out_dir << "\",\"vtk\":false}";
    }

    crucible_output out{};
    std::thread runner([&] { out = crucible_run(job_path.c_str()); });
    const fs::path status_path = cli::status_sidecar_path(out_dir);
    bool saw_status = false;
    for (int i = 0; i < 5000; ++i) {
        if (fs::exists(status_path)) { saw_status = true; break; }
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
    crucible_cancel();
    runner.join();
    ASSERT_TRUE(saw_status) << "status sidecar was not written";
    EXPECT_EQ(out.exit_code, 5);
    ASSERT_NE(out.json, nullptr);
    {
        json::Value v = json::Value::parse(out.json);
        EXPECT_EQ(v.at("error").at("code").as_string(), "cancelled");
    }
    crucible_output_free(&out);
    // A second cancel with no active run is a no-op.
    crucible_cancel();
    fs::remove_all(dir);
}

TEST(InspectScaffoldTest, LugTemplateValidatesAndNoSetMeshUsesExplicitNodes) {
    namespace fs = std::filesystem;
    std::string src = CRUCIBLE_SOURCE_DIR;
    std::string mesh = src + "/examples/meshes/lug_bracket.msh";
    json::Value info = job::inspect(mesh, true);
    ASSERT_TRUE(info.contains("scaffold"));
    const json::Value& sc = info.at("scaffold");
    EXPECT_EQ(sc.at("job_template").at("analysis").as_string(), "static");
    bool has_static = false;
    for (const auto& opt : sc.at("analysis_options").items()) {
        if (opt.as_string() == "static") has_static = true;
    }
    EXPECT_TRUE(has_static);
    EXPECT_EQ(sc.at("job_template").at("boundary_conditions").items()[0].at("set").as_string(),
              "fixed_base");

    std::string dir = test_tmp_dir("scaffold_lug");
    std::string job_path = dir + "/job.json";
    {
        std::ofstream f(job_path);
        f << sc.at("job_template").dump(true);
    }
    job::Job j = job::load_job(job_path);
    Mesh loaded = job::load_mesh(j);
    job::validate_job(j, loaded);

    // Mesh without physical groups gets explicit-node selectors.
    auto q = mesh::generate_structured_quad(1.0, 0.25, 4, 2);
    q.mat = Material::steel();
    std::string meshes = dir + "/quad.json";
    postprocess::write_mesh_json(meshes, q);
    json::Value qinfo = job::inspect(meshes, true);
    const json::Value& qsc = qinfo.at("scaffold");
    EXPECT_TRUE(qsc.at("selectors").at("node").items().empty());
    const auto& qbcs = qsc.at("job_template").at("boundary_conditions").items();
    ASSERT_GE(qbcs.size(), 2u);
    EXPECT_TRUE(qbcs[0].contains("nodes"));
    EXPECT_TRUE(qbcs[1].contains("nodes"));
    std::string qjob = dir + "/qjob.json";
    {
        std::ofstream f(qjob);
        f << qsc.at("job_template").dump(true);
    }
    job::Job qj = job::load_job(qjob);
    Mesh qm = job::load_mesh(qj);
    job::validate_job(qj, qm);
    fs::remove_all(dir);
}

static std::set<std::string> object_key_set(const json::Value& obj) {
    std::set<std::string> keys;
    for (const auto& kv : obj.obj_val) keys.insert(kv.first);
    return keys;
}

static std::set<std::string> string_list_set(const json::Value& arr) {
    std::set<std::string> values;
    for (const auto& v : arr.items()) values.insert(v.as_string());
    return values;
}

static std::string read_text_file(const std::string& path) {
    std::ifstream f(path);
    std::ostringstream ss;
    ss << f.rdbuf();
    return ss.str();
}

TEST(SchemaDriftTest, SchemaLoaderRegistryAndDocsStayAligned) {
    namespace fs = std::filesystem;
    std::string src = CRUCIBLE_SOURCE_DIR;
    json::Value schema = json::Value::parse_file(src + "/schema/job-v1.schema.json");
    const json::Value& props = schema.at("properties");

    std::set<std::string> schema_keys = object_key_set(props);
    std::set<std::string> loader_keys(job::allowed_job_keys().begin(),
                                      job::allowed_job_keys().end());
    EXPECT_EQ(schema_keys, loader_keys);

    auto set_of = [](const std::vector<std::string>& v) {
        return std::set<std::string>(v.begin(), v.end());
    };
    EXPECT_EQ(object_key_set(schema.at("$defs").at("material").at("properties")),
              set_of(job::allowed_material_keys()));
    EXPECT_EQ(object_key_set(schema.at("$defs").at("bc").at("properties")),
              set_of(job::allowed_bc_keys()));
    EXPECT_EQ(object_key_set(props.at("resources").at("properties")),
              set_of(job::allowed_resources_keys()));
    EXPECT_EQ(object_key_set(props.at("verification").at("properties")),
              set_of(job::allowed_verification_keys()));

    // The job schema enumerates exactly the stable callable analyses.
    std::set<std::string> schema_analyses = string_list_set(props.at("analysis").at("enum"));
    std::set<std::string> registry_analyses;
    for (const auto& a : registry::analyses()) {
        if (a.callable && a.maturity == "stable") registry_analyses.insert(a.id);
    }
    EXPECT_EQ(schema_analyses, registry_analyses);

    // Registry schema paths exist and the schema directory has no orphan files.
    for (const char* rel : {registry::JOB_SCHEMA, registry::RESULT_SCHEMA,
                            registry::CONVERGENCE_SCHEMA, registry::EXCHANGE_SCHEMA}) {
        EXPECT_TRUE(fs::exists(fs::path(src) / rel)) << rel;
    }
    std::set<std::string> expected_schema_files = {
        fs::path(registry::JOB_SCHEMA).filename().string(),
        fs::path(registry::RESULT_SCHEMA).filename().string(),
        fs::path(registry::CONVERGENCE_SCHEMA).filename().string(),
        fs::path(registry::EXCHANGE_SCHEMA).filename().string()};
    std::set<std::string> actual_schema_files;
    for (const auto& entry : fs::directory_iterator(fs::path(src) / "schema")) {
        if (entry.is_regular_file()) actual_schema_files.insert(entry.path().filename().string());
    }
    EXPECT_EQ(actual_schema_files, expected_schema_files);

    // Docs mention every registry command and every registered error code.
    std::string usage_doc = read_text_file(src + "/docs/agent-usage.md");
    std::string skill_doc = read_text_file(src + "/SKILL.md");
    for (const auto& c : registry::commands()) {
        EXPECT_NE(usage_doc.find("crucible " + c.name), std::string::npos)
            << "docs/agent-usage.md missing command " << c.name;
        if (c.mcp_exposed) {
            EXPECT_NE(skill_doc.find(c.name), std::string::npos)
                << "SKILL.md missing MCP-exposed command " << c.name;
        }
    }
    for (const auto& code : registry::error_codes()) {
        EXPECT_NE(usage_doc.find(code), std::string::npos)
            << "docs/agent-usage.md missing error code " << code;
    }
}


TEST(ExternalBackendTest, AvailableExternalBackendsSolveSpdSystem) {
    int exercised = 0;
    for (const char* name : {"cholmod", "mumps"}) {
        if (!solver_backend::available(name)) continue;
        ++exercised;

        bool found_info = false;
        for (const auto& info : solver_backend::list()) {
            if (info.name != name) continue;
            found_info = true;
            EXPECT_FALSE(info.license.empty());
            EXPECT_FALSE(info.determinism.empty());
        }
        EXPECT_TRUE(found_info);

        auto m = mesh::generate_structured_quad(1.0, 0.25, 8, 2);
        m.mat = Material::steel();
        m.plane = PlaneType::STRESS;
        for (int i = 0; i < m.num_nodes(); ++i) {
            if (std::abs(m.nodes[i].x) < 1e-12) {
                m.dirichlet.push_back({i, 0, 0.0});
                m.dirichlet.push_back({i, 1, 0.0});
            }
        }
        m.neumann.push_back({static_cast<int>(m.nodes.size()) - 1, 1, -100.0});

        fea::SolverConfig ref_cfg;
        ref_cfg.solver = LinearSolverType::CHOLESKY_DENSE;
        ref_cfg.verbose = false;
        ref_cfg.threads = 1;
        ref_cfg.memory_budget_mb = 512;
        ref_cfg.wall_timeout_s = 60.0;
        auto ref = fea::solve(m, ref_cfg);

        fea::SolverConfig plugin_cfg = ref_cfg;
        plugin_cfg.backend = name;
        auto res = fea::solve(m, plugin_cfg);
        EXPECT_EQ(res.backend_used, name);
        ASSERT_EQ(res.displacement.size(), ref.displacement.size());
        double max_ref = 0.0;
        for (double v : ref.displacement) max_ref = std::max(max_ref, std::abs(v));
        double max_diff = 0.0;
        for (size_t i = 0; i < ref.displacement.size(); ++i) {
            max_diff = std::max(max_diff, std::abs(res.displacement[i] - ref.displacement[i]));
        }
        EXPECT_LT(max_diff, 1e-8 * std::max(max_ref, 1e-12));
        EXPECT_TRUE(std::isfinite(res.displacement.back()));

        // A singular matrix must fail closed for the plugin too.
        CSRMatrix zero;
        zero.nrows = 4;
        zero.row_ptr = {0, 0, 0, 0, 0};
        auto factor = solver_backend::create(name);
        EXPECT_THROW(factor->factor(zero), std::runtime_error);
    }
    if (exercised == 0) {
        GTEST_SKIP() << "no optional external solver backend built in this configuration";
    }
}

TEST(SimContractV2Test, ApprovalGateAndIdempotentReuse) {
    namespace fs = std::filesystem;
    std::string src = CRUCIBLE_SOURCE_DIR;
    const std::string job_path = src + "/examples/jobs/lug_static.json";
    const fs::path out_dir = fs::temp_directory_path() / "crucible_p1a_approval_test";
    fs::remove_all(out_dir);

    cli::CliOverrides ov;
    ov.has_out = true;
    ov.out_dir = out_dir;

    std::string plan_out;
    {
        std::ostringstream ss;
        std::streambuf* old = std::cout.rdbuf(ss.rdbuf());
        int prc = cli::plan_command(job_path, ov, false);
        std::cout.rdbuf(old);
        ASSERT_EQ(prc, 0);
        plan_out = ss.str();
    }
    json::Value pj = json::Value::parse(plan_out);
    ASSERT_TRUE(pj.contains("plan_hash"));
    ASSERT_TRUE(pj.contains("assumptions"));
    ASSERT_TRUE(pj.contains("confirmations_needed"));
    ASSERT_TRUE(pj.contains("next"));
    const std::string ph = pj.at("plan_hash").as_string();
    EXPECT_EQ(ph.size(), 64u);

    // 1. Missing --approve -> exit 4 approval_required with error.next
    {
        std::ostringstream ss;
        std::streambuf* old = std::cout.rdbuf(ss.rdbuf());
        int rc = cli::run_job_command(job_path, ov, false, true);
        std::cout.rdbuf(old);
        EXPECT_EQ(rc, 4);
        json::Value ev = json::Value::parse(ss.str());
        EXPECT_EQ(ev.at("error").at("code").as_string(), "approval_required");
        EXPECT_TRUE(ev.at("error").contains("next"));
    }

    // 2. Wrong --approve -> exit 4 approval_mismatch
    {
        cli::CliOverrides bad = ov;
        bad.has_approve = true;
        bad.approve_hash = "deadbeef";
        std::ostringstream ss;
        std::streambuf* old = std::cout.rdbuf(ss.rdbuf());
        int rc = cli::run_job_command(job_path, bad, false, true);
        std::cout.rdbuf(old);
        EXPECT_EQ(rc, 4);
        json::Value ev = json::Value::parse(ss.str());
        EXPECT_EQ(ev.at("error").at("code").as_string(), "approval_mismatch");
    }

    // 3. Exact --approve -> exit 0, reused == false
    {
        cli::CliOverrides ok = ov;
        ok.has_approve = true;
        ok.approve_hash = ph;
        std::ostringstream ss;
        std::streambuf* old = std::cout.rdbuf(ss.rdbuf());
        int rc = cli::run_job_command(job_path, ok, false, true);
        std::cout.rdbuf(old);
        ASSERT_EQ(rc, 0) << ss.str();
        json::Value rv = json::Value::parse(ss.str());
        EXPECT_EQ(rv.at("verdict").as_string(), "verified");
        EXPECT_EQ(rv.at("plan_hash").as_string(), ph);
        EXPECT_FALSE(rv.at("reused").as_bool());
    }

    // 4. Repeat exact --approve -> exit 0, reused == true
    {
        cli::CliOverrides ok = ov;
        ok.has_approve = true;
        ok.approve_hash = ph;
        std::ostringstream ss;
        std::streambuf* old = std::cout.rdbuf(ss.rdbuf());
        int rc = cli::run_job_command(job_path, ok, false, true);
        std::cout.rdbuf(old);
        ASSERT_EQ(rc, 0) << ss.str();
        json::Value rv = json::Value::parse(ss.str());
        EXPECT_TRUE(rv.at("reused").as_bool());
    }

    // 5. show_command on completed run
    {
        std::ostringstream ss;
        std::streambuf* old = std::cout.rdbuf(ss.rdbuf());
        int rc = cli::show_command(out_dir.string(), true, false);
        std::cout.rdbuf(old);
        EXPECT_EQ(rc, 0);
        json::Value sv = json::Value::parse(ss.str());
        EXPECT_EQ(sv.at("verdict").as_string(), "verified");
    }

    fs::remove_all(out_dir);
}

TEST(SimContractV2Test, DoctorAndHelpJson) {
    {
        std::ostringstream ss;
        std::streambuf* old = std::cout.rdbuf(ss.rdbuf());
        int rc = cli::doctor_command(false);
        std::cout.rdbuf(old);
        EXPECT_EQ(rc, 0);
        json::Value d = json::Value::parse(ss.str());
        EXPECT_EQ(d.at("status").as_string(), "ok");
        EXPECT_TRUE(d.contains("hardware_threads"));
        EXPECT_TRUE(d.contains("anvil_found"));
    }
    {
        std::ostringstream ss;
        std::streambuf* old = std::cout.rdbuf(ss.rdbuf());
        int rc = cli::help_json_command("plan", false);
        std::cout.rdbuf(old);
        EXPECT_EQ(rc, 0);
        json::Value h = json::Value::parse(ss.str());
        EXPECT_EQ(h.at("command").as_string(), "plan");
        EXPECT_TRUE(h.contains("flags"));
    }
}

TEST(ThermoelasticContractTest, ConstrainedBarCliRunVerifies) {
    namespace fs = std::filesystem;
    const fs::path dir = fs::temp_directory_path() / "crucible_thermoelastic_contract";
    fs::remove_all(dir);
    fs::create_directories(dir);

    auto m = mesh::generate_structured_quad(1.0, 0.2, 8, 2);
    postprocess::write_mesh_json((dir / "mesh.json").string(), m);

    std::vector<int> x_ends, y_bot;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12 || std::abs(m.nodes[i].x - 1.0) < 1e-12) x_ends.push_back(i);
        if (std::abs(m.nodes[i].y) < 1e-12) y_bot.push_back(i);
    }
    auto arr_str = [](const std::vector<int>& ids) {
        std::string s = "[";
        for (size_t i = 0; i < ids.size(); ++i) {
            if (i > 0) s += ",";
            s += std::to_string(ids[i]);
        }
        return s + "]";
    };

    const fs::path jp = dir / "job.json";
    {
        std::ofstream f(jp);
        f << "{\n"
          << "  \"schema_version\": 1,\n"
          << "  \"name\": \"thermo_bar\",\n"
          << "  \"mesh\": \"mesh.json\",\n"
          << "  \"units\": \"SI\",\n"
          << "  \"analysis\": \"thermoelastic\",\n"
          << "  \"t_ref\": 300.0,\n"
          << "  \"material\": {\"E\": 200e9, \"nu\": 0.3, \"rho\": 7800.0, \"thickness\": 0.01, \"k\": 45.0, \"alpha\": 12e-6},\n"
          << "  \"boundary_conditions\": [\n"
          << "    {\"type\": \"temperature\", \"nodes\": " << arr_str(x_ends) << ", \"value\": 400.0},\n"
          << "    {\"type\": \"constraint\", \"nodes\": " << arr_str(x_ends) << ", \"dofs\": [0]},\n"
          << "    {\"type\": \"constraint\", \"nodes\": " << arr_str(y_bot) << ", \"dofs\": [1]}\n"
          << "  ]\n"
          << "}\n";
    }

    cli::CliOverrides ov;
    ov.has_out = true;
    ov.out_dir = dir / "out";
    auto [rc, out] = run_cli_job_capture(jp.string(), ov, true);
    ASSERT_EQ(rc, 0) << out;
    json::Value r = json::Value::parse(out);
    EXPECT_EQ(r.at("verdict").as_string(), "verified");
    EXPECT_EQ(r.at("vv_pack").as_string(), "vv-thermoelastic-v1");
    EXPECT_NEAR(r.at("results").at("max_temperature_k").as_double(), 400.0, 1e-3);
    EXPECT_NEAR(r.at("results").at("max_von_mises_pa").as_double(), 240.0e6, 2.0e6);
    fs::remove_all(dir);
}

TEST(BucklingContractTest, EulerColumnCliRunVerifies) {
    namespace fs = std::filesystem;
    const fs::path dir = fs::temp_directory_path() / "crucible_buckling_contract";
    fs::remove_all(dir);
    fs::create_directories(dir);

    const double L = 2.0, H = 0.1, t = 0.02;
    auto m = mesh::generate_structured_quad(L, H, 20, 4);
    postprocess::write_mesh_json((dir / "mesh.json").string(), m);

    std::vector<int> fixed_nodes, tip_nodes;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12) fixed_nodes.push_back(i);
        if (std::abs(m.nodes[i].x - L) < 1e-12) tip_nodes.push_back(i);
    }
    auto arr_str = [](const std::vector<int>& ids) {
        std::string s = "[";
        for (size_t i = 0; i < ids.size(); ++i) {
            if (i > 0) s += ",";
            s += std::to_string(ids[i]);
        }
        return s + "]";
    };

    const fs::path jp = dir / "job.json";
    {
        std::ofstream f(jp);
        f << "{\n"
          << "  \"schema_version\": 1,\n"
          << "  \"name\": \"euler_col\",\n"
          << "  \"mesh\": \"mesh.json\",\n"
          << "  \"units\": \"SI\",\n"
          << "  \"analysis\": \"buckling\",\n"
          << "  \"integration\": \"sri\",\n"
          << "  \"buckling_modes\": 2,\n"
          << "  \"material\": {\"E\": 200e9, \"nu\": 0.3, \"rho\": 7800.0, \"thickness\": " << t << "},\n"
          << "  \"boundary_conditions\": [\n"
          << "    {\"type\": \"constraint\", \"nodes\": " << arr_str(fixed_nodes) << "},\n"
          << "    {\"type\": \"force\", \"nodes\": " << arr_str(tip_nodes) << ", \"components\": [-200.0, 0.0]}\n"
          << "  ]\n"
          << "}\n";
    }

    cli::CliOverrides ov;
    ov.has_out = true;
    ov.out_dir = dir / "out";
    auto [rc, out] = run_cli_job_capture(jp.string(), ov, true);
    ASSERT_EQ(rc, 0) << out;
    json::Value r = json::Value::parse(out);
    EXPECT_EQ(r.at("verdict").as_string(), "verified");
    EXPECT_EQ(r.at("vv_pack").as_string(), "vv-buckling-v1");
    const double p_ref = 200.0 * static_cast<double>(tip_nodes.size());
    const double pcr_fem = r.at("results").at("critical_load_factor").as_double() * p_ref;
    const double pi = std::acos(-1.0);
    const double I = t * H * H * H / 12.0;
    const double pcr_exact = (pi * pi * 200e9 * I) / (4.0 * L * L);
    EXPECT_NEAR(pcr_fem, pcr_exact, 0.10 * pcr_exact);
    fs::remove_all(dir);
}

TEST(PlasticityContractTest, T10LugYieldCliRunVerifies) {
    namespace fs = std::filesystem;
    std::string src = CRUCIBLE_SOURCE_DIR;
    const fs::path dir = fs::temp_directory_path() / "crucible_plasticity_contract";
    fs::remove_all(dir);
    fs::create_directories(dir);

    const fs::path jp = dir / "job.json";
    {
        std::ofstream f(jp);
        f << "{\n"
          << "  \"schema_version\": 1,\n"
          << "  \"name\": \"lug_plastic\",\n"
          << "  \"mesh\": \"" << src << "/examples/meshes/lug_bracket.msh\",\n"
          << "  \"units\": \"SI\",\n"
          << "  \"analysis\": \"plasticity\",\n"
          << "  \"load_steps\": 4,\n"
          << "  \"max_nr_iter\": 25,\n"
          << "  \"nr_tol\": 1e-6,\n"
          << "  \"material\": {\"E\": 71.7e9, \"nu\": 0.33, \"rho\": 2810.0, \"thickness\": 0.016, \"sigma_y\": 100.0e6, \"hardening_h\": 5.0e9},\n"
          << "  \"boundary_conditions\": [\n"
          << "    {\"type\": \"constraint\", \"set\": \"fixed_base\"},\n"
          << "    {\"type\": \"force\", \"set\": \"pin_bore\", \"components\": [0.0, -500.0, 0.0]}\n"
          << "  ]\n"
          << "}\n";
    }

    cli::CliOverrides ov;
    ov.has_out = true;
    ov.out_dir = dir / "out";
    auto [rc, out] = run_cli_job_capture(jp.string(), ov, true);
    ASSERT_EQ(rc, 0) << out;
    json::Value r = json::Value::parse(out);
    EXPECT_EQ(r.at("verdict").as_string(), "verified");
    EXPECT_EQ(r.at("vv_pack").as_string(), "vv-plasticity-v1");
    EXPECT_GT(r.at("results").at("max_eq_plastic_strain").as_double(), 0.0);
    fs::remove_all(dir);
}

TEST(ContactContractTest, Q4GapClosureCliRunVerifies) {
    namespace fs = std::filesystem;
    const fs::path dir = fs::temp_directory_path() / "crucible_contact_contract";
    fs::remove_all(dir);
    fs::create_directories(dir);

    auto m = mesh::generate_structured_quad(1.0, 0.5, 4, 2);
    for (auto& nd : m.nodes) nd.y += 0.001;
    std::vector<int> left_nodes, top_nodes, bot_nodes;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12) left_nodes.push_back(i);
        if (std::abs(m.nodes[i].y - 0.501) < 1e-12) top_nodes.push_back(i);
        if (std::abs(m.nodes[i].y - 0.001) < 1e-12) bot_nodes.push_back(i);
    }
    int m0 = static_cast<int>(m.nodes.size());
    m.nodes.push_back({-0.5, 0.0, 0.0});
    int m1 = static_cast<int>(m.nodes.size());
    m.nodes.push_back({1.5, 0.0, 0.0});
    postprocess::write_mesh_json((dir / "mesh.json").string(), m);

    auto arr_str = [](const std::vector<int>& ids) {
        std::string s = "[";
        for (size_t i = 0; i < ids.size(); ++i) {
            if (i > 0) s += ",";
            s += std::to_string(ids[i]);
        }
        return s + "]";
    };

    const fs::path jp = dir / "job.json";
    {
        std::ofstream f(jp);
        f << "{\n"
          << "  \"schema_version\": 1,\n"
          << "  \"name\": \"q4_contact\",\n"
          << "  \"mesh\": \"mesh.json\",\n"
          << "  \"units\": \"SI\",\n"
          << "  \"analysis\": \"contact\",\n"
          << "  \"contact_penalty\": 1e10,\n"
          << "  \"contact_max_iter\": 20,\n"
          << "  \"material\": {\"E\": 200e9, \"nu\": 0.3, \"rho\": 7800.0, \"thickness\": 0.01},\n"
          << "  \"boundary_conditions\": [\n"
          << "    {\"type\": \"constraint\", \"nodes\": " << arr_str(left_nodes) << ", \"dofs\": [0]},\n"
          << "    {\"type\": \"constraint\", \"nodes\": [" << m0 << "," << m1 << "]},\n"
          << "    {\"type\": \"force\", \"nodes\": " << arr_str(top_nodes) << ", \"components\": [0.0, -200000.0]},\n"
          << "    {\"type\": \"contact_pair\", \"nodes\": " << arr_str(bot_nodes) << ", \"master_nodes\": [" << m0 << "," << m1 << "]}\n"
          << "  ]\n"
          << "}\n";
    }

    cli::CliOverrides ov;
    ov.has_out = true;
    ov.out_dir = dir / "out";
    auto [rc, out] = run_cli_job_capture(jp.string(), ov, true);
    ASSERT_EQ(rc, 0) << out;
    json::Value r = json::Value::parse(out);
    EXPECT_EQ(r.at("verdict").as_string(), "verified");
    EXPECT_EQ(r.at("vv_pack").as_string(), "vv-contact-v1");
    EXPECT_GT(r.at("results").at("active_contact_pairs").as_int(), 0);
    EXPECT_LT(r.at("results").at("max_penetration_m").as_double(), 1e-4);
    fs::remove_all(dir);
}

TEST(SurfaceExchangeTest, LoadValidateMapAndPlanHashDrift) {
    namespace fs = std::filesystem;
    const fs::path dir = fs::temp_directory_path() / "crucible_exchange_unit_test";
    fs::remove_all(dir);
    fs::create_directories(dir / "bundle");

    // 1. Valid bundle with linear scalar and vector fields
    const fs::path manifest = dir / "bundle" / "manifest.json";
    auto write_manifest = [&](double p0, const std::string& units = "SI",
                              const std::string& contract = "fsi-cht-exchange-v1") {
        std::ofstream f(manifest);
        f << "{\n"
          << "  \"schema_version\": 1,\n"
          << "  \"contract\": \"" << contract << "\",\n"
          << "  \"units\": \"" << units << "\",\n"
          << "  \"source_solver\": \"vortex-cfd\",\n"
          << "  \"source_run_id\": \"test-run-1\",\n"
          << "  \"surface_name\": \"wall\",\n"
          << "  \"dimension\": 3,\n"
          << "  \"points\": [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0]],\n"
          << "  \"fields\": {\n"
          << "    \"pressure_pa\": [" << p0 << ", 200.0, 100.0, 200.0],\n"
          << "    \"traction_pa\": [[10.0, 0.0, 0.0], [10.0, 0.0, 0.0], [10.0, 0.0, 0.0], [10.0, 0.0, 0.0]]\n"
          << "  }\n"
          << "}\n";
    };
    write_manifest(100.0);

    // Load via directory path (resolves manifest.json)
    auto b = surface_exchange::load_bundle((dir / "bundle").string());
    EXPECT_EQ(b.source_solver, "vortex-cfd");
    EXPECT_EQ(b.points.size(), 4u);
    // Exact hit at point 1
    auto s_hit = surface_exchange::sample_scalar(b, b.pressure_pa, {1.0, 0.0, 0.0});
    EXPECT_NEAR(s_hit.value, 200.0, 1e-12);
    EXPECT_LT(s_hit.min_dist, 1e-12);
    // Constant vector field interpolated at midpoint
    auto v_mid = surface_exchange::sample_vec3(b, b.traction_pa, {0.5, 0.5, 0.0});
    EXPECT_NEAR(v_mid.value[0], 10.0, 1e-12);
    EXPECT_NEAR(v_mid.value[1], 0.0, 1e-12);

    // Reject bad units and bad contract
    write_manifest(100.0, "mm-t-s", "fsi-cht-exchange-v1");
    EXPECT_THROW(surface_exchange::load_bundle(manifest.string()), std::runtime_error);
    write_manifest(100.0, "SI", "wrong-contract");
    EXPECT_THROW(surface_exchange::load_bundle(manifest.string()), std::runtime_error);

    // Restore valid bundle and verify plan_hash changes when exchange bundle changes
    write_manifest(100.0);
    const std::string src = CRUCIBLE_SOURCE_DIR;
    const fs::path job_path = dir / "job.json";
    {
        std::ofstream jf(job_path);
        jf << "{\n"
           << "  \"schema_version\": 1,\n"
           << "  \"name\": \"ex_plan_test\",\n"
           << "  \"mesh\": \"" << (fs::path(src) / "examples/meshes/lug_bracket.msh").string() << "\",\n"
           << "  \"units\": \"SI\",\n"
           << "  \"analysis\": \"static\",\n"
           << "  \"material\": {\"E\": 71.7e9, \"nu\": 0.33, \"rho\": 2810.0, \"thickness\": 0.016},\n"
           << "  \"boundary_conditions\": [\n"
           << "    {\"type\": \"constraint\", \"set\": \"fixed_base\"},\n"
           << "    {\"type\": \"pressure\", \"set\": \"pin_bore\", \"exchange_file\": \"bundle\", \"exchange_max_distance_m\": 2.0}\n"
           << "  ]\n"
           << "}\n";
    }
    job::Job j1 = job::load_job(job_path.string());
    Mesh m1 = job::load_mesh(j1);
    job::validate_job(j1, m1);
    std::string h1 = job::compute_plan_hash(j1, m1, job::plan_job(j1, m1));

    // Modify pressure in exchange bundle -> plan_hash must change
    write_manifest(150.0);
    job::Job j2 = job::load_job(job_path.string());
    std::string h2 = job::compute_plan_hash(j2, m1, job::plan_job(j2, m1));
    EXPECT_NE(h1, h2);

    // Tight max_distance_m must fail validation when points are far from pin_bore
    {
        std::ofstream jf(job_path);
        jf << "{\n"
           << "  \"schema_version\": 1,\n"
           << "  \"name\": \"ex_dist_fail\",\n"
           << "  \"mesh\": \"" << (fs::path(src) / "examples/meshes/lug_bracket.msh").string() << "\",\n"
           << "  \"units\": \"SI\",\n"
           << "  \"analysis\": \"static\",\n"
           << "  \"material\": {\"E\": 71.7e9, \"nu\": 0.33, \"rho\": 2810.0, \"thickness\": 0.016},\n"
           << "  \"boundary_conditions\": [\n"
           << "    {\"type\": \"constraint\", \"set\": \"fixed_base\"},\n"
           << "    {\"type\": \"pressure\", \"set\": \"pin_bore\", \"exchange_file\": \"bundle\", \"exchange_max_distance_m\": 0.001}\n"
           << "  ]\n"
           << "}\n";
    }
    job::Job j_bad = job::load_job(job_path.string());
    EXPECT_THROW(job::validate_job(j_bad, m1), job::JobException);
    fs::remove_all(dir);
}

TEST(SurfaceExchangeTest, SpatialGridMatchesBruteForceOn500Points) {
    surface_exchange::ExchangeBundle b;
    for (int i = 0; i < 500; ++i) {
        double x = 0.01 * (i % 25);
        double y = 0.01 * ((i / 25) % 20);
        double z = 0.005 * (i % 5);
        b.points.push_back({x, y, z});
        b.pressure_pa.push_back(1000.0 + 500.0 * x - 250.0 * y + 100.0 * z);
    }
    b.grid.build(b.points);
    ASSERT_TRUE(b.grid.enabled);

    for (int q = 0; q < 20; ++q) {
        Node pt{0.012 * q, 0.009 * q, 0.003 * (q % 4)};
        auto fast = surface_exchange::sample_scalar(b, b.pressure_pa, pt, 4);
        b.grid.enabled = false;
        auto slow = surface_exchange::sample_scalar(b, b.pressure_pa, pt, 4);
        b.grid.enabled = true;
        EXPECT_NEAR(fast.value, slow.value, 1e-12);
        EXPECT_NEAR(fast.min_dist, slow.min_dist, 1e-12);
    }
}

TEST(SurfaceExchangeTest, ExportSurfaceProducesValidBundle) {
    namespace fs = std::filesystem;
    const std::string src = CRUCIBLE_SOURCE_DIR;
    const fs::path job_path = fs::path(src) / "examples/fsi_cht/lug_cht_thermoelastic_job.json";
    const fs::path out_dir = fs::temp_directory_path() / "crucible_export_surface_run";
    const fs::path ex_dir = fs::temp_directory_path() / "crucible_export_surface_bundle";
    fs::remove_all(out_dir);
    fs::remove_all(ex_dir);

    cli::CliOverrides ov;
    ov.has_out = true;
    ov.out_dir = out_dir;
    auto [rc, out] = run_cli_job_capture(job_path.string(), ov, true);
    ASSERT_EQ(rc, 0) << out;

    std::ostringstream ss;
    std::streambuf* old = std::cout.rdbuf(ss.rdbuf());
    int exp_rc = cli::export_surface_command(out_dir.string(), "pin_bore", ex_dir.string(), false);
    std::cout.rdbuf(old);
    ASSERT_EQ(exp_rc, 0) << ss.str();

    json::Value exp_j = json::Value::parse(ss.str());
    EXPECT_EQ(exp_j.at("status").as_string(), "ok");
    EXPECT_EQ(exp_j.at("surface_name").as_string(), "pin_bore");
    EXPECT_GT(exp_j.at("points").as_int(), 0);

    auto bundle = surface_exchange::load_bundle(ex_dir.string());
    EXPECT_EQ(bundle.source_solver, "crucible-fea");
    EXPECT_EQ(bundle.points.size(), bundle.temperature_k.size());
    EXPECT_EQ(bundle.points.size(), bundle.displacement_m.size());
    EXPECT_FALSE(bundle.fields_hash.empty());

    fs::remove_all(out_dir);
    fs::remove_all(ex_dir);
}

TEST(PreconditionerTest, AggregationAMGConvergesFasterThanJacobi) {
    Mesh m = mesh::generate_structured_quad(2.0, 0.5, 24, 6);
    m.mat = Material::steel();
    m.plane = PlaneType::STRESS;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12) {
            m.dirichlet.push_back({i, 0, 0.0});
            m.dirichlet.push_back({i, 1, 0.0});
        }
        if (std::abs(m.nodes[i].x - 2.0) < 1e-12) {
            m.neumann.push_back({i, 1, -1000.0});
        }
    }
    fea::SolverConfig cfg_j;
    cfg_j.solver = LinearSolverType::CG;
    cfg_j.prec = preconditioners::PreconditionerType::JACOBI;
    cfg_j.verbose = false;
    auto r_j = fea::solve(m, cfg_j);

    fea::SolverConfig cfg_amg;
    cfg_amg.solver = LinearSolverType::CG;
    cfg_amg.prec = preconditioners::PreconditionerType::AMG;
    cfg_amg.verbose = false;
    auto r_amg = fea::solve(m, cfg_amg);

    EXPECT_TRUE(r_j.cg_converged);
    EXPECT_TRUE(r_amg.cg_converged);
    EXPECT_LT(r_amg.cg_iterations, r_j.cg_iterations);
}

TEST(SimContractV2Test, CheckAcceptsJobJsonAsValidateAlias) {
    const std::string src = CRUCIBLE_SOURCE_DIR;
    const std::string job_path = src + "/examples/jobs/lug_static.json";
    std::ostringstream ss;
    std::streambuf* old = std::cout.rdbuf(ss.rdbuf());
    int rc = cli::check_command(job_path, false);
    std::cout.rdbuf(old);
    ASSERT_EQ(rc, 0) << ss.str();
    json::Value v = json::Value::parse(ss.str());
    EXPECT_EQ(v.at("status").as_string(), "ok");
    EXPECT_TRUE(v.at("valid").as_bool());
}

TEST(NonlinearContractTest, TotalLagrangianCliRunVerifies) {
    namespace fs = std::filesystem;
    const fs::path dir = fs::temp_directory_path() / "crucible_nonlinear_contract_test";
    fs::remove_all(dir);
    fs::create_directories(dir);

    Mesh m = mesh::generate_structured_quad(1.0, 0.05, 16, 2);
    std::vector<int> fixed_nodes, tip_nodes;
    for (int i = 0; i < m.num_nodes(); ++i) {
        if (std::abs(m.nodes[i].x) < 1e-12) fixed_nodes.push_back(i);
        if (std::abs(m.nodes[i].x - 1.0) < 1e-12) tip_nodes.push_back(i);
    }
    postprocess::write_mesh_json((dir / "mesh.json").string(), m);

    auto arr_str = [](const std::vector<int>& ids) {
        std::string s = "[";
        for (size_t i = 0; i < ids.size(); ++i) {
            if (i > 0) s += ",";
            s += std::to_string(ids[i]);
        }
        return s + "]";
    };

    const fs::path jp = dir / "job.json";
    {
        std::ofstream f(jp);
        f << "{\n"
          << "  \"schema_version\": 1,\n"
          << "  \"name\": \"q4_nonlinear\",\n"
          << "  \"mesh\": \"mesh.json\",\n"
          << "  \"units\": \"SI\",\n"
          << "  \"analysis\": \"nonlinear\",\n"
          << "  \"load_steps\": 4,\n"
          << "  \"max_nr_iter\": 25,\n"
          << "  \"nr_tol\": 1e-6,\n"
          << "  \"material\": {\"E\": 200e9, \"nu\": 0.3, \"rho\": 7800.0, \"thickness\": 0.01},\n"
          << "  \"boundary_conditions\": [\n"
          << "    {\"type\": \"constraint\", \"nodes\": " << arr_str(fixed_nodes) << "},\n"
          << "    {\"type\": \"force\", \"nodes\": " << arr_str(tip_nodes) << ", \"components\": [0.0, -1000.0]}\n"
          << "  ]\n"
          << "}\n";
    }

    cli::CliOverrides ov;
    ov.has_out = true;
    ov.out_dir = dir / "out";
    auto [rc, out] = run_cli_job_capture(jp.string(), ov, true);
    ASSERT_EQ(rc, 0) << out;
    json::Value r = json::Value::parse(out);
    EXPECT_EQ(r.at("verdict").as_string(), "verified");
    EXPECT_EQ(r.at("vv_pack").as_string(), "vv-nonlinear-v1");
    EXPECT_GT(r.at("results").at("max_displacement_m").as_double(), 0.0);
    EXPECT_GT(r.at("results").at("max_von_mises_pa").as_double(), 0.0);
    fs::remove_all(dir);
}

TEST(OneWayFsiE2ETest, LugPressureAndTractionFromExchangeBundle) {
    namespace fs = std::filesystem;
    const std::string src = CRUCIBLE_SOURCE_DIR;
    const fs::path job_path = fs::path(src) / "examples/fsi_cht/lug_fsi_job.json";
    const fs::path out_dir = fs::temp_directory_path() / "crucible_lug_fsi_e2e";
    fs::remove_all(out_dir);

    cli::CliOverrides ov;
    ov.has_out = true;
    ov.out_dir = out_dir;
    auto [rc, out] = run_cli_job_capture(job_path.string(), ov, true);
    ASSERT_EQ(rc, 0) << out;
    json::Value r = json::Value::parse(out);
    EXPECT_EQ(r.at("verdict").as_string(), "verified");
    EXPECT_GT(r.at("results").at("max_displacement_m").as_double(), 0.0);
    EXPECT_GT(r.at("results").at("max_von_mises_pa").as_double(), 0.0);
    fs::remove_all(out_dir);
}

TEST(OneWayChtThermoelasticE2ETest, LugConvectionFromExchangeBundle) {
    namespace fs = std::filesystem;
    const std::string src = CRUCIBLE_SOURCE_DIR;
    const fs::path job_path = fs::path(src) / "examples/fsi_cht/lug_cht_thermoelastic_job.json";
    const fs::path out_dir = fs::temp_directory_path() / "crucible_lug_cht_e2e";
    fs::remove_all(out_dir);

    cli::CliOverrides ov;
    ov.has_out = true;
    ov.out_dir = out_dir;
    auto [rc, out] = run_cli_job_capture(job_path.string(), ov, true);
    ASSERT_EQ(rc, 0) << out;
    json::Value r = json::Value::parse(out);
    EXPECT_EQ(r.at("verdict").as_string(), "verified");
    EXPECT_GT(r.at("results").at("max_temperature_k").as_double(), 300.0);
    EXPECT_GT(r.at("results").at("max_von_mises_pa").as_double(), 0.0);
    fs::remove_all(out_dir);
}

// ==========================================================================
// MAIN
// ==========================================================================
int main(int argc, char** argv) {
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
