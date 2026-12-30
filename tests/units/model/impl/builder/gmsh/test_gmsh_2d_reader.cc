#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "data_type.h"
#include "gllpoints.h"
#include "gmsh_2d_reader.h"
#include "quad_observation.h"

namespace {
const std::string mesh = R"($MeshFormat
2.2 0 8
$EndMeshFormat
$Nodes
7
10 0 0 0
20 1 0 0
30 2 0 0
40 0 0 1
50 1 0 1
60 2 0 1
99 8 0 8
$EndNodes
$Elements
8
1 1 2 2 1 10 20
2 1 2 2 1 20 30
3 1 2 2 1 30 60
4 1 2 1 1 60 50
5 1 2 1 1 50 40
6 1 2 2 1 40 10
7 3 2 10 1 10 20 50 40
8 3 2 20 2 20 50 60 30
$EndElements
)";
class Gmsh2DReader : public ::testing::Test {
 protected:
  std::filesystem::path path;
  void SetUp() override {
    path = std::filesystem::temp_directory_path() /
           ("funtides_gmsh_" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()) + ".msh");
  }
  void TearDown() override { std::filesystem::remove(path); }
  void write(std::string text = mesh) { std::ofstream(path) << text; }
  auto read(int order = 2) {
    return model::readGmsh2D(path, order, {{10, {1500, 1}}, {20, {3000, 2}}},
                             {{1, model::BoundaryFlag::Surface}, {2, model::BoundaryFlag::Damping}});
  }
};

TEST_F(Gmsh2DReader, SparseTagsClockwiseQuadAndSharedGLLNodes) {
  write();
  for (int order : {1, 2, 4, 9}) {
    auto d = read(order);
    EXPECT_EQ(d.n_element_, 2);
    EXPECT_EQ(d.n_node_, (2 * order + 1) * (order + 1));
    EXPECT_EQ(d.dim_, 2);
    EXPECT_FLOAT_EQ(d.lx_, 2);
    EXPECT_FLOAT_EQ(d.lz_, 1);
    EXPECT_FLOAT_EQ(d.model_vp_element_.view_host()(0), 1500);
    EXPECT_FLOAT_EQ(d.model_vp_element_.view_host()(1), 3000);
    std::set<int> a, b;
    for (int q = 0; q < (order + 1) * (order + 1); ++q) {
      a.insert(d.global_node_index_.view_host()(0, q));
      b.insert(d.global_node_index_.view_host()(1, q));
    }
    int shared = 0;
    for (int n : a) shared += b.count(n);
    EXPECT_EQ(shared, order + 1);
    for (int j = 0; j <= order; ++j) {
      int n = d.global_node_index_.view_host()(0, order + j * (order + 1));
      EXPECT_NEAR(d.nodes_coords_x_.view_host()(n), 1, 1e-6);
      EXPECT_NEAR(d.nodes_coords_z_.view_host()(n), (GLLPoints::get(order, j) + 1) / 2, 1e-6);
    }
    for (int n = 0; n < d.n_node_; ++n)
      if (d.nodes_coords_z_.view_host()(n) == 1)
        EXPECT_EQ(d.boundaries_t_.view_host()(n), static_cast<int>(model::BoundaryFlag::Surface));
    // Construct the actual mesh too: detects inconsistent dimensions/connectivity.
    model::ModelUnstruct<float, int> actual(d);
    EXPECT_EQ(actual.getNumberOfNodes(), d.n_node_);
  }
}

// Elements in any order, each with one of the 8 numberings of its corners: every orientation of the shared edges.
// Two nodes have the same number if and only if they are at the same place.
TEST_F(Gmsh2DReader, AnyOrderAndOrientationOfTheElements) {
  constexpr int c = 8;
  constexpr int corner[4][2] = {{0, 0}, {1, 0}, {1, 1}, {0, 1}};
  std::mt19937 random(1);
  std::vector<int> tags((c + 1) * (c + 1));
  for (std::size_t i = 0; i < tags.size(); ++i) tags[i] = 7 * (i + 1);
  std::shuffle(tags.begin(), tags.end(), random);
  auto tag = [&](int x, int z) { return std::to_string(tags[x + (c + 1) * z]); };
  std::vector<std::string> rows;
  for (int z = 0; z < c; ++z)
    for (int x = 0; x < c; ++x) {
      int const first = random() % 4, step = random() % 2 ? 1 : 3;
      std::string row = (x + z) % 2 ? " 3 2 20 1" : " 3 2 10 1";
      for (int v = 0; v < 4; ++v) {
        auto const& q = corner[(first + v * step) % 4];
        row += " " + tag(x + q[0], z + q[1]);
      }
      rows.push_back(row);
    }
  for (int i = 0; i < c; ++i) {
    rows.push_back(" 1 2 1 1 " + tag(i, c) + " " + tag(i + 1, c));
    rows.push_back(" 1 2 2 1 " + tag(i + 1, 0) + " " + tag(i, 0));
    rows.push_back(" 1 2 2 1 " + tag(0, i) + " " + tag(0, i + 1));
    rows.push_back(" 1 2 2 1 " + tag(c, i + 1) + " " + tag(c, i));
  }
  std::shuffle(rows.begin(), rows.end(), random);
  std::ostringstream text;
  text << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n" << tags.size() << "\n";
  for (int z = 0; z <= c; ++z)
    for (int x = 0; x <= c; ++x) text << tag(x, z) << " " << x << " 0 " << z << "\n";
  text << "$EndNodes\n$Elements\n" << rows.size() << "\n";
  for (std::size_t i = 0; i < rows.size(); ++i) text << i + 1 << rows[i] << "\n";
  text << "$EndElements\n";
  write(text.str());
  for (int p : {1, 2, 3, 4, 7}) {
    auto d = read(p);
    int const n = p + 1, side = c * p + 1;
    ASSERT_EQ(d.n_element_, c * c);
    ASSERT_EQ(d.n_node_, side * side);
    std::set<std::array<long, 2>> places;
    for (int id = 0; id < d.n_node_; ++id) {
      float const x = d.nodes_coords_x_.view_host()(id), z = d.nodes_coords_z_.view_host()(id);
      EXPECT_TRUE(places.insert({std::lround(1e4 * x), std::lround(1e4 * z)}).second);
      EXPECT_EQ(d.boundaries_t_.view_host()(id), int(z == c                       ? model::BoundaryFlag::Surface
                                                     : x == 0 || x == c || z == 0 ? model::BoundaryFlag::Damping
                                                                                  : model::BoundaryFlag::InteriorNode));
    }
    // Distinct nodes in an element, in a unit square: its nodes are those of its neighbours
    for (int e = 0; e < d.n_element_; ++e) {
      std::set<int> nodes;
      float low[2] = {c, c}, high[2] = {0, 0};
      for (int q = 0; q < n * n; ++q) {
        int const id = d.global_node_index_.view_host()(e, q);
        nodes.insert(id);
        float const x[2] = {d.nodes_coords_x_.view_host()(id), d.nodes_coords_z_.view_host()(id)};
        for (int k = 0; k < 2; ++k) low[k] = std::min(low[k], x[k]), high[k] = std::max(high[k], x[k]);
      }
      EXPECT_EQ(nodes.size(), std::size_t(n * n));
      for (int k = 0; k < 2; ++k) EXPECT_FLOAT_EQ(high[k] - low[k], 1);
      bool const odd = std::lround(low[0] + low[1]) % 2;
      EXPECT_EQ(d.model_vp_element_.view_host()(e), odd ? 3000 : 1500);
      EXPECT_EQ(d.model_rho_element_.view_host()(e), odd ? 2 : 1);
    }
  }
}

// One part of a partitioned mesh: its edges shared with the other parts are no boundary.
TEST_F(Gmsh2DReader, InteriorEdgesKeepTheFlagsOfTheOtherEdges) {
  write();
  auto d = model::readGmsh2D(path, 3, {{10, {1500, 1}}, {20, {3000, 2}}},
                             {{1, model::BoundaryFlag::InteriorNode}, {2, model::BoundaryFlag::Damping}});
  for (int n = 0; n < d.n_node_; ++n) {
    float const x = d.nodes_coords_x_.view_host()(n), z = d.nodes_coords_z_.view_host()(n);
    EXPECT_EQ(d.boundaries_t_.view_host()(n),
              x == 0 || x == 2 || z == 0 ? model::BoundaryFlag::Damping : model::BoundaryFlag::InteriorNode);
  }
}

TEST_F(Gmsh2DReader, RejectsUnsupportedFormatAndElementType) {
  auto text = mesh;
  text.replace(text.find("2.2 0 8"), 7, "4.1 0 8");
  write(text);
  EXPECT_THROW(read(), std::runtime_error);
  text = mesh;
  text.replace(text.find("7 3 2 10"), 8, "7 2 2 10");
  write(text);
  EXPECT_THROW(read(), std::runtime_error);
  write();
  EXPECT_THROW(read(0), std::runtime_error);
}

TEST_F(Gmsh2DReader, InterpolatesGLLFieldsWithoutSnappingReceivers) {
  write();
  model::ModelUnstruct<float, int> actual(read());
  std::vector<float> field(actual.getNumberOfNodes());
  for (int i = 0; i < actual.getNumberOfNodes(); ++i) {
    double x = actual.nodeCoord(i, 0), z = actual.nodeCoord(i, 2);
    field[i] = 1 + x * x + 2 * z * z + x * z;
  }
  for (auto point : {std::pair<double, double>{.7, .4}, {1., .33}, {1.6, .2}}) {
    auto observation = model::locateQuadObservation(actual, point.first, point.second);
    double x = point.first, z = point.second;
    EXPECT_NEAR(model::observeQuad(observation, field), 1 + x * x + 2 * z * z + x * z, 1e-6);
    double sum = 0;
    for (double w : observation.weights) sum += w;
    EXPECT_NEAR(sum, 1, 1e-12);
  }
  EXPECT_THROW(model::locateQuadObservation(actual, 2.1, .5), std::runtime_error);
}

TEST_F(Gmsh2DReader, RejectsUnknownTagsAndNonplanarGeometry) {
  auto text = mesh;
  text.replace(text.find("7 3 2 10"), 8, "7 3 2 77");
  write(text);
  EXPECT_THROW(read(), std::runtime_error);
  text = mesh;
  text.replace(text.find("10 0 0 0"), 8, "10 0 1 0");
  write(text);
  EXPECT_THROW(read(), std::runtime_error);
  text = mesh;
  text.replace(text.find("10 20 50 40"), 11, "10 20 999 40");
  write(text);
  EXPECT_THROW(read(), std::runtime_error);
}

TEST_F(Gmsh2DReader, RejectsFoldedElementsAndUnmarkedBoundary) {
  auto text = mesh;
  text.replace(text.find("10 20 50 40"), 11, "10 50 20 40");
  write(text);
  EXPECT_THROW(read(), std::runtime_error);
  text = mesh;
  text.replace(text.find("1 1 2 2 1 10 20"), 15, "1 15 2 2 1 10");
  write(text);
  EXPECT_THROW(read(), std::runtime_error);
}

TEST_F(Gmsh2DReader, RejectsBadRecords) {
  for (auto pair : std::vector<std::pair<std::string, std::string>>{
           {"8 3 2 20", "7 3 2 20"},                   // duplicate element tag
           {"\n20 1 0 0", "\n10 1 0 0"},               // duplicate node tag
           {"10 20 50 40", "10 20 50"},                // missing node
           {"10 20 50 40", "10 20 50 40 3"},           // node in excess
           {"10 20 50 40", "10 20 50 4x"},             // not a number
           {"10 20 50 40", "10 20 20 40"},             // repeated corner
           {"1 1 2 2 1 10 20", "1 1 2 99 1 10 20"},    // unknown boundary
           {"1 1 2 2 1 10 20", "1 1 2 2 1 10 10"},     // line without length
           {"1 1 2 2 1 10 20", "1 1 2 2 1 30 20"},     // duplicate line
           {"1 1 2 2 1 10 20", "1 1 2 2 1 20 50"},     // line on an internal edge
           {"1 1 2 2 1 10 20", "1 1 2 2 1 10 50"}}) {  // line that is no edge
    auto text = mesh;
    auto const at = text.find(pair.first);
    ASSERT_NE(at, std::string::npos) << pair.first;
    text.replace(at, pair.first.size(), pair.second);
    write(text);
    EXPECT_THROW(read(), std::runtime_error) << pair.second;
  }
  // Three quads on an edge
  auto text = mesh;
  text.replace(text.find("$Elements\n8"), 11, "$Elements\n9");
  text.replace(text.find("$EndElements"), 0, "9 3 2 20 2 20 50 60 30\n");
  write(text);
  EXPECT_THROW(read(), std::runtime_error);
}
}  // namespace
