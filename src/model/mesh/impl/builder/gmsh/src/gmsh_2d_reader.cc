#include "gmsh_2d_reader.h"

#include <algorithm>
#include <array>
#include <climits>
#include <cmath>
#include <fstream>
#include <stdexcept>
#include <utility>
#include <vector>

#include "gllpoints.h"
#include "gmsh_reader_tools.h"

namespace model {
namespace {
using gmsh::distinct;
using gmsh::FlatMap;
using gmsh::next;
using gmsh::Tag;
struct Point {
  double x, z;
};
struct Quad {
  std::array<int, 4> vertices;  // position in the list of points
  int material;
};
struct Line {
  std::array<Tag, 2> tags;  // lowest first
  std::array<int, 2> vertices;
  int physical;
};
using Edge = std::array<int, 2>;
// Edges of a quad, from the lowest to the highest reference coordinate
constexpr int edges[4][2] = {{0, 1}, {1, 2}, {3, 2}, {0, 3}};
Edge edge(int a, int b) { return {std::min(a, b), std::max(a, b)}; }
void require(bool ok, const char* message) {
  if (!ok) throw std::runtime_error(std::string("Gmsh 2D: ") + message);
}
void require(bool ok, const char* message, const std::string& detail) {
  if (!ok) throw std::runtime_error("Gmsh 2D: " + (message + detail));
}
}  // namespace

ModelUnstructData<float, int> readGmsh2D(const std::filesystem::path& file, int order,
                                         const std::map<int, GmshAcousticMaterial>& materials,
                                         const std::map<int, BoundaryFlag>& boundaries) {
  require(order >= 1 && order <= MAX_GLL_ORDER, "unsupported GLL order");
  for (const auto& item : materials)
    require(
        item.second.vp > 0 && item.second.rho > 0 && std::isfinite(item.second.vp) && std::isfinite(item.second.rho),
        "materials must have finite positive velocity and density");
  for (const auto& item : materials) require(item.second.vs == 0, "2-D models are acoustic: vs must be 0");
  std::ifstream in(file);
  require(bool(in), "cannot open ", file.string());
  std::vector<Point> points;
  FlatMap<Tag, 1, int> position;  // of a node tag in the points
  std::vector<Quad> quads;
  std::vector<Line> lines;
  FlatMap<int, 2, int> boundary_edges;  // position in the lines
  std::vector<Tag> element_ids;
  bool format = false, have_nodes = false, have_elements = false;
  std::string section;
  while (in >> section) {
    if (section == "$MeshFormat") {
      double version;
      int binary, width;
      require(bool(in >> version >> binary >> width), "invalid mesh format");
      require(version == 2.2 && binary == 0 && width == 8,
              "expected MSH 2.2 ASCII; export with Mesh.MshFileVersion=2.2 and Mesh.Binary=0");
      std::string end;
      in >> end;
      require(end == "$EndMeshFormat", "missing format terminator");
      format = true;
    } else if (section == "$Nodes") {
      require(format && !have_nodes, "missing format or duplicate node section");
      int count;
      require(bool(in >> count) && count > 0, "invalid node count");
      for (int i = 0; i < count; ++i) {
        Tag tag;
        double x, y, z;
        require(bool(in >> tag >> x >> y >> z) && tag > 0 && std::isfinite(x + y + z), "invalid node record");
        require(std::abs(y) < 1e-8, "mesh must lie in the XZ plane (y=0)");
        require(position.emplace({tag}, i).second, "duplicate node tag");
        points.push_back({x, z});
      }
      std::string end;
      in >> end;
      require(end == "$EndNodes", "missing node terminator");
      have_nodes = true;
    } else if (section == "$Elements") {
      require(have_nodes && !have_elements, "missing nodes or duplicate element section");
      int count;
      require(bool(in >> count) && count > 0, "invalid element count");
      std::string line;
      std::getline(in, line);
      for (int i = 0; i < count; ++i) {
        require(bool(std::getline(in, line)), "truncated element section");
        const char *p = line.data(), *const stop = p + line.size();
        Tag id;
        int type, ntags;
        require(next(p, stop, id) && next(p, stop, type) && next(p, stop, ntags) && id > 0 && ntags >= 0,
                "invalid element record");
        element_ids.push_back(id);
        int physical = 0;
        for (int j = 0; j < ntags; ++j) {
          int t;
          require(next(p, stop, t), "truncated physical tags");
          if (j == 0) physical = t;
        }
        if (type != 1 && type != 3 && type != 15)
          require(false, "only linear quads, lines and points are supported; found element type ",
                  std::to_string(type));
        int n = type == 3 ? 4 : type == 1 ? 2 : 1;
        std::array<Tag, 4> v{};
        std::array<int, 4> at{};
        for (int j = 0; j < n; ++j) {
          const int* found = next(p, stop, v[j]) ? position.find({v[j]}) : nullptr;
          require(found, "unknown or missing node in element");
          at[j] = *found;
        }
        while (p != stop && (*p == ' ' || *p == '\t' || *p == '\r')) ++p;
        require(p == stop, "unexpected element data");
        if (type == 3) {
          if (!materials.count(physical)) require(false, "unknown physical material tag ", std::to_string(physical));
          require(distinct(v), "repeated quad corner");
          double area = 0;
          for (int j = 0; j < 4; ++j) {
            Point const a = points[at[j]], b = points[at[(j + 1) % 4]];
            area += a.x * b.z - b.x * a.z;
          }
          require(std::abs(area) > 1e-12, "degenerate quad");
          if (area < 0) std::swap(at[1], at[3]);
          for (int j = 0; j < 4; ++j) {
            Point const a = points[at[j]], b = points[at[(j + 1) % 4]], c = points[at[(j + 2) % 4]];
            require((b.x - a.x) * (c.z - b.z) - (b.z - a.z) * (c.x - b.x) > 1e-12, "nonconvex or folded quad");
          }
          quads.push_back({at, physical});
        } else if (type == 1) {
          require(v[0] != v[1] && boundaries.count(physical), "unknown or degenerate physical boundary line");
          require(boundary_edges.emplace(edge(at[0], at[1]), lines.size()).second, "duplicate boundary edge");
          if (v[0] > v[1]) {
            std::swap(v[0], v[1]);
            std::swap(at[0], at[1]);
          }
          lines.push_back({{v[0], v[1]}, {at[0], at[1]}, physical});
        }
      }
      std::sort(element_ids.begin(), element_ids.end());
      require(std::adjacent_find(element_ids.begin(), element_ids.end()) == element_ids.end(), "duplicate element tag");
      std::string end;
      in >> end;
      require(end == "$EndElements", "missing element terminator");
      have_elements = true;
    } else {
      require(section.size() > 1 && section[0] == '$' && section.rfind("$End", 0) != 0, "unexpected section");
      std::string end = "$End" + section.substr(1), line;
      bool found = false;
      while (std::getline(in, line)) {
        if (line == end || line == end + "\r") {
          found = true;
          break;
        }
      }
      require(found, "unterminated ", section);
    }
  }
  require(format && have_nodes && have_elements && !quads.empty(), "incomplete or empty quadrilateral mesh");
  require(quads.size() <= INT_MAX / 4, "too many quadrilaterals");
  int const n_quad = quads.size(), n = order + 1, npe = n * n, inner = order - 1;

  FlatMap<int, 2, int> edge_number;
  std::vector<std::array<int, 4>> quad_edges(n_quad);
  std::vector<char> edge_use, is_corner(points.size(), 0);
  for (int e = 0; e < n_quad; ++e) {
    const auto& v = quads[e].vertices;
    for (int l = 0; l < 4; ++l) {
      auto const [number, added] = edge_number.emplace(edge(v[edges[l][0]], v[edges[l][1]]), edge_use.size());
      if (added) edge_use.push_back(0);
      require(++edge_use[*number] <= 2, "nonmanifold edge");
      quad_edges[e][l] = *number;
      is_corner[v[l]] = 1;
    }
  }
  std::size_t external = 0;
  edge_number.forEach([&](const Edge& key, int number) {
    bool const marked = boundary_edges.find(key) != nullptr;
    require(marked == (edge_use[number] == 1),
            "unmarked external edge or boundary line on internal edge; check mesh conformity");
    external += marked;
  });
  require(external == lines.size(), "boundary line is not a quadrilateral edge");
  std::size_t const n_nodes =
      std::count(is_corner.begin(), is_corner.end(), 1) + edge_use.size() * inner + std::size_t(n_quad) * inner * inner;
  require(n_nodes <= INT_MAX, "too many GLL nodes for a 32-bit index");

  ModelUnstructData<float, int> d;
  d.dim_ = 2;
  d.order_ = order;
  d.n_element_ = n_quad;
  d.n_node_ = n_nodes;
  d.isModelOnNodes_ = false;
  d.isElastic_ = false;
  d.global_node_index_ = allocateArray2D<dualArrayInt>(d.n_element_, npe, "Gmsh GLL connectivity");
  d.nodes_coords_x_ = allocateVector<dualVectorReal>(d.n_node_, "Gmsh x");
  d.nodes_coords_y_ = allocateVector<dualVectorReal>(d.n_node_, "Gmsh y");
  d.nodes_coords_z_ = allocateVector<dualVectorReal>(d.n_node_, "Gmsh z");
  d.boundaries_t_ = allocateVector<dualVectorInt>(d.n_node_, "Gmsh boundaries");
  d.model_vp_element_ = allocateVector<dualVectorReal>(d.n_element_, "Gmsh velocity");
  d.model_rho_element_ = allocateVector<dualVectorReal>(d.n_element_, "Gmsh density");

  // Bilinear weights of the corners at the nodes
  std::vector<std::array<double, 4>> weights(npe);
  for (int q = 0; q < npe; ++q) {
    double const xi = GLLPoints::get(order, q % n), eta = GLLPoints::get(order, q / n);
    weights[q] = {(1 - xi) * (1 - eta) / 4, (1 + xi) * (1 - eta) / 4, (1 + xi) * (1 + eta) / 4,
                  (1 - xi) * (1 + eta) / 4};
  }
  auto x = d.nodes_coords_x_.view_host(), z = d.nodes_coords_z_.view_host();
  auto flags = d.boundaries_t_.view_host();
  auto index = d.global_node_index_.view_host();
  std::vector<int> vertex_node(points.size(), -1);
  // Nodes inside the edges, from the vertex of lowest position
  std::vector<int> edge_node(edge_use.size() * inner, -1);
  auto edgeNode = [&](int number, int a, int b, int s) -> int& {
    return edge_node[std::size_t(number) * inner + (a < b ? s : order - s) - 1];
  };
  Point low{HUGE_VAL, HUGE_VAL}, high{-HUGE_VAL, -HUGE_VAL};
  int created = 0;
  for (int e = 0; e < n_quad; ++e) {
    const auto& v = quads[e].vertices;
    auto onEdge = [&](int l, int s) { return &edgeNode(quad_edges[e][l], v[edges[l][0]], v[edges[l][1]], s); };
    for (int q = 0; q < npe; ++q) {
      int const i = q % n, j = q / n;
      bool const side_i = i == 0 || i == order, side_j = j == 0 || j == order;
      int corner = -1;
      int* shared = nullptr;  // number of a node that other elements can have
      if (side_i && side_j) {
        corner = j == 0 ? (i == 0 ? 0 : 1) : (i == 0 ? 3 : 2);
        shared = &vertex_node[v[corner]];
      } else if (side_j) {
        shared = onEdge(j == 0 ? 0 : 2, i);
      } else if (side_i) {
        shared = onEdge(i == 0 ? 3 : 1, j);
      }
      if (shared && *shared >= 0) {
        index(e, q) = *shared;
        continue;
      }
      Point p{0, 0};
      if (corner >= 0) {
        p = points[v[corner]];
      } else {
        for (int k = 0; k < 4; ++k) {
          p.x += weights[q][k] * points[v[k]].x;
          p.z += weights[q][k] * points[v[k]].z;
        }
      }
      int const id = created++;
      if (shared) *shared = id;
      index(e, q) = id;
      x(id) = p.x;
      z(id) = p.z;
      flags(id) = static_cast<int>(BoundaryFlag::InteriorNode);
      low = {std::min(low.x, p.x), std::min(low.z, p.z)};
      high = {std::max(high.x, p.x), std::max(high.z, p.z)};
    }
    const auto& mat = materials.at(quads[e].material);
    d.model_vp_element_.view_host()(e) = mat.vp;
    d.model_rho_element_.view_host()(e) = mat.rho;
  }
  require(created == d.n_node_, "inconsistent number of GLL nodes");
  // The free surface has priority; otherwise the last line, by tags, gives the flag of a corner
  std::sort(lines.begin(), lines.end(), [](const Line& a, const Line& b) { return a.tags < b.tags; });
  for (const Line& line : lines) {
    auto const flag = boundaries.at(line.physical);
    if (flag == BoundaryFlag::InteriorNode) continue;  // edge shared with another part
    auto apply = [&](int node) {
      if (flags(node) != static_cast<int>(BoundaryFlag::Surface)) flags(node) = static_cast<int>(flag);
    };
    int const a = line.vertices[0], b = line.vertices[1], number = *edge_number.find(edge(a, b));
    apply(vertex_node[a]);
    apply(vertex_node[b]);
    for (int s = 1; s < order; ++s) apply(edgeNode(number, a, b, s));
  }
  d.ox_ = low.x;
  d.oy_ = 0;
  d.oz_ = low.z;
  d.lx_ = high.x - low.x;
  d.ly_ = 0;
  d.lz_ = high.z - low.z;
  for (auto* v :
       {&d.nodes_coords_x_, &d.nodes_coords_y_, &d.nodes_coords_z_, &d.model_vp_element_, &d.model_rho_element_})
    v->modify_host();
  d.global_node_index_.modify_host();
  d.boundaries_t_.modify_host();
  return d;
}
}  // namespace model
