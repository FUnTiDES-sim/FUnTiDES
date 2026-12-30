#include "gmsh_3d_reader.h"

#include <algorithm>
#include <array>
#include <charconv>
#include <climits>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <utility>
#include <vector>

#include "gllpoints.h"

namespace model {
namespace {
using Tag = long long;
struct Point {
  double x, y, z;
};
struct Hex {
  std::array<int, 8> vertices;  // position in the list of points
  int material;
};
constexpr int corners[8][3] = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}};
constexpr int faces[6][4] = {{0, 1, 2, 3}, {4, 5, 6, 7}, {0, 1, 5, 4}, {1, 2, 6, 5}, {3, 2, 6, 7}, {0, 3, 7, 4}};
// By axis, then in the order of the corner (0, 0), (1, 0), (0, 1), (1, 1) of the two other axes, lowest axis first
constexpr int edges[12][2] = {{0, 1}, {3, 2}, {4, 5}, {7, 6}, {0, 3}, {1, 2},
                              {4, 7}, {5, 6}, {0, 4}, {1, 5}, {3, 7}, {2, 6}};

/// Hash table with open addressing: an entry takes its key and its value only, and nothing is allocated for it.
template <typename T, std::size_t N, typename Value>
class FlatMap {
 public:
  using Key = std::array<T, N>;
  struct Entry {
    Key key;
    Value value;
  };
  FlatMap() : entries_(1024), used_(1024, 0) {}
  /// The value of the key, and true if it was added now
  std::pair<Value*, bool> emplace(const Key& key, const Value& value) {
    if (2 * (size_ + 1) > entries_.size()) grow();
    std::size_t const i = slot(key);
    if (used_[i]) return {&entries_[i].value, false};
    used_[i] = 1;
    entries_[i] = {key, value};
    ++size_;
    return {&entries_[i].value, true};
  }
  const Value* find(const Key& key) const {
    std::size_t const i = slot(key);
    return used_[i] ? &entries_[i].value : nullptr;
  }
  std::size_t size() const { return size_; }
  template <typename F>
  void forEach(F&& f) const {
    for (std::size_t i = 0; i < entries_.size(); ++i)
      if (used_[i]) f(entries_[i].key, entries_[i].value);
  }

 private:
  std::size_t slot(const Key& key) const {
    std::uint64_t h = 0;
    for (T k : key) {
      h = (h ^ static_cast<std::uint64_t>(k)) * 0x9E3779B97F4A7C15ull;
      h ^= h >> 32;
    }
    std::size_t const mask = entries_.size() - 1;
    std::size_t i = h & mask;
    while (used_[i] && entries_[i].key != key) i = (i + 1) & mask;
    return i;
  }
  void grow() {
    std::vector<Entry> entries(2 * entries_.size());
    std::vector<char> used(entries.size(), 0);
    entries.swap(entries_);
    used.swap(used_);
    for (std::size_t i = 0; i < entries.size(); ++i)
      if (used[i]) {
        std::size_t const j = slot(entries[i].key);
        used_[j] = 1;
        entries_[j] = entries[i];
      }
  }
  std::vector<Entry> entries_;
  std::vector<char> used_;
  std::size_t size_ = 0;
};

using Face = std::array<int, 4>;
using Edge = std::array<int, 2>;
struct FaceUse {
  int first;  // first element with this face
  int count;
};
Face sorted(Face f) {
  std::sort(f.begin(), f.end());
  return f;
}
Face hexFace(const Hex& h, int f) {
  Face v{};
  for (int i = 0; i < 4; ++i) v[i] = h.vertices[faces[f][i]];
  return sorted(v);
}
Edge hexEdge(const Hex& h, int e) {
  int const a = h.vertices[edges[e][0]], b = h.vertices[edges[e][1]];
  return {std::min(a, b), std::max(a, b)};
}
template <std::size_t N>
bool distinct(const std::array<Tag, N>& v) {
  for (std::size_t i = 0; i < N; ++i)
    for (std::size_t j = 0; j < i; ++j)
      if (v[i] == v[j]) return false;
  return true;
}

/// Sign of the Jacobian on the (2*order+1)^3 reference grid. The derivative along an axis is the length of the
/// four edges of this axis, interpolated in the two other directions: it is computed on (2*order+1)^2 points.
bool positiveJacobian(const std::array<Point, 8>& q, int order, std::vector<std::array<double, 3>>& work) {
  int const m = 2 * order + 1;
  work.resize(3 * m * m);
  for (int axis = 0; axis < 3; ++axis) {
    double d[4][3];
    for (int e = 0; e < 4; ++e) {
      const Point &a = q[edges[4 * axis + e][0]], &b = q[edges[4 * axis + e][1]];
      d[e][0] = (b.x - a.x) / 2;
      d[e][1] = (b.y - a.y) / 2;
      d[e][2] = (b.z - a.z) / 2;
    }
    for (int j = 0; j < m; ++j)
      for (int i = 0; i < m; ++i) {
        double const s = double(i) / (m - 1), t = double(j) / (m - 1);
        double const w[4] = {(1 - s) * (1 - t), s * (1 - t), (1 - s) * t, s * t};
        for (int c = 0; c < 3; ++c)
          work[(axis * m + j) * m + i][c] = w[0] * d[0][c] + w[1] * d[1][c] + w[2] * d[2][c] + w[3] * d[3][c];
      }
  }
  bool positive = true;
  for (int k = 0; k < m; ++k)
    for (int j = 0; j < m; ++j) {
      const auto& a = work[k * m + j];  // along x at (y, z)
      for (int i = 0; i < m; ++i) {
        const auto& b = work[(m + k) * m + i];      // along y at (x, z)
        const auto& c = work[(2 * m + j) * m + i];  // along z at (x, y)
        double const det = a[0] * (b[1] * c[2] - c[1] * b[2]) - b[0] * (a[1] * c[2] - c[1] * a[2]) +
                           c[0] * (a[1] * b[2] - b[1] * a[2]);
        positive = positive && det > 0 && std::isfinite(det);
      }
    }
  return positive;
}
void require(bool ok, const char* message) {
  if (!ok) throw std::runtime_error(std::string("Gmsh 3D: ") + message);
}
void require(bool ok, const char* message, const std::string& detail) {
  if (!ok) throw std::runtime_error("Gmsh 3D: " + (message + detail));
}
/// Next integer of a line; false at its end or if it is not an integer
template <typename T>
bool next(const char*& p, const char* end, T& value) {
  while (p != end && (*p == ' ' || *p == '\t' || *p == '\r')) ++p;
  auto const result = std::from_chars(p, end, value);
  if (result.ec != std::errc()) return false;
  p = result.ptr;
  return true;
}
}  // namespace

ModelUnstructData<float, int> readGmsh3D(const std::filesystem::path& file, int order,
                                         const std::map<int, GmshAcousticMaterial>& materials,
                                         const std::map<int, BoundaryFlag>& boundaries) {
  require(order >= 1 && order <= MAX_GLL_ORDER, "unsupported GLL order");
  for (const auto& item : materials)
    require(
        item.second.vp > 0 && item.second.rho > 0 && std::isfinite(item.second.vp) && std::isfinite(item.second.rho),
        "materials must have finite positive velocity and density");
  auto const n_solid = std::count_if(materials.begin(), materials.end(), [](auto& m) { return m.second.vs != 0; });
  bool const elastic = n_solid > 0;
  require(!elastic || n_solid == static_cast<long>(materials.size()),
          "acoustic (vs = 0) and elastic materials in the same mesh are not supported");
  for (const auto& item : materials)
    require(
        !elastic || (item.second.vs > 0 && 3 * item.second.vp * item.second.vp > 4 * item.second.vs * item.second.vs),
        "elastic materials must have vs > 0 and vp^2 > 4/3 vs^2");
  std::ifstream in(file);
  require(bool(in), "cannot open ", file.string());
  std::vector<Point> points;
  FlatMap<Tag, 1, int> position;  // of a node tag in the points
  std::vector<Hex> hexes;
  FlatMap<int, 4, int> boundary_faces;  // physical tag
  std::vector<Tag> element_ids;
  std::vector<std::array<double, 3>> work;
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
        require(position.emplace({tag}, i).second, "duplicate node tag");
        points.push_back({x, y, z});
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
        if (type != 1 && type != 3 && type != 5 && type != 15)
          require(false, "only Hex8 volumes, Q4 surfaces, lines and points are supported; found element type ",
                  std::to_string(type));
        int n = type == 5 ? 8 : type == 3 ? 4 : type == 1 ? 2 : 1;
        std::array<Tag, 8> v{};
        std::array<int, 8> at{};
        for (int j = 0; j < n; ++j) {
          const int* found = next(p, stop, v[j]) ? position.find({v[j]}) : nullptr;
          require(found, "unknown or missing node in element");
          at[j] = *found;
        }
        while (p != stop && (*p == ' ' || *p == '\t' || *p == '\r')) ++p;
        require(p == stop, "unexpected element data");
        if (type == 5) {
          if (!materials.count(physical)) require(false, "unknown physical material tag ", std::to_string(physical));
          require(distinct(v), "repeated hex corner");
          std::array<Point, 8> q;
          for (int j = 0; j < 8; ++j) q[j] = points[at[j]];
          if (!positiveJacobian(q, order, work)) require(false, "nonpositive Jacobian in hex ", std::to_string(id));
          hexes.push_back({at, physical});
        } else if (type == 3) {
          require(distinct(std::array<Tag, 4>{v[0], v[1], v[2], v[3]}) && boundaries.count(physical),
                  "unknown or degenerate physical boundary surface");
          require(boundary_faces.emplace(sorted({at[0], at[1], at[2], at[3]}), physical).second,
                  "duplicate boundary face");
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
  require(format && have_nodes && have_elements && !hexes.empty(), "incomplete or empty hexahedral mesh");
  require(hexes.size() <= INT_MAX / 6, "too many hexahedra");
  int const n_hex = hexes.size();

  // First element of each face and edge. A node on them gets its number from this element.
  FlatMap<int, 4, FaceUse> face_use;
  FlatMap<int, 2, int> edge_first;
  std::vector<char> is_corner(points.size(), 0);
  for (int e = 0; e < n_hex; ++e) {
    for (int f = 0; f < 6; ++f) ++face_use.emplace(hexFace(hexes[e], f), {e, 0}).first->count;
    if (order > 1)
      for (int l = 0; l < 12; ++l) edge_first.emplace(hexEdge(hexes[e], l), e);
    for (int v : hexes[e].vertices) is_corner[v] = 1;
  }
  std::size_t external = 0;
  face_use.forEach([&](const Face& f, const FaceUse& use) {
    require(use.count <= 2, "nonmanifold face");
    bool const marked = boundary_faces.find(f) != nullptr;
    require(marked == (use.count == 1),
            "unmarked external face or boundary surface on internal face; check conformity");
    external += marked;
  });
  require(external == boundary_faces.size(), "boundary surface is not a hexahedron face");

  const int n = order + 1, npe = n * n * n, inner = order - 1;
  std::size_t const n_nodes = std::count(is_corner.begin(), is_corner.end(), 1) + edge_first.size() * inner +
                              face_use.size() * inner * inner + std::size_t(n_hex) * inner * inner * inner;
  require(n_nodes <= INT_MAX, "too many GLL nodes for a 32-bit index");

  ModelUnstructData<float, int> d;
  d.dim_ = 3;
  d.order_ = order;
  d.n_element_ = n_hex;
  d.n_node_ = n_nodes;
  d.isModelOnNodes_ = false;
  d.isElastic_ = elastic;
  d.global_node_index_ = allocateArray2D<dualArrayInt>(d.n_element_, npe, "Gmsh GLL connectivity");
  d.nodes_coords_x_ = allocateVector<dualVectorReal>(d.n_node_, "Gmsh x");
  d.nodes_coords_y_ = allocateVector<dualVectorReal>(d.n_node_, "Gmsh y");
  d.nodes_coords_z_ = allocateVector<dualVectorReal>(d.n_node_, "Gmsh z");
  d.boundaries_t_ = allocateVector<dualVectorInt>(d.n_node_, "Gmsh boundaries");
  d.model_vp_element_ = allocateVector<dualVectorReal>(d.n_element_, "Gmsh velocity");
  d.model_rho_element_ = allocateVector<dualVectorReal>(d.n_element_, "Gmsh density");
  if (elastic) {
    d.model_vs_element_ = allocateVector<dualVectorReal>(d.n_element_, "Gmsh S velocity");
    // Zero: isotropic
    for (auto* v : {&d.model_delta_element_, &d.model_epsilon_element_, &d.model_gamma_element_,
                    &d.model_theta_element_, &d.model_phi_element_})
      *v = allocateVector<dualVectorReal>(d.n_element_, "Gmsh anisotropy");
  }

  // Place of the nodes in an element: inside it, or on a corner, an edge or a face at (s, t) from its first corner
  struct Place {
    int dim, item, s, t;
  };
  std::vector<Place> places(npe, {3, 0, 0, 0});
  int const stride[3] = {1, n, n * n};
  int corner_node[8];
  for (int v = 0; v < 8; ++v)
    corner_node[v] = order * (corners[v][0] * stride[0] + corners[v][1] * stride[1] + corners[v][2] * stride[2]);
  for (int f = 0; f < 6; ++f) {
    int const a = corner_node[faces[f][0]], u = (corner_node[faces[f][1]] - a) / order,
              w = (corner_node[faces[f][3]] - a) / order;
    for (int t = 1; t < order; ++t)
      for (int s = 1; s < order; ++s) places[a + s * u + t * w] = {2, f, s, t};
  }
  for (int l = 0; l < 12; ++l)
    for (int s = 1; s < order; ++s)
      places[corner_node[edges[l][0]] + s * (corner_node[edges[l][1]] - corner_node[edges[l][0]]) / order] = {1, l, s,
                                                                                                              0};
  for (int v = 0; v < 8; ++v) places[corner_node[v]] = {0, v, 0, 0};
  // Trilinear weights of the corners at the nodes
  std::vector<std::array<double, 8>> weights(npe);
  for (int q = 0; q < npe; ++q) {
    double const t[3] = {GLLPoints::get(order, q % n), GLLPoints::get(order, q / n % n),
                         GLLPoints::get(order, q / (n * n))};
    for (int v = 0; v < 8; ++v) {
      double a[3];
      for (int c = 0; c < 3; ++c) a[c] = (1 + (2 * corners[v][c] - 1) * t[c]) / 2;
      weights[q][v] = a[0] * a[1] * a[2];
    }
  }

  auto x = d.nodes_coords_x_.view_host(), y = d.nodes_coords_y_.view_host(), z = d.nodes_coords_z_.view_host();
  auto flags = d.boundaries_t_.view_host();
  std::vector<int> connectivity(std::size_t(n_hex) * npe);
  std::vector<int> vertex_node(points.size(), -1);
  Point low{HUGE_VAL, HUGE_VAL, HUGE_VAL}, high{-HUGE_VAL, -HUGE_VAL, -HUGE_VAL};
  // Nodes of a face or an edge in its first element: the node (s, t) is first[s * u + t * w], null if this is the one
  struct Source {
    const int* first;
    int u, w;
  };
  auto cornerIn = [&](int e, int vertex) {
    const auto& v = hexes[e].vertices;
    return corner_node[std::find(v.begin(), v.end(), vertex) - v.begin()];
  };
  int created = 0;
  for (int e = 0; e < n_hex; ++e) {
    const Hex& h = hexes[e];
    int* const nodes = &connectivity[std::size_t(e) * npe];
    std::array<Source, 12> edge_source{};
    std::array<Source, 6> face_source{};
    std::array<const BoundaryFlag*, 6> flag{};
    for (int l = 0; l < 12 && order > 1; ++l) {
      int const first = *edge_first.find(hexEdge(h, l));
      if (first == e) continue;
      int const a = cornerIn(first, h.vertices[edges[l][0]]), b = cornerIn(first, h.vertices[edges[l][1]]);
      edge_source[l] = {&connectivity[std::size_t(first) * npe + a], (b - a) / order, 0};
    }
    for (int f = 0; f < 6; ++f) {
      Face const key = hexFace(h, f);
      FaceUse const use = *face_use.find(key);
      if (use.count == 1) flag[f] = &boundaries.at(*boundary_faces.find(key));
      if (use.first == e) continue;
      int c[4];
      for (int i = 0; i < 4; ++i) c[i] = cornerIn(use.first, h.vertices[faces[f][i]]);
      require(c[0] + c[2] == c[1] + c[3], "the two hexahedra of a face do not connect its corners in the same order");
      face_source[f] = {&connectivity[std::size_t(use.first) * npe + c[0]], (c[1] - c[0]) / order,
                        (c[3] - c[0]) / order};
    }
    for (int q = 0; q < npe; ++q) {
      Place const at = places[q];
      int id = -1;
      if (at.dim == 0) {
        id = vertex_node[h.vertices[at.item]];
      } else if (at.dim < 3) {
        Source const& from = at.dim == 1 ? edge_source[at.item] : face_source[at.item];
        if (from.first) id = from.first[at.s * from.u + at.t * from.w];
      }
      if (id < 0) {
        id = created++;
        if (at.dim == 0) vertex_node[h.vertices[at.item]] = id;
        Point p{};
        for (int v = 0; v < 8; ++v) {
          const Point& corner = points[h.vertices[v]];
          p.x += weights[q][v] * corner.x;
          p.y += weights[q][v] * corner.y;
          p.z += weights[q][v] * corner.z;
        }
        x(id) = p.x;
        y(id) = p.y;
        z(id) = p.z;
        flags(id) = static_cast<int>(BoundaryFlag::InteriorNode);
        low = {std::min(low.x, p.x), std::min(low.y, p.y), std::min(low.z, p.z)};
        high = {std::max(high.x, p.x), std::max(high.y, p.y), std::max(high.z, p.z)};
      }
      nodes[q] = id;
    }
    for (int f = 0; f < 6; ++f) {
      // InteriorNode: face shared with another part
      if (!flag[f] || *flag[f] == BoundaryFlag::InteriorNode) continue;
      int const a = corner_node[faces[f][0]], u = (corner_node[faces[f][1]] - a) / order,
                w = (corner_node[faces[f][3]] - a) / order;
      for (int t = 0; t < n; ++t)
        for (int s = 0; s < n; ++s) {
          int& current = flags(nodes[a + s * u + t * w]);
          if (current != static_cast<int>(BoundaryFlag::Surface)) current = static_cast<int>(*flag[f]);
        }
    }
  }
  require(created == d.n_node_, "inconsistent number of GLL nodes");
  d.ox_ = low.x;
  d.oy_ = low.y;
  d.oz_ = low.z;
  d.lx_ = high.x - low.x;
  d.ly_ = high.y - low.y;
  d.lz_ = high.z - low.z;
  // By blocks: the elements are contiguous in the view of a GPU build, the nodes in the list
  auto index = d.global_node_index_.view_host();
  for (int begin = 0; begin < n_hex; begin += 64)
    for (int k = 0; k < npe; ++k)
      for (int e = begin; e < std::min(n_hex, begin + 64); ++e) index(e, k) = connectivity[std::size_t(e) * npe + k];
  for (int e = 0; e < n_hex; ++e) {
    const auto& mat = materials.at(hexes[e].material);
    d.model_vp_element_.view_host()(e) = mat.vp;
    d.model_rho_element_.view_host()(e) = mat.rho;
    if (elastic) d.model_vs_element_.view_host()(e) = mat.vs;
  }
  for (auto* v :
       {&d.nodes_coords_x_, &d.nodes_coords_y_, &d.nodes_coords_z_, &d.model_vp_element_, &d.model_rho_element_})
    v->modify_host();
  if (elastic) d.model_vs_element_.modify_host();
  d.global_node_index_.modify_host();
  d.boundaries_t_.modify_host();
  return d;
}
}  // namespace model
