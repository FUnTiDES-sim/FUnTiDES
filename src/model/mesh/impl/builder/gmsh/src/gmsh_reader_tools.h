#ifndef FUNTIDES_MODEL_GMSH_READER_TOOLS_H_
#define FUNTIDES_MODEL_GMSH_READER_TOOLS_H_

// Private to the Gmsh readers: not installed.

#include <array>
#include <charconv>
#include <cstddef>
#include <cstdint>
#include <system_error>
#include <utility>
#include <vector>

namespace model::gmsh {
using Tag = long long;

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

template <std::size_t N>
bool distinct(const std::array<Tag, N>& v) {
  for (std::size_t i = 0; i < N; ++i)
    for (std::size_t j = 0; j < i; ++j)
      if (v[i] == v[j]) return false;
  return true;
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
}  // namespace model::gmsh
#endif
