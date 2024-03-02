#pragma once

#include <filesystem>
#include <loguru.hpp>
#include <thirdparty/json.hpp>

namespace fs = std::filesystem;
using json = nlohmann::json;

class Serializer {
 public:
  fs::path output_dir;

  Serializer() {}
  Serializer(fs::path output_dir) : output_dir(output_dir) {}

  void persist_msgpack_in_dir(fs::path file,
                              const std::vector<std::uint8_t> &data) const;
  void persist_json_in_dir(fs::path file, json data, bool pretty = false) const;
  void persist_json(fs::path path, json data, bool pretty = false) const;
  void persist_csv_in_dir(const fs::path &path,
                          const std::vector<std::string> &headers,
                          const std::vector<std::vector<std::string>> &rows,
                          const std::string sep = ",", bool append = true) const;
  json load_json(fs::path path) const;
};
