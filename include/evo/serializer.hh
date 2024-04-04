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

  void persist_cbor_in_dir(const fs::path &file, const json &data) const;
  static json load_cbor(const fs::path &path);
  void persist_json_in_dir(const fs::path &file, const json &data,
                           bool pretty = false) const;
  void persist_json(const fs::path &path, const json &data,
                    bool pretty = false) const;
  void persist_csv_in_dir(const fs::path &path,
                          const std::vector<std::string> &headers,
                          const std::vector<std::vector<std::string>> &rows,
                          const std::string sep = ",",
                          bool append = true) const;
  static json load_json(const fs::path &path);
};
