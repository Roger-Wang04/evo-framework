#pragma once

#include <filesystem>
#include <loguru.hpp>
#include <thirdparty/json.hpp>

namespace fs = std::filesystem;
using json = nlohmann::json;

class Serializer {
public:
  fs::path run_output_dir;

  Serializer() {}
  Serializer(fs::path run_output_dir) : run_output_dir(run_output_dir) {}

  void persist_msgpack_in_dir(fs::path file, const std::vector<std::uint8_t> &data);
  void persist_json_in_dir(fs::path file, json data, bool pretty = false);
  void persist_json(fs::path path, json data, bool pretty = false);
  void persist_csv_in_dir(
    fs::path path,
    std::vector<std::string> headers,
    std::vector<std::vector<std::string>> rows,
    std::string sep = ",",
    bool append = true
  );
  json load_json(fs::path path);
};
