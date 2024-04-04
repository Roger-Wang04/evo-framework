#include "evo/serializer.hh"

#include <filesystem>
#include <fstream>

void Serializer::persist_cbor_in_dir(const fs::path &file,
                                     const json &data) const {
  std::vector<std::uint8_t> v_cbor = json::to_cbor(data);

  fs::path path(this->output_dir / file);

  std::ofstream out_file(path, std::ios::out | std::ios::binary);
  if (!out_file.is_open()) {
    LOG_S(ERROR) << "Failed to open file for writing: " + path.string();
    exit(-1);
  }

  LOG_S(INFO) << "Persisting " << path;

  out_file.write(reinterpret_cast<const char *>(v_cbor.data()), v_cbor.size());
}

[[nodiscard]] json Serializer::load_cbor(const fs::path &path) {
  if (!fs::exists(path)) {
    LOG_S(ERROR) << "Cannot find file " << path;
    exit(-1);
  }

  std::ifstream in_file(path, std::ios::binary);

  return json::from_cbor(in_file);
}

void Serializer::persist_json_in_dir(const fs::path &file, const json &data,
                                     bool pretty) const {
  this->persist_json(this->output_dir / file, data, pretty);
}

void Serializer::persist_json(const fs::path &path, const json &data,
                              bool pretty) const {
  std::ofstream out_file(path);
  if (!out_file.is_open()) {
    LOG_S(ERROR) << "Failed to open file for writing: " + path.string();
    exit(-1);
  }

  LOG_S(INFO) << "Persisting " << path;

  if (pretty) {
    out_file << std::setw(4);
  }

  out_file << data << '\n';
}

[[nodiscard]] json Serializer::load_json(const fs::path &path) {
  if (!fs::exists(path)) {
    LOG_S(ERROR) << "Cannot find file " << path;
    exit(-1);
  }

  std::ifstream in_file(path);
  return json::parse(in_file);
}

void Serializer::persist_csv_in_dir(
    const fs::path &file, const std::vector<std::string> &headers,
    const std::vector<std::vector<std::string>> &rows, const std::string sep,
    bool append) const {
  auto flags = std::fstream::out;
  if (append) {
    flags |= std::fstream::app;
  } else {
    flags |= std::fstream::trunc;
  }

  fs::path path(this->output_dir / file);

  std::ofstream out_file(path, flags);
  if (!out_file.is_open()) {
    LOG_S(ERROR) << "Failed to open file for writing: " + path.string();
    exit(-1);
  }

  LOG_S(INFO) << "Persisting " << path;

  if (!fs::exists(path) || fs::is_empty(path)) {
    // First time writing, write headers to file
    for (std::size_t i = 0; i < headers.size(); i++) {
      const std::string &col = headers[i];
      out_file << col;
      if (i != headers.size() - 1) {
        out_file << sep;
      }
    }

    out_file << '\n';
  }

  for (const auto &row : rows) {
    for (std::size_t i = 0; i < row.size(); i++) {
      const std::string &col = row[i];
      out_file << col;
      if (i != row.size() - 1) {
        out_file << sep;
      }
    }
  }
}
