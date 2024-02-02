#include "evo/serializer.hh"

#include <fstream>

void Serializer::persist_msgpack_in_dir(fs::path file, const std::vector<std::uint8_t> &data) {
  fs::path path(this->run_output_dir / file);
  std::ofstream out_file(path, std::ios::out | std::ios::binary);

  LOG_S(INFO) << "Persisting " << path;

  out_file.write(reinterpret_cast<const char*>(data.data()), data.size());
}

void Serializer::persist_json_in_dir(fs::path file, json data, bool pretty) {
  this->persist_json(this->run_output_dir / file, data, pretty);
}

void Serializer::persist_json(fs::path path, json data, bool pretty) {
  std::ofstream out_file(path);

  LOG_S(INFO) << "Persisting " << path;

  if (pretty) {
    out_file << std::setw(4);
  }

  out_file << data << '\n';
}

json Serializer::load_json(fs::path path) {
  std::ifstream in_file(path);
  return json::parse(in_file);
}

void Serializer::persist_csv_in_dir(
  fs::path file,
  std::vector<std::string> headers,
  std::vector<std::vector<std::string>> rows,
  std::string sep,
  bool append
) {
  auto flags = std::fstream::out;
  if (append) {
    flags |= std::fstream::app;
  } else {
    flags |= std::fstream::trunc;
  }

  fs::path path(this->run_output_dir / file);
  std::ofstream out_file(path, flags);

  LOG_S(INFO) << "Persisting " << path;

  if (fs::is_empty(path)) {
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
