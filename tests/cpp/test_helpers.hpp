#pragma once
// Small helpers shared by the unit tests: each test works in its own temporary
// directory because Graph(filename) writes a ".bin" file next to its input.
#include <filesystem>
#include <fstream>
#include <random>
#include <string>

namespace dltest {

namespace fs = std::filesystem;

class TempDir {
  public:
    TempDir() {
        std::random_device rd;
        path_ = fs::temp_directory_path() / ("dl-unit-" + std::to_string(rd()) + std::to_string(rd()));
        fs::create_directories(path_);
    }
    ~TempDir() {
        std::error_code ec;
        fs::remove_all(path_, ec);
    }
    // Writes `content` to <tmp>/<name> and returns the full path.
    std::string write(const std::string &name, const std::string &content) const {
        std::ofstream out(path_ / name);
        out << content;
        return (path_ / name).string();
    }
    // Copies tests/data/<name> into the temporary directory and returns the copy's path.
    std::string copy_data(const std::string &name) const {
        fs::copy_file(fs::path(DL_TEST_DATA) / name, path_ / name, fs::copy_options::overwrite_existing);
        return (path_ / name).string();
    }
    std::string path(const std::string &name) const { return (path_ / name).string(); }

  private:
    fs::path path_;
};

}  // namespace dltest
