// Module: apps. Multi-body impact runner (SI units). See docs/impact.md.
#include "ImpactCase.hpp"

#include <exception>
#include <iostream>
#include <string>

namespace {
std::string executableDirectory(const char *argv0) {
  const std::string path = argv0 ? argv0 : "";
  const size_t separator = path.find_last_of("\\/");
  return separator == std::string::npos ? "." : path.substr(0, separator);
}
} // namespace

int main(int argc, char **argv) {
  if (argc < 2 || std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h") {
    std::cout << "Usage: vumat_pd_impact case.json [--max-steps N] [--t-end s] [--output dir]\n"
              << "                       [--field-interval s] [--history-interval s]\n"
              << "Units: SI (m, kg, s, Pa, K). Plugins are resolved from the executable directory.\n";
    return argc < 2 ? 1 : 0;
  }
  try {
    auto config = vumat::impact::loadImpactCase(argv[1], executableDirectory(argv[0]));
    long long maxSteps = -1;
    for (int a = 2; a + 1 < argc; a += 2) {
      const std::string key = argv[a], value = argv[a + 1];
      if (key == "--max-steps")
        maxSteps = std::stoll(value);
      else if (key == "--t-end")
        config.time.endTime = std::stod(value);
      else if (key == "--output")
        config.outputDirectory = value;
      else if (key == "--field-interval")
        config.time.fieldInterval = std::stod(value);
      else if (key == "--history-interval")
        config.time.historyInterval = std::stod(value);
      else
        throw std::runtime_error("Unknown option " + key);
    }
    return vumat::impact::runImpactCase(config, maxSteps);
  } catch (const std::exception &e) {
    std::cerr << "vumat_pd_impact: " << e.what() << "\n";
    return 2;
  }
}
