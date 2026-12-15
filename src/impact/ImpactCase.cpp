// Module: impact. Reads the multi-body impact case (JSON + node CSV + node sets).
#include "ImpactCase.hpp"

#include "SimpleJson.hpp"

#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

namespace vumat {
namespace impact {
namespace {

std::string directoryOf(const std::string &path) {
  const size_t sep = path.find_last_of("\\/");
  return sep == std::string::npos ? "." : path.substr(0, sep);
}

std::string resolve(const std::string &base, const std::string &path) {
  if (path.empty() || path[0] == '/' || (path.size() > 1 && path[1] == ':'))
    return path;
  return base + "/" + path;
}

const json::Value &requireObject(const json::Value &root, const std::string &name) {
  const json::Value *v = json::find(root, name);
  if (!v || v->type != json::Value::Type::Object)
    throw std::runtime_error("Impact case requires object '" + name + "'.");
  return *v;
}

pd::Vec3 vec3(const json::Value &object, const std::string &name) {
  const auto values = json::getDoubleArray(object, name);
  if (values.size() != 3)
    throw std::runtime_error("'" + name + "' must have three components.");
  return {values[0], values[1], values[2]};
}

void readNodes(const std::string &path, ImpactBodyConfig &body) {
  std::ifstream in(path);
  if (!in)
    throw std::runtime_error("Cannot open node file: " + path);
  std::string line;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#')
      continue;
    std::stringstream ss(line);
    std::string cell;
    std::vector<double> v;
    while (std::getline(ss, cell, ','))
      v.push_back(std::stod(cell));
    if (v.size() < 5)
      throw std::runtime_error("Node row needs id,x,y,z,volume: " + path);
    body.nodeId.push_back(static_cast<long long>(v[0]));
    body.position.push_back({v[1], v[2], v[3]});
    if (!(v[4] > 0.0))
      throw std::runtime_error("Node volume must be positive: " + path);
    body.volume.push_back(v[4]);
  }
  if (body.position.empty())
    throw std::runtime_error("Node file is empty: " + path);
}

std::vector<int> readNodeSet(const std::string &path,
                             const std::unordered_map<long long, int> &local) {
  std::ifstream in(path);
  if (!in)
    throw std::runtime_error("Cannot open node set: " + path);
  std::vector<int> out;
  std::string line;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#')
      continue;
    std::stringstream ss(line);
    std::string cell;
    while (std::getline(ss, cell, ',')) {
      if (cell.find_first_not_of(" \t\r") == std::string::npos)
        continue;
      const auto found = local.find(std::stoll(cell));
      if (found == local.end())
        throw std::runtime_error("Node set refers to unknown node id " + cell + ": " + path);
      out.push_back(found->second);
    }
  }
  return out;
}

int stateIndex(const json::Value &object, const std::string &name) {
  // JSON uses 1-based (Fortran) indices; store 0-based.
  return json::getInt(object, name, false, 0) - 1;
}

} // namespace

ImpactCaseConfig loadImpactCase(const std::string &casePath, const std::string &pluginDirectory) {
  const json::Value root = json::loadFile(casePath);
  const std::string base = directoryOf(casePath);
  if (json::getString(root, "schema") != "vumat-pd-impact-1")
    throw std::runtime_error("Impact case schema must be 'vumat-pd-impact-1'.");
  if (json::getString(root, "units") != "SI")
    throw std::runtime_error("Impact case units must be 'SI' (m, kg, s, Pa, K).");

  ImpactCaseConfig config;
  config.name = json::getString(root, "name");
  config.outputDirectory = resolve(base, json::getString(root, "output_directory", false, "output"));

  const auto &pdj = requireObject(root, "pd");
  auto &p = config.pd;
  p.dx = json::getDouble(pdj, "dx");
  p.horizon = json::getDouble(pdj, "horizon");
  p.hourglassCoefficient = json::getDouble(pdj, "hourglass_coefficient");
  p.stabilization = json::getString(pdj, "stabilization", false, "bond_based");
  if (p.stabilization != "bond_based" && p.stabilization != "state_based")
    throw std::runtime_error("pd.stabilization must be 'bond_based' or 'state_based'.");
  p.bulkViscosityQ1 = json::getDouble(pdj, "bulk_viscosity_q1");
  p.bulkViscosityQ2 = json::getDouble(pdj, "bulk_viscosity_q2");
  p.bondFailureStretch = json::getDouble(pdj, "bond_failure_stretch");
  p.bondMaxStretch = json::getDouble(pdj, "bond_max_stretch");
  p.minIntactBonds = json::getInt(pdj, "min_intact_bonds");
  p.shapeTensorTolerance = json::getDouble(pdj, "shape_tensor_tolerance", false, 1e-6);
  p.contactRadius = json::getDouble(pdj, "contact_radius");
  p.contactCoefficient = json::getDouble(pdj, "contact_coefficient");
  p.contactBulkModulus = json::getDouble(pdj, "contact_bulk_modulus");
  if (!(p.dx > 0.0) || !(p.horizon > p.dx) || p.contactRadius < 0.0 || p.minIntactBonds < 3 ||
      !(p.shapeTensorTolerance > 0.0 && p.shapeTensorTolerance < 1.0))
    throw std::runtime_error("Invalid impact PD controls (dx, horizon, contact radius, bonds).");

  const auto &tj = requireObject(root, "time");
  config.time.endTime = json::getDouble(tj, "t_end");
  config.time.dt = json::getDouble(tj, "dt", false, 0.0);
  config.time.dtSafetyFactor = json::getDouble(tj, "dt_safety_factor", false, 0.0);
  config.time.historyInterval = json::getDouble(tj, "history_interval");
  config.time.fieldInterval = json::getDouble(tj, "field_interval", false, 0.0);
  if (!(config.time.dt > 0.0 || config.time.dtSafetyFactor > 0.0) || !(config.time.endTime > 0.0))
    throw std::runtime_error("Impact case needs t_end and either dt or dt_safety_factor.");

  const json::Value *bodies = json::find(root, "bodies");
  if (!bodies || bodies->type != json::Value::Type::Array || bodies->array.empty())
    throw std::runtime_error("Impact case requires a non-empty 'bodies' array.");
  for (const auto &bj : bodies->array) {
    ImpactBodyConfig body;
    body.name = json::getString(bj, "name");
    readNodes(resolve(base, json::getString(bj, "nodes")), body);
    std::unordered_map<long long, int> local;
    for (size_t i = 0; i < body.nodeId.size(); ++i)
      if (!local.emplace(body.nodeId[i], static_cast<int>(i)).second)
        throw std::runtime_error("Duplicate node id in body " + body.name);
    const std::string fixed = json::getString(bj, "fixed_set", false, "");
    if (!fixed.empty())
      body.fixedNodes = readNodeSet(resolve(base, fixed), local);
    const std::string rear = json::getString(bj, "rear_set", false, "");
    if (!rear.empty())
      body.rearNodes = readNodeSet(resolve(base, rear), local);
    body.initialVelocity = vec3(bj, "initial_velocity");
    body.bulkModulus = json::getDouble(bj, "bulk_modulus");
    body.soundSpeed = json::getDouble(bj, "sound_speed");

    const auto &mj = requireObject(bj, "material");
    auto &m = body.material;
    m.name = body.name;
    m.cmname = json::getString(mj, "cmname", false, body.name);
    m.pluginPath = resolve(pluginDirectory, json::getString(mj, "plugin"));
    m.nstatev = json::getInt(mj, "nstatev");
    m.nfieldv = 1;
    m.props = json::getDoubleArray(mj, "props");
    m.density = json::getDouble(mj, "density");
    m.stressFrame = "corotational";
    body.referenceTemperature = json::getDouble(mj, "reference_temperature");
    if (const json::Value *si = json::find(mj, "state_index")) {
      body.stateIndex.eqps = stateIndex(*si, "eqps");
      body.stateIndex.temperature = stateIndex(*si, "temperature");
      body.stateIndex.damage = stateIndex(*si, "damage");
      body.stateIndex.failed = stateIndex(*si, "failed");
      body.stateIndex.pressure = stateIndex(*si, "pressure");
      body.stateIndex.mises = stateIndex(*si, "mises");
    }
    if (!(m.density > 0.0) || !(body.bulkModulus > 0.0) || !(body.soundSpeed > 0.0))
      throw std::runtime_error("Body " + body.name + " needs positive density, bulk modulus, sound speed.");
    config.bodies.push_back(std::move(body));
  }
  return config;
}

} // namespace impact
} // namespace vumat
