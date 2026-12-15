#pragma once

// Multi-body impact case for the correspondence PD host (SI units throughout).
// See docs/impact.md for the JSON schema and the numerical choices.

#include "PdTypes.hpp"
#include "VumatTypes.hpp"

#include <string>
#include <vector>

namespace vumat {
namespace impact {

struct ImpactPdControls {
  double dx = 0.0;                    // m, nominal node spacing
  double horizon = 0.0;               // m
  double hourglassCoefficient = 0.0;  // multiplies 18K/(pi delta^4) or 18K/(pi delta^5)
  // "bond_based": Peridigm 'Bond Based' (Littlewood) force along the deformed bond;
  // "state_based": Peridigm 'State Based' (Silling 2017) force on the full
  // non-uniform deformation vector Y - F xi.
  std::string stabilization = "bond_based";
  double bulkViscosityQ1 = 1.5;       // quadratic artificial viscosity
  double bulkViscosityQ2 = 0.06;      // linear artificial viscosity
  double bondFailureStretch = 0.05;   // break bond when an end point failed and stretch > this
  double bondMaxStretch = 1.0;        // break any bond beyond this stretch
  int minIntactBonds = 6;             // fewer intact bonds -> node detached (contact only)
  double shapeTensorTolerance = 1e-6; // det(K) / (tr K / 3)^3 below this -> node detached
  double contactRadius = 0.0;         // m
  double contactCoefficient = 15.0;   // multiplies 18K_c/(pi delta^4)
  double contactBulkModulus = 0.0;    // Pa
};

struct ImpactTimeControls {
  double endTime = 0.0;
  double dt = 0.0;               // used when dtSafetyFactor <= 0
  double dtSafetyFactor = 0.0;   // > 0: dt = factor * Silling-Askari critical step
  double historyInterval = 0.0;
  double fieldInterval = 0.0;  // <= 0 disables field output
};

struct ImpactStateIndex {
  // 0-based indices into the VUMAT state vector; -1 when not provided.
  int eqps = -1, temperature = -1, damage = -1, failed = -1, pressure = -1, mises = -1;
};

struct ImpactBodyConfig {
  std::string name;
  std::vector<pd::Vec3> position;  // reference coordinates, m
  std::vector<double> volume;      // m^3
  std::vector<long long> nodeId;
  std::vector<int> fixedNodes;     // local indices
  std::vector<int> rearNodes;      // local indices
  pd::Vec3 initialVelocity{0.0, 0.0, 0.0};
  double bulkModulus = 0.0;        // Pa, used for hourglass stiffness
  double soundSpeed = 0.0;         // m/s, used for artificial viscosity
  double referenceTemperature = 293.0;
  VumatMaterialConfig material;    // density = reference density, kg/m^3
  ImpactStateIndex stateIndex;
};

struct ImpactCaseConfig {
  std::string name;
  std::string outputDirectory;
  ImpactPdControls pd;
  ImpactTimeControls time;
  std::vector<ImpactBodyConfig> bodies;
};

ImpactCaseConfig loadImpactCase(const std::string &casePath, const std::string &pluginDirectory);

int runImpactCase(const ImpactCaseConfig &config, long long maxSteps = -1);

} // namespace impact
} // namespace vumat
