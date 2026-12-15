// Module: impact. Explicit multi-body correspondence PD host for impact.
//
// Reuses the library's VUMAT coupling (VumatPdCorrespondenceMaterial:
// corotational kinematics + block VUMAT calls) and adds what the tensile host
// does not have: several bodies with separate neighbourhoods, initial
// velocities, node-set constraints, bond breakage driven by the material's
// failure flag, zero-energy (hourglass) control, artificial bulk viscosity and
// short-range contact.  Units: SI.  Algorithm per step (velocity Verlet):
//   v += a dt/2; u += v dt; [constraints]
//   bonds: break by stretch / failure; K_i and F_i from intact bonds
//   VUMAT update -> spatial Cauchy stress; add artificial viscosity -q I
//   correspondence force + hourglass force; contact force
//   a = f / rho0; v += a dt/2; [constraints]
#include "ImpactCase.hpp"
#include "VumatPdCorrespondenceMaterial.hpp"
#include "PdCorrespondenceSkeleton.hpp"

#include <algorithm>
#include <chrono>
#include <climits>
#include <sstream>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <stdexcept>

namespace vumat {
namespace impact {
namespace {

using pd::Tensor3;
using pd::Vec3;
constexpr double kPi = 3.141592653589793238462643383279502884;

inline Vec3 sub(const Vec3 &a, const Vec3 &b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
inline double dot(const Vec3 &a, const Vec3 &b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
inline Vec3 mul(const Tensor3 &t, const Vec3 &x) {
  return {t[0] * x[0] + t[1] * x[1] + t[2] * x[2], t[3] * x[0] + t[4] * x[1] + t[5] * x[2],
          t[6] * x[0] + t[7] * x[1] + t[8] * x[2]};
}
inline Tensor3 mul(const Tensor3 &a, const Tensor3 &b) {
  Tensor3 c{};
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      for (int k = 0; k < 3; ++k)
        c[3 * i + j] += a[3 * i + k] * b[3 * k + j];
  return c;
}
inline double det(const Tensor3 &a) {
  return a[0] * (a[4] * a[8] - a[5] * a[7]) - a[1] * (a[3] * a[8] - a[5] * a[6]) +
         a[2] * (a[3] * a[7] - a[4] * a[6]);
}
inline Tensor3 inv(const Tensor3 &a, double d) {
  return {(a[4] * a[8] - a[5] * a[7]) / d, -(a[1] * a[8] - a[2] * a[7]) / d,
          (a[1] * a[5] - a[2] * a[4]) / d, -(a[3] * a[8] - a[5] * a[6]) / d,
          (a[0] * a[8] - a[2] * a[6]) / d, -(a[0] * a[5] - a[2] * a[3]) / d,
          (a[3] * a[7] - a[4] * a[6]) / d, -(a[0] * a[7] - a[1] * a[6]) / d,
          (a[0] * a[4] - a[1] * a[3]) / d};
}
inline Tensor3 transpose(const Tensor3 &a) {
  return {a[0], a[3], a[6], a[1], a[4], a[7], a[2], a[5], a[8]};
}
const Tensor3 kIdentity{1, 0, 0, 0, 1, 0, 0, 0, 1};

struct Body {
  const ImpactBodyConfig *cfg = nullptr;
  size_t n = 0;
  double rho0 = 0.0, hgStiffness = 0.0;
  std::vector<double> mass;
  std::vector<std::vector<int>> nbr;
  std::vector<std::vector<char>> intact;
  std::vector<int> initialBonds, lastIntact;
  long long rereferenced = 0;
  std::vector<char> fixed, detached, failed;
  std::vector<Vec3> u, v, f, fhg, fc;
  std::vector<Tensor3> F, Kinv, forceMap;
  std::vector<double> Jold, viscousQ, viscousWork;
  std::unique_ptr<pd::VumatPdCorrespondenceMaterial> material;
  pd::MaterialState mstate;
  int rearCentre = -1;
};

Vec3 current(const Body &b, size_t i) {
  const auto &x = b.cfg->position[i];
  return {x[0] + b.u[i][0], x[1] + b.u[i][1], x[2] + b.u[i][2]};
}

double stateValue(const Body &b, size_t i, int index) {
  return index >= 0 ? b.mstate.vumatStateN[i][static_cast<size_t>(index)] : 0.0;
}

struct Energies {
  double viscous = 0.0, hourglass = 0.0, contact = 0.0;
};

class ImpactSolver {
public:
  explicit ImpactSolver(const ImpactCaseConfig &cfg) : cfg_(cfg) {
    const auto &p = cfg_.pd;
    contactStiffness_ =
        p.contactCoefficient * 18.0 * p.contactBulkModulus / (kPi * std::pow(p.horizon, 4));
    for (const auto &bc : cfg_.bodies) {
      Body b;
      b.cfg = &bc;
      b.n = bc.position.size();
      b.rho0 = bc.material.density;
      b.hgStiffness = p.hourglassCoefficient * 18.0 * bc.bulkModulus /
                      (kPi * std::pow(p.horizon, p.stabilization == "state_based" ? 5 : 4));
      b.mass.resize(b.n);
      for (size_t i = 0; i < b.n; ++i)
        b.mass[i] = b.rho0 * bc.volume[i];
      b.nbr = pd::buildNeighborList(bc.position, p.horizon);
      b.intact.resize(b.n);
      b.initialBonds.resize(b.n);
      for (size_t i = 0; i < b.n; ++i) {
        b.intact[i].assign(b.nbr[i].size(), 1);
        b.initialBonds[i] = static_cast<int>(b.nbr[i].size());
        b.lastIntact.push_back(b.initialBonds[i]);
      }
      b.fixed.assign(b.n, 0);
      for (int i : bc.fixedNodes)
        b.fixed[static_cast<size_t>(i)] = 1;
      b.detached.assign(b.n, 0);
      b.failed.assign(b.n, 0);
      b.u.assign(b.n, {0, 0, 0});
      b.v.assign(b.n, bc.initialVelocity);
      for (size_t i = 0; i < b.n; ++i)
        if (b.fixed[i])
          b.v[i] = {0, 0, 0};
      b.f.assign(b.n, {0, 0, 0});
      b.fhg.assign(b.n, {0, 0, 0});
      b.fc.assign(b.n, {0, 0, 0});
      b.viscousWork.assign(b.n, 0.0);
      b.F.assign(b.n, kIdentity);
      b.Kinv.assign(b.n, kIdentity);
      b.forceMap.assign(b.n, Tensor3{});
      b.Jold.assign(b.n, 1.0);
      b.viscousQ.assign(b.n, 0.0);
      pd::VumatPdCorrespondenceConfig mc;
      mc.material = bc.material;
      mc.charLength = p.dx;
      mc.referenceTemperature = bc.referenceTemperature;
      b.material = std::make_unique<pd::VumatPdCorrespondenceMaterial>(mc);
      b.material->initialize(b.F, b.mstate);
      double best = 1e300;
      for (int i : bc.rearNodes) {
        const auto &x = bc.position[static_cast<size_t>(i)];
        const double r = x[0] * x[0] + x[1] * x[1];
        if (r < best) {
          best = r;
          b.rearCentre = i;
        }
      }
      bodies_.push_back(std::move(b));
    }
    stateBased_ = p.stabilization == "state_based";
    // Silling & Askari (2005) critical step, as in Peridigm and CabanaPD:
    // dt_i = sqrt(2 rho / sum_j V_j c / |xi|), c = 18 K / (pi delta^4); minimum over nodes.
    dtCritical_ = 1e300;
    for (const auto &b : bodies_) {
      const double c = 18.0 * b.cfg->bulkModulus / (kPi * std::pow(p.horizon, 4));
      for (size_t i = 0; i < b.n; ++i) {
        double sum = 0.0;
        for (int jj : b.nbr[i]) {
          const size_t j = static_cast<size_t>(jj);
          const Vec3 xi = sub(b.cfg->position[j], b.cfg->position[i]);
          sum += b.cfg->volume[j] * c / std::sqrt(dot(xi, xi));
        }
        if (sum > 0.0)
          dtCritical_ = std::min(dtCritical_, std::sqrt(2.0 * b.rho0 / sum));
      }
    }
    dt_ = cfg_.time.dtSafetyFactor > 0.0 ? cfg_.time.dtSafetyFactor * dtCritical_ : cfg_.time.dt;
    std::cout << "critical dt (Silling-Askari) = " << dtCritical_ << " s, using dt = " << dt_ << " s\n";
  }

  int run(long long maxSteps) {
    namespace fs = std::filesystem;
    fs::create_directories(cfg_.outputDirectory);
    const double dt = dt_;
    const long long steps =
        std::min(maxSteps < 0 ? LLONG_MAX : maxSteps,
                 static_cast<long long>(std::ceil(cfg_.time.endTime / dt - 1e-9)));
    writeMeta(steps);
    std::ofstream hist(cfg_.outputDirectory + "/history.csv");
    writeHistoryHeader(hist);

    computeForces(0.0, dt);  // t = 0: initialises VUMAT state, contact only
    initialEnergy_ = totalEnergy();
    double nextHistory = 0.0, nextField = 0.0;
    int fieldCount = 0;
    double t = 0.0;
    const auto wall0 = std::chrono::steady_clock::now();
    for (long long step = 0; step <= steps; ++step) {
      if (t >= nextHistory - 1e-15 || step == steps) {
        writeHistory(hist, t);
        nextHistory += cfg_.time.historyInterval;
      }
      if (cfg_.time.fieldInterval > 0.0 && (t >= nextField - 1e-15 || step == steps)) {
        writeField(fieldCount++, t);
        nextField += cfg_.time.fieldInterval;
      }
      if (step == steps)
        break;
      advance(t, dt);
      t += dt;
      if (step % std::max<long long>(1, steps / 20) == 0) {
        const double wall =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - wall0).count();
        std::cout << "step " << step + 1 << "/" << steps << "  t=" << std::scientific
                  << std::setprecision(3) << t << " s  wall=" << std::fixed
                  << std::setprecision(1) << wall << " s" << std::endl;
      }
    }
    std::cout << "Normal termination at t=" << std::scientific << t << " s\n";
    return 0;
  }

private:
  void advance(double t, double dt) {
    for (auto &b : bodies_) {
#pragma omp parallel for schedule(static)
      for (size_t i = 0; i < b.n; ++i) {
        if (b.fixed[i])
          continue;
        for (int d = 0; d < 3; ++d) {
          b.v[i][d] += 0.5 * dt * b.f[i][d] / b.rho0;
          b.u[i][d] += dt * b.v[i][d];
        }
      }
    }
    computeForces(t + dt, dt);
    for (auto &b : bodies_) {
#pragma omp parallel for schedule(static)
      for (size_t i = 0; i < b.n; ++i) {
        if (b.fixed[i])
          continue;
        for (int d = 0; d < 3; ++d)
          b.v[i][d] += 0.5 * dt * b.f[i][d] / b.rho0;
      }
    }
    // Mechanism energies use the mid-step velocity estimate (end-of-step v).
    accumulatePower(dt);
  }

  void updateBonds(Body &b) {
    const auto &p = cfg_.pd;
#pragma omp parallel for schedule(dynamic, 256)
    for (size_t i = 0; i < b.n; ++i) {
      const Vec3 yi = current(b, i);
      for (size_t k = 0; k < b.nbr[i].size(); ++k) {
        if (!b.intact[i][k])
          continue;
        const size_t j = static_cast<size_t>(b.nbr[i][k]);
        if (b.detached[i] || b.detached[j]) {
          b.intact[i][k] = 0;
          continue;
        }
        const Vec3 xi = sub(b.cfg->position[j], b.cfg->position[i]);
        const Vec3 Y = sub(current(b, j), yi);
        const double s = std::sqrt(dot(Y, Y) / dot(xi, xi)) - 1.0;
        if (s > p.bondMaxStretch || ((b.failed[i] || b.failed[j]) && s > p.bondFailureStretch))
          b.intact[i][k] = 0;
      }
    }
  }

  void kinematics(Body &b) {
    const int minBonds = cfg_.pd.minIntactBonds;
    const double kTol = cfg_.pd.shapeTensorTolerance;
#pragma omp parallel for schedule(dynamic, 256)
    for (size_t i = 0; i < b.n; ++i) {
      if (b.detached[i])
        continue;
      Tensor3 K{}, N{};
      int count = 0;
      const Vec3 yi = current(b, i);
      for (size_t k = 0; k < b.nbr[i].size(); ++k) {
        if (!b.intact[i][k])
          continue;
        const size_t j = static_cast<size_t>(b.nbr[i][k]);
        const Vec3 xi = sub(b.cfg->position[j], b.cfg->position[i]);
        const Vec3 Y = sub(current(b, j), yi);
        const double vj = b.cfg->volume[j];
        for (int r = 0; r < 3; ++r)
          for (int c = 0; c < 3; ++c) {
            K[3 * r + c] += vj * xi[r] * xi[c];
            N[3 * r + c] += vj * Y[r] * xi[c];
          }
        ++count;
      }
      const double dK = det(K);
      const double scale = std::pow((K[0] + K[4] + K[8]) / 3.0, 3);
      if (count < minBonds || !(dK > kTol * scale)) {
        b.detached[i] = 1;  // F frozen at its last value; no stress, contact only
        continue;
      }
      b.Kinv[i] = inv(K, dK);
      const Tensor3 Fi = mul(N, b.Kinv[i]);
      const double J = det(Fi);
      if (!(J > 0.05) || J > 20.0) {
        b.detached[i] = 1;
        continue;
      }
      b.F[i] = Fi;
      if (count != b.lastIntact[i]) {
        // Bond loss changes K_i and makes F_i jump.  That jump is not a
        // deformation: re-reference the material's previous F and the
        // viscosity's previous J so the jump produces no strain increment
        // and no artificial-viscosity work.
        b.mstate.deformationGradientN[i] = Fi;
        b.Jold[i] = J;
        b.lastIntact[i] = count;
#pragma omp atomic
        ++b.rereferenced;
      }
    }
  }

  void stressAndForce(Body &b, double t, double dt, bool initial) {
    const auto &p = cfg_.pd;
    const auto *si = &b.cfg->stateIndex;
    // F of detached nodes stays frozen -> zero strain increment for the VUMAT.
    const auto result = b.material->update(b.F, b.mstate, dt, t, t);
#pragma omp parallel for schedule(static)
    for (size_t i = 0; i < b.n; ++i) {
      if (si->failed >= 0 && stateValue(b, i, si->failed) >= 1.0)
        b.failed[i] = 1;
      b.viscousWork[i] = 0.0;
      if (b.detached[i]) {
        b.forceMap[i] = Tensor3{};
        b.viscousQ[i] = 0.0;
        continue;
      }
      Tensor3 sigma = result.rawStress[i];
      const double J = det(b.F[i]);
      double q = 0.0;
      if (!initial) {
        const double trD = (J - b.Jold[i]) / (0.5 * (J + b.Jold[i]) * dt);
        if (trD < 0.0) {
          const double rho = b.rho0 / J;
          q = rho * p.dx * (p.bulkViscosityQ1 * p.dx * trD * trD - p.bulkViscosityQ2 * b.cfg->soundSpeed * trD);
        }
      }
      if (q > 0.0)
        b.viscousWork[i] = q * (b.Jold[i] - J) * b.cfg->volume[i];  // J, dissipated
      b.Jold[i] = J;
      b.viscousQ[i] = q;
      sigma[0] -= q;
      sigma[4] -= q;
      sigma[8] -= q;
      // First Piola P = J sigma F^-T, force map P K^-1.
      const Tensor3 Finv = inv(b.F[i], J);
      Tensor3 P = mul(sigma, transpose(Finv));
      for (double &x : P)
        x *= J;
      b.forceMap[i] = mul(P, b.Kinv[i]);
    }

#pragma omp parallel for schedule(dynamic, 256)
    for (size_t i = 0; i < b.n; ++i) {
      Vec3 fi{0, 0, 0}, fh{0, 0, 0};
      if (!b.detached[i]) {
        const Vec3 yi = current(b, i);
        for (size_t k = 0; k < b.nbr[i].size(); ++k) {
          if (!b.intact[i][k])
            continue;
          const size_t j = static_cast<size_t>(b.nbr[i][k]);
          if (b.detached[j])
            continue;
          const Vec3 xi = sub(b.cfg->position[j], b.cfg->position[i]);
          const Vec3 Y = sub(current(b, j), yi);
          const double vj = b.cfg->volume[j];
          const Vec3 ti = mul(b.forceMap[i], xi);
          const Vec3 tj = mul(b.forceMap[j], xi);  // = -T_j<-xi>
          // Hourglass: penalise the part of the bond not represented by F.
          const Vec3 Fi_xi = mul(b.F[i], xi), Fj_xi = mul(b.F[j], xi);
          const Vec3 zdiff{2 * Y[0] - Fi_xi[0] - Fj_xi[0], 2 * Y[1] - Fi_xi[1] - Fj_xi[1],
                           2 * Y[2] - Fi_xi[2] - Fj_xi[2]};
          Vec3 hgf{0, 0, 0};
          if (stateBased_) {
            // Peridigm 'State Based' (Silling 2017): C 18K/(pi delta^5) (2Y - (Fi+Fj) xi)
            for (int d = 0; d < 3; ++d)
              hgf[d] = b.hgStiffness * zdiff[d];
          } else {
            // Peridigm 'Bond Based': C 18K/(pi delta^4) ((2Y - (Fi+Fj) xi) . e) / |xi| e
            const double yl = std::sqrt(dot(Y, Y));
            if (yl > 0.0) {
              const Vec3 e{Y[0] / yl, Y[1] / yl, Y[2] / yl};
              const double hg = b.hgStiffness * dot(zdiff, e) / std::sqrt(dot(xi, xi));
              hgf = {hg * e[0], hg * e[1], hg * e[2]};
            }
          }
          for (int d = 0; d < 3; ++d) {
            fi[d] += (ti[d] + tj[d] + hgf[d]) * vj;
            fh[d] += hgf[d] * vj;
          }
        }
      }
      b.f[i] = fi;
      b.fhg[i] = fh;
      b.fc[i] = {0, 0, 0};
    }
  }

  void contact() {
    const auto &p = cfg_.pd;
    if (p.contactRadius <= 0.0 || contactStiffness_ <= 0.0)
      return;
    // Global cell list over all nodes of all bodies.
    struct Entry {
      std::int64_t key;
      int body;
      int index;
    };
    const double h = p.contactRadius;
    auto keyOf = [h](const Vec3 &x, long long ox, long long oy, long long oz) {
      const long long a = static_cast<long long>(std::floor(x[0] / h)) + ox + (1 << 20);
      const long long b = static_cast<long long>(std::floor(x[1] / h)) + oy + (1 << 20);
      const long long c = static_cast<long long>(std::floor(x[2] / h)) + oz + (1 << 20);
      return (a << 42) | (b << 21) | c;
    };
    std::vector<Entry> entries;
    std::vector<Vec3> pos;
    for (int bi = 0; bi < static_cast<int>(bodies_.size()); ++bi) {
      const auto &b = bodies_[static_cast<size_t>(bi)];
      for (size_t i = 0; i < b.n; ++i)
        entries.push_back({0, bi, static_cast<int>(i)});
    }
    pos.resize(entries.size());
#pragma omp parallel for schedule(static)
    for (size_t e = 0; e < entries.size(); ++e) {
      pos[e] = current(bodies_[static_cast<size_t>(entries[e].body)], static_cast<size_t>(entries[e].index));
      entries[e].key = keyOf(pos[e], 0, 0, 0);
    }
    std::vector<size_t> order(entries.size());
    for (size_t e = 0; e < order.size(); ++e)
      order[e] = e;
    std::sort(order.begin(), order.end(),
              [&](size_t a, size_t b) { return entries[a].key < entries[b].key; });
    std::vector<std::int64_t> sortedKeys(order.size());
    for (size_t e = 0; e < order.size(); ++e)
      sortedKeys[e] = entries[order[e]].key;

#pragma omp parallel for schedule(dynamic, 512)
    for (size_t e = 0; e < entries.size(); ++e) {
      const auto &me = entries[e];
      Body &bi = bodies_[static_cast<size_t>(me.body)];
      const size_t i = static_cast<size_t>(me.index);
      const Vec3 yi = pos[e];
      Vec3 fc{0, 0, 0};
      for (long long ox = -1; ox <= 1; ++ox)
        for (long long oy = -1; oy <= 1; ++oy)
          for (long long oz = -1; oz <= 1; ++oz) {
            const auto key = keyOf(yi, ox, oy, oz);
            auto it = std::lower_bound(sortedKeys.begin(), sortedKeys.end(), key);
            for (; it != sortedKeys.end() && *it == key; ++it) {
              const size_t o = order[static_cast<size_t>(it - sortedKeys.begin())];
              if (o == e)
                continue;
              const auto &other = entries[o];
              const Vec3 d = sub(pos[o], yi);
              const double r = std::sqrt(dot(d, d));
              if (r >= h || r <= 0.0)
                continue;
              // Same-body pairs from the reference neighbourhood never contact,
              // broken or not: a compressed pair whose bond breaks would
              // otherwise act as a released pre-loaded spring.
              if (other.body == me.body && referenceNeighbours(bi, i, static_cast<size_t>(other.index)))
                continue;
              const Body &bj = bodies_[static_cast<size_t>(other.body)];
              const double mag = contactStiffness_ * (h - r) / p.horizon *
                                 bj.cfg->volume[static_cast<size_t>(other.index)];
              for (int c = 0; c < 3; ++c)
                fc[c] -= mag * d[c] / r;
            }
          }
      for (int c = 0; c < 3; ++c) {
        bi.f[i][c] += fc[c];
        bi.fc[i][c] = fc[c];
      }
    }
  }

  static bool referenceNeighbours(const Body &b, size_t i, size_t j) {
    const auto &list = b.nbr[i];
    return std::binary_search(list.begin(), list.end(), static_cast<int>(j));
  }

  void computeForces(double t, double dt) {
    for (auto &b : bodies_) {
      updateBonds(b);
      kinematics(b);
      stressAndForce(b, t, dt, t == 0.0);
    }
    contact();
    for (auto &b : bodies_)
      for (size_t i = 0; i < b.n; ++i)
        for (int d = 0; d < 3; ++d)
          if (!std::isfinite(b.f[i][d]))
            throw std::runtime_error("Non-finite force in body " + b.cfg->name + " at node id " +
                                     std::to_string(b.cfg->nodeId[i]) + ", t=" + std::to_string(t));
  }

  // Energy bookkeeping: viscous dissipation q*(-trD)*V and the work of the
  // non-material forces are integrated from end-of-step quantities; internal
  // energy comes from the VUMAT (e in J/kg).  The balance is a diagnostic.
  void accumulatePower(double dt) {
    double visc = 0.0, hg = 0.0, con = 0.0;
    for (auto &b : bodies_)
      for (size_t i = 0; i < b.n; ++i) {
        visc += b.viscousWork[i];
        const double vol = b.cfg->volume[i];
        hg -= dot(b.fhg[i], b.v[i]) * vol * dt;
        con -= dot(b.fc[i], b.v[i]) * vol * dt;
      }
    energies_.viscous += visc;
    energies_.hourglass += hg;
    energies_.contact += con;
  }

  double kinetic(const Body &b) const {
    double ke = 0.0;
    for (size_t i = 0; i < b.n; ++i)
      ke += 0.5 * b.mass[i] * dot(b.v[i], b.v[i]);
    return ke;
  }
  double internal(const Body &b) const {
    double ie = 0.0;
    for (size_t i = 0; i < b.n; ++i)
      ie += b.mass[i] * b.mstate.internalEnergyN[i];
    return ie;
  }
  double plastic(const Body &b) const {
    double w = 0.0;
    for (size_t i = 0; i < b.n; ++i)
      w += b.mass[i] * b.mstate.inelasticEnergyN[i];
    return w;
  }
  double totalEnergy() const {
    double e = energies_.viscous + energies_.hourglass + energies_.contact;
    for (const auto &b : bodies_)
      e += kinetic(b) + internal(b);
    return e;
  }

  void writeHistoryHeader(std::ofstream &out) const {
    out << "time_s";
    for (const auto &b : bodies_) {
      const std::string n = b.cfg->name;
      out << ',' << n << "_vz_mean_m_per_s," << n << "_pz_kg_m_per_s," << n << "_KE_J," << n
          << "_IE_J," << n << "_plastic_work_J," << n << "_failed_nodes," << n << "_detached_nodes,"
          << n << "_broken_bond_fraction";
      if (b.rearCentre >= 0)
        out << ',' << n << "_rear_centre_uz_m," << n << "_rear_centre_vz_m_per_s," << n
            << "_rear_max_abs_uz_m";
    }
    out << ",viscous_J,hourglass_J,contact_J,total_J,energy_error_rel\n";
  }

  void writeHistory(std::ofstream &out, double t) const {
    out << std::scientific << std::setprecision(8) << t;
    for (const auto &b : bodies_) {
      double m = 0.0, pz = 0.0;
      long long failed = 0, detached = 0, broken = 0, total = 0;
      for (size_t i = 0; i < b.n; ++i) {
        m += b.mass[i];
        pz += b.mass[i] * b.v[i][2];
        failed += b.failed[i];
        detached += b.detached[i];
        for (char c : b.intact[i])
          broken += c ? 0 : 1;
        total += static_cast<long long>(b.intact[i].size());
      }
      out << ',' << pz / m << ',' << pz << ',' << kinetic(b) << ',' << internal(b) << ','
          << plastic(b) << ',' << failed << ',' << detached << ','
          << (total ? static_cast<double>(broken) / total : 0.0);
      if (b.rearCentre >= 0) {
        double umax = 0.0;
        for (int i : b.cfg->rearNodes)
          umax = std::max(umax, std::abs(b.u[static_cast<size_t>(i)][2]));
        const size_t c = static_cast<size_t>(b.rearCentre);
        out << ',' << b.u[c][2] << ',' << b.v[c][2] << ',' << umax;
      }
    }
    const double total = totalEnergy();
    out << ',' << energies_.viscous << ',' << energies_.hourglass << ',' << energies_.contact
        << ',' << total << ','
        << (initialEnergy_ > 0 ? (total - initialEnergy_) / initialEnergy_ : 0.0) << '\n';
    out.flush();
  }

  // Legacy VTK, binary big-endian float32, one POLYDATA file per frame.
  void writeField(int frame, double t) const {
    std::ostringstream name;
    name << cfg_.outputDirectory << "/field_" << std::setw(4) << std::setfill('0') << frame << ".vtk";
    std::ofstream out(name.str(), std::ios::binary);
    size_t n = 0;
    for (const auto &b : bodies_)
      n += b.n;
    out << "# vtk DataFile Version 3.0\nVUMAT-PD impact t=" << std::scientific << t
        << "\nBINARY\nDATASET POLYDATA\nPOINTS " << n << " float\n";
    auto put = [&out](float x) {
      std::uint32_t w;
      std::memcpy(&w, &x, 4);
      w = (w >> 24) | ((w >> 8) & 0xFF00u) | ((w << 8) & 0xFF0000u) | (w << 24);
      out.write(reinterpret_cast<const char *>(&w), 4);
    };
    for (const auto &b : bodies_)
      for (size_t i = 0; i < b.n; ++i) {
        const Vec3 y = current(b, i);
        put(static_cast<float>(y[0]));
        put(static_cast<float>(y[1]));
        put(static_cast<float>(y[2]));
      }
    out << "\nPOINT_DATA " << n << "\n";
    auto scalar = [&](const char *label, auto value) {
      out << "SCALARS " << label << " float 1\nLOOKUP_TABLE default\n";
      for (size_t bi = 0; bi < bodies_.size(); ++bi)
        for (size_t i = 0; i < bodies_[bi].n; ++i)
          put(static_cast<float>(value(bodies_[bi], bi, i)));
      out << "\n";
    };
    scalar("body", [](const Body &, size_t bi, size_t) { return static_cast<double>(bi); });
    scalar("bond_damage", [](const Body &b, size_t, size_t i) {
      int ok = 0;
      for (char c : b.intact[i])
        ok += c;
      return b.initialBonds[i] ? 1.0 - static_cast<double>(ok) / b.initialBonds[i] : 0.0;
    });
    scalar("failed", [](const Body &b, size_t, size_t i) { return double(b.failed[i]); });
    scalar("detached", [](const Body &b, size_t, size_t i) { return double(b.detached[i]); });
    scalar("eqps", [](const Body &b, size_t, size_t i) { return stateValue(b, i, b.cfg->stateIndex.eqps); });
    scalar("temperature", [](const Body &b, size_t, size_t i) {
      return stateValue(b, i, b.cfg->stateIndex.temperature);
    });
    scalar("jc_damage", [](const Body &b, size_t, size_t i) { return stateValue(b, i, b.cfg->stateIndex.damage); });
    scalar("pressure", [](const Body &b, size_t, size_t i) { return stateValue(b, i, b.cfg->stateIndex.pressure); });
    scalar("mises", [](const Body &b, size_t, size_t i) { return stateValue(b, i, b.cfg->stateIndex.mises); });
    scalar("specific_energy", [](const Body &b, size_t, size_t i) { return b.mstate.internalEnergyN[i]; });
    scalar("J", [](const Body &b, size_t, size_t i) { return det(b.F[i]); });
    scalar("intact_bonds", [](const Body &b, size_t, size_t i) { return double(b.lastIntact[i]); });
    out << "VECTORS velocity float\n";
    for (const auto &b : bodies_)
      for (size_t i = 0; i < b.n; ++i)
        for (int d = 0; d < 3; ++d)
          put(static_cast<float>(b.v[i][d]));
    out << "\nVECTORS displacement float\n";
    for (const auto &b : bodies_)
      for (size_t i = 0; i < b.n; ++i)
        for (int d = 0; d < 3; ++d)
          put(static_cast<float>(b.u[i][d]));
    out << "\n";
  }

  void writeMeta(long long steps) const {
    std::ofstream out(cfg_.outputDirectory + "/run_meta.json");
    out << std::setprecision(10) << "{\n  \"case\": \"" << cfg_.name << "\",\n  \"units\": \"SI\",\n"
        << "  \"dt\": " << dt_ << ",\n  \"dt_critical_silling_askari\": " << dtCritical_
        << ",\n  \"stabilization\": \"" << cfg_.pd.stabilization << "\",\n  \"steps\": " << steps << ",\n  \"t_end\": "
        << cfg_.time.endTime << ",\n  \"horizon\": " << cfg_.pd.horizon << ",\n  \"bodies\": [";
    for (size_t bi = 0; bi < bodies_.size(); ++bi) {
      const auto &b = bodies_[bi];
      size_t bonds = 0;
      for (const auto &l : b.nbr)
        bonds += l.size();
      out << (bi ? ", " : "") << "{\"name\": \"" << b.cfg->name << "\", \"nodes\": " << b.n
          << ", \"mean_bonds\": " << static_cast<double>(bonds) / b.n
          << ", \"fixed\": " << b.cfg->fixedNodes.size() << "}";
    }
    out << "]\n}\n";
  }

  const ImpactCaseConfig &cfg_;
  std::vector<Body> bodies_;
  double dt_ = 0.0, dtCritical_ = 0.0;
  bool stateBased_ = false;
  double contactStiffness_ = 0.0;
  double initialEnergy_ = 0.0;
  Energies energies_;
};

} // namespace

int runImpactCase(const ImpactCaseConfig &config, long long maxSteps) {
  ImpactSolver solver(config);
  return solver.run(maxSteps);
}

} // namespace impact
} // namespace vumat
