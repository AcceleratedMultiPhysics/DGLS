// Section timer of the time step (environment MPS_PROFILE=1, only in TIMING runs): MPS_PROF("name") synchronizes the
// device and adds the wall time since the previous mark to "name". Marks are placed at the end of each part of the step
// (mpsFlow.cpp, mpsLevelSet.cpp); the totals per step are printed with the TIMING line (rank 0 and max over ranks).
// Without MPS_PROFILE the marks cost one branch each.
#pragma once
#include <map>
#include <string>
#include <chrono>
#include <cstdlib>
namespace mpsprof {
  inline bool enabled() { static const bool b = std::getenv("MPS_PROFILE") != nullptr; return b; }
  inline bool& active() { static bool a = false; return a; }
  inline double& last() { static double t = 0.0; return t; }
  inline std::map<std::string, double>& acc() { static std::map<std::string, double> m; return m; }
  inline double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
}
#define MPS_PROF(name) do { if (mpsprof::enabled() && mpsprof::active()) { platform.device.finish(); \
  const double _t = mpsprof::now(); mpsprof::acc()[name] += _t - mpsprof::last(); mpsprof::last() = _t; } } while (0)
