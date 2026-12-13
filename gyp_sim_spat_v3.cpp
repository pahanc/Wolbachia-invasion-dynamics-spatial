// gyp_sim_spat_v3.cpp
//
// gyp_sim_spat_v2.cpp with two corrections to the larval model. Unlike v2, its results differ
// from those of the original gyp_sim_spat.cpp (P. A. Hancock, 12/05/2019), the spatial model of
// Aedes aegypti - Wolbachia dynamics in Hancock et al. 2019, "Predicting the spatial dynamics of
// Wolbachia infections in Aedes aegypti arbovirus vector populations in heterogeneous
// landscapes", Journal of Applied Ecology.
//
//   Build: g++ -O2 -std=c++17 gyp_sim_spat_v3.cpp -o gyp_sim_spat_v3 -lgsl -lgslcblas
//   Run:   ./gyp_sim_spat_v3 < gyp_sim_spat_inits.txt
//
// Model corrections in v3 (marked FIX in the code)
//  1. Larval numbers can no longer go negative. Emergence is worked out from yesterday's larvae
//     but taken from today's survivors; the original capped it at yesterday's larvae, so when a
//     cohort's last larvae emerged more left than had survived. It is now capped at today's
//     survivors.
//  2. Larvae are no longer silently deleted when a cohort slot is reused. Each house now has 56
//     cohort slots instead of 28, so a slot is reused about 130 days after its hatch date rather
//     than 65. Any larvae still left in a slot when it is reused are counted and reported at the
//     end of the run.
//  3. (No change: fecundity is eggs per laying female per cohort, a definition rather than an error.)
//  4. A cohort's emergence on the previous day is counted once, not twice, in the density used to
//     set its development time.
//  5. The development time == 1 special case now applies to low quality houses as presumably
//     intended (the original tested habitat class 2 twice). With the current parameters the mean
//     is never exactly 1, so this has no effect on results.
//  6. Early in the run, the crowding average divides by the number of days available rather than
//     by 21, and the end-of-run emergence adjustment uses floating-point division (never reached
//     with hdate3.txt).
//  7. The daily emergence probability is the gamma hazard computed directly from the current
//     development-time distribution, (F(a) - F(a-1)) / (1 - F(a-1)). The original divided
//     F(a) - F(a-1) by a running "not yet emerged" probability that drifted from 1 - F(a-1)
//     whenever emergence was blocked or the distribution was re-estimated, so larvae that had
//     missed their development days never emerged.
//
// Still open: the hazard is applied to yesterday's larvae but the emerging larvae are taken from
// today's survivors, so the effective share of survivors emerging is hazard / larval survival.
// A consistent order (survive then emerge, or emerge then survive) is a modelling choice.
//
// Everything below describes v2, and applies to v3 except where the corrections above differ.
//
// Inputs and output files are the same as in gyp_sim_spat.cpp. Only GSL is needed (Rmath was
// included in the original but never used).
//
// Main changes from the original
//  * Structure: constants, parameters, landscape and simulation state are grouped instead of being
//    globals; the 1,000-line Lhood_dt() is split into one function per model step; the neighbour
//    tables are built from the grid geometry (the original hand-written tables are exactly the
//    8-cell neighbourhood); unused variables, arrays and commented-out code are gone.
//  * Speed:
//    - neighbour tables are no longer copied on every dispersal call (they were passed by value,
//      about a million heap allocations a day);
//    - only the history each quantity actually needs is stored (6 days for ovipositing adults
//      instead of 65), and histories are ring buffers, so ageing them by a day is O(1) per row;
//    - empty houses skip the larval submodel (their larval numbers are always zero);
//    - the cumulative larval exposure is a running sum instead of a nested loop;
//    - development-time parameters of infected and uninfected larvae are always identical in
//      this model, so the emergence probability is computed once for both;
//    - consecutive days reuse the previous day's gamma CDF value when the parameters are unchanged;
//    - cohorts that can no longer produce adults (no larvae left) skip the emergence calculation.
//    All of these give the same numbers as before; none changes the order of floating-point
//    operations on any model quantity.
//  * Robustness: missing or unreadable input files stop the run with a message.
//
// Differences in output
//  * nbrs.txt and nbrs_ne.txt list the same neighbours, in a different order within each line.
//  * The empty files loc_class_file.txt and L_cohort_file.txt are no longer created.
//  * The never-output development-time statistics (mean_dt, std_dt) are no longer computed; the
//    infected-larvae version read one element outside its array.
//  * Console output: the freq_end message ends with a newline, and the trailing "0" is gone.

#include <gsl/gsl_cdf.h>
#include <gsl/gsl_randist.h>
#include <gsl/gsl_rng.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

// ===================================================================== constants

// Landscape: a kNx x kNy grid of houses (locations).
constexpr int kNx = 101;
constexpr int kNy = 101;
constexpr int kNumLocns = kNx * kNy;
constexpr int kMaxNbrs = 8;

// Habitat quality of a house.
enum Habitat : int { kEmpty = 0, kLow = 1, kHigh = 2 };

// Time (days).
constexpr int kMaxTime = 1100;
constexpr int kNumHatchDates = 1300;     // values read from hdate3.txt
// Larval cohorts alive at once per house; slots are reused in turn. FIX 2: 56 (was 28), so a
// slot lasts about 130 days and almost no larvae are still developing when it is reused.
constexpr int kNumCohortSlots = 56;
constexpr int kLarvalHistory = 65;       // days of larval density kept (t_steps)
constexpr int kEmergHistory = kLarvalHistory + 1;
constexpr int kMinEmergAge = 5;          // cohorts start emerging when older than this

// Lags (days).
constexpr int kLagHatch = 5;             // oviposition -> hatching (tlagh)
constexpr int kLagDensAvg = 21;          // window for the average larval density (tlagi)
constexpr int kOviposHistory = kLagHatch + 1;

// Female fecundity by fecundity class: eggs per laying female counted into each new cohort (only
// the females laying kLagHatch days before a hatch date are counted, once per cohort, not per
// day). The class depends on the larval density
// the female experienced, with thresholds that depend on habitat quality.
constexpr int kNumClasses = 8;
constexpr std::array<double, kNumClasses> kLambda = {14, 11, 9, 7, 5, 3, 1.0, 0.5};
constexpr std::array<double, kNumClasses - 1> kLambdaThreshHigh = {100, 250, 550, 1350,
                                                                   2140, 4300, 5250};
constexpr std::array<double, kNumClasses - 1> kLambdaThreshLow = {5, 10, 25, 50, 100, 660, 975};
constexpr double kLambdaMax = 14;        // fecundity of released females

// Adults.
constexpr int kNumAges = 6;              // female age classes before oviposition starts

// Wolbachia.
constexpr double kSh = 0.99;             // cytoplasmic incompatibility
constexpr double kW = 0.01;              // maternal transmission failure

// Larval development time: gamma distribution whose mean and sd depend on larval density.
struct DevParams {
  double intc, alpha, expo;              // mean = intc + alpha * L^expo
  double a, b, b2;                       // sd   = a + b * L^b2
};
constexpr DevParams kDevHigh = {1.2, 0.154, 0.68, 12.0, 0.24, 0.44};
constexpr DevParams kDevLow = {19.6, 2.74, 0.43, -0.97, 1.0, 0.32};
constexpr double kMeanMax = 60;
constexpr double kStdMax = 40;

// Releases of infected adults: weekly, in a central block of houses.
constexpr int kReleaseStart = 400;
constexpr int kReleaseEnd = kReleaseStart + 105;
constexpr int kReleaseInterval = 7;
constexpr int kReleaseHalfWidth = 15;

constexpr unsigned long kRngSeed = 3;

// ===================================================================== input

struct Params {
  double surv_adult = 0;   // daily adult survival (survA)
  double surv_larva = 0;   // daily density-independent larval survival (surv_L)
  double move_prob = 0;    // daily probability an adult moves to a neighbouring house
  double fit_cost = 0;     // reduction in daily survival of infected adults
  double release_size = 0;
  double rel_mod = 0;      // multiplier on release_size
  double p_high = 0;       // ran >= p_high: high quality habitat
  double p_low = 0;        // p_low <= ran < p_high: low quality; ran < p_low: empty
};

struct Outputs {
  std::ofstream adults, adults_wolb, lambda;
};

std::ifstream open_input(const std::string& name) {
  std::ifstream f(name);
  if (!f) throw std::runtime_error("cannot open input file '" + name + "'");
  return f;
}

std::ofstream open_output(const std::string& name) {
  std::ofstream f(name);
  if (!f) throw std::runtime_error("cannot create output file '" + name + "'");
  return f;
}

template <class T>
void read_value(std::istream& in, T& value, const std::string& what) {
  if (!(in >> value)) throw std::runtime_error("could not read " + what);
}

// Reads the run settings from `in` (the inits file), in the same order as the original program.
void read_inputs(std::istream& in, Params& p, Outputs& out, std::vector<int>& hdate) {
  std::string demog_file;
  read_value(in, demog_file, "demographic parameters file name");
  {
    std::ifstream f = open_input(demog_file);
    read_value(f, p.surv_adult, "adult survival");
    read_value(f, p.surv_larva, "larval survival");
    read_value(f, p.move_prob, "movement probability");
  }
  std::cout << "survA " << p.surv_adult << " surv_L " << p.surv_larva << " move_prob "
            << p.move_prob << std::endl;

  {
    std::ifstream f = open_input("hdate3.txt");
    hdate.resize(kNumHatchDates);
    for (int& d : hdate) read_value(f, d, "hatch dates from hdate3.txt");
  }

  std::string a_file, a_wolb_file, lambda_file, rel_siz_file, rel_mod_file, patch_probs_file;
  read_value(in, a_file, "adults output file name");
  read_value(in, a_wolb_file, "infected adults output file name");
  read_value(in, lambda_file, "lambda output file name");
  read_value(in, rel_siz_file, "release size file name");
  read_value(in, rel_mod_file, "release modifier file name");
  read_value(in, patch_probs_file, "patch probabilities file name");
  std::cout << " A_file " << a_file << " A_wolb_file " << a_wolb_file << " release_siz_file "
            << rel_siz_file << " rel mod file " << rel_mod_file << " patch_probs_file "
            << patch_probs_file << " lambda_file " << lambda_file << std::endl;

  out.adults = open_output(a_file);
  out.adults_wolb = open_output(a_wolb_file);
  out.lambda = open_output(lambda_file);

  {
    std::ifstream f = open_input(rel_siz_file);
    read_value(f, p.release_size, "release size");
  }
  read_value(in, p.fit_cost, "fitness cost");
  {
    std::ifstream f = open_input(rel_mod_file);
    read_value(f, p.rel_mod, "release modifier");
  }
  {
    std::ifstream f = open_input(patch_probs_file);
    read_value(f, p.p_high, "high quality patch probability");
    read_value(f, p.p_low, "low quality patch probability");
  }
  std::cout << " release_size " << p.release_size << " fit_cost " << p.fit_cost << " rel_mod "
            << p.rel_mod << std::endl;
}

// ===================================================================== landscape

struct Landscape {
  std::vector<std::array<int, 2>> xy;                 // location -> (x, y)
  std::vector<int> loc_at;                            // x * kNy + y -> location
  std::vector<std::array<int, kMaxNbrs>> nbrs;        // neighbouring locations
  std::vector<int> n_nbrs;
  std::vector<int> habitat;                           // Habitat of each location
  std::vector<char> release;                          // 1 if released into

  int locn(int x, int y) const { return loc_at[x * kNy + y]; }
};

// Numbers the locations as the original model did (and as the output columns are ordered): the
// two outer rings of the grid first, then the interior column by column.
std::vector<std::array<int, 2>> location_order() {
  std::vector<std::array<int, 2>> xy;
  xy.reserve(kNumLocns);
  auto add = [&](int x, int y) { xy.push_back({x, y}); };
  // outer ring
  for (int y = 0; y < kNy; ++y) add(0, y);
  for (int x = 1; x < kNx; ++x) add(x, kNy - 1);
  for (int y = kNy - 2; y >= 0; --y) add(kNx - 1, y);
  for (int x = kNx - 2; x > 0; --x) add(x, 0);
  // second ring
  for (int y = 1; y < kNy - 1; ++y) add(1, y);
  for (int x = 2; x < kNx - 1; ++x) add(x, kNy - 2);
  for (int y = kNy - 3; y > 0; --y) add(kNx - 2, y);
  for (int x = kNx - 3; x > 1; --x) add(x, 1);
  // interior
  for (int x = 2; x < kNx - 2; ++x)
    for (int y = 2; y < kNy - 2; ++y) add(x, y);
  return xy;
}

Landscape make_landscape(const Params& p, gsl_rng* rng) {
  Landscape g;
  g.xy = location_order();
  if (static_cast<int>(g.xy.size()) != kNumLocns) throw std::logic_error("bad location order");

  g.loc_at.assign(kNumLocns, -1);
  for (int l = 0; l < kNumLocns; ++l) g.loc_at[g.xy[l][0] * kNy + g.xy[l][1]] = l;

  // 8-cell neighbourhood, truncated at the edges of the grid.
  g.nbrs.assign(kNumLocns, {});
  g.n_nbrs.assign(kNumLocns, 0);
  for (int l = 0; l < kNumLocns; ++l) {
    const int x = g.xy[l][0], y = g.xy[l][1];
    for (int dx = -1; dx <= 1; ++dx)
      for (int dy = -1; dy <= 1; ++dy) {
        if (dx == 0 && dy == 0) continue;
        const int nx = x + dx, ny = y + dy;
        if (nx < 0 || nx >= kNx || ny < 0 || ny >= kNy) continue;
        g.nbrs[l][g.n_nbrs[l]++] = g.locn(nx, ny);
      }
  }

  // Habitat quality: one uniform draw per location, in location order.
  g.habitat.resize(kNumLocns);
  for (int l = 0; l < kNumLocns; ++l) {
    const double ran = gsl_ran_flat(rng, 0, 1);
    g.habitat[l] = ran >= p.p_high ? kHigh : ran >= p.p_low ? kLow : kEmpty;
  }

  // Single central release block.
  g.release.assign(kNumLocns, 0);
  const double cx = 0.5 * (kNx - 1), cy = 0.5 * (kNy - 1);
  for (int l = 0; l < kNumLocns; ++l) {
    const int x = g.xy[l][0], y = g.xy[l][1];
    g.release[l] = x > cx - kReleaseHalfWidth && x < cx + kReleaseHalfWidth &&
                   y > cy - kReleaseHalfWidth && y < cy + kReleaseHalfWidth;
  }
  return g;
}

void write_landscape_files(const Landscape& g) {
  std::ofstream loc_ind = open_output("loc_ind_file.txt");
  for (int l = 0; l < kNumLocns; ++l) loc_ind << g.xy[l][0] << " " << g.xy[l][1] << " " << l << '\n';

  std::ofstream no_nbrs = open_output("no_nbrs.txt"), no_nbrs_ne = open_output("no_nbrs_ne.txt");
  std::ofstream nbrs = open_output("nbrs.txt"), nbrs_ne = open_output("nbrs_ne.txt");
  for (int l = 0; l < kNumLocns; ++l) {
    // neighbours that are not empty houses (output only; dispersal uses all neighbours)
    std::array<int, kMaxNbrs> ne{};
    int n_ne = 0;
    for (int k = 0; k < g.n_nbrs[l]; ++k)
      if (g.habitat[g.nbrs[l][k]] != kEmpty) ne[n_ne++] = g.nbrs[l][k];

    no_nbrs << g.n_nbrs[l] << '\n';
    no_nbrs_ne << n_ne << '\n';
    for (int k = 0; k < kMaxNbrs; ++k) {
      nbrs << (k < g.n_nbrs[l] ? g.nbrs[l][k] : 0) << " ";
      nbrs_ne << ne[k] << " ";
    }
    nbrs << '\n';
    nbrs_ne << '\n';
  }

  std::ofstream loc_pos = open_output("loc_pos.txt");
  for (int y = kNy - 1; y >= 0; --y) {
    for (int x = 0; x < kNx; ++x) loc_pos << g.locn(x, y) << " ";
    loc_pos << '\n';
  }

  std::ofstream release_flag = open_output("release_flag.txt");
  for (int l = 0; l < kNumLocns; ++l) release_flag << int(g.release[l]) << '\n';
}

// ===================================================================== helpers

// The last `depth` daily values of a quantity for each of `rows` rows, stored as a ring buffer so
// that ageing every row by one day costs O(rows) rather than O(rows * depth).
// at(row, 0) is today's value, at(row, k) the value k days ago.
class History {
 public:
  enum class NewDay { kCopyYesterday, kZero };

  History(int rows, int depth)
      : rows_(rows), depth_(depth), data_(static_cast<std::size_t>(rows) * depth, 0.0) {}

  double& at(int row, int lag) { return data_[index(row, lag)]; }
  double at(int row, int lag) const { return data_[index(row, lag)]; }

  void clear_row(int row) {
    std::fill_n(data_.begin() + static_cast<std::ptrdiff_t>(row) * depth_, depth_, 0.0);
  }

  // Moves every value one day back and drops the oldest. Today's new value starts as either
  // yesterday's value (what the original array shift left behind) or zero.
  void advance(NewDay start) {
    head_ = head_ == 0 ? depth_ - 1 : head_ - 1;
    const int today = head_, yesterday = head_ + 1 == depth_ ? 0 : head_ + 1;
    for (std::size_t r = 0; r < static_cast<std::size_t>(rows_); ++r) {
      double* row = &data_[r * depth_];
      row[today] = start == NewDay::kCopyYesterday ? row[yesterday] : 0.0;
    }
  }

 private:
  std::size_t index(int row, int lag) const {
    int slot = head_ + lag;
    if (slot >= depth_) slot -= depth_;
    return static_cast<std::size_t>(row) * depth_ + slot;
  }

  int rows_, depth_, head_ = 0;
  std::vector<double> data_;
};

// Daily emergence hazard for a gamma-distributed development time T: the probability that
// development ends on day x (x - 1 < T <= x) given that it has not ended by day x - 1,
//   (F(x) - F(x-1)) / (1 - F(x-1)).
// FIX 7: computed directly from the current distribution. The original divided F(x) - F(x-1) by a
// running "not yet emerged" probability, which drifted from 1 - F(x-1) whenever emergence was
// blocked (0.001 threshold, mean at its cap) or the distribution was re-estimated.
// Keeps the last F(x) so that on the next day, if the parameters are unchanged, F(x-1) is reused.
struct GammaHazard {
  double x = -1;
  double shape = std::numeric_limits<double>::quiet_NaN();
  double scale = std::numeric_limits<double>::quiet_NaN();
  double value = 0;

  double operator()(int x_hi, double shp, double scl) {
    const double hi = gsl_cdf_gamma_P(x_hi, shp, scl);
    const double lo = (x == x_hi - 1 && shape == shp && scale == scl)
                          ? value
                          : gsl_cdf_gamma_P(x_hi - 1, shp, scl);
    x = x_hi;
    shape = shp;
    scale = scl;
    value = hi;
    return (1 - lo) > 0 ? (hi - lo) / (1 - lo) : 1.0;  // past the whole distribution: all emerge
  }
};

// Applies one day's emergence to one strain of a cohort and returns the number emerging.
// The hazard is applied to yesterday's larvae; the emerging larvae are taken from
// `larvae_today`, yesterday's larvae after today's survival.
double emerge_strain(double larvae_yesterday, double larvae_today, double hazard) {
  double n = larvae_yesterday * hazard;
  // FIX 1: cap at today's survivors (the original capped at yesterday's larvae, which let the
  // cohort go negative when its last larvae emerged).
  if (n > larvae_today) n = larvae_today;
  if (n < 0.001) n = 0;
  return n;
}

// True when emerge_strain() would return 0. Larval numbers are never negative in v3, so that is
// exactly when no larvae are left.
bool cannot_emerge(double larvae_yesterday) { return larvae_yesterday <= 0; }

// Moves a fraction move_prob of the adults at every location, shared equally among its neighbours.
class Disperser {
 public:
  Disperser(const Landscape& g, double move_prob)
      : g_(g), move_prob_(move_prob), leave_(kNumLocns), leave_imm_(kNumLocns * kNumClasses) {}

  // Females tracked by fecundity class: residents `local(x)` and immigrants `imm(x, c)`.
  // Residents leaving x arrive as immigrants of x's current fecundity class.
  template <class Local, class Imm>
  void with_classes(Local local, Imm imm, const std::vector<int>& lambda_class) {
    for (int x = 0; x < kNumLocns; ++x) {
      leave_[x] = move_prob_ * local(x);
      local(x) -= leave_[x];
      for (int c = 0; c < kNumClasses; ++c) {
        double& out = leave_imm_[x * kNumClasses + c];
        out = move_prob_ * imm(x, c);
        imm(x, c) -= out;
      }
    }
    for (int x = 0; x < kNumLocns; ++x) {
      const int n = g_.n_nbrs[x];
      for (int c = 0; c < kNumClasses; ++c) {
        const double share_imm = leave_imm_[x * kNumClasses + c] / n;
        const bool own_class = c == lambda_class[x];
        const double share_loc = leave_[x] / n;
        for (int k = 0; k < n; ++k) {
          const int to = g_.nbrs[x][k];
          imm(to, c) += share_imm;
          if (own_class) imm(to, c) += share_loc;
        }
      }
    }
  }

  // Adults not tracked by fecundity class.
  template <class Count>
  void simple(Count count) {
    for (int x = 0; x < kNumLocns; ++x) {
      leave_[x] = move_prob_ * count(x);
      count(x) -= leave_[x];
    }
    for (int x = 0; x < kNumLocns; ++x) {
      const int n = g_.n_nbrs[x];
      const double share = leave_[x] / n;
      for (int k = 0; k < n; ++k) count(g_.nbrs[x][k]) += share;
    }
  }

 private:
  const Landscape& g_;
  double move_prob_;
  std::vector<double> leave_, leave_imm_;
};

// ===================================================================== simulation

// One larval cohort at one location. Uninfected and infected (_w) larvae share a hatch date and
// development-time distribution.
struct Cohort {
  double larvae_prev = 0, larvae = 0;      // yesterday, today
  double larvae_w_prev = 0, larvae_w = 0;
  double dt_mean = 999, dt_sd = 1;         // development-time distribution
  bool dt_fixed = false;                   // set once the cohort has started emerging
  GammaHazard hazard;
};

class Simulation {
 public:
  Simulation(const Params& p, const Landscape& g, std::vector<int> hdate, Outputs& out)
      : p_(p),
        g_(g),
        out_(out),
        hdate_(std::move(hdate)),
        surv_wolb_(p.surv_adult - p.fit_cost),
        surv_rel_(p.surv_adult - p.fit_cost),
        cohort_hatch_(hdate_.begin(), hdate_.begin() + kNumCohortSlots),
        cohorts_(static_cast<std::size_t>(kNumLocns) * kNumCohortSlots),
        emerged_(kNumLocns * kNumCohortSlots, kEmergHistory),
        larval_density_(kNumLocns, kLarvalHistory),
        pupae_(kNumLocns, std::array<double, 3>{}),
        pupae_w_(kNumLocns, std::array<double, 3>{}),
        lambda_class_(kNumLocns, 0),
        af_(kNumLocns * kNumAges, 0.0),
        af_w_(kNumLocns * kNumAges, 0.0),
        af_rel_(kNumLocns * kNumAges, 0.0),
        af_imm_(kNumLocns * kNumClasses * kNumAges, 0.0),
        af_w_imm_(kNumLocns * kNumClasses * kNumAges, 0.0),
        ovi_(kNumLocns, kOviposHistory),
        ovi_w_(kNumLocns, kOviposHistory),
        ovi_rel_(kNumLocns, kOviposHistory),
        ovi_imm_(kNumLocns * kNumClasses, kOviposHistory),
        ovi_w_imm_(kNumLocns * kNumClasses, kOviposHistory),
        am_(kNumLocns, 1.0),
        am_w_(kNumLocns, 0.0),
        freq_wolb_(kNumLocns, 0.0),
        disperser_(g, p.move_prob) {
    // Start with one newly emerged female and one male per house.
    for (int x = 0; x < kNumLocns; ++x) af_[x * kNumAges] = 1;
  }

  void run() {
    for (int t = 1; t < kMaxTime; ++t) {
      const Day d = start_day(t);
      for (int x = 0; x < kNumLocns; ++x) {
        larval_step(x, d);
        adult_step(x, d);
      }
      if (t == kReleaseEnd) print_release_area_frequency();
      out_.adults << '\n';
      out_.adults_wolb << '\n';
      out_.lambda << '\n';
      disperse(t);
      age_histories();
    }
    print_release_area_frequency();
    std::cout << "larvae still developing when their cohort slot was reused: " << larvae_discarded_
              << " (" << 100 * larvae_discarded_ / larvae_hatched_ << "% of " << larvae_hatched_
              << " hatched)" << std::endl;
  }

 private:
  struct Day {
    int t;
    bool hatch;          // a new cohort hatches today
    int slot;            // its cohort slot
    int lag_gravid;      // pupation -> gravid lag (tlagg)
    bool release;        // infected adults are released today
  };

  Day start_day(int t) {
    Day d{t, false, -1, t <= hdate_[2] ? 5 : 6, false};  // faster oviposition for the first cohorts
    if (t == hdate_.at(cohorts_hatched_)) {
      d.hatch = true;
      d.slot = cohorts_hatched_ % kNumCohortSlots;
      cohort_hatch_[d.slot] = t;
      ++cohorts_hatched_;
    }
    d.release = t >= kReleaseStart && t < kReleaseEnd && (t - kReleaseStart) % kReleaseInterval == 0;
    std::cout << "time1 " << t << " cohort " << cohorts_hatched_ - 1 << '\n';
    return d;
  }

  Cohort& cohort(int x, int c) { return cohorts_[static_cast<std::size_t>(x) * kNumCohortSlots + c]; }
  static int emerg_row(int x, int c) { return x * kNumCohortSlots + c; }

  // ------------------------------------------------------------------ larvae and pupae

  void larval_step(int x, const Day& d) {
    auto& pu = pupae_[x];
    auto& pw = pupae_w_[x];
    pu[2] = pu[1] * p_.surv_adult;
    pu[1] = pu[0] * p_.surv_adult;
    pu[0] = 0;
    pw[2] = pw[1] * surv_wolb_;
    pw[1] = pw[0] * surv_wolb_;
    pw[0] = 0;

    // Empty houses never hold larvae, so all their larval quantities stay zero.
    if (g_.habitat[x] == kEmpty) return;

    for (int c = 0; c < kNumCohortSlots; ++c) {
      Cohort& k = cohort(x, c);
      k.larvae = k.larvae_prev * p_.surv_larva;
      k.larvae_w = k.larvae_w_prev * p_.surv_larva;
    }

    if (d.hatch) hatch_cohort(x, d);

    double total = 0, total_w = 0;
    for (int c = 0; c < kNumCohortSlots; ++c) {
      if (d.t > cohort_hatch_[c] + kMinEmergAge - 1) emerge(x, c, d.t);
      Cohort& k = cohort(x, c);
      total += k.larvae;
      total_w += k.larvae_w;
      k.larvae_prev = k.larvae;
      k.larvae_w_prev = k.larvae_w;
    }
    larval_density_.at(x, 0) = total + total_w;
  }

  // Mean larval density over kLagDensAvg days, lagged by the time from hatching to oviposition.
  double lagged_larval_density(int x, const Day& d) const {
    const int lag = kLagHatch + d.lag_gravid;
    const int dens_lag = d.t - kLagHatch - kLagDensAvg - d.lag_gravid;
    double sum = 0;
    if (dens_lag >= hdate_[0]) {
      for (int j = lag + kLagDensAvg; j > lag; --j) sum += larval_density_.at(x, j);
      return sum / kLagDensAvg;
    }
    if (dens_lag >= 0 && d.t - lag > hdate_[0]) {
      // The window starts before the first hatch date: average the days available.
      // FIX 6: divide by the number of those days (the original divided by kLagDensAvg).
      int days = 0;
      for (int j = d.t - hdate_[0] - 1; j >= lag; --j, ++days) sum += larval_density_.at(x, j);
      return sum / days;
    }
    return 0;
  }

  void hatch_cohort(int x, const Day& d) {
    // Fecundity class of the females laying this cohort.
    const double dens = lagged_larval_density(x, d);
    const auto& thresh = g_.habitat[x] == kHigh ? kLambdaThreshHigh : kLambdaThreshLow;
    int lc = 0;
    while (lc < kNumClasses - 1 && dens > thresh[lc]) ++lc;
    lambda_class_[x] = lc;

    // Eggs laid kLagHatch days ago by resident, immigrant and released females.
    double hatch = 0, hatch_w = 0;
    if (d.t > kLagHatch + d.lag_gravid) {
      out_.lambda << kLambda[lc] << " ";
      const double own = kLambda[lc];
      const double ovi = ovi_.at(x, kLagHatch), ovi_w = ovi_w_.at(x, kLagHatch),
                   ovi_rel = ovi_rel_.at(x, kLagHatch);
      for (int c = 0; c < kNumClasses; ++c) {
        if (c == lc) {
          hatch += own * ovi + kW * own * ovi_w + kW * kLambdaMax * ovi_rel;
          hatch_w += own * (1 - kW) * ovi_w + kLambdaMax * (1 - kW) * ovi_rel;
        }
        const double lam = kLambda[c];
        const int r = x * kNumClasses + c;
        hatch += lam * ovi_imm_.at(r, kLagHatch) + kW * lam * ovi_w_imm_.at(r, kLagHatch);
        hatch_w += lam * (1 - kW) * ovi_w_imm_.at(r, kLagHatch);
      }
    }

    Cohort& k = cohort(x, d.slot);
    // FIX 2: account for any larvae of the slot's previous cohort, which are lost here.
    larvae_discarded_ += k.larvae + k.larvae_w;
    larvae_hatched_ += hatch + hatch_w;
    k.larvae = hatch;
    k.larvae_w = hatch_w;
    k.dt_mean = 0;
    k.dt_sd = 0;
    k.dt_fixed = false;
    emerged_.clear_row(emerg_row(x, d.slot));
  }

  // Sets the development-time distribution of a cohort from the larval density it has
  // experienced. Repeated daily until the cohort starts to emerge, then kept fixed.
  void update_development_time(int x, int c, int t) {
    const int hatched = cohort_hatch_[c];
    const int row = emerg_row(x, c);
    const int k_max = std::min(t - hatched, kLarvalHistory - 1);
    const int e_max = t - std::max(t - kLarvalHistory, hatched + kMinEmergAge);

    // For each past emergence day (e days ago), the density experienced up to the day before,
    // weighted by the number that emerged that day. exposure is a running sum over k_max..e+1.
    // FIX 4: emerged_ at lag 0 starts each day at zero (the original left yesterday's value
    // there, counting yesterday's emergence at both e = 0 and e = 1).
    double exposure = 0, weighted = 0, total_emerged = 0;
    int k = k_max;
    for (int e = e_max; e >= 0; --e) {
      while (k > e) exposure += larval_density_.at(x, k--);
      const double n = emerged_.at(row, e);
      weighted += n * exposure / (t - e - hatched);
      total_emerged += n;
    }
    const double dens = total_emerged > 0 ? weighted / total_emerged : exposure / (t - hatched);

    const DevParams& dp = g_.habitat[x] == kHigh ? kDevHigh : kDevLow;
    Cohort& co = cohort(x, c);

    double mean = dp.intc + dp.alpha * std::pow(dens, dp.expo);
    if (dens < 50) mean = 15;
    if (mean < 0) mean = 0;
    if (mean > kMeanMax) mean = kMeanMax;

    double sd = dp.a + dp.b * std::pow(dens, dp.b2);
    if (dens < 100) sd = dp.a + dp.b * std::pow(100.0, dp.b2);
    if (sd > kStdMax) sd = kStdMax;

    co.dt_mean = mean;
    co.dt_sd = sd;
    if (total_emerged > 0) co.dt_fixed = true;
  }

  // Probability that a larva of the cohort still developing emerges today (the hazard).
  double emergence_prob(Cohort& co, int age, int t, int habitat) {
    const double mean = co.dt_mean;
    if (mean == 0) return co.hazard(age - 4, 9.0, 0.2);

    double shape = std::pow(mean / co.dt_sd, 2);
    double scale = mean / shape;
    // FIX 5: scale 0.2 for high quality houses and 0.8 for low quality ones. The original tested
    // class 2 in both branches, so high quality houses got 0.8 and low quality ones nothing.
    // (The mean is never exactly 1 with the current development parameters.)
    if (mean == 1) {
      shape = 9.0;
      scale = habitat == kHigh ? 0.2 : 0.8;
    }
    if (!(age > kMinEmergAge && mean > 0 && mean < kMeanMax && shape > 0 && scale > 0 &&
          shape < 200 && scale < 200))
      return 0;

    double prob = co.hazard(age - kMinEmergAge, shape, scale);
    const int last_hatch = hdate_.back();
    // FIX 6: floating-point division (the original divided integers). Not reached while
    // last_hatch >= kMaxTime. (Since FIX 7 this scales the hazard rather than the daily density.)
    if (t > last_hatch)
      prob *= std::sqrt(static_cast<double>(kMaxTime - last_hatch) / (kMaxTime - t + 1));
    return prob;
  }

  void emerge(int x, int c, int t) {
    Cohort& co = cohort(x, c);
    const bool none = cannot_emerge(co.larvae_prev);
    const bool none_w = cannot_emerge(co.larvae_w_prev);
    // A cohort with no larvae left stays that way until its slot is reused, so nothing about it
    // (development time included) can affect the model any more.
    if (none && none_w) {
      emerged_.at(emerg_row(x, c), 0) = 0;
      return;
    }

    if (!co.dt_fixed) update_development_time(x, c, t);
    const double prob = emergence_prob(co, t - cohort_hatch_[c], t, g_.habitat[x]);

    const double n = none ? 0.0 : emerge_strain(co.larvae_prev, co.larvae, prob);
    const double n_w = none_w ? 0.0 : emerge_strain(co.larvae_w_prev, co.larvae_w, prob);

    co.larvae -= n;
    co.larvae_w -= n_w;
    emerged_.at(emerg_row(x, c), 0) = n + n_w;
    pupae_[x][0] += n;
    pupae_w_[x][0] += n_w;
  }

  // ------------------------------------------------------------------ adults

  void adult_step(int x, const Day& d) {
    const double sa = p_.surv_adult, sw = surv_wolb_, sr = surv_rel_;
    double* af = &af_[x * kNumAges];
    double* af_w = &af_w_[x * kNumAges];
    double* af_rel = &af_rel_[x * kNumAges];
    const auto& pu = pupae_[x];
    const auto& pw = pupae_w_[x];

    // Resident females: age, start ovipositing, recruit from pupae.
    for (int i = kNumAges - 1; i > 0; --i) {
      af[i] = af[i - 1] * sa;
      af_w[i] = af_w[i - 1] * sw;
    }
    af[0] = 0;
    af_w[0] = 0;
    ovi_.at(x, 0) = ovi_.at(x, 1) * sa;
    ovi_w_.at(x, 0) = ovi_w_.at(x, 1) * sw;
    ovi_.at(x, 0) += af[kNumAges - 1];
    ovi_w_.at(x, 0) += af_w[kNumAges - 1];
    af[0] = 0.5 * (1 - kSh * freq_wolb_[x]) * pu[2];  // cytoplasmic incompatibility
    af_w[0] = 0.5 * pw[2];

    // Immigrant females, by the fecundity class of the house they came from.
    for (int c = 0; c < kNumClasses; ++c) {
      const int r = x * kNumClasses + c;
      double* ai = &af_imm_[r * kNumAges];
      double* ai_w = &af_w_imm_[r * kNumAges];
      for (int i = kNumAges - 1; i > 0; --i) {
        ai[i] = ai[i - 1] * sa;
        ai_w[i] = ai_w[i - 1] * sw;
      }
      ai[0] = 0;
      ai_w[0] = 0;
      ovi_imm_.at(r, 0) = ovi_imm_.at(r, 1) * sa;
      ovi_w_imm_.at(r, 0) = ovi_w_imm_.at(r, 1) * sw;
      ovi_imm_.at(r, 0) += ai[kNumAges - 1];
      ovi_w_imm_.at(r, 0) += ai_w[kNumAges - 1];
    }

    am_[x] *= sa;
    am_w_[x] *= sw;

    // Released infected females.
    if (d.t > kReleaseStart) {
      for (int i = kNumAges - 1; i > 0; --i) af_rel[i] = af_rel[i - 1] * sr;
      af_rel[0] = 0;
      ovi_rel_.at(x, 0) = ovi_rel_.at(x, 1) * sr;
      ovi_rel_.at(x, 0) += af_rel[kNumAges - 1];
    }
    if (d.release && g_.release[x]) {
      af_rel[0] = 0.5 * p_.release_size * p_.rel_mod;
      am_w_[x] += 0.5 * p_.release_size * p_.rel_mod;
    }

    am_[x] += 0.5 * pu[2];
    am_w_[x] += 0.5 * pw[2];
    freq_wolb_[x] = am_w_[x] > 0 ? am_w_[x] / (am_[x] + am_w_[x]) : 0;

    out_.adults << am_[x] << " ";
    out_.adults_wolb << am_w_[x] << " ";

    if (d.t == kReleaseEnd && g_.release[x]) {
      release_area_total_ += am_[x] + am_w_[x];
      release_area_wolb_ += am_w_[x];
    }
  }

  void disperse(int t) {
    const bool wolb = t > kReleaseStart;
    auto& dsp = disperser_;
    const auto& lc = lambda_class_;

    for (int i = 0; i < kNumAges; ++i)
      dsp.with_classes([&](int x) -> double& { return af_[x * kNumAges + i]; },
                       [&](int x, int c) -> double& { return af_imm_[(x * kNumClasses + c) * kNumAges + i]; },
                       lc);
    if (wolb)
      for (int i = 0; i < kNumAges; ++i)
        dsp.with_classes([&](int x) -> double& { return af_w_[x * kNumAges + i]; },
                         [&](int x, int c) -> double& { return af_w_imm_[(x * kNumClasses + c) * kNumAges + i]; },
                         lc);

    dsp.with_classes([&](int x) -> double& { return ovi_.at(x, 0); },
                     [&](int x, int c) -> double& { return ovi_imm_.at(x * kNumClasses + c, 0); }, lc);
    if (wolb) {
      dsp.with_classes([&](int x) -> double& { return ovi_w_.at(x, 0); },
                       [&](int x, int c) -> double& { return ovi_w_imm_.at(x * kNumClasses + c, 0); }, lc);
      for (int i = 0; i < kNumAges; ++i)
        dsp.simple([&](int x) -> double& { return af_rel_[x * kNumAges + i]; });
      dsp.simple([&](int x) -> double& { return ovi_rel_.at(x, 0); });
    }

    dsp.simple([&](int x) -> double& { return am_[x]; });
    if (wolb) dsp.simple([&](int x) -> double& { return am_w_[x]; });
  }

  void age_histories() {
    using N = History::NewDay;
    for (History* h : {&ovi_, &ovi_w_, &ovi_rel_, &ovi_imm_, &ovi_w_imm_})
      h->advance(N::kCopyYesterday);
    emerged_.advance(N::kZero);  // FIX 4
    larval_density_.advance(N::kZero);
  }

  void print_release_area_frequency() const {
    // 10 significant figures, as the original printed it
    std::cout << std::setprecision(10) << "freq_end " << release_area_wolb_ / release_area_total_
              << " A_tot_in_rel " << release_area_total_ << " A_tot_wolb_in_rel "
              << release_area_wolb_ << std::setprecision(6) << std::endl;
  }

  // ------------------------------------------------------------------ state

  const Params& p_;
  const Landscape& g_;
  Outputs& out_;
  const std::vector<int> hdate_;
  const double surv_wolb_, surv_rel_;  // daily survival of infected and released adults

  int cohorts_hatched_ = 0;
  std::vector<int> cohort_hatch_;      // hatch date of the cohort in each slot

  // Larvae and pupae
  std::vector<Cohort> cohorts_;        // [location][slot]
  History emerged_;                    // [location][slot]: number emerging (both strains)
  History larval_density_;             // [location]: total larvae (both strains)
  std::vector<std::array<double, 3>> pupae_, pupae_w_;  // [location][age]
  std::vector<int> lambda_class_;      // fecundity class of females raised at each location

  // Adult females: before oviposition by age, and ovipositing by recent history.
  // _imm: immigrants, by fecundity class; _rel: released infected females.
  std::vector<double> af_, af_w_, af_rel_;   // [location][age]
  std::vector<double> af_imm_, af_w_imm_;    // [location][class][age]
  History ovi_, ovi_w_, ovi_rel_;            // [location]
  History ovi_imm_, ovi_w_imm_;              // [location][class]

  // Adult males and the local infection frequency among them.
  std::vector<double> am_, am_w_, freq_wolb_;

  double release_area_total_ = 0, release_area_wolb_ = 0;
  double larvae_hatched_ = 0, larvae_discarded_ = 0;  // FIX 2 bookkeeping
  Disperser disperser_;
};

}  // namespace

int main() {
  try {
    Params params;
    Outputs out;
    std::vector<int> hdate;
    read_inputs(std::cin, params, out, hdate);

    gsl_rng* rng = gsl_rng_alloc(gsl_rng_ranlxd1);
    gsl_rng_set(rng, kRngSeed);
    const Landscape landscape = make_landscape(params, rng);
    gsl_rng_free(rng);
    write_landscape_files(landscape);

    Simulation sim(params, landscape, std::move(hdate), out);
    sim.run();
  } catch (const std::exception& e) {
    std::cerr << "error: " << e.what() << std::endl;
    return 1;
  }
  return 0;
}
