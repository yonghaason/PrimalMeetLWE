#include "functions.h"
#include "cmdline.h"
#include <iostream>
#include <iomanip>
#include <random>
#include <chrono>
#include <algorithm>
#include <functional>
#include <thread>

using namespace std;

namespace {

double clamp_prob(double x)
{
  return max(0.0, min(1.0, x));
}

double many_witness_success(uint64_t pair_count, double single_pair_success)
{
  single_pair_success = clamp_prob(single_pair_success);
  if (pair_count == 0 || single_pair_success == 0.0) return 0.0;
  if (single_pair_success == 1.0) return 1.0;
  return 1.0 - exp((double) pair_count * log1p(-single_pair_success));
}

secret subtract_secret(const secret& a, const secret& b)
{
  secret c(a.size());
  for (size_t i = 0; i < a.size(); i++) {
    c[i] = a[i] - b[i];
  }
  return c;
}

secret negate_secret(const secret& a)
{
  secret c(a.size());
  for (size_t i = 0; i < a.size(); i++) {
    c[i] = -a[i];
  }
  return c;
}

pair<secret, secret> canonical_target_class_pair(
  const secret& left,
  const secret& right)
{
  pair<secret, secret> direct{left, right};
  pair<secret, secret> symmetric{negate_secret(right), negate_secret(left)};
  return min(direct, symmetric);
}

uint64_t count_target_level1_classes(
  const set<secret>& survivors,
  const secret& target)
{
  set<pair<secret, secret>> classes;
  for (const auto& left: survivors)
  {
    secret right = subtract_secret(left, target);
    if (survivors.find(right) == survivors.end()) continue;
    classes.insert(canonical_target_class_pair(left, right));
  }
  return classes.size();
}

uint32_t hamming_weight(const secret& x)
{
  uint32_t w = 0;
  for (auto v: x) w += (v != 0);
  return w;
}

// Over the whole top-survivor set, count witness "left children" x of the target
// (i.e. x and x - target are both weight child_weight, so (x, x-target) is a valid
// level-1 representation of target) that survived, and how many of those also have
// their partner x - target in S_top. This measures, with all survivors at once:
//   q2_single  = left_child_survivors / R1   (single-child top-survival prob)
//   rho        = left_child_partner_survivors / left_child_survivors
//              = P[partner child survives | this child survives].
void count_target_child_survival(
  const set<secret>& survivors,
  const secret& target,
  uint32_t child_weight,
  uint64_t& left_child_survivors,
  uint64_t& left_child_partner_survivors)
{
  left_child_survivors = 0;
  left_child_partner_survivors = 0;
  for (const auto& x: survivors)
  {
    if (hamming_weight(x) != child_weight) continue;
    secret partner = subtract_secret(x, target);
    if (hamming_weight(partner) != child_weight) continue;
    left_child_survivors++;
    if (survivors.find(partner) != survivors.end()) left_child_partner_survivors++;
  }
}

bool build_target_level1_pair(
  const secret& target,
  uint32_t child_weight,
  secret& child_1,
  secret& child_2)
{
  struct Choice {
    int64_t a;
    int64_t b;
  };

  int d = target.size();
  vector<vector<vector<bool>>> seen(
    d + 1, vector<vector<bool>>(child_weight + 1, vector<bool>(child_weight + 1, false)));
  vector<vector<vector<bool>>> memo(
    d + 1, vector<vector<bool>>(child_weight + 1, vector<bool>(child_weight + 1, false)));
  vector<vector<vector<Choice>>> choice(
    d + 1, vector<vector<Choice>>(child_weight + 1, vector<Choice>(child_weight + 1, {0, 0})));

  function<bool(int, int, int)> dfs = [&](int idx, int rem1, int rem2) -> bool {
    if (rem1 < 0 || rem2 < 0) return false;
    if (idx == d) return rem1 == 0 && rem2 == 0;
    if (seen[idx][rem1][rem2]) return memo[idx][rem1][rem2];
    seen[idx][rem1][rem2] = true;

    vector<Choice> options;
    if (target[idx] == 1) {
      options = {{1, 0}, {0, -1}};
    }
    else if (target[idx] == -1) {
      options = {{-1, 0}, {0, 1}};
    }
    else {
      options = {{0, 0}, {1, 1}, {-1, -1}};
    }

    for (const auto& opt: options)
    {
      int next_rem1 = rem1 - (opt.a != 0);
      int next_rem2 = rem2 - (opt.b != 0);
      if (dfs(idx + 1, next_rem1, next_rem2)) {
        memo[idx][rem1][rem2] = true;
        choice[idx][rem1][rem2] = opt;
        return true;
      }
    }
    memo[idx][rem1][rem2] = false;
    return false;
  };

  if (!dfs(0, child_weight, child_weight)) return false;

  child_1.assign(d, 0);
  child_2.assign(d, 0);
  int rem1 = child_weight;
  int rem2 = child_weight;
  for (int idx = 0; idx < d; idx++)
  {
    Choice opt = choice[idx][rem1][rem2];
    child_1[idx] = opt.a;
    child_2[idx] = opt.b;
    rem1 -= (opt.a != 0);
    rem2 -= (opt.b != 0);
  }
  return true;
}

// GOAL Table 6: sample an unconditional random weight-`weight` ternary child of dim d.
secret sample_random_level1_child(int d, uint32_t weight, mt19937_64& gen)
{
  secret x(d, 0);
  vector<int> idx(d);
  for (int i = 0; i < d; i++) idx[i] = i;
  for (uint32_t k = 0; k < weight && k < (uint32_t) d; k++) {
    uniform_int_distribution<int> pick(k, d - 1);
    int j = pick(gen);
    swap(idx[k], idx[j]);
    x[idx[k]] = (gen() & 1) ? 1 : -1;
  }
  return x;
}

bool sample_target_level1_pair(
  const secret& target,
  uint32_t child_weight,
  mt19937_64& gen,
  secret& child_1,
  secret& child_2)
{
  struct Choice {
    int64_t a;
    int64_t b;
  };

  int d = target.size();
  vector<vector<vector<bool>>> seen(
    d + 1, vector<vector<bool>>(child_weight + 1, vector<bool>(child_weight + 1, false)));
  vector<vector<vector<uint64_t>>> ways(
    d + 1, vector<vector<uint64_t>>(child_weight + 1, vector<uint64_t>(child_weight + 1, 0)));

  function<uint64_t(int, int, int)> count_ways = [&](int idx, int rem1, int rem2) -> uint64_t {
    if (rem1 < 0 || rem2 < 0) return 0;
    if (idx == d) return (rem1 == 0 && rem2 == 0) ? 1 : 0;
    if (seen[idx][rem1][rem2]) return ways[idx][rem1][rem2];
    seen[idx][rem1][rem2] = true;

    uint64_t total = 0;
    if (target[idx] == 1) {
      total += count_ways(idx + 1, rem1 - 1, rem2);
      total += count_ways(idx + 1, rem1, rem2 - 1);
    }
    else if (target[idx] == -1) {
      total += count_ways(idx + 1, rem1 - 1, rem2);
      total += count_ways(idx + 1, rem1, rem2 - 1);
    }
    else {
      total += count_ways(idx + 1, rem1, rem2);
      total += count_ways(idx + 1, rem1 - 1, rem2 - 1);
      total += count_ways(idx + 1, rem1 - 1, rem2 - 1);
    }
    ways[idx][rem1][rem2] = total;
    return total;
  };

  if (count_ways(0, child_weight, child_weight) == 0) return false;

  child_1.assign(d, 0);
  child_2.assign(d, 0);
  int rem1 = child_weight;
  int rem2 = child_weight;
  for (int idx = 0; idx < d; idx++)
  {
    vector<Choice> options;
    if (target[idx] == 1) {
      options = {{1, 0}, {0, -1}};
    }
    else if (target[idx] == -1) {
      options = {{-1, 0}, {0, 1}};
    }
    else {
      options = {{0, 0}, {1, 1}, {-1, -1}};
    }

    vector<uint64_t> option_counts;
    uint64_t total = 0;
    for (const auto& opt: options)
    {
      int next_rem1 = rem1 - (opt.a != 0);
      int next_rem2 = rem2 - (opt.b != 0);
      uint64_t cnt = count_ways(idx + 1, next_rem1, next_rem2);
      option_counts.push_back(cnt);
      total += cnt;
    }
    uniform_int_distribution<uint64_t> dist(0, total - 1);
    uint64_t pick = dist(gen);
    size_t chosen = 0;
    while (pick >= option_counts[chosen]) {
      pick -= option_counts[chosen];
      chosen++;
    }

    child_1[idx] = options[chosen].a;
    child_2[idx] = options[chosen].b;
    rem1 -= (options[chosen].a != 0);
    rem2 -= (options[chosen].b != 0);
  }
  return true;
}

double top_level_survivor_quality(
  const vector<double>& residual,
  const vector<double>& p_hash_block_lengths_2,
  uint64_t R_lsh_2,
  uint64_t R2,
  double p_sp_2_scale)
{
  double p_hash_single_2 = prob_admissible_fixed(
    residual, p_hash_block_lengths_2, residual.size());
  double p_hash_2 = many_witness_success(R_lsh_2, p_hash_single_2);
  return many_witness_success(R2, clamp_prob(p_sp_2_scale * p_hash_2));
}

double estimate_p_suc_many_t2(
  uint64_t level1_pair_count,
  int r0,
  int r1,
  const vector<double>& split_coord_lengths,
  const vector<double>& split_coord_moduli,
  double stddev,
  double p_adm_1,
  const vector<double>& p_hash_block_lengths_1,
  uint64_t R_lsh_1,
  double top_box_ell,
  const vector<double>& p_hash_block_lengths_2,
  uint64_t R_lsh_2,
  uint64_t top_pair_count,
  double p_sp_2_scale,
  uint32_t samples,
  uint64_t rng_seed)
{
  if (samples == 0 || r0 == 0 || r1 == 0) return 0.0;

  mt19937 gen(rng_seed);
  normal_distribution<double> gaussian_noise(0, stddev);
  uniform_real_distribution<double> top_unif_noise(-top_box_ell, top_box_ell);

  double acc = 0.0;
  for (uint32_t sample = 0; sample < samples; sample++)
  {
    vector<double> bottom_residual(r0);
    for (int i = 0; i < r0; i++) {
      bottom_residual[i] = gaussian_noise(gen);
    }

    double p_rep = 1.0;
    int split_offset = r0 - r1;
    for (int i = 0; i < r1; i++) {
      double error = bottom_residual[split_offset + i];
      p_rep *= max(0.0, split_coord_lengths[i] - abs(error)) / split_coord_moduli[i];
    }

    double p_hash_single_1 = prob_admissible_fixed(
      bottom_residual, p_hash_block_lengths_1, p_hash_block_lengths_1.size());
    double p_ncf_1 = many_witness_success(R_lsh_1, p_hash_single_1);

    vector<double> top_child_1(r1);
    vector<double> top_child_2(r1);
    for (int i = 0; i < r1; i++) {
      top_child_1[i] = top_unif_noise(gen);
      top_child_2[i] = top_unif_noise(gen);
    }
    double q2_left = top_level_survivor_quality(
      top_child_1, p_hash_block_lengths_2, R_lsh_2, top_pair_count, p_sp_2_scale);
    double q2_right = top_level_survivor_quality(
      top_child_2, p_hash_block_lengths_2, R_lsh_2, top_pair_count, p_sp_2_scale);

    double theta = clamp_prob(
      p_rep * p_adm_1 * many_witness_success(2, p_ncf_1 * q2_left * q2_right));
    acc += many_witness_success(level1_pair_count, theta);
  }
  return acc / samples;
}

double estimate_exchange_score_gaussian(
  int dim, double ell, double stddev, uint32_t samples, uint64_t rng_seed)
{
  if (dim <= 0) return 1.0;

  double mean_prob = 1.0;
  for (int i = 0; i < dim; i++) {
    mean_prob *= prob_admissible_gaussian(stddev, 2 * ell);
  }
  uint64_t repetitions = max<uint64_t>(1, (uint64_t) ceil(1.0 / mean_prob));

  mt19937 gen(rng_seed);
  normal_distribution<double> gaussian_noise(0, stddev);

  double acc = 0.0;
  for (uint32_t sample = 0; sample < samples; sample++)
  {
    vector<double> error(dim);
    for (int i = 0; i < dim; i++) {
      error[i] = gaussian_noise(gen);
    }
    double p = prob_admissible_fixed(error, 2 * ell, dim);
    acc += many_witness_success(repetitions, p);
  }
  return acc / samples;
}

double estimate_exchange_score_uniform(
  int dim, double parent_ell, double child_ell, uint32_t samples, uint64_t rng_seed)
{
  if (dim <= 0) return 1.0;

  double mean_prob = 1.0;
  for (int i = 0; i < dim; i++) {
    mean_prob *= prob_admissible_uniform(parent_ell, 2 * child_ell);
  }
  uint64_t repetitions = max<uint64_t>(1, (uint64_t) ceil(1.0 / mean_prob));

  mt19937 gen(rng_seed);
  uniform_real_distribution<double> unif_noise(-parent_ell, parent_ell);

  double acc = 0.0;
  for (uint32_t sample = 0; sample < samples; sample++)
  {
    vector<double> error(dim);
    for (int i = 0; i < dim; i++) {
      error[i] = unif_noise(gen);
    }
    double p = prob_admissible_fixed(error, 2 * child_ell, dim);
    acc += many_witness_success(repetitions, p);
  }
  return acc / samples;
}

vector<vector<double>> sample_residuals(
  uint32_t samples, int dim, bool is_gaussian, double dist_param, uint64_t rng_seed)
{
  vector<vector<double>> residuals(samples, vector<double>(dim));
  if (samples == 0 || dim == 0) return residuals;

  mt19937 gen(rng_seed);
  normal_distribution<double> gaussian_noise(0, dist_param);
  uniform_real_distribution<double> unif_noise(-dist_param, dist_param);

  for (uint32_t sample = 0; sample < samples; sample++) {
    for (int i = 0; i < dim; i++) {
      residuals[sample][i] = is_gaussian ? gaussian_noise(gen) : unif_noise(gen);
    }
  }
  return residuals;
}

double average_many_witness_score_from_products(
  const vector<double>& single_pair_probs, uint64_t pair_count)
{
  if (single_pair_probs.empty()) return 0.0;
  double acc = 0.0;
  for (double p: single_pair_probs) {
    acc += many_witness_success(pair_count, p);
  }
  return acc / single_pair_probs.size();
}

vector<double> sample_p_hash_probs(
  const vector<double>& block_lengths,
  bool is_gaussian,
  double dist_param,
  uint32_t samples,
  uint64_t rng_seed)
{
  if (samples == 0) return {};

  mt19937 gen(rng_seed);
  normal_distribution<double> gaussian_noise(0, dist_param);
  uniform_real_distribution<double> unif_noise(-dist_param, dist_param);

  vector<double> probs(samples, 1.0);
  for (uint32_t sample = 0; sample < samples; sample++)
  {
    double p = 1.0;
    for (double block_length: block_lengths)
    {
      double error = is_gaussian ? gaussian_noise(gen) : unif_noise(gen);
      p *= max(0.0, 1.0 - abs(error) / block_length);
    }
    probs[sample] = clamp_prob(p);
  }
  return probs;
}

double average_p_hash_score(const vector<double>& probs, uint64_t repetitions)
{
  if (probs.empty()) return 0.0;
  double acc = 0.0;
  for (double p: probs) {
    acc += many_witness_success(repetitions, p);
  }
  return acc / probs.size();
}

} // namespace

int main(int argc, char* argv[])
{ 
  cmdline::parser parser;

  parser.add<uint32_t>("m", 'm', "matrix dimension", true, 0);
  parser.add<uint32_t>("d", 'd', "secret dimension", true, 0);
  parser.add<uint32_t>("h", 'h', "secret weight", true, 0);
  parser.add<double>("stddev", '\0', "error stddev", false, 1);
  parser.add<double>("q", 'q', "modulus param", false, 2048);

  parser.add<uint32_t>("t", 't', "level t", false, 2);
  parser.add<uint32_t>("C", 'C', "lsh iteration multiple", false, 2);
  parser.add<double>("rhf", '\0', "root-hermite-factor", false, 1.05);
  
  parser.add<uint32_t>("w1", '\0', "lv 1 weight", false, -1);
  parser.add<uint32_t>("w2", '\0', "lv 2 weight", false, -1);
  parser.add<int>("r1-override", '\0', "override level-1 projection dimension", false, -1);
  parser.add<int>("R1-lsh-override", '\0', "override level-1 LSH repetition", false, -1);
  parser.add<int>("R2-lsh-override", '\0', "override level-2 LSH repetition", false, -1);

  parser.add<uint64_t>("repeat", '\0', "# of experiments", false, 1);
  parser.add<uint32_t>("theory-samples", '\0', "# of Monte Carlo samples for many-witness theory", false, 20000);
  parser.add<uint32_t>("lsh-samples", '\0', "# of Monte Carlo samples for calibrating R_lsh", false, 4000);
  parser.add<uint32_t>("split-samples", '\0', "# of Monte Carlo samples for calibrating r[i]", false, 4000);
  parser.add<string>("ncf-backend", '\0', "NCF backend: ram or file", false, "ram");
  parser.add<string>("ncf-spill-dir", '\0', "spill directory for file-based NCF", false, "./.ncf_spill");
  parser.add<uint64_t>("seed", '\0', "seed for reproducible attack randomness", false, 0);
  parser.add<uint32_t>("threads", '\0', "number of worker threads for NCF repetitions", false, 1);
  parser.add<uint32_t>("repeat-threads", '\0', "number of worker threads across repeated attack runs", false, 1);
  parser.add("theory-only", '\0', "skip empirical attack and print theory estimates only");

  parser.parse_check(argc, argv);

  // LWE parameters
  auto m = parser.get<uint32_t>("m");
  auto d = parser.get<uint32_t>("d");
  auto h = parser.get<uint32_t>("h");
  auto stddev = parser.get<double>("stddev");
  auto q0 = parser.get<double>("q");

  // Attack parameters  
  auto t = parser.get<uint32_t>("t");
  auto C = parser.get<uint32_t>("C");
  auto rhf = parser.get<double>("rhf");
  int r1_override = parser.get<int>("r1-override");
  int R1_lsh_override = parser.get<int>("R1-lsh-override");
  int R2_lsh_override = parser.get<int>("R2-lsh-override");
  
  auto repeat = parser.get<uint64_t>("repeat");
  auto theory_samples = parser.get<uint32_t>("theory-samples");
  auto lsh_samples = parser.get<uint32_t>("lsh-samples");
  auto split_samples = parser.get<uint32_t>("split-samples");
  auto ncf_backend = parser.get<string>("ncf-backend");
  auto ncf_spill_dir = parser.get<string>("ncf-spill-dir");
  bool has_seed = parser.exist("seed");
  uint64_t seed = parser.get<uint64_t>("seed");
  uint32_t threads = parser.get<uint32_t>("threads");
  uint32_t repeat_threads = parser.get<uint32_t>("repeat-threads");
  bool theory_only = parser.exist("theory-only");

  if (ncf_backend != "ram" && ncf_backend != "file") {
    throw invalid_argument("ncf-backend should be either 'ram' or 'file'");
  }

  random_device rd;
  mt19937_64 theory_seed_gen(has_seed ? (seed ^ 0x5448454F52594D43ULL) : rd());
  auto next_theory_seed = [&]() {
    uniform_int_distribution<uint64_t> dist;
    return dist(theory_seed_gen);
  };

  vector<double> q(m);
  for (int i = 0; i < m; i++) {
    q[m-i-1] = q0 * pow(rhf, 2*i);
  }

  vector<double> ell(t+1);
  vector<double> b(t+1);
  ell[0] = 6*stddev;
  b[0] = 0; // dummy; never used
  for (size_t i = 1; i <= t; i++) 
  {
    ell[i] = ell[i-1];
    b[i] = 2*ell[i-1];
  }
  
  vector<uint32_t> w(t+1);
  w[0] = h;
  if (parser.get<uint32_t>("w1") != -1 && parser.get<uint32_t>("w2") != -1) {
    w[1] = parser.get<uint32_t>("w1");
    w[2] = parser.get<uint32_t>("w2");
  }
  else {
    for (size_t i = 1; i <= t; i++)
    {
      std::cout << "Insert w[" << i << "]: "; 
      cin >> w[i];
    }
  }
  
  for (size_t i = 1; i <= t; i++) {
    auto eps = w[i] - w[i-1]/2;
    if (eps < 0)
      throw invalid_argument("w[i] < w[i-1]/2, fail");
    if ((i != t) && (w[i] % 2 != 0))
      throw invalid_argument("Intermediate level w[i] should be even");
    if (eps > d - w[i-1])
      throw invalid_argument("w[i] > d - w[i-1]/2, fail");
  }

  vector<uint64_t> R(t+1);
  R[0] = 0; // dummy: never used
  for (size_t i = 1; i <= t; i++)
  {
    R[i] = ambiguity(d, w[i-1], w[i]); 
  }

  vector<int> r(t+1);
  vector<double> p_rep(t+1);
  vector<double> p_sp(t+1);
  vector<double> vol_ratio(t+1);
  r[0] = m;
  double split_target_mass = 2.0 * (double) C;
  for (size_t i = 1; i <= t; i++)
  {
    r[i] = 0;
    p_rep[i] = 1;
    if (i == t) continue;

    vector<double> coord_lengths(r[i-1]);
    vector<double> coord_moduli(r[i-1]);
    for (int dim = 1; dim <= r[i-1]; dim++)
    {
      coord_lengths[dim - 1] = min(q[m - dim], 2 * ell[i]);
      coord_moduli[dim - 1] = q[m - dim];
    }

    uint64_t pair_count = R[i];
    vol_ratio[i] = 1;
    if (i == 1 && r1_override > 0) {
      r[i] = r1_override;
      p_rep[i] = 1;
      vol_ratio[i] = 1;
      for (int dim = 1; dim <= r[i]; dim++)
      {
        double cur_ratio = coord_lengths[dim - 1] / coord_moduli[dim - 1];
        p_rep[i] *= cur_ratio;
        p_rep[i] *= prob_admissible_gaussian(stddev, coord_lengths[dim - 1]);
        vol_ratio[i] *= cur_ratio;
      }
    }
    else {
      for (int dim = 1; dim <= r[i-1]; dim++)
      {
        double cur_ratio = coord_lengths[dim - 1] / coord_moduli[dim - 1];
        double next_p_rep = p_rep[i] * cur_ratio;
        if (i == 1)
          next_p_rep *= prob_admissible_gaussian(stddev, coord_lengths[dim - 1]);
        else
          next_p_rep *= prob_admissible_uniform(ell[i-1], coord_lengths[dim - 1]);

        if ((double) pair_count * next_p_rep >= split_target_mass) {
          r[i] = dim;
          p_rep[i] = next_p_rep;
          vol_ratio[i] *= cur_ratio;
        }
        else {
          break;
        }
      }
    }
    if (r[i] == 0)
      throw invalid_argument("Cannot set projection dimension r" + to_string(i));

    bool is_gaussian_level = (i == 1);
    double dist_param = is_gaussian_level ? stddev : ell[i-1];
    auto residual_samples = sample_residuals(split_samples, r[i], is_gaussian_level, dist_param, next_theory_seed());
    vector<double> chosen_single_pair_probs(residual_samples.size(), 1.0);
    for (size_t sample = 0; sample < residual_samples.size(); sample++) {
      for (int dim = 1; dim <= r[i]; dim++) {
        chosen_single_pair_probs[sample] *= max(0.0, coord_lengths[dim - 1] - abs(residual_samples[sample][dim - 1])) / coord_moduli[dim - 1];
      }
    }
    p_sp[i] = average_many_witness_score_from_products(chosen_single_pair_probs, pair_count);
  }

  vector<uint64_t> R_lsh(t+1);
  vector<double> p_adm(t+1);
  vector<double> p_hash(t+1);
  vector<double> p_hash_single_mean(t+1);
  vector<vector<double>> hash_block_lengths(t+1);
  for (int i = t; i >= 1; i--)
  {  
    domain dom(r[i-1]);
    for (int k = 0; k < r[i-1] - r[i]; k++) 
      {dom[k] = q[m - r[i-1] + k];}
    for (int k = r[i-1] - r[i]; k < r[i-1]; k++) 
      {dom[k] = ell[i];}

    p_adm[i] = 1;
    for (int k = 0; k < r[i-1] - r[i]; k++)
    {
      if (i == 1) p_adm[i] *= prob_admissible_gaussian(stddev, q[m - r[i-1] + k]);
      else p_adm[i] *= prob_admissible_uniform(ell[i-1], q[m - r[i-1] + k]);
    }
    p_hash_single_mean[i] = 1;

    vector<int> n_tmp(r[i-1]);
    vector<double> b_tmp(r[i-1]);
    for (size_t k = 0; k < r[i-1]; k++) {
      n_tmp[k] = max(1, (int) floor(dom[k] / b[i]));
      b_tmp[k] = (double) dom[k] / n_tmp[k];
      if (n_tmp[k] > 1) 
      {
        if (i != 1) {p_hash_single_mean[i] *= prob_admissible_uniform(ell[i-1], b_tmp[k]);}
        else {p_hash_single_mean[i] *= prob_admissible_gaussian(stddev, b_tmp[k]);}
      }
    }

    uint64_t chosen_R_lsh = max<uint64_t>(1, (uint64_t) ceil(C / p_hash_single_mean[i]));
    if (i == 1 && R1_lsh_override > 0) chosen_R_lsh = (uint64_t) R1_lsh_override;
    if (i == 2 && R2_lsh_override > 0) chosen_R_lsh = (uint64_t) R2_lsh_override;
    bool is_gaussian_level = (i == 1);
    double dist_param = is_gaussian_level ? stddev : ell[i-1];
    auto p_hash_samples = sample_p_hash_probs(
      b_tmp, is_gaussian_level, dist_param, lsh_samples, next_theory_seed());
    R_lsh[i] = chosen_R_lsh;
    p_hash[i] = average_p_hash_score(p_hash_samples, R_lsh[i]);
    hash_block_lengths[i] = b_tmp;
  }

  // GOAL (p_ncf^(1) discrepancy): bottom NCF geometry for i=1 (E[A]E[H] vs E[AH] experiment).
  vector<double> bnd_b;            // LSH block lengths b_tmp (level 1)
  vector<int> bnd_islsh;           // coord is an LSH coord (n_tmp>1)
  double bnd_ell0 = (t == 2) ? ell[0] : 0.0;     // bottom near-collision norm bound
  uint64_t bnd_Rlsh = (t == 2) ? R_lsh[1] : 1;   // R_lsh^(1)
  if (t == 2) {
    bnd_b = hash_block_lengths[1];
    bnd_islsh.assign(r[0], 0);
    domain dom1(r[0]);
    for (int k = 0; k < r[0] - r[1]; k++) dom1[k] = q[m - r[0] + k];
    for (int k = r[0] - r[1]; k < r[0]; k++) dom1[k] = ell[1];
    for (int k = 0; k < r[0]; k++) {
      int nt = max(1, (int) floor(dom1[k] / b[1]));
      bnd_islsh[k] = (nt > 1) ? 1 : 0;
    }
  }

  vector<double> expected_list_size(t+1);
  for (size_t i = 1; i <= t; i++)
  {
    uint64_t list_size = binom(d, w[i]) * (1ull << w[i]);
    double vol_ratio = 1;
    for (size_t j = 1; j <= r[i]; j++) 
    {
      double cur_len = min(q[m-j], 2*ell[i]);
      vol_ratio *= q[m-j] / cur_len;
    }
    expected_list_size[i] = (double) list_size / vol_ratio;
  }
  
  size_t top_level_full_size = binom(d, w[t]) * (1ull << w[t]);
  size_t top_level_size = top_level_full_size;
  
  top_level_size = sqrt(3) * (double) top_level_full_size / sqrt(R[t]);
  expected_list_size[t] = top_level_size;      
  double top_pair_inclusion = 0.0;
  if (top_level_size >= 2 && top_level_full_size >= 2) {
    top_pair_inclusion = ((double) top_level_size / top_level_full_size)
      * ((double) (top_level_size - 1) / (top_level_full_size - 1));
  }
  
  
  std::cout << "---------- Calibrated Parameters ----------" << endl;
  std::cout << "Gram-Schmidt norm = " << q[0] << " -> " << q[m-1]
            << " (assume GSA with rhf =" << rhf << ")" << endl;
  std::cout << "      "
    << setw(6) << "w," << setw(6) << "r," << setw(6) << "ell," << setw(7) << "b_lsh," << setw(8) << "R_lsh,"
    << setw(11) << "p_hash," << setw(11) << "p_adm," << setw(11) << "p_sp," << setw(10) << "R," << setw(9) << "size" << endl;
  std::cout << "lv 0: " 
    << setw(5) << w[0] << "," << setw(5) << r[0] << "," << setw(5) << ell[0] << "," << setw(7) << "-," << setw(7) << R_lsh[1] << ","
    << setw(10) << p_hash[1] << "," << setw(10) << p_adm[1] << "," << setw(11) << "-," << setw(9) << R[1] << ", " << setw(8) << "-" << endl;
  for (size_t i = 1; i < t; i++) {
    std::cout << "lv " << i << ": " 
    << setw(5) << w[i] << "," << setw(5) <<  r[i] << "," << setw(5) << ell[i] << "," << setw(6) <<  b[i] << "," << setw(7) << R_lsh[i+1] << "," 
    << setw(10) << p_hash[i+1] << "," << setw(10) << p_adm[i+1] << "," << setw(10) << p_sp[i] << "," << setw(9) << R[i+1] << "," << setw(9) << expected_list_size[i] << endl;
  }
  
  std::cout << "lv " << t << ": " 
  << setw(5) << w[t] << "," << setw(6) << "-," << setw(6) <<  "-," << setw(6) << b[t] << ",      -,"
  << setw(10) << p_hash[t] << "," << setw(11) << "-," << setw(11) << "-," << "        -," << setw(9) << expected_list_size[t] << endl;
  std::cout << endl;
  /**
   * Original (single-witness) lower-style model in the notation:
   *
   * p_meet >= p_ex^(1) * p_adm^(1) * p_hash^(1)
   *           * (p_sp^(2) * p_adm^(2) * p_hash^(2))^2   for t = 2.
   *
   * Here we keep the same frame in C++:
   * - p_ex^(1)    : Gaussian exchange-style surrogate over r[1]
   * - p_hash^(1)  : Gaussian exchange-style surrogate over r[0]
   * - p_adm^(1)   : already stored in p_adm[1]
   * - p_sp^(2)    : (1 - e^-3) surrogate
   * - p_hash^(2)  : Uniform exchange-style surrogate over r[1]
   * - p_adm^(2)   : already stored in p_adm[2]
   *
   * For t > 2, the same pattern is multiplied level-by-level.
  */
  double p_ex_1_lower = estimate_exchange_score_gaussian(r[1], ell[1], stddev, theory_samples, next_theory_seed());
  double p_hash_1_lower = estimate_exchange_score_gaussian(r[0], ell[0], stddev, theory_samples, next_theory_seed());

  double p_suc_original = p_ex_1_lower * p_hash_1_lower * p_adm[1];

  for (int i = 1; i < t; i++)
  {
    double p_hash_ip1_lower = estimate_exchange_score_uniform(r[i+1], ell[i], ell[i+1], theory_samples, next_theory_seed());
    p_suc_original *= pow((1 - exp(-3)) * p_hash_ip1_lower * p_adm[i+1], (1 << i));
  }

  double p_suc_compressed = 0.0;
  double p_suc_many = 0.0;
  // Model-side decomposition diagnostics (filled in for t == 2 below)
  double model_q2 = 0.0;              // per-child top-survival prob in the model
  double model_p_both_top = 0.0;      // model P[both children survive top] = q2^2 (independence)
  double model_Ntop = 0.0;            // model E[N_top] = (R1/2) * q2^2
  double model_bottom_factor = 0.0;   // per-representation bottom local factor p_rep*p_adm1*p_hash1
  double model_top_single = 0.0;      // single top rep-pair success: incl * p_adm2 * p_hash2

  cout << "---------- p_suc Estimates ----------" << endl;
  if (t == 2)
  {
    vector<double> split_coord_lengths;
    vector<double> split_coord_moduli;
    for (int j = 1; j <= r[1]; j++)
    {
      split_coord_lengths.push_back(min(q[m - j], 2 * ell[1]));
      split_coord_moduli.push_back(q[m - j]);
    }

    uint64_t top_pair_count = R[2];
    uint64_t level1_pair_count = R[1] / 2;

    // Top level pair success for a fixed rep pair:
    // both children are sampled into L2, the pair is admissible, and LSH-NCF finds it.
    double p_sp_2_scale = top_pair_inclusion * p_adm[2];

    vector<double> p_hash_block_lengths_2(r[1]);
    for (int j = 0; j < r[1]; j++) {
      p_hash_block_lengths_2[j] = b[2];
    }

    double p_rep_1_mean = p_rep[1];
    double compressed_p_lv_2to1 = many_witness_success(
      top_pair_count, clamp_prob(top_pair_inclusion * p_adm[2] * p_hash[2]));
    model_top_single = clamp_prob(top_pair_inclusion * p_adm[2] * p_hash[2]);
    model_q2 = compressed_p_lv_2to1;
    model_p_both_top = model_q2 * model_q2;
    model_Ntop = (double) level1_pair_count * model_p_both_top;
    model_bottom_factor = p_rep_1_mean * p_adm[1] * p_hash[1];
    p_suc_compressed = many_witness_success(
      level1_pair_count,
      clamp_prob(p_rep_1_mean * p_adm[1] * many_witness_success(
        2, p_hash[1] * compressed_p_lv_2to1 * compressed_p_lv_2to1)));
    p_suc_many = estimate_p_suc_many_t2(
      level1_pair_count,
      r[0], r[1],
      split_coord_lengths, split_coord_moduli,
      stddev, p_adm[1],
      hash_block_lengths[1], R_lsh[1],
      ell[1], p_hash_block_lengths_2, R_lsh[2],
      top_pair_count, p_sp_2_scale,
      theory_samples, next_theory_seed());
    cout << "* p_suc by original (single-witness) model: "
         << p_suc_original << endl;
    cout << "* p_suc by compressed many-witness model: "
         << p_suc_compressed << endl;
    cout << "* p_suc by many-witness model: "
         << p_suc_many << endl;
  }
  cout << endl;   
  if (theory_only) {
    return 0;
  }
  
  //////////////////////////////////////////////////////

  int success_count = 0;
  int unwanted_count = 0;
  vector<double> list_sizes(t+1);
  vector<double> collision_numbers(t+1);
  double top_target_class_count_sum = 0.0;
  uint64_t top_target_class_positive_runs = 0;
  uint64_t top_target_class_positive_successes = 0;
  uint64_t top_target_class_zero_successes = 0;
  double tracked_top_child_count_sum = 0.0;
  uint64_t tracked_top_child_positive_count = 0;
  uint64_t tracked_top_child_sample_count = 0;
  uint64_t tracked_top_child_survivor_count = 0;
  uint64_t tracked_top_child_survivor_with_zero_pairs = 0;
  double tracked_rand_child_count_sum = 0.0;
  uint64_t tracked_rand_child_positive_count = 0;
  uint64_t tracked_rand_child_sample_count = 0;
  uint64_t tracked_rand_child_survivor_count = 0;
  double stage_listincl_sum = 0.0;
  double stage_admiss_sum = 0.0;
  uint64_t stage_child_samples = 0;
  double be_unc_A = 0.0, be_unc_H = 0.0, be_unc_AH = 0.0; uint64_t be_unc_n = 0;
  double be_unc_AHw = 0.0, be_unc_w = 0.0, be_unc_union = 0.0;   // TILT + LB
  double be_top_A = 0.0, be_top_H = 0.0, be_top_AH = 0.0, be_top_union = 0.0; uint64_t be_top_n = 0;
  uint64_t tracked_class_sample_count = 0;
  uint64_t tracked_class_both_survive = 0;
  uint64_t tracked_class_any_survive = 0;
  uint64_t left_child_survivor_sum = 0;
  uint64_t left_child_partner_sum = 0;
  double top_target_class_count_sq_sum = 0.0;
  double top_target_class_factorial_sum = 0.0;
  vector<uint64_t> ntop_run_hist;
  vector<uint64_t> ntop_success_hist;

  auto start = chrono::steady_clock::now();
  mt19937_64 master_gen(has_seed ? seed : rd());
  uniform_int_distribution<uint64_t> seed_dist;

  struct IterSeeds {
    uint64_t instance_seed;
    uint64_t top_level_seed;
    vector<uint64_t> ncf_seeds;
  };
  vector<IterSeeds> iter_seeds(repeat);
  for (size_t iter = 0; iter < repeat; iter++)
  {
    iter_seeds[iter].instance_seed = seed_dist(master_gen);
    iter_seeds[iter].top_level_seed = seed_dist(master_gen);
    iter_seeds[iter].ncf_seeds.resize(t+1);
    for (size_t i = 1; i <= t; i++) {
      iter_seeds[iter].ncf_seeds[i] = seed_dist(master_gen);
    }
  }

  struct LocalStats {
    int success_count = 0;
    int unwanted_count = 0;
    vector<double> list_sizes;
    vector<double> collision_numbers;
    double top_target_class_count_sum = 0.0;
    double top_target_class_count_sq_sum = 0.0;       // Σ n^2  (for Var[N_top])
    double top_target_class_factorial_sum = 0.0;      // Σ n(n-1)  (E[N(N-1)] factorial moment)
    uint64_t top_target_class_positive_runs = 0;
    uint64_t top_target_class_positive_successes = 0;
    uint64_t top_target_class_zero_successes = 0;
    vector<uint64_t> ntop_run_hist;                   // ntop_run_hist[n]   = #runs with N_top=n
    vector<uint64_t> ntop_success_hist;               // ntop_success_hist[n]= #runs with N_top=n AND success
    double tracked_top_child_count_sum = 0.0;
    uint64_t tracked_top_child_positive_count = 0;
    uint64_t tracked_top_child_sample_count = 0;
    uint64_t tracked_top_child_survivor_count = 0;
    uint64_t tracked_top_child_survivor_with_zero_pairs = 0;
    double tracked_rand_child_count_sum = 0.0;          // GOAL §7: random child X_top
    uint64_t tracked_rand_child_positive_count = 0;
    uint64_t tracked_rand_child_sample_count = 0;
    uint64_t tracked_rand_child_survivor_count = 0;
    double stage_listincl_sum = 0.0;                    // GOAL Table 6: per-child list-included rep-pairs
    double stage_admiss_sum = 0.0;                      //   admissible (norm<=ell) rep-pairs
    uint64_t stage_child_samples = 0;
    // GOAL p_ncf^(1): E[A], E[H], E[AH] over target rep pairs (d = y1-y2 bottom residual).
    double be_unc_A = 0.0, be_unc_H = 0.0, be_unc_AH = 0.0; uint64_t be_unc_n = 0;
    double be_unc_AHw = 0.0, be_unc_w = 0.0, be_unc_union = 0.0;   // TILT + LB
    double be_top_A = 0.0, be_top_H = 0.0, be_top_AH = 0.0, be_top_union = 0.0; uint64_t be_top_n = 0;
    uint64_t tracked_class_sample_count = 0;
    uint64_t tracked_class_both_survive = 0;
    uint64_t tracked_class_any_survive = 0;
    uint64_t left_child_survivor_sum = 0;
    uint64_t left_child_partner_sum = 0;
    LocalStats(size_t levels) : list_sizes(levels, 0.0), collision_numbers(levels, 0.0) {}
  };

  auto run_attack_iteration = [&](size_t iter, LocalStats& stats)
  {
    constexpr size_t tracked_target_pair_samples = 16;

    matrix M; matrix B; secret s; vector<double> e;
    gen_noisy_instance(
      m, d, h, stddev, q,
      M, B, s, e, iter_seeds[iter].instance_seed);
    auto Mtrans = transpose(M);

    mt19937_64 tracked_pair_gen(iter_seeds[iter].instance_seed ^ 0x545241434B504149ULL);
    vector<secret> tracked_children;
    vector<pair<secret, secret>> tracked_class_pairs;
    set<secret> tracked_top_outputs;
    for (size_t sample = 0; sample < tracked_target_pair_samples; sample++)
    {
      secret tracked_child_1;
      secret tracked_child_2;
      if (!sample_target_level1_pair(s, w[1], tracked_pair_gen, tracked_child_1, tracked_child_2)) {
        continue;
      }
      tracked_children.push_back(tracked_child_1);
      tracked_children.push_back(tracked_child_2);
      tracked_class_pairs.emplace_back(tracked_child_1, tracked_child_2);
      tracked_top_outputs.insert(tracked_child_1);
      tracked_top_outputs.insert(tracked_child_2);
    }
    // GOAL §7: also track unconditional random weight-w1 children (background X_top).
    vector<secret> tracked_rand_children;
    for (size_t sample = 0; sample < tracked_target_pair_samples; sample++) {
      secret rc = sample_random_level1_child(d, w[1], tracked_pair_gen);
      tracked_rand_children.push_back(rc);
      tracked_top_outputs.insert(rc);
    }
    tracked_pair_map tracked_top_pairs;

    set<secret> candidate_S;
    set<secret> top_level_survivors;
    set<secret> basic_secret = enumerate_secrets(w[t], w[t]);
    vector<secret> basic_secret_vec(basic_secret.begin(), basic_secret.end());
    mt19937 gen(iter_seeds[iter].top_level_seed);
    uniform_int_distribution<int64_t> randindex(0, basic_secret_vec.size() - 1);

    while (candidate_S.size() < top_level_size)
    {
      auto index = randindex(gen);
      secret tmp(basic_secret_vec[index]);
      tmp.resize(d);
      shuffle(tmp.begin(), tmp.end(), gen);
      candidate_S.insert(tmp);
    }

    // GOAL Table 6: snapshot of top list S_top and its residual map (filled at i==t).
    set<secret> stage_top_list;
    map<secret, vector<double>> stage_ms_map;
    double stage_ell = (t == 2) ? ell[1] : 0.0;

    for (int i = t; i >= 1; i--)
    {
      list L;
      for (auto s_cand: candidate_S)
      {
        auto Ms = babaiNP(matmul(Mtrans, s_cand), B, r[i-1]);
        L.push_back(make_pair(s_cand, Ms));
      }

      stats.list_sizes[i] += L.size();

      if (t == 2 && i == t) {
        stage_top_list = candidate_S;
        for (const auto& s_Ms: L) stage_ms_map[s_Ms.first] = s_Ms.second;
      }

      domain dom(r[i-1]);
      for (int k = 0; k < r[i-1] - r[i]; k++)
        {dom[k] = q[m - r[i-1] + k];}
      for (int k = r[i-1] - r[i]; k < r[i-1]; k++)
        {dom[k] = ell[i];}

      size_t collision_nums = 0;
      uint64_t ncf_seed = iter_seeds[iter].ncf_seeds[i];
      if (ncf_backend == "file") {
        if (t == 2 && i == t && !tracked_children.empty()) {
          candidate_S = NCF_lsh_file(
            dom, L, ell[i-1], w[i-1], b[i], R_lsh[i],
            collision_nums, tracked_top_outputs, tracked_top_pairs,
            ncf_spill_dir, ncf_seed, threads);
        }
        else {
          candidate_S = NCF_lsh_file(
            dom, L, ell[i-1], w[i-1], b[i], R_lsh[i],
            collision_nums, ncf_spill_dir, ncf_seed, threads);
        }
      }
      else {
        if (t == 2 && i == t && !tracked_children.empty()) {
          candidate_S = NCF_lsh_ram(
            dom, L, ell[i-1], w[i-1], b[i], R_lsh[i],
            collision_nums, tracked_top_outputs, tracked_top_pairs,
            ncf_seed, threads);
        }
        else {
          candidate_S = NCF_lsh_ram(
            dom, L, ell[i-1], w[i-1], b[i], R_lsh[i],
            collision_nums, ncf_seed, threads);
        }
      }
      stats.collision_numbers[i] += collision_nums;
      if (t == 2 && i == t) {
        top_level_survivors = candidate_S;
      }
    }

    bool success = false;
    if (candidate_S.size() != 0) {
      success = (find(candidate_S.begin(), candidate_S.end(), s) != candidate_S.end());
    }

    if (t == 2) {
      uint64_t top_target_class_count = count_target_level1_classes(top_level_survivors, s);
      stats.top_target_class_count_sum += (double) top_target_class_count;
      stats.top_target_class_count_sq_sum += (double) top_target_class_count * (double) top_target_class_count;
      if (top_target_class_count > 1)
        stats.top_target_class_factorial_sum +=
          (double) top_target_class_count * (double) (top_target_class_count - 1);
      if (stats.ntop_run_hist.size() <= top_target_class_count) {
        stats.ntop_run_hist.resize(top_target_class_count + 1, 0);
        stats.ntop_success_hist.resize(top_target_class_count + 1, 0);
      }
      stats.ntop_run_hist[top_target_class_count]++;
      if (success) stats.ntop_success_hist[top_target_class_count]++;
      uint64_t left_child_survivors = 0;
      uint64_t left_child_partner_survivors = 0;
      count_target_child_survival(
        top_level_survivors, s, w[1], left_child_survivors, left_child_partner_survivors);
      stats.left_child_survivor_sum += left_child_survivors;
      stats.left_child_partner_sum += left_child_partner_survivors;
      if (top_target_class_count > 0) {
        stats.top_target_class_positive_runs++;
        if (success) stats.top_target_class_positive_successes++;
      }
      else if (success) {
        stats.top_target_class_zero_successes++;
      }

      for (const auto& child: tracked_children)
      {
        auto iter = tracked_top_pairs.find(child);
        uint64_t count = (iter == tracked_top_pairs.end()) ? 0 : iter->second.size();
        bool survives_top = (top_level_survivors.find(child) != top_level_survivors.end());
        stats.tracked_top_child_count_sum += (double) count;
        stats.tracked_top_child_positive_count += (count > 0);
        stats.tracked_top_child_sample_count++;
        stats.tracked_top_child_survivor_count += survives_top;
        if (survives_top && count == 0) {
          stats.tracked_top_child_survivor_with_zero_pairs++;
        }
      }

      for (const auto& child: tracked_rand_children)
      {
        auto it = tracked_top_pairs.find(child);
        uint64_t count = (it == tracked_top_pairs.end()) ? 0 : it->second.size();
        bool survives_top = (top_level_survivors.find(child) != top_level_survivors.end());
        stats.tracked_rand_child_count_sum += (double) count;
        stats.tracked_rand_child_positive_count += (count > 0);
        stats.tracked_rand_child_sample_count++;
        stats.tracked_rand_child_survivor_count += survives_top;
      }

      // GOAL Table 6: per-child stage breakdown (candidate=R2 -> list-included -> admissible -> dedup=X_top).
      for (const auto& child: tracked_children)
      {
        uint64_t listincl = 0, admiss = 0;
        for (const auto& sa: stage_top_list) {
          secret sb = subtract_secret(sa, child);     // (sa, sb=sa-child): rep-pair of child if sb in S_top
          if (stage_top_list.find(sb) == stage_top_list.end()) continue;
          listincl++;
          const auto& msa = stage_ms_map[sa];
          const auto& msb = stage_ms_map[sb];
          double mx = 0.0;
          for (size_t k = 0; k < msa.size() && k < msb.size(); k++)
            mx = max(mx, fabs(msa[k] - msb[k]));
          if (mx <= stage_ell) admiss++;
        }
        stats.stage_listincl_sum += (double) listincl;
        stats.stage_admiss_sum += (double) admiss;
        stats.stage_child_samples++;
      }

      for (const auto& class_pair: tracked_class_pairs)
      {
        bool left_survives =
          (top_level_survivors.find(class_pair.first) != top_level_survivors.end());
        bool right_survives =
          (top_level_survivors.find(class_pair.second) != top_level_survivors.end());
        stats.tracked_class_sample_count++;
        if (left_survives && right_survives) stats.tracked_class_both_survive++;
        if (left_survives || right_survives) stats.tracked_class_any_survive++;

        // GOAL p_ncf^(1): bottom residual d = y1 - y2, then A(d), C(d), H(d).
        secret a = class_pair.first, bsec = class_pair.second;
        auto ya = babaiNP(matmul(Mtrans, a), B, r[0]);
        auto yb = babaiNP(matmul(Mtrans, bsec), B, r[0]);
        double mx = 0.0, Cd = 1.0;
        size_t kn = min(ya.size(), yb.size());
        for (size_t k = 0; k < kn; k++) {
          double dk = ya[k] - yb[k];
          if (fabs(dk) > mx) mx = fabs(dk);
          if (k < bnd_islsh.size() && bnd_islsh[k] && k < bnd_b.size() && bnd_b[k] > 0)
            Cd *= max(0.0, 1.0 - fabs(dk) / bnd_b[k]);
        }
        double Ad = (mx <= bnd_ell0) ? 1.0 : 0.0;
        double Hd = 1.0 - pow(1.0 - Cd, (double) bnd_Rlsh);
        stats.be_unc_A += Ad; stats.be_unc_H += Hd; stats.be_unc_AH += Ad * Hd; stats.be_unc_n++;
        // TILT: box-overlap survival weight w(d) = prod (1 - |d_k|/(2*ell_top))_+, ell_top = bnd_ell0
        double wtilt = 1.0;
        for (size_t k = 0; k < kn; k++) {
          double dk = ya[k] - yb[k];
          wtilt *= max(0.0, 1.0 - fabs(dk) / (2.0 * bnd_ell0));
        }
        stats.be_unc_AHw += Ad * Hd * wtilt; stats.be_unc_w += wtilt;
        stats.be_unc_union += 1.0 - (1.0 - Ad*Hd)*(1.0 - Ad*Hd);
      }

      // GOAL p_ncf^(1) top-conditioned: iterate ACTUAL top-survived target classes (s1=x, s2=x-s both in S~1).
      for (const auto& x: top_level_survivors)
      {
        if (hamming_weight(x) != w[1]) continue;
        secret partner = subtract_secret(x, s);
        if (hamming_weight(partner) != w[1]) continue;
        if (top_level_survivors.find(partner) == top_level_survivors.end()) continue;
        secret a = x, bsec = partner;
        auto ya = babaiNP(matmul(Mtrans, a), B, r[0]);
        auto yb = babaiNP(matmul(Mtrans, bsec), B, r[0]);
        double mx = 0.0, Cd = 1.0; size_t kn = min(ya.size(), yb.size());
        for (size_t k = 0; k < kn; k++) {
          double dk = ya[k] - yb[k];
          if (fabs(dk) > mx) mx = fabs(dk);
          if (k < bnd_islsh.size() && bnd_islsh[k] && k < bnd_b.size() && bnd_b[k] > 0)
            Cd *= max(0.0, 1.0 - fabs(dk) / bnd_b[k]);
        }
        double Ad = (mx <= bnd_ell0) ? 1.0 : 0.0;
        double Hd = 1.0 - pow(1.0 - Cd, (double) bnd_Rlsh);
        stats.be_top_A += Ad; stats.be_top_H += Hd; stats.be_top_AH += Ad * Hd;
        stats.be_top_union += 1.0 - (1.0 - Ad * Hd) * (1.0 - Ad * Hd);
        stats.be_top_n++;
      }
    }

    if (success) {
      stats.success_count++;
    }
    if (candidate_S.size() > 2) {
      stats.unwanted_count++;
    }
  };

  ///////////////////////////////////////////////////////////////////////////////////////// Original (RAM)
  uint32_t outer_threads = max<uint32_t>(1, repeat_threads);
  outer_threads = min<uint32_t>(outer_threads, max<uint64_t>(1, repeat));
  if (outer_threads == 1)
  {
    LocalStats stats(t+1);
    for (size_t iter = 0; iter < repeat; iter++)
    {
      std::cout << "... Runnning " << iter + 1 << "-th, until now "
        << stats.success_count << " successes" << '\r' << std::flush;
      run_attack_iteration(iter, stats);
    }
    success_count = stats.success_count;
    unwanted_count = stats.unwanted_count;
    list_sizes = stats.list_sizes;
    collision_numbers = stats.collision_numbers;
    top_target_class_count_sum = stats.top_target_class_count_sum;
    top_target_class_positive_runs = stats.top_target_class_positive_runs;
    top_target_class_positive_successes = stats.top_target_class_positive_successes;
    top_target_class_zero_successes = stats.top_target_class_zero_successes;
    tracked_top_child_count_sum = stats.tracked_top_child_count_sum;
    tracked_top_child_positive_count = stats.tracked_top_child_positive_count;
    tracked_top_child_sample_count = stats.tracked_top_child_sample_count;
    tracked_top_child_survivor_count = stats.tracked_top_child_survivor_count;
    tracked_top_child_survivor_with_zero_pairs = stats.tracked_top_child_survivor_with_zero_pairs;
    tracked_rand_child_count_sum = stats.tracked_rand_child_count_sum;
    tracked_rand_child_positive_count = stats.tracked_rand_child_positive_count;
    tracked_rand_child_sample_count = stats.tracked_rand_child_sample_count;
    tracked_rand_child_survivor_count = stats.tracked_rand_child_survivor_count;
    stage_listincl_sum = stats.stage_listincl_sum;
    stage_admiss_sum = stats.stage_admiss_sum;
    stage_child_samples = stats.stage_child_samples;
    be_unc_A = stats.be_unc_A; be_unc_H = stats.be_unc_H; be_unc_AH = stats.be_unc_AH; be_unc_n = stats.be_unc_n;
    be_unc_AHw = stats.be_unc_AHw; be_unc_w = stats.be_unc_w; be_unc_union = stats.be_unc_union;
    be_top_A = stats.be_top_A; be_top_H = stats.be_top_H; be_top_AH = stats.be_top_AH;
    be_top_union = stats.be_top_union; be_top_n = stats.be_top_n;
    tracked_class_sample_count = stats.tracked_class_sample_count;
    tracked_class_both_survive = stats.tracked_class_both_survive;
    tracked_class_any_survive = stats.tracked_class_any_survive;
    left_child_survivor_sum = stats.left_child_survivor_sum;
    left_child_partner_sum = stats.left_child_partner_sum;
    top_target_class_count_sq_sum = stats.top_target_class_count_sq_sum;
    top_target_class_factorial_sum = stats.top_target_class_factorial_sum;
    ntop_run_hist = stats.ntop_run_hist;
    ntop_success_hist = stats.ntop_success_hist;
  }
  else
  {
    vector<LocalStats> all_stats;
    all_stats.reserve(outer_threads);
    for (uint32_t thread_idx = 0; thread_idx < outer_threads; thread_idx++) {
      all_stats.emplace_back(t+1);
    }

    vector<thread> repeat_workers;
    repeat_workers.reserve(outer_threads);
    for (uint32_t thread_idx = 0; thread_idx < outer_threads; thread_idx++)
    {
      repeat_workers.emplace_back([&, thread_idx]() {
        for (size_t iter = thread_idx; iter < repeat; iter += outer_threads) {
          run_attack_iteration(iter, all_stats[thread_idx]);
        }
      });
    }
    for (auto& worker: repeat_workers) {
      worker.join();
    }

    for (uint32_t thread_idx = 0; thread_idx < outer_threads; thread_idx++)
    {
      success_count += all_stats[thread_idx].success_count;
      unwanted_count += all_stats[thread_idx].unwanted_count;
      for (size_t i = 1; i <= t; i++) {
        list_sizes[i] += all_stats[thread_idx].list_sizes[i];
        collision_numbers[i] += all_stats[thread_idx].collision_numbers[i];
      }
      top_target_class_count_sum += all_stats[thread_idx].top_target_class_count_sum;
      top_target_class_positive_runs += all_stats[thread_idx].top_target_class_positive_runs;
      top_target_class_positive_successes += all_stats[thread_idx].top_target_class_positive_successes;
      top_target_class_zero_successes += all_stats[thread_idx].top_target_class_zero_successes;
      tracked_top_child_count_sum += all_stats[thread_idx].tracked_top_child_count_sum;
      tracked_top_child_positive_count += all_stats[thread_idx].tracked_top_child_positive_count;
      tracked_top_child_sample_count += all_stats[thread_idx].tracked_top_child_sample_count;
      tracked_top_child_survivor_count += all_stats[thread_idx].tracked_top_child_survivor_count;
      tracked_top_child_survivor_with_zero_pairs += all_stats[thread_idx].tracked_top_child_survivor_with_zero_pairs;
      tracked_rand_child_count_sum += all_stats[thread_idx].tracked_rand_child_count_sum;
      tracked_rand_child_positive_count += all_stats[thread_idx].tracked_rand_child_positive_count;
      tracked_rand_child_sample_count += all_stats[thread_idx].tracked_rand_child_sample_count;
      tracked_rand_child_survivor_count += all_stats[thread_idx].tracked_rand_child_survivor_count;
      stage_listincl_sum += all_stats[thread_idx].stage_listincl_sum;
      stage_admiss_sum += all_stats[thread_idx].stage_admiss_sum;
      stage_child_samples += all_stats[thread_idx].stage_child_samples;
      be_unc_A += all_stats[thread_idx].be_unc_A; be_unc_H += all_stats[thread_idx].be_unc_H;
      be_unc_AH += all_stats[thread_idx].be_unc_AH; be_unc_n += all_stats[thread_idx].be_unc_n;
      be_unc_AHw += all_stats[thread_idx].be_unc_AHw; be_unc_w += all_stats[thread_idx].be_unc_w; be_unc_union += all_stats[thread_idx].be_unc_union;
      be_top_A += all_stats[thread_idx].be_top_A; be_top_H += all_stats[thread_idx].be_top_H;
      be_top_AH += all_stats[thread_idx].be_top_AH; be_top_union += all_stats[thread_idx].be_top_union;
      be_top_n += all_stats[thread_idx].be_top_n;
      tracked_class_sample_count += all_stats[thread_idx].tracked_class_sample_count;
      tracked_class_both_survive += all_stats[thread_idx].tracked_class_both_survive;
      tracked_class_any_survive += all_stats[thread_idx].tracked_class_any_survive;
      left_child_survivor_sum += all_stats[thread_idx].left_child_survivor_sum;
      left_child_partner_sum += all_stats[thread_idx].left_child_partner_sum;
      top_target_class_count_sq_sum += all_stats[thread_idx].top_target_class_count_sq_sum;
      top_target_class_factorial_sum += all_stats[thread_idx].top_target_class_factorial_sum;
      const auto& th_run_hist = all_stats[thread_idx].ntop_run_hist;
      const auto& th_suc_hist = all_stats[thread_idx].ntop_success_hist;
      if (ntop_run_hist.size() < th_run_hist.size()) {
        ntop_run_hist.resize(th_run_hist.size(), 0);
        ntop_success_hist.resize(th_run_hist.size(), 0);
      }
      for (size_t n = 0; n < th_run_hist.size(); n++) {
        ntop_run_hist[n] += th_run_hist[n];
        ntop_success_hist[n] += th_suc_hist[n];
      }
    }
  }
  ///////////////////////////////////////////////////////////////////////////////////////// 

  auto end = chrono::steady_clock::now();

  std::cout << "----------- Takes " 
      << chrono::duration_cast<chrono::milliseconds>(end - start).count()
      << " ms for " << repeat << " runs -----------------" << endl;
  double real_success = (double) success_count / repeat;
  std::cout << "Success prob: " << real_success
        << " (# multiple sol: " << (double) unwanted_count / repeat << ")" << endl;
  std::cout << "|S_i|: real, theory" << endl;
  for (size_t i = 1; i <= t; i++)
    std::cout << "lv " << i << ": " << (double) list_sizes[i] / repeat << ", " 
        << expected_list_size[i] << endl;
  if (t == 2)
  {
    double top_target_class_mean = top_target_class_count_sum / repeat;
    // N_top distribution diagnostics (GOAL table 4): variance, dispersion, factorial moment.
    double ntop_var = top_target_class_count_sq_sum / repeat - top_target_class_mean * top_target_class_mean;
    double ntop_var_over_mean = (top_target_class_mean > 0.0) ? ntop_var / top_target_class_mean : 0.0;
    double ntop_factorial = top_target_class_factorial_sum / repeat;       // E[N(N-1)]
    double ntop_poisson_factorial = top_target_class_mean * top_target_class_mean; // Poisson E[N]^2
    double ntop_empirical_p0 = (ntop_run_hist.empty() ? 0.0 : (double) ntop_run_hist[0] / repeat);
    double ntop_exp_neg_mean = exp(-top_target_class_mean);
    // pairwise covariance proxy: (E[N(N-1)] - E[N]^2) / (K*(K-1)) averaged; here report Cov-sum = E[N(N-1)]-E[N]^2
    double ntop_covsum = ntop_factorial - ntop_poisson_factorial;
    double top_target_class_posfrac = (double) top_target_class_positive_runs / repeat;
    double top_target_class_poisson = 1.0 - exp(-top_target_class_mean);
    uint64_t top_target_class_zero_runs = repeat - top_target_class_positive_runs;
    double success_given_top_pos = (top_target_class_positive_runs == 0) ? 0.0
      : (double) top_target_class_positive_successes / top_target_class_positive_runs;
    double success_given_top_zero = (top_target_class_zero_runs == 0) ? 0.0
      : (double) top_target_class_zero_successes / top_target_class_zero_runs;
    double tracked_top_child_mean = (tracked_top_child_sample_count == 0) ? 0.0
      : tracked_top_child_count_sum / tracked_top_child_sample_count;
    double tracked_top_child_posfrac = (tracked_top_child_sample_count == 0) ? 0.0
      : (double) tracked_top_child_positive_count / tracked_top_child_sample_count;
    double tracked_top_child_survivor_frac = (tracked_top_child_sample_count == 0) ? 0.0
      : (double) tracked_top_child_survivor_count / tracked_top_child_sample_count;
    double tracked_top_child_survivor_zero_pair_frac = (tracked_top_child_sample_count == 0) ? 0.0
      : (double) tracked_top_child_survivor_with_zero_pairs / tracked_top_child_sample_count;
    double top_single_pair_success = clamp_prob(top_pair_inclusion * p_adm[2] * p_hash[2]);
    double tracked_top_child_model_mean = R[2] * top_single_pair_success;
    double tracked_top_child_model_posfrac = many_witness_success(R[2], top_single_pair_success);
    // Empirical per-class (target witness pair) top-survival decomposition.
    double emp_class_both_frac = (tracked_class_sample_count == 0) ? 0.0
      : (double) tracked_class_both_survive / tracked_class_sample_count;
    double emp_class_any_frac = (tracked_class_sample_count == 0) ? 0.0
      : (double) tracked_class_any_survive / tracked_class_sample_count;
    // Conditional survival of the partner child given one child survives:
    //   rho = P[both survive] / P[a single child survives].
    double emp_partner_given_one = (tracked_top_child_survivor_count == 0) ? 0.0
      : (double) tracked_class_both_survive / tracked_top_child_survivor_count;
    // Empirical E[N_top] / (R1/2) = P[a target witness class has both children in S_top].
    uint64_t level1_pair_count_out = R[1] / 2;
    double emp_class_both_from_Ntop = (level1_pair_count_out == 0) ? 0.0
      : top_target_class_mean / (double) level1_pair_count_out;
    // Whole-survivor-set measurement of single-child survival and partner correlation.
    //   emp_q2_single = (mean # surviving witness children) / R1
    //   emp_rho       = P[partner survives | child survives]
    double emp_q2_single = (R[1] == 0) ? 0.0
      : (double) left_child_survivor_sum / ((double) repeat * (double) R[1]);
    double emp_rho = (left_child_survivor_sum == 0) ? 0.0
      : (double) left_child_partner_sum / (double) left_child_survivor_sum;

    std::cout << "Top-stage target witness-class count: mean = "
              << top_target_class_mean
              << ", positive fraction = " << top_target_class_posfrac
              << ", 1-exp(-mean) = " << top_target_class_poisson << endl;
    std::cout << "Conditional success: P(suc | top>0) = "
              << success_given_top_pos
              << ", P(suc | top=0) = " << success_given_top_zero << endl;
    std::cout << "Tracked top child X_top: mean = "
              << tracked_top_child_mean
              << ", positive fraction = " << tracked_top_child_posfrac
              << ", survivor fraction = " << tracked_top_child_survivor_frac
              << ", survivor&zero-pairs fraction = " << tracked_top_child_survivor_zero_pair_frac
              << ", Bin-model mean = " << tracked_top_child_model_mean
              << ", Bin-model positive fraction = " << tracked_top_child_model_posfrac
              << endl;
    std::cout << "ScanSummary"
              << " q=" << q0
              << " r1=" << r[1]
              << " original=" << p_suc_original
              << " compressed=" << p_suc_compressed
              << " many=" << p_suc_many
              << " real=" << real_success
              << " top_target_class_mean=" << top_target_class_mean
              << " top_target_class_posfrac=" << top_target_class_posfrac
              << " top_target_class_poisson=" << top_target_class_poisson
              << " success_given_top_pos=" << success_given_top_pos
              << " success_given_top_zero=" << success_given_top_zero
              << " tracked_top_child_mean=" << tracked_top_child_mean
              << " tracked_top_child_posfrac=" << tracked_top_child_posfrac
              << " tracked_top_child_survivor_frac=" << tracked_top_child_survivor_frac
              << " tracked_top_child_survivor_zero_pair_frac=" << tracked_top_child_survivor_zero_pair_frac
              << " tracked_top_child_model_mean=" << tracked_top_child_model_mean
              << " tracked_top_child_model_posfrac=" << tracked_top_child_model_posfrac
              << " model_q2=" << model_q2
              << " model_p_both_top=" << model_p_both_top
              << " model_Ntop=" << model_Ntop
              << " model_bottom_factor=" << model_bottom_factor
              << " model_top_single=" << model_top_single
              << " emp_class_both_frac=" << emp_class_both_frac
              << " emp_class_any_frac=" << emp_class_any_frac
              << " emp_partner_given_one=" << emp_partner_given_one
              << " emp_class_both_from_Ntop=" << emp_class_both_from_Ntop
              << " emp_q2_single=" << emp_q2_single
              << " emp_rho=" << emp_rho
              << " p_rep1=" << p_rep[1]
              << " p_adm1=" << p_adm[1]
              << " p_hash1=" << p_hash[1]
              << " p_adm2=" << p_adm[2]
              << " p_hash2=" << p_hash[2]
              << " R1=" << R[1]
              << " R2=" << R[2]
              << endl;

    // GOAL §7 Table 6: child-type comparison (target-conditioned vs unconditional random child).
    double rc_mean = (tracked_rand_child_sample_count == 0) ? 0.0
      : tracked_rand_child_count_sum / (double) tracked_rand_child_sample_count;
    double rc_posfrac = (tracked_rand_child_sample_count == 0) ? 0.0
      : (double) tracked_rand_child_positive_count / (double) tracked_rand_child_sample_count;
    double rc_survfrac = (tracked_rand_child_sample_count == 0) ? 0.0
      : (double) tracked_rand_child_survivor_count / (double) tracked_rand_child_sample_count;
    std::cout << "ChildType"
              << " q=" << q0
              << " r1=" << r[1]
              << " tgt_Xtop_mean=" << tracked_top_child_mean
              << " tgt_survfrac=" << tracked_top_child_survivor_frac
              << " rand_Xtop_mean=" << rc_mean
              << " rand_posfrac=" << rc_posfrac
              << " rand_survfrac=" << rc_survfrac
              << " rand_samples=" << tracked_rand_child_sample_count
              << " model_Xtop_mean=" << tracked_top_child_model_mean
              << endl;

    // GOAL §7 Table 6: per-child stage breakdown candidate(R2) -> list-included -> admissible -> dedup(X_top).
    double stage_listincl_mean = (stage_child_samples == 0) ? 0.0
      : stage_listincl_sum / (double) stage_child_samples;
    double stage_admiss_mean = (stage_child_samples == 0) ? 0.0
      : stage_admiss_sum / (double) stage_child_samples;
    std::cout << "StageBreakdown"
              << " q=" << q0
              << " r1=" << r[1]
              << " candidate_R2=" << R[2]
              << " listincl_mean=" << stage_listincl_mean
              << " admiss_mean=" << stage_admiss_mean
              << " dedup_Xtop_mean=" << tracked_top_child_mean
              << " model_listincl=" << (R[2] * top_pair_inclusion)
              << " top_pair_inclusion=" << top_pair_inclusion
              << endl;

    // GOAL p_ncf^(1): E[A]E[H] vs E[AH] (uncond & top-conditioned) + symmetric class union.
    auto sd = [](double s, uint64_t n){ return n ? s/(double)n : 0.0; };
    std::cout << "BottomNCF"
              << " q=" << q0
              << " r1=" << r[1]
              << " p_adm1_model=" << p_adm[1]
              << " p_hash1_model=" << p_hash[1]
              << " p_prod_model=" << (p_adm[1]*p_hash[1])
              << " E_A_unc=" << sd(be_unc_A,be_unc_n)
              << " E_H_unc=" << sd(be_unc_H,be_unc_n)
              << " E_AH_unc=" << sd(be_unc_AH,be_unc_n)
              << " E_A_top=" << sd(be_top_A,be_top_n)
              << " E_H_top=" << sd(be_top_H,be_top_n)
              << " E_AH_top=" << sd(be_top_AH,be_top_n)
              << " E_AH_top_TILT=" << (be_unc_w > 0 ? be_unc_AHw / be_unc_w : 0.0)
              << " LB_union_unc=" << sd(be_unc_union,be_unc_n)
              << " E_classunion_top=" << sd(be_top_union,be_top_n)
              << " n_unc=" << be_unc_n
              << " n_top=" << be_top_n
              << endl;

    // GOAL table 4: N_top distribution + Poisson diagnostics (machine-parseable).
    std::cout << "NtopDist"
              << " q=" << q0
              << " r1=" << r[1]
              << " mean=" << top_target_class_mean
              << " var=" << ntop_var
              << " var_over_mean=" << ntop_var_over_mean
              << " emp_p0=" << ntop_empirical_p0
              << " exp_neg_mean=" << ntop_exp_neg_mean
              << " p_gt0=" << top_target_class_posfrac
              << " one_minus_exp=" << (1.0 - ntop_exp_neg_mean)
              << " factorial_ENN1=" << ntop_factorial
              << " poisson_EN2=" << ntop_poisson_factorial
              << " covsum=" << ntop_covsum
              << " repeat=" << repeat
              << endl;

    // GOAL table 5: per-n run counts and conditional success Pr[success | N_top=n].
    for (size_t n = 0; n < ntop_run_hist.size(); n++) {
      if (ntop_run_hist[n] == 0) continue;
      double pcond = (double) ntop_success_hist[n] / (double) ntop_run_hist[n];
      std::cout << "NtopN"
                << " q=" << q0
                << " n=" << n
                << " runs=" << ntop_run_hist[n]
                << " succ=" << ntop_success_hist[n]
                << " p_suc_cond=" << pcond
                << endl;
    }
  }

  return 0;
}
