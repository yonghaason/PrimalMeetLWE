#include "functions.h"
#include <iostream>
#include <random>
#include <algorithm>
#include <map>
#include <fstream>
#include <filesystem>
#include <thread>
#include <mutex>

using namespace std;

namespace {

vector<int32_t> lsh_address(
  const vector<double>& Ms,
  const domain& dom,
  const vector<double>& lsh_starts,
  const vector<int>& n,
  const vector<double>& b)
{
  size_t r = dom.size();
  vector<int32_t> address(r);
  for (size_t i = 0; i < r; i++) {
    int32_t a = floor((Ms[i] + dom[i] - lsh_starts[i]) / b[i]);
    address[i] = a % n[i];
  }
  return address;
}

void collect_bucket_collisions(
  const list& bin, double ell, int h,
  set<secret>& sol, size_t& collision_nums,
  witness_map* witnesses = nullptr,
  const set<secret>* tracked_outputs = nullptr,
  tracked_pair_map* tracked_pairs = nullptr)
{
  auto N = bin.size();
  for (size_t i = 0; i < N; i++)
  {
    for (size_t j = i + 1; j < N; j++) {
      collision_nums++;
      auto left_Ms = bin[i].second;
      auto right_Ms = bin[j].second;
      auto norm_check = subvec(left_Ms, right_Ms);
      if (inf_norm(norm_check) <= ell)
      {
        auto left_s = bin[i].first;
        auto right_s = bin[j].first;
        auto weight_check = sub(left_s, right_s);
        if (weight_ternary_check(weight_check, h))
        {
          sol.insert(weight_check);
          if (witnesses != nullptr && witnesses->find(weight_check) == witnesses->end()) {
            (*witnesses)[weight_check] = make_pair(left_s, right_s);
          }
          if (tracked_outputs != nullptr && tracked_pairs != nullptr &&
              tracked_outputs->find(weight_check) != tracked_outputs->end()) {
            (*tracked_pairs)[weight_check].insert(make_pair(left_s, right_s));
          }
          secret zero(weight_check.size());
          weight_check = sub(zero, weight_check);
          sol.insert(weight_check);
          if (witnesses != nullptr && witnesses->find(weight_check) == witnesses->end()) {
            (*witnesses)[weight_check] = make_pair(right_s, left_s);
          }
          if (tracked_outputs != nullptr && tracked_pairs != nullptr &&
              tracked_outputs->find(weight_check) != tracked_outputs->end()) {
            (*tracked_pairs)[weight_check].insert(make_pair(right_s, left_s));
          }
        }
      }
    }
  }
}

void write_bucket_record(ofstream& out, const pair<secret, vector<double>>& s_Ms)
{
  out.write(reinterpret_cast<const char*>(s_Ms.first.data()),
            static_cast<streamsize>(sizeof(int64_t) * s_Ms.first.size()));
  out.write(reinterpret_cast<const char*>(s_Ms.second.data()),
            static_cast<streamsize>(sizeof(double) * s_Ms.second.size()));
}

list read_bucket_records(
  const filesystem::path& bucket_path,
  size_t secret_dim,
  size_t residual_dim)
{
  list bin;
  ifstream in(bucket_path, ios::binary);
  if (!in) {
    return bin;
  }

  while (true)
  {
    secret s(secret_dim);
    vector<double> Ms(residual_dim);
    in.read(reinterpret_cast<char*>(s.data()),
            static_cast<streamsize>(sizeof(int64_t) * secret_dim));
    if (!in) {
      break;
    }
    in.read(reinterpret_cast<char*>(Ms.data()),
            static_cast<streamsize>(sizeof(double) * residual_dim));
    if (!in) {
      break;
    }
    bin.push_back(make_pair(move(s), move(Ms)));
  }
  return bin;
}

filesystem::path make_spill_run_dir(const string& spill_dir)
{
  filesystem::path base_dir = spill_dir.empty()
    ? filesystem::temp_directory_path() / "PrimalMeetLWE_ncf_spill"
    : filesystem::path(spill_dir);
  filesystem::create_directories(base_dir);

  random_device rd;
  mt19937_64 gen(rd());
  uniform_int_distribution<uint64_t> dist;
  auto stamp = chrono::steady_clock::now().time_since_epoch().count();
  filesystem::path run_dir = base_dir / ("run_" + to_string(stamp) + "_" + to_string(dist(gen)));
  filesystem::create_directories(run_dir);
  return run_dir;
}

} // namespace

void gen_uniform_matrix(
  const int m, const int d, const domain& q,
  matrix& A)
{
  random_device rd;
  mt19937 gen(rd());
  vector<uniform_real_distribution<double>> coord_sampler(m);
  
  A.resize(m);
  for (size_t i = 0 ; i < m; i++) {
    A[i].resize(d);
    coord_sampler[i] = uniform_real_distribution<double>(-q[i]/2, q[i]/2);
    for (size_t j = 0; j < d; j++) {
      A[i][j] = coord_sampler[i](gen);
    }
  }
}

void gen_noisy_instance(
  const int m, const int d, const int h, const double stddev, const domain& q,
  matrix& M, matrix& B, vector<int64_t>& s, vector<double>& e)
{
  random_device rd;
  gen_noisy_instance(m, d, h, stddev, q, M, B, s, e, rd());
};

void gen_noisy_instance(
  const int m, const int d, const int h, const double stddev, const domain& q,
  matrix& M, matrix& B, vector<int64_t>& s, vector<double>& e,
  uint64_t rng_seed)
{
  mt19937 gen(rng_seed);
  vector<uniform_real_distribution<double>> coord_sampler(m);

  B.resize(m);
  for (size_t i = 0; i < m; i++) {
    B[i].resize(m);
  }
  for (size_t j = 0; j < m; j++) {
    B[j][j] = q[j];
    coord_sampler[j] = uniform_real_distribution<double>(-q[j]/2, q[j]/2);
    for (size_t i = 0; i < j; i++) {
      B[i][j] = coord_sampler[j](gen);
    }
  }
  
  matrix A;
  A.resize(m);
  for (size_t i = 0 ; i < m; i++) {
    A[i].resize(d-1);
    coord_sampler[i] = uniform_real_distribution<double>(-q[i]/2, q[i]/2);
    for (size_t j = 0; j < d-1; j++) {
      A[i][j] = coord_sampler[i](gen);
    }
  }

  s.resize(d-1);
  uniform_int_distribution<int64_t> binrand(0, 1);
  for (size_t i = 0; i < h-1; i++) {
    s[i] = 2*binrand(gen)-1;
  }
  for (size_t i = h-1; i < d-1; i++) {
    s[i] = 0;
  }
  shuffle(begin(s), end(s), gen);
  s.push_back(1);

  vector<double> b(m);
  for (size_t k = 0; k < d-1; k++) {
    if (s[k] != 0) {
      for (size_t i = 0; i < m; i++) {
        b[i] += s[k] * A[i][k];
      }
    }
  }

  e.resize(m);
  normal_distribution<double> gaussian_noise(0, stddev);
  for (size_t k = 0; k < m; k++) {
    e[k] = gaussian_noise(gen);
    b[k] += e[k];
  }
  b = babaiNP(b, B);
  
  M.resize(m);
  for (size_t i = 0; i < m; i++) {
    M[i].resize(d);
    for (size_t j = 0; j < d-1; j++) {
      M[i][j] = -A[i][j];
    }
    M[i][d-1] = b[i];
  }
};

list sparse_secret_list(
  matrix& Mtrans, uint32_t m, uint32_t d, uint32_t w) 
{
  vector<pair<secret, vector<double>>> R;
  if (d == 0 | d < w) {
    return R;
  }
  else if (w == 0) {
    R.push_back(make_pair(vector<int64_t>(d), vector<double>(m)));
    return R;
  }
  else if (d == 1 && w == 1) {
    R.push_back(make_pair(vector<int64_t>{1}, Mtrans[0]));
    vector<double> zerovec(m);
    R.push_back(make_pair(vector<int64_t>{-1}, subvec(zerovec, Mtrans[0])));
    return R;
  }
  else {
    auto R1 = sparse_secret_list(Mtrans, m, d-1, w-1);
    auto R2 = sparse_secret_list(Mtrans, m, d-1, w);

    for (size_t i = 0; i < R1.size(); i++) {
      auto v = R1[i].first;
      v.push_back(1);
      R.push_back(make_pair(v, addvec(R1[i].second, Mtrans[d-1])));
      v[d-1] = -1;
      R.push_back(make_pair(v, subvec(R1[i].second, Mtrans[d-1])));
    }
    for (size_t i = 0; i < R2.size(); i++) {
      auto v = R2[i].first;
      v.push_back(0);
      R.push_back(make_pair(v, R2[i].second));
    }
    return R;
  }
};

set<secret> enumerate_secrets(uint32_t d, uint32_t w) 
{
  set<secret> R;
  if (d == 0 | d < w) {
    return R;
  }
  else if (w == 0) {
    R.insert(vector<int64_t>(d));
    return R;
  }
  else if (d == 1 && w == 1) {
    R.insert(vector<int64_t>{1});
    R.insert(vector<int64_t>{-1});
    return R;
  }
  else {
    auto R1 = enumerate_secrets(d-1, w-1);
    auto R2 = enumerate_secrets(d-1, w);

    for (auto v: R1) {
      v.push_back(1);
      R.insert(v);
      v[d-1] = -1;
      R.insert(v);
    }
    for (auto v: R2) {
      v.push_back(0);
      R.insert(v);
    }
    return R;
  }
};

set<secret> NCF_lsh_ram(
  domain dom, list& L, double ell, int h,
  double block_length, uint64_t R_lsh,
  size_t& collision_nums)
{
  random_device rd;
  return NCF_lsh_ram(dom, L, ell, h, block_length, R_lsh, collision_nums, rd(), 1);
};

set<secret> NCF_lsh_file(
  domain dom, list& L, double ell, int h,
  double block_length, uint64_t R_lsh,
  size_t& collision_nums,
  const string& spill_dir)
{
  random_device rd;
  return NCF_lsh_file(dom, L, ell, h, block_length, R_lsh, collision_nums, spill_dir, rd(), 1);
}

set<secret> NCF_lsh_ram(
  domain dom, list& L, double ell, int h,
  double block_length, uint64_t R_lsh,
  size_t& collision_nums,
  uint64_t rng_seed)
{
  return NCF_lsh_ram(dom, L, ell, h, block_length, R_lsh, collision_nums, rng_seed, 1);
}

set<secret> NCF_lsh_ram(
  domain dom, list& L, double ell, int h,
  double block_length, uint64_t R_lsh,
  size_t& collision_nums,
  witness_map& witnesses,
  uint64_t rng_seed,
  uint32_t num_threads)
{
  auto r = dom.size();

  vector<int> n(r);
  vector<double> b(r);
  for (size_t i = 0; i < r; i++) {
    n[i] = max(1, (int) floor(dom[i] / block_length));
    b[i] = (double) dom[i] / n[i];
  }

  set<secret> sol;
  collision_nums = 0;
  witnesses.clear();
  uint32_t threads = max<uint32_t>(1, num_threads);
  threads = min<uint32_t>(threads, max<uint64_t>(1, R_lsh));

  mutex merge_mutex;
  vector<thread> workers;
  workers.reserve(threads);
  for (uint32_t thread_idx = 0; thread_idx < threads; thread_idx++)
  {
    workers.emplace_back([&, thread_idx]() {
      mt19937 gen(rng_seed + 0x9e3779b97f4a7c15ULL * (thread_idx + 1));
      set<secret> local_sol;
      size_t local_collision_nums = 0;
      witness_map local_witnesses;
      for (uint64_t iter = thread_idx; iter < R_lsh; iter += threads)
      {
        vector<double> lsh_starts(r);
        for (size_t i = 0; i < r; i++) {
          uniform_real_distribution<double> lsh_random_starts(0, b[i]);
          lsh_starts[i] = lsh_random_starts(gen);
        }

        map<vector<int32_t>, list> hash_table;
        for (const auto& s_Ms: L) {
          auto address = lsh_address(s_Ms.second, dom, lsh_starts, n, b);
          hash_table[address].push_back(s_Ms);
        }

        for (auto &iterator: hash_table)
        {
          collect_bucket_collisions(
            iterator.second, ell, h, local_sol, local_collision_nums, &local_witnesses);
        }
      }

      lock_guard<mutex> lock(merge_mutex);
      collision_nums += local_collision_nums;
      sol.insert(local_sol.begin(), local_sol.end());
      for (const auto& entry: local_witnesses) {
        witnesses.emplace(entry);
      }
    });
  }
  for (auto& worker: workers) {
    worker.join();
  }
  return sol;
}

set<secret> NCF_lsh_ram(
  domain dom, list& L, double ell, int h,
  double block_length, uint64_t R_lsh,
  size_t& collision_nums,
  const set<secret>& tracked_outputs,
  tracked_pair_map& tracked_pairs,
  uint64_t rng_seed,
  uint32_t num_threads)
{
  auto r = dom.size();

  vector<int> n(r);
  vector<double> b(r);
  for (size_t i = 0; i < r; i++) {
    n[i] = max(1, (int) floor(dom[i] / block_length));
    b[i] = (double) dom[i] / n[i];
  }

  set<secret> sol;
  collision_nums = 0;
  tracked_pairs.clear();
  uint32_t threads = max<uint32_t>(1, num_threads);
  threads = min<uint32_t>(threads, max<uint64_t>(1, R_lsh));

  mutex merge_mutex;
  vector<thread> workers;
  workers.reserve(threads);
  for (uint32_t thread_idx = 0; thread_idx < threads; thread_idx++)
  {
    workers.emplace_back([&, thread_idx]() {
      mt19937 gen(rng_seed + 0x9e3779b97f4a7c15ULL * (thread_idx + 1));
      set<secret> local_sol;
      size_t local_collision_nums = 0;
      tracked_pair_map local_tracked_pairs;
      for (uint64_t iter = thread_idx; iter < R_lsh; iter += threads)
      {
        vector<double> lsh_starts(r);
        for (size_t i = 0; i < r; i++) {
          uniform_real_distribution<double> lsh_random_starts(0, b[i]);
          lsh_starts[i] = lsh_random_starts(gen);
        }

        map<vector<int32_t>, list> hash_table;
        for (const auto& s_Ms: L) {
          auto address = lsh_address(s_Ms.second, dom, lsh_starts, n, b);
          hash_table[address].push_back(s_Ms);
        }

        for (auto &iterator: hash_table)
        {
          collect_bucket_collisions(
            iterator.second, ell, h, local_sol, local_collision_nums,
            nullptr, &tracked_outputs, &local_tracked_pairs);
        }
      }

      lock_guard<mutex> lock(merge_mutex);
      collision_nums += local_collision_nums;
      sol.insert(local_sol.begin(), local_sol.end());
      for (const auto& entry: local_tracked_pairs) {
        auto& merged = tracked_pairs[entry.first];
        merged.insert(entry.second.begin(), entry.second.end());
      }
    });
  }
  for (auto& worker: workers) {
    worker.join();
  }
  return sol;
}

set<secret> NCF_lsh_ram(
  domain dom, list& L, double ell, int h,
  double block_length, uint64_t R_lsh,
  size_t& collision_nums,
  uint64_t rng_seed,
  uint32_t num_threads)
{
  auto r = dom.size();

  vector<int> n(r);
  vector<double> b(r);
  for (size_t i = 0; i < r; i++) {
    n[i] = max(1, (int) floor(dom[i] / block_length));
    b[i] = (double) dom[i] / n[i];
  }

  set<secret> sol;
  collision_nums = 0;
  uint32_t threads = max<uint32_t>(1, num_threads);
  threads = min<uint32_t>(threads, max<uint64_t>(1, R_lsh));

  mutex merge_mutex;
  vector<thread> workers;
  workers.reserve(threads);
  for (uint32_t thread_idx = 0; thread_idx < threads; thread_idx++)
  {
    workers.emplace_back([&, thread_idx]() {
      mt19937 gen(rng_seed + 0x9e3779b97f4a7c15ULL * (thread_idx + 1));
      set<secret> local_sol;
      size_t local_collision_nums = 0;
      for (uint64_t iter = thread_idx; iter < R_lsh; iter += threads)
      {
        vector<double> lsh_starts(r);
        for (size_t i = 0; i < r; i++) {
          uniform_real_distribution<double> lsh_random_starts(0, b[i]);
          lsh_starts[i] = lsh_random_starts(gen);
        }

        map<vector<int32_t>, list> hash_table;
        for (const auto& s_Ms: L) {
          auto address = lsh_address(s_Ms.second, dom, lsh_starts, n, b);
          hash_table[address].push_back(s_Ms);
        }

        for (auto &iterator: hash_table)
        {
          collect_bucket_collisions(iterator.second, ell, h, local_sol, local_collision_nums);
        }
      }

      lock_guard<mutex> lock(merge_mutex);
      collision_nums += local_collision_nums;
      sol.insert(local_sol.begin(), local_sol.end());
    });
  }
  for (auto& worker: workers) {
    worker.join();
  }
  return sol;
}

set<secret> NCF_lsh_file(
  domain dom, list& L, double ell, int h,
  double block_length, uint64_t R_lsh,
  size_t& collision_nums,
  const string& spill_dir,
  uint64_t rng_seed)
{
  return NCF_lsh_file(dom, L, ell, h, block_length, R_lsh, collision_nums, spill_dir, rng_seed, 1);
}

set<secret> NCF_lsh_file(
  domain dom, list& L, double ell, int h,
  double block_length, uint64_t R_lsh,
  size_t& collision_nums,
  witness_map& witnesses,
  const string& spill_dir,
  uint64_t rng_seed,
  uint32_t num_threads)
{
  auto r = dom.size();

  vector<int> n(r);
  vector<double> b(r);
  for (size_t i = 0; i < r; i++) {
    n[i] = max(1, (int) floor(dom[i] / block_length));
    b[i] = (double) dom[i] / n[i];
  }

  set<secret> sol;
  if (L.empty()) {
    return sol;
  }
  collision_nums = 0;
  witnesses.clear();

  size_t secret_dim = L.front().first.size();
  size_t residual_dim = L.front().second.size();
  auto run_dir = make_spill_run_dir(spill_dir);
  uint32_t threads = max<uint32_t>(1, num_threads);
  threads = min<uint32_t>(threads, max<uint64_t>(1, R_lsh));
  mutex merge_mutex;
  vector<thread> workers;
  workers.reserve(threads);

  try
  {
    for (uint32_t thread_idx = 0; thread_idx < threads; thread_idx++)
    {
      workers.emplace_back([&, thread_idx]() {
        mt19937 gen(rng_seed + 0x9e3779b97f4a7c15ULL * (thread_idx + 1));
        set<secret> local_sol;
        size_t local_collision_nums = 0;
        witness_map local_witnesses;
        for (uint64_t iter = thread_idx; iter < R_lsh; iter += threads)
        {
          vector<double> lsh_starts(r);
          for (size_t i = 0; i < r; i++) {
            uniform_real_distribution<double> lsh_random_starts(0, b[i]);
            lsh_starts[i] = lsh_random_starts(gen);
          }

          filesystem::path iter_dir = run_dir / ("iter_" + to_string(iter));
          filesystem::create_directories(iter_dir);

          map<vector<int32_t>, size_t> bucket_ids;
          vector<filesystem::path> bucket_paths;
          for (const auto& s_Ms: L)
          {
            auto address = lsh_address(s_Ms.second, dom, lsh_starts, n, b);
            auto [it, inserted] = bucket_ids.emplace(address, bucket_paths.size());
            if (inserted) {
              bucket_paths.push_back(iter_dir / ("bucket_" + to_string(it->second) + ".bin"));
            }

            ofstream out(bucket_paths[it->second], ios::binary | ios::app);
            write_bucket_record(out, s_Ms);
          }

          for (const auto& bucket_path: bucket_paths)
          {
            auto bin = read_bucket_records(bucket_path, secret_dim, residual_dim);
            collect_bucket_collisions(bin, ell, h, local_sol, local_collision_nums, &local_witnesses);
          }
          filesystem::remove_all(iter_dir);
        }

        lock_guard<mutex> lock(merge_mutex);
        collision_nums += local_collision_nums;
        sol.insert(local_sol.begin(), local_sol.end());
        for (const auto& entry: local_witnesses) {
          witnesses.emplace(entry);
        }
      });
    }
    for (auto& worker: workers) {
      worker.join();
    }
  }
  catch (...)
  {
    for (auto& worker: workers) {
      if (worker.joinable()) worker.join();
    }
    filesystem::remove_all(run_dir);
    throw;
  }
  filesystem::remove_all(run_dir);
  return sol;
}

set<secret> NCF_lsh_file(
  domain dom, list& L, double ell, int h,
  double block_length, uint64_t R_lsh,
  size_t& collision_nums,
  const set<secret>& tracked_outputs,
  tracked_pair_map& tracked_pairs,
  const string& spill_dir,
  uint64_t rng_seed,
  uint32_t num_threads)
{
  auto r = dom.size();

  vector<int> n(r);
  vector<double> b(r);
  for (size_t i = 0; i < r; i++) {
    n[i] = max(1, (int) floor(dom[i] / block_length));
    b[i] = (double) dom[i] / n[i];
  }

  set<secret> sol;
  if (L.empty()) {
    return sol;
  }
  collision_nums = 0;
  tracked_pairs.clear();

  size_t secret_dim = L.front().first.size();
  size_t residual_dim = L.front().second.size();
  auto run_dir = make_spill_run_dir(spill_dir);
  uint32_t threads = max<uint32_t>(1, num_threads);
  threads = min<uint32_t>(threads, max<uint64_t>(1, R_lsh));
  mutex merge_mutex;
  vector<thread> workers;
  workers.reserve(threads);

  try
  {
    for (uint32_t thread_idx = 0; thread_idx < threads; thread_idx++)
    {
      workers.emplace_back([&, thread_idx]() {
        mt19937 gen(rng_seed + 0x9e3779b97f4a7c15ULL * (thread_idx + 1));
        set<secret> local_sol;
        size_t local_collision_nums = 0;
        tracked_pair_map local_tracked_pairs;
        for (uint64_t iter = thread_idx; iter < R_lsh; iter += threads)
        {
          vector<double> lsh_starts(r);
          for (size_t i = 0; i < r; i++) {
            uniform_real_distribution<double> lsh_random_starts(0, b[i]);
            lsh_starts[i] = lsh_random_starts(gen);
          }

          filesystem::path iter_dir = run_dir / ("iter_" + to_string(iter));
          filesystem::create_directories(iter_dir);

          map<vector<int32_t>, size_t> bucket_ids;
          vector<filesystem::path> bucket_paths;
          for (const auto& s_Ms: L)
          {
            auto address = lsh_address(s_Ms.second, dom, lsh_starts, n, b);
            auto [it, inserted] = bucket_ids.emplace(address, bucket_paths.size());
            if (inserted) {
              bucket_paths.push_back(iter_dir / ("bucket_" + to_string(it->second) + ".bin"));
            }

            ofstream out(bucket_paths[it->second], ios::binary | ios::app);
            write_bucket_record(out, s_Ms);
          }

          for (const auto& bucket_path: bucket_paths)
          {
            auto bin = read_bucket_records(bucket_path, secret_dim, residual_dim);
            collect_bucket_collisions(
              bin, ell, h, local_sol, local_collision_nums,
              nullptr, &tracked_outputs, &local_tracked_pairs);
          }
          filesystem::remove_all(iter_dir);
        }

        lock_guard<mutex> lock(merge_mutex);
        collision_nums += local_collision_nums;
        sol.insert(local_sol.begin(), local_sol.end());
        for (const auto& entry: local_tracked_pairs) {
          auto& merged = tracked_pairs[entry.first];
          merged.insert(entry.second.begin(), entry.second.end());
        }
      });
    }
    for (auto& worker: workers) {
      worker.join();
    }
  }
  catch (...)
  {
    for (auto& worker: workers) {
      if (worker.joinable()) worker.join();
    }
    filesystem::remove_all(run_dir);
    throw;
  }
  filesystem::remove_all(run_dir);
  return sol;
}

set<secret> NCF_lsh_file(
  domain dom, list& L, double ell, int h,
  double block_length, uint64_t R_lsh,
  size_t& collision_nums,
  const string& spill_dir,
  uint64_t rng_seed,
  uint32_t num_threads)
{
  auto r = dom.size();

  vector<int> n(r);
  vector<double> b(r);
  for (size_t i = 0; i < r; i++) {
    n[i] = max(1, (int) floor(dom[i] / block_length));
    b[i] = (double) dom[i] / n[i];
  }

  set<secret> sol;
  if (L.empty()) {
    return sol;
  }
  collision_nums = 0;

  size_t secret_dim = L.front().first.size();
  size_t residual_dim = L.front().second.size();
  auto run_dir = make_spill_run_dir(spill_dir);
  uint32_t threads = max<uint32_t>(1, num_threads);
  threads = min<uint32_t>(threads, max<uint64_t>(1, R_lsh));
  mutex merge_mutex;
  vector<thread> workers;
  workers.reserve(threads);

  try
  {
    for (uint32_t thread_idx = 0; thread_idx < threads; thread_idx++)
    {
      workers.emplace_back([&, thread_idx]() {
        mt19937 gen(rng_seed + 0x9e3779b97f4a7c15ULL * (thread_idx + 1));
        set<secret> local_sol;
        size_t local_collision_nums = 0;
        for (uint64_t iter = thread_idx; iter < R_lsh; iter += threads)
        {
          vector<double> lsh_starts(r);
          for (size_t i = 0; i < r; i++) {
            uniform_real_distribution<double> lsh_random_starts(0, b[i]);
            lsh_starts[i] = lsh_random_starts(gen);
          }

          filesystem::path iter_dir = run_dir / ("iter_" + to_string(iter));
          filesystem::create_directories(iter_dir);

          map<vector<int32_t>, size_t> bucket_ids;
          vector<filesystem::path> bucket_paths;
          for (const auto& s_Ms: L)
          {
            auto address = lsh_address(s_Ms.second, dom, lsh_starts, n, b);
            auto [it, inserted] = bucket_ids.emplace(address, bucket_paths.size());
            if (inserted) {
              bucket_paths.push_back(iter_dir / ("bucket_" + to_string(it->second) + ".bin"));
            }

            ofstream out(bucket_paths[it->second], ios::binary | ios::app);
            write_bucket_record(out, s_Ms);
          }

          for (const auto& bucket_path: bucket_paths)
          {
            auto bin = read_bucket_records(bucket_path, secret_dim, residual_dim);
            collect_bucket_collisions(bin, ell, h, local_sol, local_collision_nums);
          }
          filesystem::remove_all(iter_dir);
        }

        lock_guard<mutex> lock(merge_mutex);
        collision_nums += local_collision_nums;
        sol.insert(local_sol.begin(), local_sol.end());
      });
    }
    for (auto& worker: workers) {
      worker.join();
    }
  }
  catch (...)
  {
    for (auto& worker: workers) {
      if (worker.joinable()) worker.join();
    }
    filesystem::remove_all(run_dir);
    throw;
  }
  filesystem::remove_all(run_dir);
  return sol;
}

set<secret> NCF_lsh(
  domain dom, list& L, double ell, int h,
  double block_length, uint64_t R_lsh,
  size_t& collision_nums)
{
  return NCF_lsh_ram(dom, L, ell, h, block_length, R_lsh, collision_nums);
}
