#pragma once

#include "utils.h"
#include <set>
#include <string>
#include <map>

using namespace std;

using witness_map = map<secret, pair<secret, secret>>;
using tracked_pair_map = map<secret, set<pair<secret, secret>>>;

void gen_uniform_matrix(
  const int m, const int d, const domain& q,
  matrix& A);

void gen_noisy_instance(
  const int m, const int d, const int h, const double stddev, const domain& q,
  matrix& M, matrix& B, vector<int64_t>& s, vector<double>& e);
void gen_noisy_instance(
  const int m, const int d, const int h, const double stddev, const domain& q,
  matrix& M, matrix& B, vector<int64_t>& s, vector<double>& e,
  uint64_t rng_seed);

list sparse_secret_list(matrix& Mtrans, uint32_t m, uint32_t d, uint32_t w);

set<secret> enumerate_secrets(uint32_t d, uint32_t w);

set<secret> NCF_lsh_ram(
  domain dom, list& L, double ell, int h,
  double block_length, uint64_t C,
  size_t& collision_nums);
set<secret> NCF_lsh_ram(
  domain dom, list& L, double ell, int h,
  double block_length, uint64_t C,
  size_t& collision_nums,
  uint64_t rng_seed);
set<secret> NCF_lsh_ram(
  domain dom, list& L, double ell, int h,
  double block_length, uint64_t C,
  size_t& collision_nums,
  uint64_t rng_seed,
  uint32_t num_threads);
set<secret> NCF_lsh_ram(
  domain dom, list& L, double ell, int h,
  double block_length, uint64_t C,
  size_t& collision_nums,
  witness_map& witnesses,
  uint64_t rng_seed,
  uint32_t num_threads);
set<secret> NCF_lsh_ram(
  domain dom, list& L, double ell, int h,
  double block_length, uint64_t C,
  size_t& collision_nums,
  const set<secret>& tracked_outputs,
  tracked_pair_map& tracked_pairs,
  uint64_t rng_seed,
  uint32_t num_threads);

set<secret> NCF_lsh_file(
  domain dom, list& L, double ell, int h,
  double block_length, uint64_t C,
  size_t& collision_nums,
  const string& spill_dir);
set<secret> NCF_lsh_file(
  domain dom, list& L, double ell, int h,
  double block_length, uint64_t C,
  size_t& collision_nums,
  const string& spill_dir,
  uint64_t rng_seed);
set<secret> NCF_lsh_file(
  domain dom, list& L, double ell, int h,
  double block_length, uint64_t C,
  size_t& collision_nums,
  const string& spill_dir,
  uint64_t rng_seed,
  uint32_t num_threads);
set<secret> NCF_lsh_file(
  domain dom, list& L, double ell, int h,
  double block_length, uint64_t C,
  size_t& collision_nums,
  witness_map& witnesses,
  const string& spill_dir,
  uint64_t rng_seed,
  uint32_t num_threads);
set<secret> NCF_lsh_file(
  domain dom, list& L, double ell, int h,
  double block_length, uint64_t C,
  size_t& collision_nums,
  const set<secret>& tracked_outputs,
  tracked_pair_map& tracked_pairs,
  const string& spill_dir,
  uint64_t rng_seed,
  uint32_t num_threads);

set<secret> NCF_lsh(
  domain dom, list& L, double ell, int h,
  double block_length, uint64_t C,
  size_t& collision_nums);
