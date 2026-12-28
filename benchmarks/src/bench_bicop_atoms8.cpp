// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#include "helpers.hpp"
#include <benchmark/benchmark.h>
#include <memory>
#include <string>
#include <vector>

using namespace vinecopulib;

namespace {

using DataPtr = std::shared_ptr<const Eigen::MatrixXd>;
using ModelPtr = std::shared_ptr<const Bicop>;

void
register_atoms8_fit(const std::string& label,
                    const DataPtr& data,
                    const std::vector<std::string>& var_types)
{
  benchmark::RegisterBenchmark("atoms8/" + label +
                                 "/n=" + std::to_string(data->rows()),
                               [data, var_types](benchmark::State& st) {
                                 for (auto _ : st) {
                                   Bicop bc(BicopFamily::atoms8);
                                   bc.set_var_types(var_types);
                                   bc.fit(*data);
                                   benchmark::DoNotOptimize(bc);
                                 }
                               });
}

//! Loading a model builds the grid of the density from the parameters.
void
register_atoms8_from_parameters(const Bicop& fitted)
{
  const Eigen::MatrixXd parameters = fitted.get_parameters();
  benchmark::RegisterBenchmark("atoms8/from_parameters",
                               [parameters](benchmark::State& st) {
                                 for (auto _ : st) {
                                   Bicop bc(BicopFamily::atoms8, 0, parameters);
                                   benchmark::DoNotOptimize(bc);
                                 }
                               });
}

void
register_atoms8_eval(const ModelPtr& bc, const DataPtr& data)
{
  benchmark::RegisterBenchmark("atoms8/pdf/n=1000",
                               [bc, data](benchmark::State& st) {
                                 for (auto _ : st)
                                   benchmark::DoNotOptimize(bc->pdf(*data));
                               });
  benchmark::RegisterBenchmark("atoms8/hfunc1/n=1000",
                               [bc, data](benchmark::State& st) {
                                 for (auto _ : st)
                                   benchmark::DoNotOptimize(bc->hfunc1(*data));
                               });
  benchmark::RegisterBenchmark("atoms8/hinv1/n=1000",
                               [bc, data](benchmark::State& st) {
                                 for (auto _ : st)
                                   benchmark::DoNotOptimize(bc->hinv1(*data));
                               });
}

struct Registrar
{
  Registrar()
  {
    // the Newton steps cost the same at every `n`, one pass over the data does
    // not
    for (size_t n : { 200, 1000, 5000, 100000 }) {
      register_atoms8_fit("fit",
                          std::make_shared<const Eigen::MatrixXd>(
                            bench::sim_data(BicopFamily::gaussian, 0, n)),
                          { "c", "c" });
    }
    const auto data = std::make_shared<const Eigen::MatrixXd>(
      bench::sim_data(BicopFamily::gaussian, 0, 1000));
    register_atoms8_fit(
      "fit_disc/dc",
      std::make_shared<const Eigen::MatrixXd>(bench::discretize_first(*data)),
      { "d", "c" });
    register_atoms8_fit(
      "fit_disc/dd",
      std::make_shared<const Eigen::MatrixXd>(bench::discretize_both(*data)),
      { "d", "d" });

    Bicop fitted(BicopFamily::atoms8);
    fitted.fit(*data);
    register_atoms8_from_parameters(fitted);
    register_atoms8_eval(std::make_shared<const Bicop>(fitted), data);
  }
};
const Registrar registrar;

} // namespace
