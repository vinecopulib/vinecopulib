// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#include "helpers.hpp"
#include <algorithm>
#include <benchmark/benchmark.h>
#include <memory>
#include <sstream>

using namespace vinecopulib;

namespace {

using DataPtr = std::shared_ptr<const Eigen::MatrixXd>;

void
register_eval_benchmarks(BicopFamily family)
{
  const std::string fam_name = get_family_name(family);
  for (size_t n : { size_t(1000), size_t(10000) }) {
    auto data =
      std::make_shared<const Eigen::MatrixXd>(bench::sim_data(family, 0, n));
    const Bicop bc(family, 0, bench::family_parameters(family));
    const std::string suffix = fam_name + "/n=" + std::to_string(n);

    benchmark::RegisterBenchmark(("bicop/pdf/" + suffix).c_str(),
                                 [bc, data](benchmark::State& st) {
                                   for (auto _ : st)
                                     benchmark::DoNotOptimize(bc.pdf(*data));
                                 });
    benchmark::RegisterBenchmark(("bicop/cdf/" + suffix).c_str(),
                                 [bc, data](benchmark::State& st) {
                                   for (auto _ : st)
                                     benchmark::DoNotOptimize(bc.cdf(*data));
                                 });
    benchmark::RegisterBenchmark(("bicop/hfunc1/" + suffix).c_str(),
                                 [bc, data](benchmark::State& st) {
                                   for (auto _ : st)
                                     benchmark::DoNotOptimize(bc.hfunc1(*data));
                                 });
    benchmark::RegisterBenchmark(("bicop/hfunc2/" + suffix).c_str(),
                                 [bc, data](benchmark::State& st) {
                                   for (auto _ : st)
                                     benchmark::DoNotOptimize(bc.hfunc2(*data));
                                 });
    benchmark::RegisterBenchmark(("bicop/hinv1/" + suffix).c_str(),
                                 [bc, data](benchmark::State& st) {
                                   for (auto _ : st)
                                     benchmark::DoNotOptimize(bc.hinv1(*data));
                                 });
    benchmark::RegisterBenchmark(("bicop/hinv2/" + suffix).c_str(),
                                 [bc, data](benchmark::State& st) {
                                   for (auto _ : st)
                                     benchmark::DoNotOptimize(bc.hinv2(*data));
                                 });
    if (n == 1000) {
      benchmark::RegisterBenchmark(
        ("bicop/loglik/" + suffix).c_str(), [bc, data](benchmark::State& st) {
          for (auto _ : st)
            benchmark::DoNotOptimize(bc.loglik(*data));
        });
    }
  }
}

void
register_fit_benchmarks(BicopFamily family)
{
  const std::string fam_name = get_family_name(family);
  FitControlsBicop controls_mle({ family });
  controls_mle.set_parametric_method("mle");
  for (size_t n : { size_t(200), size_t(1000), size_t(5000) }) {
    auto data =
      std::make_shared<const Eigen::MatrixXd>(bench::sim_data(family, 0, n));
    benchmark::RegisterBenchmark(
      "bicop/fit_mle/" + fam_name + "/n=" + std::to_string(n),
      [family, data, controls_mle](benchmark::State& st) {
        for (auto _ : st) {
          Bicop bc(family);
          bc.fit(*data, controls_mle);
          benchmark::DoNotOptimize(bc);
        }
      });
  }

  const size_t n = 1000;
  auto data =
    std::make_shared<const Eigen::MatrixXd>(bench::sim_data(family, 0, n));
  const auto& itau_families = bicop_families::itau;
  if (std::find(itau_families.begin(), itau_families.end(), family) !=
      itau_families.end()) {
    FitControlsBicop controls_itau({ family });
    controls_itau.set_parametric_method("itau");
    benchmark::RegisterBenchmark(
      "bicop/fit_itau/" + fam_name + "/n=1000",
      [family, data, controls_itau](benchmark::State& st) {
        for (auto _ : st) {
          Bicop bc(family);
          bc.fit(*data, controls_itau);
          benchmark::DoNotOptimize(bc);
        }
      });
  }

  // misspecified fits, as performed during family selection
  for (auto gen : bench::tau_families) {
    auto u =
      std::make_shared<const Eigen::MatrixXd>(bench::sim_data_tau(gen, 0.5, n));
    benchmark::RegisterBenchmark(
      "bicop/fit_mle_misspec/" + fam_name + "/data=" + get_family_name(gen) +
        "/n=1000",
      [family, u, controls_mle](benchmark::State& st) {
        for (auto _ : st) {
          Bicop bc(family);
          bc.fit(*u, controls_mle);
          benchmark::DoNotOptimize(bc);
        }
      });
  }
}

void
register_discrete_benchmarks(BicopFamily family)
{
  const std::string fam_name = get_family_name(family);
  const size_t n = 1000;
  auto data = std::make_shared<const Eigen::MatrixXd>(
    bench::discretize_first(bench::sim_data(family, 0, n)));
  Bicop bc(family, 0, bench::family_parameters(family));
  bc.set_var_types({ "d", "c" });

  benchmark::RegisterBenchmark(
    ("bicop/pdf_disc/" + fam_name + "/n=1000").c_str(),
    [bc, data](benchmark::State& st) {
      for (auto _ : st)
        benchmark::DoNotOptimize(bc.pdf(*data));
    });
  benchmark::RegisterBenchmark(
    ("bicop/hfunc1_disc/" + fam_name + "/n=1000").c_str(),
    [bc, data](benchmark::State& st) {
      for (auto _ : st)
        benchmark::DoNotOptimize(bc.hfunc1(*data));
    });

  FitControlsBicop controls({ family }, "mle");
  benchmark::RegisterBenchmark("bicop/fit_mle_disc/" + fam_name + "/n=1000",
                               [family, data, controls](benchmark::State& st) {
                                 for (auto _ : st) {
                                   Bicop bc(family);
                                   bc.set_var_types({ "d", "c" });
                                   bc.fit(*data, controls);
                                   benchmark::DoNotOptimize(bc);
                                 }
                               });

  auto u_cont =
    std::make_shared<const Eigen::MatrixXd>(bench::sim_data(family, 0, n));
  FitControlsBicop controls_w({ family }, "mle");
  controls_w.set_weights(bench::weights(n));
  benchmark::RegisterBenchmark(
    "bicop/fit_mle_weighted/" + fam_name + "/n=1000",
    [family, u_cont, controls_w](benchmark::State& st) {
      for (auto _ : st) {
        Bicop bc(family);
        bc.fit(*u_cont, controls_w);
        benchmark::DoNotOptimize(bc);
      }
    });
}

void
register_select_benchmarks()
{
  auto reg = [](const std::string& set_name,
                const std::vector<BicopFamily>& set,
                BicopFamily gen,
                double tau,
                size_t n) {
    auto u =
      std::make_shared<const Eigen::MatrixXd>(bench::sim_data_tau(gen, tau, n));
    FitControlsBicop controls(set, "mle");
    std::ostringstream name;
    name << "bicop/select/" << set_name << "/data=" << get_family_name(gen)
         << "/tau=" << tau << "/n=" << n;
    benchmark::RegisterBenchmark(name.str(),
                                 [u, controls](benchmark::State& st) {
                                   for (auto _ : st) {
                                     Bicop bc;
                                     bc.select(*u, controls);
                                     benchmark::DoNotOptimize(bc);
                                   }
                                 });
  };
  for (auto gen : bench::tau_families) {
    for (double tau : { 0.2, 0.5, 0.8 }) {
      for (size_t n : { size_t(200), size_t(1000) }) {
        reg("parametric", bicop_families::parametric, gen, tau, n);
      }
    }
  }
  for (auto gen : { BicopFamily::clayton, BicopFamily::student }) {
    for (size_t n : { size_t(200), size_t(1000) }) {
      reg("all", bicop_families::all, gen, 0.5, n);
    }
  }
}

void
register_smoke_benchmark()
{
  auto data = std::make_shared<const Eigen::MatrixXd>(
    bench::sim_data(BicopFamily::gaussian, 0, 100));
  const Bicop bc(
    BicopFamily::gaussian, 0, bench::family_parameters(BicopFamily::gaussian));
  benchmark::RegisterBenchmark("smoke/bicop_pdf",
                               [bc, data](benchmark::State& st) {
                                 for (auto _ : st)
                                   benchmark::DoNotOptimize(bc.pdf(*data));
                               });
}

struct Registrar
{
  Registrar()
  {
    const std::vector<BicopFamily> families = {
      BicopFamily::gaussian, BicopFamily::student, BicopFamily::clayton,
      BicopFamily::gumbel,   BicopFamily::frank,   BicopFamily::joe,
      BicopFamily::bb1,      BicopFamily::bb6,     BicopFamily::bb7,
      BicopFamily::bb8,      BicopFamily::tawn
    };
    register_smoke_benchmark();
    for (auto family : families) {
      register_eval_benchmarks(family);
      register_fit_benchmarks(family);
    }
    for (auto family :
         { BicopFamily::gaussian, BicopFamily::clayton, BicopFamily::bb8 }) {
      register_discrete_benchmarks(family);
    }
    register_select_benchmarks();
  }
};
const Registrar registrar;

} // namespace
