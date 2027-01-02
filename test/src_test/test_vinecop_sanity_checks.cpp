// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#include "gtest/gtest.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <vinecopulib.hpp>
#include <vinecopulib/vinecop/tools_select.hpp>
#include <wdm/eigen.hpp>

namespace test_vinecop_sanity_checks {
using namespace vinecopulib;

// A model constructed from a structure alone has no families to fit; fitting a
// truncated-at-zero model is the independence fit, whose log-likelihood is 0.
TEST(vinecop_sanity_checks, fit_needs_pair_copulas)
{
  const auto data = tools_stats::simulate_uniform(50, 4, false, { 1 });

  Vinecop no_families(DVineStructure({ 1, 2, 3, 4 }));
  EXPECT_THROW(no_families.fit(data), std::runtime_error);

  Vinecop independence(4); // a D-vine truncated at 0
  ASSERT_EQ(independence.get_trunc_lvl(), static_cast<size_t>(0));
  EXPECT_NO_THROW(independence.fit(data));
  EXPECT_EQ(independence.get_loglik(), 0.0);
  EXPECT_EQ(independence.get_nobs(), static_cast<size_t>(50));
}

TEST(vinecop_sanity_checks, catches_wrong_tree)
{
  Vinecop vinecop(3);
  EXPECT_ANY_THROW(vinecop.get_pair_copula(3, 0));
}

TEST(vinecop_sanity_checks, catches_wrong_edge)
{
  Vinecop vinecop(3);
  EXPECT_ANY_THROW(vinecop.get_pair_copula(0, -1));
  EXPECT_ANY_THROW(vinecop.get_pair_copula(0, 2));
}

TEST(vinecop_sanity_checks, catches_wrong_size)
{
  auto pair_copulas = Vinecop::make_pair_copula_store(3);
  Eigen::Matrix<size_t, Eigen::Dynamic, Eigen::Dynamic> mat(3, 3);
  mat << 2, 2, 2, 1, 1, 0, 3, 0, 0;
  Vinecop vinecop(mat, pair_copulas);

  Eigen::MatrixXd U = Eigen::MatrixXd::Constant(4, 4, 0.5);
  try {
    vinecop.pdf(U);
    FAIL() << "expected invalid column count to throw";
  } catch (const std::runtime_error& error) {
    EXPECT_EQ(error.what(),
              std::string("data has wrong number of columns; expected: 3 "
                          "(n x d continuous layout), actual: 4 (model "
                          "contains no discrete variables)."));
  }
  EXPECT_ANY_THROW(vinecop.cdf(U));
  try {
    vinecop.inverse_rosenblatt(U);
    FAIL() << "expected invalid inverse Rosenblatt column count to throw";
  } catch (const std::runtime_error& error) {
    EXPECT_EQ(error.what(),
              std::string("data has wrong number of columns; expected: 3 "
                          "(n x d input), actual: 4."));
  }
  EXPECT_ANY_THROW(vinecop.select(U));

  vinecop.set_var_types({ "d", "c", "c" });
  auto U_discrete = Eigen::MatrixXd::Constant(4, 3, 0.5);
  try {
    vinecop.pdf(U_discrete);
    FAIL() << "expected invalid discrete column count to throw";
  } catch (const std::runtime_error& error) {
    EXPECT_EQ(error.what(),
              std::string("data has wrong number of columns; expected: 6 "
                          "(n x 2d expanded layout) or 4 (n x (d + k) "
                          "compact layout), actual: 3 (model contains 1 "
                          "discrete variable)."));
  }

  vinecop.set_var_types({ "d", "d", "d" });
  try {
    vinecop.pdf(U_discrete);
    FAIL() << "expected missing discrete left-limit columns to throw";
  } catch (const std::runtime_error& error) {
    EXPECT_EQ(error.what(),
              std::string("data has wrong number of columns; expected: 6 "
                          "(n x 2d expanded or n x (d + k) compact layout), "
                          "actual: 3 (model contains 3 discrete variables)."));
  }

  vinecop = Vinecop(301);
  U = tools_stats::simulate_uniform(1, 301, false, { 1 });
  EXPECT_NO_THROW(vinecop.cdf(U, 10000, 1, { 1 }));
  vinecop = Vinecop(21202);
  U = tools_stats::simulate_uniform(1, 21202, false, { 1 });
  EXPECT_ANY_THROW(vinecop.cdf(U));

  pair_copulas.resize(4); // too many
  EXPECT_ANY_THROW(Vinecop(mat, pair_copulas));
  pair_copulas = Vinecop::make_pair_copula_store(3);
  pair_copulas[0].pop_back(); // to few
  EXPECT_ANY_THROW(Vinecop(mat, pair_copulas));
}

TEST(vinecop_sanity_checks, var_types_needs_one_entry_per_variable)
{
  // `check_var_types` rejected a vector longer than the dimension but accepted
  // a shorter one, which `set_var_types_internal` then stored and the pair-type
  // derivation indexed per variable -- an out-of-bounds read on every
  // evaluation. `Bicop::check_var_types` has always required exactly two.
  auto vinecop = Vinecop(RVineStructure(std::vector<size_t>{ 1, 2, 3, 4 }));
  EXPECT_ANY_THROW(vinecop.set_var_types({ "c", "c" }));
  EXPECT_ANY_THROW(vinecop.set_var_types({ "c" }));
  EXPECT_ANY_THROW(vinecop.set_var_types({ "c", "c", "c", "c", "c" }));
  EXPECT_NO_THROW(vinecop.set_var_types({ "c", "d", "c", "d" }));
}

TEST(vinecop_sanity_checks, controls_print)
{
  auto controls = FitControlsVinecop();
  EXPECT_NO_THROW(controls.str());

  // Each flag has to report itself. The two "Select ..." lines are adjacent
  // and otherwise identical, so one reading the other's getter still prints
  // something plausible.
  auto reports = [](const FitControlsVinecop& c, const std::string& label) {
    const auto str = c.str();
    const auto at = str.find(label + ": ");
    EXPECT_NE(at, std::string::npos) << label << " missing from str()";
    return str.substr(at + label.size() + 2, 3) == "yes";
  };

  controls.set_select_trunc_lvl(true);
  controls.set_select_threshold(false);
  EXPECT_TRUE(reports(controls, "Select truncation level"));
  EXPECT_FALSE(reports(controls, "Select threshold"));

  controls.set_select_trunc_lvl(false);
  controls.set_select_threshold(true);
  EXPECT_FALSE(reports(controls, "Select truncation level"));
  EXPECT_TRUE(reports(controls, "Select threshold"));
}

TEST(vinecop_sanity_checks, fit_controls_config_works)
{
  // Some controls for testing
  // Only the non FitControlsBicop fields are tested here
  FitControlsVinecop controls;
  controls.set_trunc_lvl(3);
  controls.set_tree_criterion("rho");
  controls.set_threshold(0.5);
  controls.set_select_threshold(true);
  controls.set_select_trunc_lvl(true);
  controls.set_select_families(false);
  controls.set_show_trace(true);
  controls.set_tree_algorithm("mst_kruskal");
  std::vector<int> seeds = { 1, 2, 3, 4, 5 };
  controls.set_seeds(seeds);
  controls.set_conditioning_set({ 2, 4 });

  // Create a config object from the controls
  FitControlsConfig config;
  config.trunc_lvl = controls.get_trunc_lvl();
  config.tree_criterion = controls.get_tree_criterion();
  config.threshold = controls.get_threshold();
  config.select_threshold = controls.get_select_threshold();
  config.select_trunc_lvl = controls.get_select_trunc_lvl();
  config.select_families = controls.get_select_families();
  config.show_trace = controls.get_show_trace();
  config.num_threads = controls.get_num_threads();
  config.tree_algorithm = controls.get_tree_algorithm();
  config.seeds = controls.get_seeds();
  config.conditioning_set = controls.get_conditioning_set();

  // Create and test new controls from the config object
  FitControlsVinecop controls2(config);
  EXPECT_EQ(controls.get_trunc_lvl(), controls2.get_trunc_lvl());
  EXPECT_EQ(controls.get_tree_criterion(), controls2.get_tree_criterion());
  EXPECT_EQ(controls.get_threshold(), controls2.get_threshold());
  EXPECT_EQ(controls.get_select_threshold(), controls2.get_select_threshold());
  EXPECT_EQ(controls.get_select_trunc_lvl(), controls2.get_select_trunc_lvl());
  EXPECT_EQ(controls.get_select_families(), controls2.get_select_families());
  EXPECT_EQ(controls.get_show_trace(), controls2.get_show_trace());
  EXPECT_EQ(controls.get_num_threads(), controls2.get_num_threads());
  EXPECT_EQ(controls.get_tree_algorithm(), controls2.get_tree_algorithm());
  EXPECT_EQ(controls.get_seeds(), controls2.get_seeds());
  EXPECT_EQ(controls.get_conditioning_set(), controls2.get_conditioning_set());
}

TEST(vinecop_sanity_checks, seeds_report_what_was_set)
{
  // An empty `seeds` means "seed the RNG non-reproducibly", and the getter has
  // to keep saying so: it is the only way a caller can tell whether seeds were
  // chosen. The RNG is still seeded, just not from anything reported back.
  FitControlsVinecop unseeded;
  EXPECT_TRUE(unseeded.get_seeds().empty());

  FitControlsVinecop other;
  auto rng1 = unseeded.get_rng();
  auto rng2 = other.get_rng();
  EXPECT_NE(rng1(), rng2());

  std::vector<int> seeds = { 1, 2, 3, 4, 5 };
  FitControlsVinecop seeded;
  seeded.set_seeds(seeds);
  EXPECT_EQ(seeded.get_seeds(), seeds);

  FitControlsVinecop same;
  same.set_seeds(seeds);
  auto a = seeded.get_rng();
  auto b = same.get_rng();
  EXPECT_EQ(a(), b());
}

TEST(vinecop_sanity_checks, controls_check)
{
  auto controls = FitControlsVinecop();
  EXPECT_NO_THROW(controls.set_tree_criterion("cxi"));
  EXPECT_ANY_THROW(controls.set_tree_criterion("foo"));
  EXPECT_ANY_THROW(controls.set_threshold(-1.0));
  EXPECT_ANY_THROW(controls.set_threshold(2.0));
  EXPECT_ANY_THROW(controls.set_conditioning_set({ 0 }));
  EXPECT_ANY_THROW(controls.set_conditioning_set({ 2, 2 }));
}

TEST(vinecop_sanity_checks, joe_criterion_allows_boundary_values)
{
  auto joe = [](const Eigen::MatrixXd& u) {
    return tools_select::calculate_criterion(
      u, "joe", Eigen::VectorXd(), nullptr);
  };
  Bicop cop(BicopFamily::gaussian, 0, Eigen::VectorXd::Constant(1, 0.7));
  const Eigen::MatrixXd u = cop.simulate(500, false, { 1 });
  const double rho = wdm::wdm(tools_stats::qnorm(u), "pearson")(0, 1);
  const double interior = joe(u);
  EXPECT_EQ(interior, std::fabs(-0.5 * std::log(1 - rho * rho)));

  // the largest and the smallest value of a variable on the boundary
  Eigen::Index largest, smallest;
  u.col(0).maxCoeff(&largest);
  u.col(1).minCoeff(&smallest);
  Eigen::MatrixXd at_one = u, at_zero = u;
  at_one(largest, 0) = 1.0;
  at_zero(smallest, 1) = 0.0;
  EXPECT_GT(joe(at_one), 0.8 * interior);
  EXPECT_GT(joe(at_zero), 0.8 * interior);

  // a discrete variable has a whole level there
  const Eigen::MatrixXd discrete = (5 * u.array()).ceil() / 5;
  ASSERT_GT((discrete.array() == 1.0).count(), 50);
  EXPECT_GT(joe(discrete), 0.4 * interior);
  EXPECT_NEAR(joe(1 - discrete.array()), joe(discrete), 1e-6);

  // perfect dependence comes first, and is finite
  Eigen::MatrixXd perfect = u;
  perfect.col(1) = u.col(0);
  EXPECT_TRUE(std::isfinite(joe(perfect)));
  EXPECT_GT(joe(perfect), 10.0);
}

TEST(vinecop_sanity_checks,
     joe_criterion_finds_the_partner_of_a_discrete_variable)
{
  // the third variable is discrete and depends on one of the first two
  const Eigen::MatrixXd z =
    tools_stats::qnorm(tools_stats::simulate_uniform(500, 3, false, { 1 }));
  FitControlsVinecop controls({ BicopFamily::indep });
  controls.set_tree_criterion("joe");
  controls.set_trunc_lvl(1);
  for (Eigen::Index partner : { 0, 1 }) {
    Eigen::MatrixXd u(500, 4);
    u.leftCols(3) = z;
    u.col(2) += z.col(partner);
    u.leftCols(3) = tools_stats::to_pseudo_obs(u.leftCols(3));
    const Eigen::ArrayXd level = (3 * u.col(2).array()).ceil();
    u.col(2) = level / 3;
    u.col(3) = (level - 1) / 3;
    const Vinecop fit(u, RVineStructure(), { "c", "c", "d" }, controls);
    const auto matrix = fit.get_matrix();
    bool found = false;
    for (Eigen::Index e = 0; e < 2; ++e) {
      const size_t a = matrix(2 - e, e), b = matrix(0, e);
      found = found || ((std::min(a, b) == static_cast<size_t>(partner) + 1) &&
                        (std::max(a, b) == 3));
    }
    EXPECT_TRUE(found) << partner;
  }
}

TEST(vinecop_sanity_checks, prim_and_kruskal_agree_on_criteria_above_one)
{
  // the normal scores of the first three variables correlate above 0.93,
  // where "joe" exceeds one
  const Eigen::MatrixXd noise =
    tools_stats::qnorm(tools_stats::simulate_uniform(500, 5, false, { 1 }));
  Eigen::MatrixXd z = noise;
  z.col(1) = z.col(0) + 0.1 * noise.col(1);
  z.col(2) = z.col(1) + 0.2 * noise.col(2);
  z.col(3) = z.col(0) + noise.col(3);
  const Eigen::MatrixXd u = tools_stats::to_pseudo_obs(z);

  FitControlsVinecop controls({ BicopFamily::gaussian });
  controls.set_tree_criterion("joe");
  controls.set_tree_algorithm("mst_kruskal");
  const Vinecop kruskal(u, RVineStructure(), {}, controls);
  controls.set_tree_algorithm("mst_prim");
  const Vinecop prim(u, RVineStructure(), {}, controls);
  EXPECT_NEAR(prim.get_loglik(), kruskal.get_loglik(), 1e-8);

  // a conditioning set shifts the weights itself
  controls.set_conditioning_set({ 1, 2 });
  EXPECT_NO_THROW(Vinecop(u, RVineStructure(), {}, controls));
}

TEST(vinecop_sanity_checks, tree_algorithms_agree_on_criteria_they_cannot_use)
{
  Eigen::MatrixXd u = tools_stats::simulate_uniform(100, 4, false, { 1 });
  u.col(3) = 0.7 * u.col(0) + 0.3 * u.col(3);
  u = tools_stats::to_pseudo_obs(u);

  for (std::string algorithm :
       { "mst_prim", "mst_kruskal", "random_weighted", "random_unweighted" }) {
    // the first pair has the given criterion, all others Kendall's tau
    auto select = [&](double first) {
      size_t calls = 0;
      FitControlsVinecop controls({ BicopFamily::gaussian });
      controls.set_tree_criterion("custom");
      controls.set_tree_criterion_function(
        [&](const Eigen::MatrixXd& data, const Eigen::VectorXd& weights) {
          return (calls++ == 0) ? first : wdm::wdm(data, "tau", weights)(0, 1);
        });
      controls.set_tree_algorithm(algorithm);
      controls.set_seeds({ 1 });
      return Vinecop(u, RVineStructure(), {}, controls);
    };

    const double inf = std::numeric_limits<double>::infinity();
    for (double infinite : { inf, -inf }) {
      try {
        select(infinite);
        ADD_FAILURE() << algorithm << " accepts an infinite criterion";
      } catch (const std::runtime_error& error) {
        EXPECT_NE(std::string(error.what()).find("\"custom\" is infinite"),
                  std::string::npos)
          << algorithm << ": " << error.what();
      }
    }
    EXPECT_EQ(select(std::numeric_limits<double>::quiet_NaN()).get_matrix(),
              select(0.0).get_matrix())
      << algorithm;
  }
}
}
