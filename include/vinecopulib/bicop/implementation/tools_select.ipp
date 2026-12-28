// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#include <algorithm>
#include <cmath>
#include <vinecopulib/misc/tools_stats.hpp>
#include <vinecopulib/misc/tools_stl.hpp>
#include <wdm/eigen.hpp>

namespace vinecopulib {
namespace tools_select {
//! @brief Gets only those rotations that yield the appropriate
//! association direction.
//! @param data Captured by reference to avoid data copies;
//!     should NOT be modified though.
//! @param controls The controls for the pair-copula fit, whose family set and
//!     selection criterion the candidates are drawn from.
inline std::vector<Bicop>
create_candidate_bicops(const Eigen::MatrixXd& data,
                        const FitControlsBicop& controls)
{
  std::vector<BicopFamily> families = get_candidate_families(controls);

  // Kendall's tau picks the rotations of the families that have any, and the
  // preselection compares the tails of those and of the Frank copula; every
  // other family is a candidate whatever the data
  const bool rotated =
    std::any_of(families.begin(), families.end(), [](BicopFamily fam) {
      return !tools_stl::is_member(fam, bicop_families::rotationless);
    });
  const bool preselected =
    controls.get_preselect_families() &&
    (rotated || tools_stl::is_member(BicopFamily::frank, families));
  double tau = 0.0;
  if (rotated || preselected) {
    tau = wdm::wdm(data.leftCols(2), "tau", controls.get_weights())(0, 1);
  } else {
    // wdm() checks the weights, the independence copula does not
    wdm::utils::validate_weights(
      wdm::utils::convert_vec(controls.get_weights()));
  }
  std::vector<int> which_rotations;
  if (controls.get_allow_rotations()) {
    if (tau > 0) {
      which_rotations = { 0, 180 };
    } else {
      which_rotations = { 90, 270 };
    }
  }

  // create Bicop objects for all valid family/rotation combinations
  std::vector<Bicop> new_bicops;
  for (auto& fam : families) {
    if (tools_stl::is_member(fam, bicop_families::rotationless)) {
      new_bicops.emplace_back(fam, 0);
    } else {
      if (controls.get_allow_rotations()) {
        new_bicops.emplace_back(fam, which_rotations[0]);
        new_bicops.emplace_back(fam, which_rotations[1]);
      } else if (tau > 0) {
        new_bicops.emplace_back(fam, 0);
      }
    }
  }

  // remove combinations based on symmetry characteristics
  if (preselected) {
    preselect_candidates(
      new_bicops, data.leftCols(2), tau, controls.get_weights());
  }

  return new_bicops;
}

inline std::vector<BicopFamily>
get_candidate_families(const FitControlsBicop& controls)
{
  //! adjusts the family_set according to parameteric_method.
  std::vector<BicopFamily> family_set = controls.get_family_set();
  if (family_set.empty()) {
    // use all (allowed) families
    if (controls.get_parametric_method() == "itau") {
      family_set = bicop_families::itau;
    } else {
      family_set = bicop_families::all;
    }
  } else {
    if (controls.get_parametric_method() == "itau") {
      family_set = tools_stl::intersect(family_set, bicop_families::itau);
      if (family_set.empty()) {
        throw std::runtime_error("No family with method itau provided");
      }
    }
  }

  return family_set;
}

//! removes candidates whose symmetry properties does not correspond to those
//! of the data.
inline void
preselect_candidates(std::vector<Bicop>& bicops,
                     const Eigen::MatrixXd& data,
                     double tau,
                     const Eigen::VectorXd& weights)
{
  auto c = get_c1c2(data, tau, weights);
  bicops.erase(std::remove_if(bicops.begin(),
                              bicops.end(),
                              [&](const Bicop& cop) {
                                return !(preselect_family(c, tau, cop));
                              }),
               bicops.end());
}

inline std::vector<double>
get_c1c2(const Eigen::MatrixXd& data,
         double tau,
         const Eigen::VectorXd& weights)
{
  const Eigen::MatrixXd x = tools_stats::qnorm(data);
  const Eigen::Index n = x.rows();
  const bool weighted = weights.size() > 0;
  Eigen::MatrixXd z1(n, 2), z2(n, 2);
  Eigen::VectorXd w1(weighted ? n : 0), w2(weighted ? n : 0);
  Eigen::Index count1 = 0, count2 = 0;
  auto append = [&](Eigen::MatrixXd& z,
                    Eigen::VectorXd& w,
                    Eigen::Index& count,
                    Eigen::Index j) {
    z.row(count) = x.row(j);
    if (weighted) {
      w(count) = weights(j);
    }
    ++count;
  };

  for (Eigen::Index j = 0; j < n; ++j) {
    if (tau > 0) {
      if ((x(j, 0) > 0) && (x(j, 1) > 0)) {
        append(z1, w1, count1, j);
      }
      if ((x(j, 0) < 0) && (x(j, 1) < 0)) {
        append(z2, w2, count2, j);
      }
    } else {
      if ((x(j, 0) < 0) && (x(j, 1) > 0)) {
        append(z1, w1, count1, j);
      }
      if ((x(j, 0) > 0) && (x(j, 1) < 0)) {
        append(z2, w2, count2, j);
      }
    }
  }

  // A quadrant without a defined correlation (e.g., fewer than two
  // observations) counts as independent.
  auto correlation = [weighted](const Eigen::MatrixXd& z,
                                const Eigen::VectorXd& w,
                                Eigen::Index count) {
    Eigen::VectorXd w_count =
      weighted ? Eigen::VectorXd(w.head(count)) : Eigen::VectorXd();
    double c = wdm::wdm(z.topRows(count), "cor", w_count)(0, 1);
    return std::isfinite(c) ? c : 0.0;
  };

  return { correlation(z1, w1, count1), correlation(z2, w2, count2) };
}

inline bool
preselect_family(std::vector<double> c, double tau, const Bicop& bicop)
{
  using namespace tools_stl;
  BicopFamily family = bicop.get_family();
  int rotation = bicop.get_rotation();

  bool preselect = false;
  if (is_member(family, bicop_families::rotationless)) {
    preselect = true;
    if ((std::fabs(c[0] - c[1]) > 0.3) & (family == BicopFamily::frank))
      preselect = false;
  } else {
    if (is_member(family, bicop_families::bb)) {
      if ((tau > 0) && is_member(rotation, { 0, 180 })) {
        preselect = true;
      }
      if ((tau < 0) && is_member(rotation, { 90, 270 })) {
        preselect = true;
      }
    }
    bool is_90or180 = is_member(rotation, { 90, 180 });
    if (c[0] - c[1] > 0.05) {
      if (is_member(family, bicop_families::lt) && is_90or180) {
        preselect = true;
      }
      if (is_member(family, bicop_families::ut) && !is_90or180) {
        preselect = true;
      }
    } else if (c[0] - c[1] < -0.05) {
      if (is_member(family, bicop_families::lt) && !is_90or180) {
        preselect = true;
      }
      if (is_member(family, bicop_families::ut) && is_90or180) {
        preselect = true;
      }
    } else {
      if ((tau > 0) && is_member(rotation, { 0, 180 })) {
        preselect = true;
      }
      if ((tau < 0) && is_member(rotation, { 90, 270 })) {
        preselect = true;
      }
    }
  }
  return preselect;
}
}
}
