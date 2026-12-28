// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#pragma once

#include <array>
#include <vinecopulib/bicop/kernel.hpp>

namespace vinecopulib {

//! @brief The ATOMS8 copula, an exponential family of 52 fixed shapes.
//!
//! @details With \f$ z_j = \Phi^{-1}(u_j) \f$ clipped to
//! \f$ [-3.5, 3.5] \f$, the log-density is, up to a constant,
//! \f[ \sum_{1 \le j + k \le 8} \theta_{jk} H_j(z_1) H_k(z_2)
//!     + \sum_{a = 1}^8 \beta_a g_a(u_1, u_2), \f]
//! with \f$ H_j \f$ the orthonormal Hermite polynomials and \f$ g_a \f$ the
//! log-densities of a Clayton and a Gumbel copula with parameter 2, each in
//! its four reflections and standardized. The margins of this density are not
//! uniform; the copula is the one obtained by rescaling its rows and columns
//! until they are. The parameters are the \f$ \theta_{jk} \f$, ordered by
//! \f$ j \f$ and then \f$ k \f$, followed by the \f$ \beta_a \f$: Clayton
//! then Gumbel, each at \f$ (u_1, u_2) \f$, \f$ (1 - u_1, 1 - u_2) \f$,
//! \f$ (u_1, 1 - u_2) \f$, and \f$ (1 - u_1, u_2) \f$.
//!
//! This class is used in the implementation underlying the Bicop class.
//! Users should not use AbstractBicop or derived classes directly, but
//! always work with the Bicop interface.
//!
//! @literature
//! Kiirikki, Konsta. *atomvine: Fast Vine Copulas from Exponential-Family Pair
//! Copulas with Tail Atoms*. https://github.com/PlayerPlanet/atomvine, 2026
class Atoms8Bicop : public KernelBicop
{
public:
  Atoms8Bicop();

protected:
  BicopPtr clone() const override;

  Eigen::MatrixXd get_parameters() const override;

  Eigen::MatrixXd get_parameters_lower_bounds() const override;

  Eigen::MatrixXd get_parameters_upper_bounds() const override;

  void set_parameters(const Eigen::MatrixXd& parameters) override;

  void flip() override;

  void fit(const Eigen::MatrixXd& data,
           std::string method,
           double mult,
           size_t grid_size,
           const Eigen::VectorXd& weights) override;

private:
  static constexpr Eigen::Index n_hermite = 9;
  static constexpr Eigen::Index n_products = 45;
  static constexpr Eigen::Index n_poly = 44;
  static constexpr Eigen::Index n_atoms = 8;
  static constexpr Eigen::Index n_pars = n_poly + n_atoms;

  using MatrixRef = Eigen::Ref<const Eigen::MatrixXd>;

  //! what the shapes need of one coordinate, one row per point
  struct Margin
  {
    Eigen::MatrixXd hermite; // `H_0, ..., H_8`
    Eigen::MatrixXd tails;   // inputs of the atoms, for `u` and `1 - u`
  };

  //! a product quadrature rule for the uniform measure on the unit square
  struct Quadrature
  {
    Eigen::MatrixXd hermite;  // one row per node
    Eigen::MatrixXd products; // `H_j H_k` for `j <= k`
    Eigen::MatrixXd atoms;    // one row per pair of nodes, the first fastest
    Eigen::MatrixXd weights;  // of the pairs of nodes
  };

  //! the nodes the density is evaluated at before it is stored
  struct Lattice
  {
    Eigen::VectorXd knots; // of the interpolation grid
    Eigen::MatrixXd hermite;
    Eigen::MatrixXd atoms;
    Eigen::MatrixXd average; // weights of a node and its two neighbors
  };

  //! mean and covariance of the shapes
  struct Moments
  {
    Eigen::VectorXd mean;
    Eigen::MatrixXd cov;

    void center();
  };

  //! the distinct rectangles that interval-censored observations fall in
  struct Rectangles
  {
    //! the intervals of one variable and quadrature nodes for them
    struct Side
    {
      Margin nodes;
      Eigen::VectorXd weights;          // of the nodes
      std::vector<Eigen::Index> starts; // first node of each interval
    };
    std::array<Side, 2> sides;
    std::vector<std::pair<Eigen::Index, Eigen::Index>> intervals;
    std::vector<double> counts;
    double total;
  };

  static Eigen::MatrixXd times(const MatrixRef& a, const MatrixRef& b);
  static Eigen::MatrixXd cross(const MatrixRef& a, const MatrixRef& b);
  static Eigen::MatrixXd solve(const Eigen::MatrixXd& a,
                               const Eigen::MatrixXd& b);
  static Eigen::MatrixXd project(const Eigen::MatrixXd& t,
                                 Eigen::MatrixXd a,
                                 const Eigen::VectorXd& d);

  static Eigen::Index product_index(Eigen::Index j, Eigen::Index k);
  static const std::vector<std::pair<Eigen::Index, Eigen::Index>>& degrees();
  static const Eigen::VectorXd& independence_means();
  static Margin make_margin(const Eigen::VectorXd& u, const Eigen::VectorXd& z);
  static Eigen::MatrixXd raw_atoms(const Eigen::MatrixXd& tails1,
                                   const Eigen::MatrixXd& tails2);
  static const Eigen::MatrixXd& atom_moments();
  static Eigen::MatrixXd standardized_atoms(const Eigen::MatrixXd& tails1,
                                            const Eigen::MatrixXd& tails2);
  static Eigen::MatrixXd over_pairs(
    const Eigen::MatrixXd& tails,
    Eigen::MatrixXd (*atoms)(const Eigen::MatrixXd&, const Eigen::MatrixXd&));
  static void legendre_nodes(Eigen::Index size,
                             Eigen::VectorXd& nodes,
                             Eigen::VectorXd& weights);
  static void interval_nodes(double lower,
                             double upper,
                             Eigen::Index size,
                             Eigen::VectorXd& nodes,
                             Eigen::VectorXd& weights);
  static Quadrature make_quadrature(Eigen::Index size);
  static const Quadrature& get_quadrature(int level);
  static Lattice make_lattice();
  static const Lattice& get_lattice();

  static Eigen::MatrixXd hermite_coefficients(const Eigen::VectorXd& theta);
  static Eigen::VectorXd flip_parameters(const Eigen::VectorXd& theta);
  static Eigen::MatrixXd exponent(const Eigen::MatrixXd& hermite,
                                  const Eigen::MatrixXd& atoms,
                                  const Eigen::VectorXd& theta);
  static double log_partition(const Quadrature& rule,
                              const Eigen::VectorXd& theta,
                              Eigen::MatrixXd& prob);
  static Moments get_moments(const Quadrature& rule,
                             const Eigen::MatrixXd& prob);
  static std::shared_ptr<const tools_interpolation::InterpolationGrid>
  make_grid(const Eigen::VectorXd& theta);

  static Eigen::MatrixXd pick_shapes(bool first, bool second, bool others);
  static Eigen::MatrixXd tangent_space(const Eigen::MatrixXd& fixed,
                                       const Eigen::MatrixXd& free,
                                       const Eigen::MatrixXd& cov);
  static double center_shapes(const Quadrature& rule,
                              const Eigen::MatrixXd& select,
                              Eigen::VectorXd& theta,
                              Eigen::MatrixXd& prob);
  static Eigen::VectorXd mean_shapes(const Eigen::MatrixXd& data,
                                     const Eigen::VectorXd& weights);
  Rectangles find_rectangles(const Eigen::MatrixXd& data,
                             const Eigen::VectorXd& weights) const;
  static double conditional_moments(const Rectangles& rectangles,
                                    const Eigen::VectorXd& theta,
                                    Moments& moments);

  Eigen::VectorXd theta_;
};
}

#include <vinecopulib/bicop/implementation/atoms8.ipp>
