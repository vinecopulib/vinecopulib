// one tll fit of a library whose namespace was renamed at compile time
#pragma once
#include <Eigen/Dense>
#include <string>
struct LibFit { Eigen::VectorXd g, t; double factor, ll, npars; };
#define DECL(ns) namespace ns { LibFit fit(const Eigen::MatrixXd& u, const std::string& types, const std::string& method, const Eigen::VectorXd& w, const Eigen::MatrixXd& g, const Eigen::MatrixXd& t); \
  double factor(const Eigen::MatrixXd& psobs, const Eigen::VectorXd& w); double statistic(const Eigen::MatrixXd& psobs, const Eigen::VectorXd& w); }
DECL(L_main) DECL(L_pr) DECL(L_new)
#ifdef THIRD
DECL(L_third)
#endif
