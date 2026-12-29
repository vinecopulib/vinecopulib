// from the independent review: vines and pairs of one version of the library
#pragma once
#include <Eigen/Dense>
#include <string>
#include <vector>
struct VOut { double out, worst, in, npars; int ntll, nind, npairs; };
struct BOut { std::string fam; double in, npars; Eigen::VectorXd lp; double cmax; };
#define DECL(ns) namespace ns { \
  VOut vine(const Eigen::MatrixXd& u, const std::string& fs, const std::string& me, const std::string& cr, const Eigen::MatrixXd& t); \
  BOut biv(const Eigen::MatrixXd& u, const std::string& fs, const std::string& me, const std::string& cr, double mult, const Eigen::MatrixXd& t, const std::vector<std::string>& vt, const Eigen::VectorXd& w); }
DECL(api_M) DECL(api_P) DECL(api_N) DECL(api_T)
