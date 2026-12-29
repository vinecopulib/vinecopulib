// the second set of copulas for the confirmation, fixed before the rule with the characteristic function was run on any of them. The first 12 are parametric ("standard").
#pragma once
#include "held.hpp"
inline std::vector<Cop> held2_cops() {
  using F = vinecopulib::BicopFamily; std::vector<Cop> v; auto P = [](F f, int rot, std::vector<double> p) { return par("", f, rot, p); };
  v.push_back(par("gauss(.3)", F::gaussian, 0, { .3 })); v.push_back(par("gauss(-.9)", F::gaussian, 0, { -.9 })); v.push_back(par("t(.4,5)", F::student, 0, { .4, 5 })); v.push_back(par("t(-.3,2.5)", F::student, 0, { -.3, 2.5 }));
  v.push_back(par("clayton90(1.5)", F::clayton, 90, { 1.5 })); v.push_back(par("gumbel180(1.8)", F::gumbel, 180, { 1.8 })); v.push_back(par("frank(9)", F::frank, 0, { 9 })); v.push_back(par("joe180(1.6)", F::joe, 180, { 1.6 }));
  v.push_back(par("bb1_90(.4,1.7)", F::bb1, 90, { .4, 1.7 })); v.push_back(par("bb7_270(1.3,.7)", F::bb7, 270, { 1.3, .7 })); v.push_back(par("bb8_180(5,.6)", F::bb8, 180, { 5, .6 })); v.push_back(par("tawn180(.5,.5,2.5)", F::tawn, 180, { .5, .5, 2.5 }));
  v.push_back(mix("gumb3+gumb3_90", .5, P(F::gumbel, 0, { 3 }), P(F::gumbel, 90, { 3 }))); v.push_back(mix("frank10+frank-10", .5, P(F::frank, 0, { 10 }), P(F::frank, 0, { -10 }))); v.push_back(mix(".3clay5+indep", .3, P(F::clayton, 0, { 5 }), P(F::gaussian, 0, { 0 })));
  v.push_back(mix(".5gauss.9+indep", .5, P(F::gaussian, 0, { .9 }), P(F::gaussian, 0, { 0 }))); v.push_back(mix(".6t(.7,3)+t(-.7,3)", .6, P(F::student, 0, { .7, 3 }), P(F::student, 0, { -.7, 3 })));
  v.push_back(circle(.2)); v.push_back(clusters("clusters2", { -1, 1 }, { 0, 1 }, .4)); v.push_back(clusters("clusters5", { -2, -1, 0, 1, 2 }, { 2, 0, 4, 1, 3 }, .3));
  auto con = [](double s) { return [s](double) { return s; }; };
  v.push_back(regression("sine(.75,.25)", [](double u) { return std::sin(1.5 * M_PI * u); }, con(.25))); v.push_back(regression("sine(2,.15)", [](double u) { return std::sin(4 * M_PI * u); }, con(.15))); v.push_back(regression("vee(.2)", [](double u) { return std::fabs(2 * u - 1); }, con(.2)));
  v.push_back(regression("cubic(.1)", [](double u) { return std::pow(2 * u - 1, 3); }, con(.1))); v.push_back(regression("funnel", [](double) { return 0.; }, [](double u) { return .1 + u; })); v.push_back(regression("wave+trend", [](double u) { return 2 * u + .5 * std::sin(6 * M_PI * u); }, con(.2)));
  v.push_back(board(2, -.7)); v.push_back(block(.5)); v.push_back(tent(.35, .1)); v.push_back(frac(4, .08));
  for (auto& c : v) c.truth = svd_truth(c); return v; }
