// the third set, written after the rule was final (1.15 max(1, curvature)^-0.4) and used once. The first 12 are parametric ("standard").
#pragma once
#include "held2.hpp"
inline std::vector<Cop> held3_cops() {
  using F = vinecopulib::BicopFamily; std::vector<Cop> v; auto P = [](F f, int rot, std::vector<double> p) { return par("", f, rot, p); };
  v.push_back(par("gauss(.65)", F::gaussian, 0, { .65 })); v.push_back(par("gauss(-.1)", F::gaussian, 0, { -.1 })); v.push_back(par("t(.7,4)", F::student, 0, { .7, 4 })); v.push_back(par("t(.25,8)", F::student, 0, { .25, 8 }));
  v.push_back(par("clayton(.5)", F::clayton, 0, { .5 })); v.push_back(par("clayton270(3)", F::clayton, 270, { 3 })); v.push_back(par("gumbel(3)", F::gumbel, 0, { 3 })); v.push_back(par("frank(1.5)", F::frank, 0, { 1.5 }));
  v.push_back(par("joe(1.4)", F::joe, 0, { 1.4 })); v.push_back(par("bb1_180(1,1.2)", F::bb1, 180, { 1, 1.2 })); v.push_back(par("bb8(2.5,.9)", F::bb8, 0, { 2.5, .9 })); v.push_back(par("tawn(.7,.4,2)", F::tawn, 0, { .7, .4, 2 }));
  v.push_back(mix(".8gauss.8+gauss-.6", .8, P(F::gaussian, 0, { .8 }), P(F::gaussian, 0, { -.6 }))); v.push_back(mix("joe4+joe4_90", .5, P(F::joe, 0, { 4 }), P(F::joe, 90, { 4 }))); v.push_back(mix("gumb4+gumb4_180", .5, P(F::gumbel, 0, { 4 }), P(F::gumbel, 180, { 4 })));
  v.push_back(mix(".7t(0,2)+gauss.95", .7, P(F::student, 0, { 0, 2.01 }), P(F::gaussian, 0, { .95 })));
  v.push_back(circle(.15)); v.push_back(clusters("clusters3b", { -2, 0, 1.2 }, { 2, 0, 1 }, .5)); v.push_back(clusters("clusters6", { -2.5, -1.5, -.5, .5, 1.5, 2.5 }, { 3, 5, 1, 4, 0, 2 }, .4));
  auto con = [](double s) { return [s](double) { return s; }; };
  v.push_back(regression("sine(1.25,.4)", [](double u) { return std::sin(2.5 * M_PI * u); }, con(.4))); v.push_back(regression("sine(3,.2)", [](double u) { return std::sin(6 * M_PI * u); }, con(.2))); v.push_back(regression("cosine(.5)", [](double u) { return std::cos(2 * M_PI * u); }, con(.5)));
  v.push_back(regression("bump(.15)", [](double u) { return std::exp(-60 * (u - .4) * (u - .4)); }, con(.15))); v.push_back(regression("parabola,wedge", [](double u) { return (2 * u - 1) * (2 * u - 1); }, [](double u) { return .05 + .3 * u; })); v.push_back(regression("two steps", [](double u) { return u < .5 ? 0. : 1.; }, con(.2)));
  v.push_back(board(4, .5)); v.push_back(block(.15)); v.push_back(tent(.45, .25)); v.push_back(frac(1, .15));
  for (auto& c : v) c.truth = svd_truth(c); return v; }
// correlations beyond the bound of 0.95 in select_bandwidth()
inline std::vector<Cop> strong_cops() {
  using F = vinecopulib::BicopFamily; std::vector<Cop> v; for (double r : { .97, .99, .998 }) { char b[32]; snprintf(b, 32, "gauss(%.3f)", r); v.push_back(par(b, F::gaussian, 0, { r })); }
  v.push_back(par("t(.98,3)", F::student, 0, { .98, 3 })); v.push_back(par("clayton(12)", F::clayton, 0, { 12 })); v.push_back(par("gumbel(8)", F::gumbel, 0, { 8 })); v.push_back(par("frank(35)", F::frank, 0, { 35 })); v.push_back(par("joe(12)", F::joe, 0, { 12 }));
  for (auto& c : v) c.truth = 1; return v; }
// the set of a name: known, held, held2, held3, strong
inline std::vector<Cop> cops_of(const std::string& set) { return set == "held" ? held_cops() : set == "held2" ? held2_cops() : set == "held3" ? held3_cops() : set == "strong" ? strong_cops() : all_cops(); }
