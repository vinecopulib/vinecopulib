// the fourth set, written on 2026-12-29 before the second version of the rule was final, and to be used once. The first 12 are parametric ("standard").
#pragma once
#include "held3.hpp"
inline std::vector<Cop> held4_cops() {
  using F = vinecopulib::BicopFamily; std::vector<Cop> v; auto P = [](F f, int rot, std::vector<double> p) { return par("", f, rot, p); }; auto con = [](double s) { return [s](double) { return s; }; };
  v.push_back(par("gauss(.4)", F::gaussian, 0, { .4 })); v.push_back(par("gauss(-.7)", F::gaussian, 0, { -.7 })); v.push_back(par("t(.85,5)", F::student, 0, { .85, 5 })); v.push_back(par("t(-.15,3.5)", F::student, 0, { -.15, 3.5 }));
  v.push_back(par("clayton(2.5)", F::clayton, 0, { 2.5 })); v.push_back(par("gumbel90(1.4)", F::gumbel, 90, { 1.4 })); v.push_back(par("frank(7)", F::frank, 0, { 7 })); v.push_back(par("joe270(2.5)", F::joe, 270, { 2.5 }));
  v.push_back(par("bb1(.3,2)", F::bb1, 0, { .3, 2 })); v.push_back(par("bb7_180(1.2,1.5)", F::bb7, 180, { 1.2, 1.5 })); v.push_back(par("bb6(1.2,1.3)", F::bb6, 0, { 1.2, 1.3 })); v.push_back(par("tawn90(.8,.5,2.2)", F::tawn, 90, { .8, .5, 2.2 }));
  v.push_back(mix(".4gauss.9+gauss-.4", .4, P(F::gaussian, 0, { .9 }), P(F::gaussian, 0, { -.4 }))); v.push_back(mix(".5gauss.8+gauss-.8", .5, P(F::gaussian, 0, { .8 }), P(F::gaussian, 0, { -.8 })));
  v.push_back(mix("clay6+clay6_180", .5, P(F::clayton, 0, { 6 }), P(F::clayton, 180, { 6 }))); v.push_back(mix(".6gumb5+frank-6", .6, P(F::gumbel, 0, { 5 }), P(F::frank, 0, { -6 }))); v.push_back(mix(".85gauss.3+gauss.97", .85, P(F::gaussian, 0, { .3 }), P(F::gaussian, 0, { .97 })));
  v.push_back(circle(.25)); v.push_back(clusters("clusters3c", { -1, .5, 2 }, { 0, 2, 1 }, .45)); v.push_back(clusters("clusters4b", { -2.2, -.7, .9, 2 }, { 2, 0, 3, 1 }, .5));
  v.push_back(regression("U(.2)", [](double u) { return 4 * (u - .6) * (u - .6); }, con(.2))); v.push_back(regression("sine(.6,.35)", [](double u) { return std::sin(1.2 * M_PI * u); }, con(.35))); v.push_back(regression("sine(1.75,.25)", [](double u) { return std::sin(3.5 * M_PI * u); }, con(.25)));
  v.push_back(regression("hinge(.15)", [](double u) { return std::max(0., u - .5); }, con(.15))); v.push_back(regression("fan", [](double u) { return u; }, [](double u) { return .03 + .5 * u * u; })); v.push_back(regression("quartic(.2)", [](double u) { const double t = 2 * u - 1; return 4 * t * t * (1 - t * t); }, con(.2)));
  v.push_back(board(3, .6)); v.push_back(block(.4)); v.push_back(tent(.55, .3)); v.push_back(frac(2, .2));
  for (auto& c : v) c.truth = svd_truth(c); return v; }
inline std::vector<Cop> cops_named(const std::string& set) { return set == "held4" ? held4_cops() : cops_of(set); }
