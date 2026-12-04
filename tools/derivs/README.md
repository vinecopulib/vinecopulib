# Analytic derivative code generation (BB families)

The analytic derivative leaves (`pdf_deriv_raw`, `pdf_deriv2_raw`,
`hfunc1_deriv_raw`, `hfunc1_deriv2_raw`, `logpdf_deriv_raw`,
`logpdf_deriv2_raw`) of the BB1/BB6/BB7/BB8 copulas are **machine generated**,
and so is their density (`pdf_raw`). The generated C++ lives between the

```
// [BEGIN generated derivative leaves - regenerate with tools/derivs/generate.py]
...
// [END generated derivative leaves]
```

markers in `include/vinecopulib/bicop/implementation/{bb1,bb6,bb7,bb8}.ipp`.
**Do not edit that code by hand** — edit the generator and regenerate.

## Why generated

VineCopula has no closed-form derivatives for these families, so there is no C
source to port. Differentiating the closed-form copula directly is intractable
(4th-order mixed derivatives of the BB6/7/8 inverses). Instead we differentiate
the *generator* / *Pickands* function — cheap — and feed it through the
family-independent "derivative calculus" of the derivation note
(`bb_tawn_analytic_derivatives.tex`), expanded per selector and CSE'd.

The Clayton, Gumbel, Frank, Joe and Tawn families do not use this generator:
they write their density and h-functions once as stable closed forms and
obtain every leaf by automatic differentiation (`bicop/autodiff.hpp`).

## Files

- `assembly.py` — the symbolic derivative calculus of Archimedean copulas,
  i.e. the `T_i`/`T_ij`, implicit `w_i`/`w_ij`, coordinate
  pullback, and `D f = f · L`, `D² f = f · (L'' + L'⊗L')` assembly. Family
  independent.
- `generate.py` — per-family specs (generator `phi`, preamble)
  + the emitter that CSE's each selector and splices the C++ into the `.ipp`
  files.

## Numerical stability (BB families)

Written naively, the BB densities and derivatives lose all accuracy near the
corners of the unit square: `1 - (1 - u)^theta` cancels for small `u`,
`(1 - A)^(-delta) - 1` for small `A`, and the copula value `w = C(u, v)` is
rounded to 1 near the upper corner, so `1 - w` is lost. The generator therefore
writes every expression in terms of atoms of each point `p` in `(u, v, w)`: the
base `b` (`1 - p` for BB6/BB7, `1 - delta p` for BB8, `p` for BB1), its log
`L`, `A = b^(+-theta)`, `B = 1 - A` (or `A - 1`) and `LB = log(B)`. The
preamble computes them with `log1p`/`expm1`, and the atoms of `w` straight from
the generator equation `phi(w) = phi(u) + phi(v)`, never from `w`. The density
is assembled in logs from the generator derivatives. `generate.py` checks that
the rewrite and the log-density are exact identities.

## Regenerate

From the repo root:

```bash
python3 tools/derivs/generate.py            # all families
python3 tools/derivs/generate.py bb6 bb7    # a subset
```

Requires `sympy`. Re-running is idempotent (it replaces the marked region).

## Correctness

`generate.py` asserts that its power-rewrite is an exact symbolic identity. The
generated leaves are then gated in CI by
`ParBicopTest.derivatives_match_finite_differences` (analytic vs. independent
central finite differences, all families and rotations). The derivation itself
was verified by hand, symbolically (sympy), and against 45-digit numerical
partials of the closed-form copula.
