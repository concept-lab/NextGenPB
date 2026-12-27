#ifndef MIXED_SOLVER_H
#define MIXED_SOLVER_H

#include <algorithm>
#include <cmath>
#include <vector>

/// Solves a symmetric system for several right-hand sides at once, with conjugate
/// gradients in single precision and iterative refinement in double precision.
///
/// The SSOR preconditioner is applied with Eisenstat's trick, which makes an iteration
/// about as expensive as one product with the matrix. Fixed nodes keep the value they
/// have on input, and are not part of the residual.
class mixed_solver_t
{
public:
  mixed_solver_t (const std::vector<int> & ptr_, const std::vector<int> & col_,
                  const std::vector<double> & val_, const std::vector<char> & fixed_)
    : n (fixed_.size ()), ptr (ptr_), col (col_), val (val_), fixed (fixed_),
      scale (n, 0.0), lower {std::vector<int> (n + 1, 0), {}, {}}, upper (lower)
  {
    for (int i = 0; i < n; ++i)
      for (int k = ptr[i]; k < ptr[i + 1]; ++k)
        if (col[k] == i && ! fixed[i])
          scale[i] = std::sqrt (omega / val[k]);

    for (int i = 0; i < n; ++i) {
      for (int k = ptr[i]; k < ptr[i + 1]; ++k) {
        const int j = col[k];
        const double v = val[k] * scale[i] * scale[j];

        if (j != i && v != 0.0) {
          triangle_t & part = j < i ? lower : upper;
          part.col.push_back (j);
          part.val.push_back (v);
        }
      }

      lower.ptr[i + 1] = lower.col.size ();
      upper.ptr[i + 1] = upper.col.size ();
    }
  }

  /// Solve until the 1-norm of each residual is below tol. Returns false if it stalls.
  bool
  solve (const std::vector<std::vector<double>> & rhs,
         std::vector<std::vector<double>> & x, double tol)
  {
    iterations = 0;
    residual = 0.0;
    bool converged = true;

    // Four values fill a vector register. The time is about the same for three.
    for (size_t first = 0, size; first < rhs.size (); first += size) {
      size = rhs.size () - first;

      if (size == 1)
        converged &= solve_group<1> (size, &rhs[first], &x[first], tol);
      else if (size == 2)
        converged &= solve_group<2> (size, &rhs[first], &x[first], tol);
      else if (size == 5)
        converged &= solve_group<5> (size, &rhs[first], &x[first], tol);
      else {
        size = std::min<size_t> (size, 4);
        converged &= solve_group<4> (size, &rhs[first], &x[first], tol);
      }
    }

    return converged;
  }

  int iterations = 0;
  double residual = 0.0;

private:
  static constexpr double omega = 1.7;
  // Single precision gains little beyond this reduction of the residual.
  static constexpr double min_reduction = 1e-5;
  static constexpr int max_iterations = 500;

  struct triangle_t {
    std::vector<int> ptr, col;
    std::vector<float> val;
  };

  const int n;
  const std::vector<int> & ptr, & col;
  const std::vector<double> & val;
  const std::vector<char> fixed;
  std::vector<double> scale;
  triangle_t lower, upper;

  /// a -= row i of the triangle times y
  template<int K> static void
  subtract_row (const triangle_t & part, int i, const std::vector<float> & y, float (&a)[K])
  {
    for (int k = part.ptr[i]; k < part.ptr[i + 1]; ++k) {
      const float v = part.val[k];
      const float * yj = &y[static_cast<size_t> (part.col[k]) * K];

      for (int q = 0; q < K; ++q)
        a[q] -= v * yj[q];
    }
  }

  /// Solves for up to K right-hand sides. The values of each node are contiguous.
  template<int K> bool
  solve_group (int size, const std::vector<double> * rhs, std::vector<double> * phi, double tol)
  {
    std::vector<double> b (static_cast<size_t> (n) * K, 0.0), x (b), r (b);

    for (int i = 0; i < n; ++i)
      for (int q = 0; q < size; ++q) {
        b[i * size_t (K) + q] = rhs[q][i];
        x[i * size_t (K) + q] = phi[q][i];
      }

    double norm = set_residual<K> (b, x, r);

    while (norm > tol) {
      const double previous = norm;

      add_correction<K> (r, x, std::max (min_reduction, std::min (0.5, 0.5 * tol / norm)));
      norm = set_residual<K> (b, x, r);

      if (! (norm < 0.5 * previous))
        break;
    }

    for (int i = 0; i < n; ++i)
      for (int q = 0; q < size; ++q)
        phi[q][i] = x[i * size_t (K) + q];

    residual = std::max (residual, norm);
    return norm <= tol;
  }

  /// r = b - A x. Returns the largest 1-norm.
  template<int K> double
  set_residual (const std::vector<double> & b, const std::vector<double> & x,
                std::vector<double> & r) const
  {
    double norm[K] = {};

    for (int i = 0; i < n; ++i) {
      if (fixed[i])
        continue;

      double a[K];

      for (int q = 0; q < K; ++q)
        a[q] = b[i * size_t (K) + q];

      for (int k = ptr[i]; k < ptr[i + 1]; ++k)
        for (int q = 0; q < K; ++q)
          a[q] -= val[k] * x[col[k] * size_t (K) + q];

      for (int q = 0; q < K; ++q) {
        r[i * size_t (K) + q] = a[q];
        norm[q] += std::fabs (a[q]);
      }
    }

    double largest = 0.0;

    for (double value : norm)
      largest = value <= largest ? largest : value; // keeps NaN

    return largest;
  }

  /// Solve A d = residuals in single precision and add d to x.
  template<int K> void
  add_correction (const std::vector<double> & residuals, std::vector<double> & x, double reduction)
  {
    const size_t size = residuals.size ();
    std::vector<float> r (size), t (size), w (size), y (size, 0.0f);
    double rr[K] = {}, target[K];

    for (int i = 0; i < n; ++i) {
      const size_t I = i * size_t (K);
      float a[K];

      for (int q = 0; q < K; ++q)
        a[q] = residuals[I + q] * scale[i];

      subtract_row<K> (lower, i, r, a);

      for (int q = 0; q < K; ++q) {
        r[I + q] = a[q];
        rr[q] += double (a[q]) * a[q];
      }
    }

    std::vector<float> p (r);

    for (int q = 0; q < K; ++q)
      target[q] = reduction * reduction * rr[q];

    for (int it = 0; it < max_iterations; ++it) {
      ++iterations;

      for (int i = n - 1; i >= 0; --i) {
        const size_t I = i * size_t (K);
        float a[K];

        for (int q = 0; q < K; ++q)
          a[q] = p[I + q];

        subtract_row<K> (upper, i, t, a);

        for (int q = 0; q < K; ++q)
          t[I + q] = a[q];
      }

      double pw[K] = {}, next[K] = {};

      for (int i = 0; i < n; ++i) {
        const size_t I = i * size_t (K);
        float a[K];

        for (int q = 0; q < K; ++q)
          a[q] = p[I + q] + float (omega - 2.0) * t[I + q];

        subtract_row<K> (lower, i, w, a);

        for (int q = 0; q < K; ++q) {
          w[I + q] = a[q];
          pw[q] += double (p[I + q]) * (a[q] + t[I + q]);
        }
      }

      float alpha[K], beta[K];
      bool done = true;

      for (int q = 0; q < K; ++q)
        alpha[q] = pw[q] > 0.0 ? rr[q] / pw[q] : 0.0;

      for (size_t I = 0; I < size; I += K)
        for (int q = 0; q < K; ++q) {
          y[I + q] += alpha[q] * t[I + q];
          r[I + q] -= alpha[q] * (w[I + q] + t[I + q]);
          next[q] += double (r[I + q]) * r[I + q];
        }

      for (int q = 0; q < K; ++q) {
        beta[q] = rr[q] > 0.0 ? next[q] / rr[q] : 0.0;
        rr[q] = next[q];
        done = done && rr[q] <= target[q];
      }

      if (done)
        break;

      for (size_t I = 0; I < size; I += K)
        for (int q = 0; q < K; ++q)
          p[I + q] = r[I + q] + beta[q] * p[I + q];
    }

    for (int i = 0; i < n; ++i)
      for (int q = 0; q < K; ++q)
        x[i * size_t (K) + q] += y[i * size_t (K) + q] * scale[i];
  }
};

#endif
