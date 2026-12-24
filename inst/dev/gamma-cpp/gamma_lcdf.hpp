#ifndef PRIMARYCENSORED_GAMMA_LCDF_HPP
#define PRIMARYCENSORED_GAMMA_LCDF_HPP

/**
 * C++ versions, with closed-form gradients, of the primarycensored Stan
 * functions gamma_lcdf_logx() and gamma_lcdf_lccdf_logx().
 *
 * Their Stan bodies are the reference. Values match the Stan code. With f the
 * unit rate gamma density, the partials by log x are x f(x) / P and
 * -x f(x) / Q. The partials by the shape are those of uniform_lcdf.hpp and
 * exptilt.hpp. Each call is one autodiff node.
 *
 * The functions are put in stan::math, as in uniform_lcdf.hpp.
 */

#include "exptilt.hpp"
#include <stan/math.hpp>
#include <array>
#include <cmath>
#include <ostream>

namespace primarycensored {
namespace internal {

/** Add to the adjoint of an input, or do nothing for data. */
inline void add_adj(const stan::math::var& x, double adj) { x.adj() += adj; }
inline void add_adj(double, double) {}

template <typename T_x, typename T_a>
inline stan::math::var gamma_lcdf_logx_var(const T_x& log_x, const T_a& a) {
  using stan::math::value_of;
  const double lx = value_of(log_x);
  const double av = value_of(a);
  const double log_p = gamma_lcdf_logx(lx, av);
  const double d_lx
      = std::exp(av * lx - std::exp(lx) - stan::math::lgamma(av) - log_p);
  const double d_a = stan::is_var<T_a>::value ? dlogP_da(av, lx, log_p) : 0;
  return stan::math::make_callback_var(
      log_p, [log_x, a, d_lx, d_a](auto& vi) mutable {
        add_adj(log_x, vi.adj() * d_lx);
        add_adj(a, vi.adj() * d_a);
      });
}

template <typename T_x, typename T_a>
inline Eigen::Matrix<stan::math::var, -1, 1> gamma_lcdf_lccdf_logx_var(
    const T_x& log_x, const T_a& a) {
  using stan::math::value_of;
  const double lx = value_of(log_x);
  const double av = value_of(a);
  std::array<double, 2> da = {0, 0};
  const std::array<double, 2> v
      = gamma_lcdf_lccdf_logx(lx, av, stan::is_var<T_a>::value ? &da : nullptr);
  const double log_xf = av * lx - std::exp(lx) - stan::math::lgamma(av);
  const std::array<double, 2> dx
      = {std::exp(log_xf - v[0]),
         v[1] == neg_inf ? 0 : -std::exp(log_xf - v[1])};
  Eigen::VectorXd val(2);
  val << v[0], v[1];
  stan::arena_t<Eigen::Matrix<stan::math::var, -1, 1>> res
      = val.template cast<stan::math::var>();
  stan::math::reverse_pass_callback([res, log_x, a, dx, da]() mutable {
    for (int i = 0; i < 2; ++i) {
      const double adj = res(i).adj();
      if (adj != 0) {
        add_adj(log_x, adj * dx[i]);
        add_adj(a, adj * da[i]);
      }
    }
  });
  return res;
}

}  // namespace internal

/** With data only, for code that declares the functions without a body. */
inline double gamma_lcdf_logx(const double& log_x, const double& a,
                              std::ostream* /* pstream__ */) {
  return internal::gamma_lcdf_logx(log_x, a);
}
inline Eigen::VectorXd gamma_lcdf_lccdf_logx(const double& log_x,
                                             const double& a,
                                             std::ostream* /* pstream__ */) {
  const std::array<double, 2> v
      = internal::gamma_lcdf_lccdf_logx(log_x, a, nullptr);
  Eigen::VectorXd out(2);
  out << v[0], v[1];
  return out;
}

// Non-template overloads win over the templates stanc generates for the
// Stan bodies.
#define PRIMARYCENSORED_GAMMA_LCDF(T_X, T_A)                                  \
  inline stan::math::var gamma_lcdf_logx(const T_X& log_x, const T_A& a,      \
                                         std::ostream* /* pstream__ */) {     \
    return internal::gamma_lcdf_logx_var(log_x, a);                           \
  }                                                                           \
  inline Eigen::Matrix<stan::math::var, -1, 1> gamma_lcdf_lccdf_logx(         \
      const T_X& log_x, const T_A& a, std::ostream* /* pstream__ */) {        \
    return internal::gamma_lcdf_lccdf_logx_var(log_x, a);                     \
  }
PRIMARYCENSORED_GAMMA_LCDF(stan::math::var, stan::math::var)
PRIMARYCENSORED_GAMMA_LCDF(stan::math::var, double)
PRIMARYCENSORED_GAMMA_LCDF(double, stan::math::var)
#undef PRIMARYCENSORED_GAMMA_LCDF

}  // namespace primarycensored

namespace stan {
namespace math {
using ::primarycensored::gamma_lcdf_logx;
#ifndef PRIMARYCENSORED_NO_LCCDF
using ::primarycensored::gamma_lcdf_lccdf_logx;
#endif
}  // namespace math
}  // namespace stan

#endif
