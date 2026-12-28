#pragma once

#include <mfem.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <variant>
#include <vector>

// Field strength H from flux density B. Every law is written once, for plain and for dual numbers,
// so its derivative always belongs to the same curve.
namespace materials
{
constexpr double pi = 3.14159265358979323846;
constexpr double mu0 = 4e-7 * pi;

using Dual = mfem::future::dual<double, double>;

inline double ValueOf(double x) { return x; }
inline double ValueOf(const Dual &x) { return x.value; }

struct Linear
{
   double mu_r;

   template <typename T> T Strength(const T &b) const { return b / (mu0 * mu_r); }
   double Slope(double) const { return 1.0 / (mu0 * mu_r); }
};

// Smooth made-up steel, used by the tests only: B = mu0 H + (2 Js / pi) atan(k H).
struct ArctanSteel
{
   double saturation;
   double initial_mu_r;

   double Steepness() const { return pi * mu0 * (initial_mu_r - 1.0) / (2.0 * saturation); }

   double FluxSlope(double h) const
   {
      const double k = Steepness();
      return mu0 + 2.0 * saturation / pi * k / (1.0 + k * k * h * h);
   }

   double Flux(double h) const { return mu0 * h + 2.0 * saturation / pi * std::atan(Steepness() * h); }

   double Solve(double b) const
   {
      double low = 0.0, high = b / mu0, h = std::min(high, b / (mu0 * initial_mu_r));
      for (int i = 0; i < 200; i++)
      {
         const double error = Flux(h) - b;
         (error > 0.0 ? high : low) = h;
         double next = h - error / FluxSlope(h);
         if (next <= low || next >= high) { next = 0.5 * (low + high); }
         if (std::abs(next - h) <= 1e-15 * h) { return next; }
         h = next;
      }
      return h;
   }

   // One more Newton step taken in dual numbers carries the exact derivative of the inverse curve.
   template <typename T> T Strength(const T &b) const
   {
      const double h = Solve(ValueOf(b));
      return h - (Flux(h) - b) / FluxSlope(h);
   }
   double Slope(double b) const { return 1.0 / FluxSlope(Solve(b)); }
};

// Smooth monotone curve through data points, each with its slope. Beyond the last point steel gains field as air does.
struct TabulatedSteel
{
   std::vector<double> b, h, slope;

   template <typename T> T Strength(const T &flux) const
   {
      const double value = ValueOf(flux);
      if (value >= b.back()) { return h.back() + (flux - b.back()) / mu0; }
      const auto [i, width] = Cell(value);
      const T t = (flux - b[i]) / width;
      const T s = 1.0 - t;
      return s * s * ((1.0 + 2.0 * t) * h[i] + t * width * slope[i])
             + t * t * ((3.0 - 2.0 * t) * h[i + 1] - s * width * slope[i + 1]);
   }

   double Slope(double flux) const
   {
      if (flux >= b.back()) { return 1.0 / mu0; }
      const auto [i, width] = Cell(flux);
      const double t = (flux - b[i]) / width;
      return 6.0 * t * (1.0 - t) * (h[i + 1] - h[i]) / width + (1.0 - t) * (1.0 - 3.0 * t) * slope[i]
             + t * (3.0 * t - 2.0) * slope[i + 1];
   }

private:
   std::pair<std::size_t, double> Cell(double flux) const
   {
      const auto above = std::upper_bound(b.begin(), b.end(), flux);
      const auto i = static_cast<std::size_t>(std::max<std::ptrdiff_t>(above - b.begin() - 1, 0));
      return {i, b[i + 1] - b[i]};
   }
};

// Along its magnetization: a straight line that bends at the knee. Past the knee the magnet returns on a line parallel
// to the straight part, from the worst field it has seen. Across its magnetization: constant permeability.
struct Magnet
{
   double remanence;
   double recoil_mu_r;
   double knee;
   double slope_after_knee;

   double Recoil() const { return mu0 * recoil_mu_r; }

   double RemanenceLeft(double worst) const
   {
      return worst >= knee ? remanence : remanence + (slope_after_knee - Recoil()) * (worst - knee);
   }

   template <typename T> T Along(const T &b, double worst) const
   {
      const T returning = (b - RemanenceLeft(worst)) / Recoil();
      if (ValueOf(returning) >= std::min(worst, knee)) { return returning; }
      return knee + (b - (remanence + Recoil() * knee)) / slope_after_knee;
   }
};

using Material = std::variant<Linear, ArctanSteel, TabulatedSteel, Magnet>;

struct State
{
   double worst = std::numeric_limits<double>::infinity();
};

using Direction = std::array<double, 2>;

template <typename T> std::array<T, 2> Strength(const Material &material, const std::array<T, 2> &b, const Direction &easy, const State &state)
{
   return std::visit([&](const auto &law) -> std::array<T, 2>
   {
      using Law = std::decay_t<decltype(law)>;
      if constexpr (std::is_same_v<Law, Magnet>)
      {
         const T along = b[0] * easy[0] + b[1] * easy[1];
         const T across = b[1] * easy[0] - b[0] * easy[1];
         const T h_along = law.Along(along, state.worst);
         const T h_across = across / law.Recoil();
         return {h_along * easy[0] - h_across * easy[1], h_along * easy[1] + h_across * easy[0]};
      }
      else
      {
         using std::sqrt;
         const double size = std::hypot(ValueOf(b[0]), ValueOf(b[1]));
         if (size < 1e-10) { return {b[0] * law.Slope(0.0), b[1] * law.Slope(0.0)}; }
         const T magnitude = sqrt(b[0] * b[0] + b[1] * b[1]);
         const T reluctivity = law.Strength(magnitude) / magnitude;
         return {b[0] * reluctivity, b[1] * reluctivity};
      }
   }, material);
}

using Tangent = std::array<std::array<double, 2>, 2>; // [i][j] = dH_i / dB_j

inline Tangent StrengthDerivative(const Material &material, const std::array<double, 2> &b, const Direction &easy, const State &state)
{
   Tangent result;
   for (std::size_t j = 0; j < 2; j++)
   {
      std::array<Dual, 2> seeded{Dual{b[0], j == 0 ? 1.0 : 0.0}, Dual{b[1], j == 1 ? 1.0 : 0.0}};
      const auto h = Strength(material, seeded, easy, state);
      for (std::size_t i = 0; i < 2; i++) { result[i][j] = h[i].gradient; }
   }
   return result;
}

// The same derivative worked out by hand, kept only to check the automatic one.
inline Tangent SteelDerivativeByHand(const Material &material, const std::array<double, 2> &b)
{
   return std::visit([&](const auto &law) -> Tangent
   {
      if constexpr (std::is_same_v<std::decay_t<decltype(law)>, Magnet>) { throw std::runtime_error("not a steel"); }
      else
      {
         const double size = std::hypot(b[0], b[1]);
         const double across = law.Strength(size) / size, along = law.Slope(size);
         Tangent result;
         for (std::size_t i = 0; i < 2; i++)
         {
            for (std::size_t j = 0; j < 2; j++)
            {
               result[i][j] = (i == j ? across : 0.0) + (along - across) * b[i] * b[j] / (size * size);
            }
         }
         return result;
      }
   }, material);
}
} // namespace materials
