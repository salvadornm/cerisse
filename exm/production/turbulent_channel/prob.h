#ifndef CNS_PROB_H_
#define CNS_PROB_H_

#include <Closures.h>
#include <RHS.h>

namespace PROB {

using namespace amrex;
using Gas = calorifically_perfect_gas_t<indicies_t>;

constexpr Real half_height = 0.006845;
constexpr Real wall_temperature = 500.0;
constexpr Real gas_constant_mass = universal_constants::gas_constant / Gas::mw;
constexpr Real prandtl = 0.7;
constexpr Real re_tau_star = CHANNEL_SUBSONIC ? 180.0 : 190.71;
constexpr Real mach_tau_star = CHANNEL_SUBSONIC ? 0.01 : 0.0955;
constexpr Real pi = 3.14159265358979323846;

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real velocity_scale() {
  return mach_tau_star * std::sqrt(Gas::gamma * gas_constant_mass * wall_temperature);
}

struct ProbParm {};

struct ChannelTransport {
  AMREX_GPU_DEVICE AMREX_FORCE_INLINE Real visc(Real temperature) const {
    return velocity_scale() * half_height / re_tau_star *
           std::pow(temperature / wall_temperature, Real(0.7));
  }

  AMREX_GPU_DEVICE AMREX_FORCE_INLINE Real cond(Real temperature) const {
    constexpr Real cp = Gas::gamma * gas_constant_mass / (Gas::gamma - Real(1));
    return visc(temperature) * cp / prandtl;
  }
};

using ProbClosures = closures_dt<indicies_stat_t, Gas, ChannelTransport>;

struct ViscousParameters {
  static constexpr int order = 2;
};

struct KeepParameters {
  static constexpr int order = 6;
  static constexpr bool dissipation = false;
  static constexpr Real C2skew = 0;
  static constexpr Real C4skew = 0;
};

#if CHANNEL_SCHEME == 1
using Convection = weno_t<ReconScheme::WenoZ5, ProbClosures>;
#elif CHANNEL_SCHEME == 2
using Convection = weno_t<ReconScheme::Teno5, ProbClosures>;
#else
using Convection = keep_t<KeepParameters, ProbClosures>;
#endif

// Apply the impermeable wall's inviscid flux before adding wall shear and heat flux.
class ChannelConvection : public Convection {
  using Real = amrex::Real;

 public:
  void eflux(const Geometry& geom, const MFIter& mfi, const Array4<Real>& q,
             const std::array<FArrayBox*, AMREX_SPACEDIM>& flux,
             const Array4<Real>& state, const ProbClosures* cls) {
    Convection::eflux(geom, mfi, q, flux, state, cls);
    const auto faces = surroundingNodes(mfi.tilebox(), 1);
    const auto fy = flux[1]->array();
    const int lower = geom.Domain().smallEnd(1);
    const int upper = geom.Domain().bigEnd(1) + 1;
    ParallelFor(faces, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      if (j == lower || j == upper) {
        const int interior = j == lower ? j : j - 1;
        fy(i,j,k,ProbClosures::URHO) = 0;
        fy(i,j,k,ProbClosures::UMX) = 0;
        fy(i,j,k,ProbClosures::UMY) = q(i,interior,k,ProbClosures::QPRES);
        fy(i,j,k,ProbClosures::UMZ) = 0;
        fy(i,j,k,ProbClosures::UET) = 0;
      }
    });
  }
};

class ChannelDiffusion : public viscous_t<ViscousParameters, ProbClosures> {
 public:
  void dflux(const Geometry& geom, const MFIter& mfi, const Array4<Real>& q,
             const std::array<FArrayBox*, AMREX_SPACEDIM>& flux,
             const Array4<Real>&, const ProbClosures* cls) {
    const auto dx = geom.CellSizeArray();
    const auto dxinv = geom.InvCellSizeArray();
    const auto cells = grow(mfi.tilebox(), 1);
    FArrayBox coefficients(cells, ProbClosures::NCOEF, The_Async_Arena());
    const auto coeff = coefficients.array();
    const int lower = geom.Domain().smallEnd(1);
    const int upper = geom.Domain().bigEnd(1);
    const Real delta = std::cbrt(dx[0] * dx[1] * dx[2]);
    ParallelFor(cells, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      using C = ProbClosures;
      const Real t = q(i,j,k,C::QT);
      Real mu = cls->visc(t);
      Real conductivity = cls->cond(t);
      if (j < lower || j > upper) {
        // Reflect coefficients so their face average equals the wall value.
        const int interior = j < lower ? lower : upper;
        const Real ti = q(i,interior,k,C::QT);
        mu = 2 * cls->visc(wall_temperature) - cls->visc(ti);
        conductivity = 2 * cls->cond(wall_temperature) - cls->cond(ti);
        if constexpr (CHANNEL_WALE) {
          const Real mut = wale(i,interior,k,q,dxinv,delta);
          mu -= mut;
          conductivity -= cls->cp * mut;
        }
      } else if constexpr (CHANNEL_WALE) {
        const Real mut = wale(i,j,k,q,dxinv,delta);
        mu += mut;
        conductivity += cls->cp * mut;  // turbulent Prandtl number = 1
      }
      coeff(i,j,k,C::CMU) = mu;
      coeff(i,j,k,C::CLAM) = conductivity;
      coeff(i,j,k,C::CXI) = 0;
    });

    for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
      const auto faces = surroundingNodes(mfi.tilebox(), dir);
      const auto face_flux = flux[dir]->array();
      ParallelFor(faces, [=, *this] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
        cns_diff(i,j,k,dir,q,face_flux,coeff,dxinv,cls);
      });
    }
  }

 private:
  AMREX_GPU_DEVICE AMREX_FORCE_INLINE
  static Real wale(int i, int j, int k, const Array4<Real>& q,
                   const GpuArray<Real, 3>& dxinv, Real delta) {
    Real gradient[3][3]{};
    const IntVect cell(i,j,k);
    for (int a = 0; a < 3; ++a) {
      for (int b = 0; b < 3; ++b) {
        const auto offset = IntVect::TheDimensionVector(b);
        const int component = ProbClosures::QU + a;
        gradient[a][b] = (q(cell + offset, component) - q(cell - offset, component))
                         * dxinv[b] * Real(0.5);
      }
    }
    Real square[3][3]{};
    Real trace = 0;
    for (int a = 0; a < 3; ++a) {
      for (int b = 0; b < 3; ++b) {
        for (int c = 0; c < 3; ++c) {
          square[a][b] += gradient[a][c] * gradient[c][b];
        }
      }
      trace += square[a][a];
    }
    Real strain_norm = 0;
    Real deviator_norm = 0;
    for (int a = 0; a < 3; ++a) {
      for (int b = 0; b < 3; ++b) {
        const Real strain = Real(0.5) * (gradient[a][b] + gradient[b][a]);
        const Real deviator = Real(0.5) * (square[a][b] + square[b][a])
                             - Real(a == b) * trace / Real(3);
        strain_norm += strain * strain;
        deviator_norm += deviator * deviator;
      }
    }
    const Real denominator = std::pow(strain_norm, Real(2.5)) +
                             std::pow(deviator_norm, Real(1.25));
    const Real length = Real(0.325) * delta;
    return denominator > 0 ? q(i,j,k,ProbClosures::QRHO) * length * length *
                            std::pow(deviator_norm, Real(1.5)) / denominator : 0;
  }
};

class ChannelSource {
 public:
  void src(const Geometry&, const MFIter& mfi, const Array4<const Real>& q,
           const Array4<Real>& rhs, const ProbClosures*, Real, Real) {
    const Real scale = velocity_scale();
    const Real force = scale * scale / half_height;  // bulk density = 1 kg/m^3
    ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      rhs(i,j,k,ProbClosures::UMX) += force;
      rhs(i,j,k,ProbClosures::UET) += force * q(i,j,k,ProbClosures::QU);
    });
  }
};

using ProbRHS = rhs_dt<ChannelConvection, ChannelDiffusion, ChannelSource>;

inline void inputs() {}

AMREX_GPU_DEVICE AMREX_FORCE_INLINE void
prob_initdata(int i, int j, int k, const Array4<Real>& state,
              const GeometryData& geom, const ProbClosures& cls, const ProbParm&) {
  const auto* lo = geom.ProbLo();
  const auto* hi = geom.ProbHi();
  const auto* dx = geom.CellSize();
  const Real x_phase = 4 * pi * (i + Real(0.5)) * dx[0] / (hi[0] - lo[0]);
  const Real z_phase = 2 * pi * (k + Real(0.5)) * dx[2] / (hi[2] - lo[2]);
  const Real y = 2 * (j + Real(0.5)) * dx[1] / (hi[1] - lo[1]) - 1;
  const Real yp = (1 - std::abs(y)) * re_tau_star;
  const Real mean = yp < 10 ? yp : 2.5 * std::log(yp) + 5.5;
  const Real amp = Real(0.1) * (2.5 * std::log(re_tau_star) + 5.5);
  const Real scale = velocity_scale();
  const Real u = scale * (mean + amp * 2 * pi * std::cos(x_phase) *
                                  std::sin(pi*y) * std::sin(z_phase));
  const Real v = -scale * amp * std::sin(x_phase) * (1 + std::cos(pi*y)) *
                 std::sin(z_phase);
  const Real w = -scale * amp * (2*pi/3) * std::sin(x_phase) *
                 std::sin(pi*y) * std::cos(z_phase);

  state(i,j,k,cls.URHO) = 1;
  state(i,j,k,cls.UMX) = u;
  state(i,j,k,cls.UMY) = v;
  state(i,j,k,cls.UMZ) = w;
  state(i,j,k,cls.UET) = cls.cv * wall_temperature + Real(0.5) * (u*u + v*v + w*w);
}

AMREX_GPU_DEVICE AMREX_FORCE_INLINE void
bcnormal(const Real*, Real, const Real*, const Real* reflected, Real* ghost,
         int, int, Real, const GeometryData&, const ProbClosures& cls,
         const ProbParm&) {
  const Real rho = reflected[cls.URHO];
  const Real u = reflected[cls.UMX] / rho;
  const Real v = reflected[cls.UMY] / rho;
  const Real w = reflected[cls.UMZ] / rho;
  const Real kinetic = Real(0.5) * (u*u + v*v + w*w);
  const Real temperature = (reflected[cls.UET] / rho - kinetic) / cls.cv;
  const Real t_ghost = amrex::max(Real(0.1) * wall_temperature,
                                2 * wall_temperature - temperature);
  const Real rho_ghost = rho * temperature / t_ghost;  // even pressure
  ghost[cls.URHO] = rho_ghost;
  ghost[cls.UMX] = -rho_ghost * u;
  ghost[cls.UMY] = -rho_ghost * v;
  ghost[cls.UMZ] = -rho_ghost * w;
  ghost[cls.UET] = rho_ghost * (cls.cv * t_ghost + kinetic);
}

AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void user_tagging(int, int, int, int, auto&, const auto&, const auto&,
                  const ProbParm&, int) {}

}  // namespace PROB
#endif
