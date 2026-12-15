#pragma once

#include <Closures.h>
#include <RHS.h>
#include <ibm_solver.h>
#include <ibm_walltypes.h>

namespace PROB {
using namespace amrex;
using Gas = calorifically_perfect_gas_t<indicies_t>;

constexpr Real R = 0.05, Ub = 35, T0 = 300, rho0 = 1;
constexpr Real Re = 5300, Retau = 180.3;
constexpr Real nu = 2*R*Ub/Re, utau = Retau*nu/R;
constexpr Real pi = 3.14159265358979323846;
struct ProbParm {};

struct Transport {
  static constexpr Real viscosity = rho0*nu;
  static constexpr Real conductivity = viscosity*Gas::gamma*universal_constants::gas_constant/(Gas::mw*(Gas::gamma-1)*0.71);
  static constexpr int order = 4;
  static constexpr bool use_LES = false;
};
using ProbClosures = closures_dt<indicies_t, transport_const_t<Transport>, Gas>;

struct ibmparm_t {
  static constexpr int interp_order = 1, extrap_order = 1, ghost_layers = 2;
  static constexpr int interp_order_surf = 1, extrap_order_surf = 1;
  static constexpr Real alpha = 1.5, alpha_surf = 0.6, Twall = T0;
  static constexpr bool interior_is_solid = false;
};
using TypeWall = ibm_isothermal_noslip_wall_t<ibmparm_t, ProbClosures>;
using ProbIB = ibm_solver_t<TypeWall, ibmparm_t, ProbClosures>;

struct Skew {
  static constexpr int order = 4;
  static constexpr bool dissipation = false;
  static constexpr Real C2skew = 0.5, C4skew = 0.016;
};

struct Drive {
  void src(const Geometry& geom, const MFIter& mfi, const Array4<const Real>& q,
           const Array4<Real>& rhs, const ProbClosures*, Real, Real,
           const Array4<uint8_t>& /*geoMarkers*/) {
    if (!geom.isPeriodic(0)) return;
    // Fully developed pipe balance: -dp/dx = 2 tau_wall / R.
    ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      constexpr Real force = 2*rho0*utau*utau/R;
      rhs(i,j,k,ProbClosures::UMX) += force;
      rhs(i,j,k,ProbClosures::UET) += force*q(i,j,k,ProbClosures::QU);
    });
  }
};
#ifdef PIPE_WENO5
using Convection = weno_t<ReconScheme::WenoZ5, ProbClosures>;
#else
using Convection = skew_t<Skew, ProbClosures>;
#endif
using ProbRHS = rhs_dt<Convection, viscous_t<Transport,ProbClosures>, Drive>;

inline void inputs() {}

// Streamfunction modes in the transverse plane vanish at the pipe wall.
// Their axial phases are periodic in the box or convect past the inlet.
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void profile(Real y, Real z, Real phase, bool periodic, Real& u, Real& v, Real& w) {
  y /= R;
  z /= R;
  Real r = std::sqrt(y*y + z*z);
  Real h = amrex::max(Real(0), 1-r*r);
  Real a = std::sin(3*phase), b = std::cos(5*phase + 0.7);
  Real f = a*(y*y-z*z) + b*y;
  v = 0.1*Ub*h*(-4*z*f - 2*h*z*a);
  w = 0.1*Ub*h*(4*y*f - h*(2*y*a+b));
  // Area-normalized 1/7-power initial profile or nearly uniform inlet.
  Real mean = periodic ? (60.0/49)*std::pow(amrex::max(Real(0),1-r),1.0/7)
                       : (21.0/20)*(1-std::pow(amrex::min(r,Real(1)),40));
  u = Ub*(mean + 0.12*h*(y*std::cos(4*phase) + z*std::sin(7*phase)));
}

AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void prob_initdata(int i, int j, int k, const Array4<Real>& s,
                   const GeometryData& g, const ProbClosures& c, const ProbParm&) {
  const auto* dx = g.CellSize();
  const auto* lo = g.ProbLo();
  const Real x = (i+0.5)*dx[0];
  const bool periodic = g.isPeriodic(0);
  Real u,v,w;
  profile(lo[1]+(j+0.5)*dx[1], lo[2]+(k+0.5)*dx[2],
          2*pi*x/(periodic ? g.ProbHi()[0]-lo[0] : 4*R), periodic, u,v,w);
  s(i,j,k,c.URHO) = rho0;
  s(i,j,k,c.UMX) = rho0*u;
  s(i,j,k,c.UMY) = rho0*v;
  s(i,j,k,c.UMZ) = rho0*w;
  s(i,j,k,c.UET) = rho0*(c.cv*T0 + 0.5*(u*u+v*v+w*w));
}

AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void bcnormal(const Real* x, Real, const Real* s, const Real*, Real* out,
              int, int side, Real time, const GeometryData&, const ProbClosures& c,
              const ProbParm&) {
  // Subsonic inlet: extrapolate pressure. Outlet: impose ambient pressure
  // while extrapolating density and momentum.
  const Real rho = s[c.URHO];
  const Real kin = (s[c.UMX]*s[c.UMX]+s[c.UMY]*s[c.UMY]+s[c.UMZ]*s[c.UMZ])/(2*rho);
  if (side > 0) {
    Real u,v,w;
    profile(x[1],x[2],-2*pi*Ub*time/(4*R),false,u,v,w);
    const Real rin = (s[c.UET]-kin)/(c.cv*T0);
    out[c.URHO] = rin;
    out[c.UMX] = rin*u;
    out[c.UMY] = rin*v;
    out[c.UMZ] = rin*w;
    out[c.UET] = rin*(c.cv*T0 + 0.5*(u*u+v*v+w*w));
  } else {
    for (int n=0; n<c.NCONS; ++n) out[n] = s[n];
    out[c.UET] = rho0*c.cv*T0 + kin;
  }
}

AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void user_tagging(int,int,int,int,auto&,const auto&,const auto&,const auto&,const ProbParm&,int) {}
} // namespace PROB
