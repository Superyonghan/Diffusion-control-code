/**
 * Hack et al., Phys. Rev. Fluids 6, 104002 (2021), Fig. 12:
 * axisymmetric coalescence of two equal, initially stationary miscible
 * droplets with different surface tensions.
 *
 * Representative Fig. 12 case (all values are fixed here; no CLI input):
 *   R1 = R2 = R = 35 um, We = 0
 *   rho1 = rho2 = 1000 kg/m3, mu1 = mu2 = 1 mPa s
 *   D = 1e-9 m2/s
 *   sigma1 = 20 mN/m, sigma2 = 100 mN/m
 *   gamma_tilde = (sigma2 - sigma1)/sigma1 = 4
 *
 * The code uses R, rho1 and sigma1 as the length, density and surface-
 * tension scales.  Thus tau1 = sqrt(rho1 R^3/sigma1), velocity is R/tau1,
 * the low-sigma droplet radius is one, and Oh1 = mu1/sqrt(rho1*sigma1*R).
 * Droplet 1 (low sigma, comp=1) is on x<0 and droplet 2 (high sigma,
 * comp=0) is on x>0.
 *
 * Hack/Koldeweij engulfing-front scaling in the present variables:
 *   Delta_sigma = sigma2 - sigma1 = sigma1*(sigma_r - 1)
 *   L* = L/[mu1^2/(rho1 Delta_sigma)]
 *      = L_nd*(sigma_r - 1)/Oh^2
 *   t* = t/[mu1^3/(rho1 Delta_sigma^2)]
 *      = t_nd*(sigma_r - 1)^2/Oh^3
 *
 * The front location follows Hack et al., Phys. Rev. Fluids 6, 104002
 * (2021), Eq. (8): theta is measured on the INITIAL high-surface-tension
 * drop and L = R2*theta_front.  Because this VOF calculation starts with a
 * finite numerical bridge, theta=0 is placed at the initial bridge edge;
 * this removes the artificial O(neck0) length offset.  The strict continuum
 * condition sigma < sigma2 is regularised by a small, explicit relative
 * surface-tension-deficit threshold.  Only the connected coated interval
 * starting at the bridge is accepted, so round-off traces far from the front
 * cannot be mistaken for spreading.
 *
 * This L is the engulfing-front length used in Hack et al. Fig. 12.  It is
 * not the geometrical L1 and L2 asymmetry measure used in their Fig. 4.
 * Both published reference prefactors are logged: Hack et al. Fig. 12 uses
 * L* = 1.1*t*^(3/4), whereas Koldeweij et al. report 0.6*t*^(3/4).
 *
 * Basilisk axisymmetric convention:
 *   x is the axial coordinate z, y is the radial coordinate r.
 */

#include "axi.h"
#include "navier-stokes/centered.h"
#include "two-phase-clsvof.h"
#include "integral.h"
#include "diffusion.h"
#include "output.h"

#define F_ERR 1e-12

scalar comp[];             // 1 in low-sigma droplet 1, 0 in high-sigma droplet 2
scalar sigmaf[];           // variable surface tension field for integral.h

// Dimensional parameters used by Hack et al. for the simplified model.
static const double R_PHYS = 35.e-6;
static const double RHO_PHYS = 1000.;
static const double MU_PHYS = 1.e-3;
static const double DIFFUSIVITY_PHYS = 1.e-9;
static const double SIGMA1_PHYS = 20.e-3;
static const double SIGMA2_PHYS = 100.e-3;

double Oh;
double Dr = 1.;             // R2/R1; equal droplets in Hack et al.
double rho_ratio = 1.0e-3;  // passive numerical gas/rho1
double mu_ratio = 1.8e-2;   // air/mu1; Hack neglects gas at We=0
double rho21 = 1.;          // rho2/rho1
double mu21 = 1.;           // mu2/mu1
double sigma_r = 5.;        // sigma2/sigma1; gamma_tilde=sigma_r-1=4
double Sc;
double kstar = 1.;
double tc_ms;
double tau2_over_tau1;
double TEND = 2.2;          // time normalized with tau1
double DTMAX = 1.0e-3;
double neck0 = 0.05;        // numerical bridge radius/R (not a physical gap)
double SNAPSHOT_DT = 0.025;
double SPREADING_LOG_TSTAR_MIN = 1.0e2;
double SPREADING_LOG_TSTAR_FACTOR = 1.1220184543019633; // 0.05 decade
double FRONT_SIGMA_REL_TOL = 1.0e-3; // (sigma2 - sigma)/(sigma2 - sigma1)

int MINLEVEL = 5;
int MAXLEVEL_LIQUID = 9;
int MAXLEVEL_ADAPT = 12;
int MAXLEVEL_INTERFACE = 12;
int INITLEVEL_INTERFACE = 12;
int OUTPUT_PPM = 1;

static double xs, xl, rs, rl;
static const char * image_dir = "images";
static const char * output_dir = "output";

u.n[left]   = neumann(0.);
u.t[left]   = neumann(0.);
p[left]     = dirichlet(0.);
pf[left]    = dirichlet(0.);

u.n[right]  = neumann(0.);
u.t[right]  = neumann(0.);
p[right]    = dirichlet(0.);
pf[right]   = dirichlet(0.);

u.n[top]    = neumann(0.);
u.t[top]    = neumann(0.);
p[top]      = dirichlet(0.);
pf[top]     = dirichlet(0.);

// y = 0 is the symmetry axis.
u.n[bottom] = dirichlet(0.);
u.t[bottom] = neumann(0.);

static void set_drop_centres (void)
{
  // Hack et al. use the common initial radius R as length scale.
  rs = 1.;
  rl = Dr;

  if (neck0 <= 0. || neck0 >= min(rs, rl)) {
    fprintf (stderr,
             "Error: neck0=%g is invalid. It must satisfy 0 < neck0 < %g\n",
             neck0, min(rs, rl));
    exit (1);
  }

  // Prescribe a finite numerical bridge: both surfaces cross x=0 at
  // y=neck0. Hack et al. connect/remesh the interfaces once their separation
  // is below 0.01R; the exact ALE bridge geometry is not published, so neck0
  // is explicit and its angular offset is removed from the L diagnostic.
  xs = -sqrt(sq(rs) - sq(neck0));
  xl =  sqrt(sq(rl) - sq(neck0));
}

static double phis (double xp, double yp)
{
  return sq(rs) - sq(xp - xs) - sq(yp);
}

static double phil (double xp, double yp)
{
  return sq(rl) - sq(xp - xl) - sq(yp);
}

static double drop_distance (double xp, double yp)
{
  double ds = sqrt(sq(xp - xs) + sq(yp)) - rs;
  double dl = sqrt(sq(xp - xl) + sq(yp)) - rl;
  return - min(ds, dl);
}

static double composition_value (double ff, double cc)
{
  return ff > F_ERR ? clamp(cc/ff, 0., 1.) : 0.;
}

static double liquid_density (double C)
{
  return C + (1. - C)*rho21;
}

static double liquid_viscosity (double C)
{
  return Oh*(C + (1. - C)*mu21);
}

static double liquid_sigma (double C)
{
  // comp=1 is droplet 1 with sigma1=1; comp=0 is droplet 2 with
  // sigma2/sigma1=sigma_r. Hack Fig. 12 uses this linear sigma(C) model.
  C = clamp(C, 0., 1.);
  return C + (1. - C)*sigma_r;
}

static double extended_composition (Point point)
{
  double ff = clamp(f[], 0., 1.);
  if (ff > F_ERR)
    return composition_value (ff, comp[]);

  double csum = 0., wsum = 0.;
  foreach_neighbor(1) {
    double fn = clamp(f[], 0., 1.);
    if (fn > F_ERR) {
      csum += fn*composition_value (fn, comp[]);
      wsum += fn;
    }
  }

  return wsum > 0. ? clamp(csum/wsum, 0., 1.) : 0.;
}

static void update_sigmaf (void)
{
  foreach()
    sigmaf[] = liquid_sigma (extended_composition (point));
  boundary ({sigmaf});
}

static bool near_initial_contact (double xp, double yp, double width)
{
  return fabs(xp) < width && yp < width;
}

static bool near_drop_interfaces (double xp, double yp, double width)
{
  double ds = fabs(sqrt(sq(xp - xs) + sq(yp)) - rs);
  double dl = fabs(sqrt(sq(xp - xl) + sq(yp)) - rl);
  return ds < width || dl < width;
}

static double neck_radius_x0 (void)
{
  double dy = L0/(1 << (MAXLEVEL_INTERFACE + 2));
  double ymax = min(1.20*max(rs, rl), L0 - 2.*dy);
  double yprev = 0.;
  double gprev = interpolate (f, 0., yprev) - 0.5;

  for (double yy = dy; yy <= ymax; yy += dy) {
    double gcur = interpolate (f, 0., yy) - 0.5;
    if (gprev*gcur <= 0.) {
      double yl = yprev, yr = yy;
      double gl = gprev;
      for (int k = 0; k < 30; k++) {
        double ym = 0.5*(yl + yr);
        double gm = interpolate (f, 0., ym) - 0.5;
        if (gl*gm <= 0.)
          yr = ym;
        else {
          yl = ym;
          gl = gm;
        }
      }
      return 0.5*(yl + yr);
    }
    yprev = yy;
    gprev = gcur;
  }

  return 0.;
}

#define N_FRONT_THRESHOLDS 4

typedef struct {
  double theta_front[N_FRONT_THRESHOLDS];
  double Lfront[N_FRONT_THRESHOLDS];
  double Cmax;
  double theta_bridge;
} SpreadingFront;

/**
 * Intersect a ray from the initial centre of the high-surface-tension drop
 * with the current f=0.5 free surface and sample the normalized surface-
 * tension deficit
 *
 *       (sigma2 - sigma)/(sigma2 - sigma1) = C.
 *
 * Sampling a narrow inward layer is needed because the engulfing liquid can
 * be only a few cells thick.  The ray construction is the same angular
 * coordinate used by Hack et al.: it is tied to the initial drop, rather than
 * to the deformed interfacial arclength.
 */
static bool lower_surface_deficit_on_ray (double alpha, double * deficit)
{
  double ca = cos(alpha), sa = sin(alpha);
  double rlo = 0., rhi = 1.25*rl;
  double flo = interpolate (f, xl, 0.) - 0.5;
  double fhi = interpolate (f, xl + rhi*ca, rhi*sa) - 0.5;

  // Allow for moderate deformation of the high-surface-tension drop.  Rays
  // passing through the other drop close to the bridge deliberately fail;
  // the first valid exposed-surface ray is then used below.
  while (fhi > 0. && rhi < 1.75*rl) {
    rhi += 0.05*rl;
    fhi = interpolate (f, xl + rhi*ca, rhi*sa) - 0.5;
  }
  if (flo < 0. || fhi > 0.)
    return false;

  for (int k = 0; k < 35; k++) {
    double rm = 0.5*(rlo + rhi);
    double fm = interpolate (f, xl + rm*ca, rm*sa) - 0.5;
    if (fm > 0.)
      rlo = rm;
    else
      rhi = rm;
  }

  double rr = 0.5*(rlo + rhi);
  double ds_sample = 0.5*L0/(1 << MAXLEVEL_INTERFACE);
  double Csurface = 0.;
  for (int m = 0; m <= 8; m++) {
    double rin = max(rr - m*ds_sample, 0.);
    double xi = xl + rin*ca;
    double yi = rin*sa;
    double ff = interpolate (f, xi, yi);
    if (ff != nodata && ff > 1e-4) {
      double cc = interpolate (comp, xi, yi);
      if (cc != nodata) {
        double C = clamp(cc/ff, 0., 1.);
        if (C > Csurface)
          Csurface = C;
      }
    }
  }

  *deficit = Csurface;
  return true;
}

static SpreadingFront spreading_front_hack (void)
{
  // For a tangent pair theta=0 at the contact point.  A finite VOF bridge
  // hides theta_bridge of the original spherical surface, so subtract it.
  double theta_bridge = asin(clamp(neck0/rl, 0., 1.));
  double theta_available = pi - theta_bridge;
  const int ntheta = 1440;
  const int gap_tolerance = 4;
  double thresholds[N_FRONT_THRESHOLDS] = {
    1.e-4, FRONT_SIGMA_REL_TOL, 1.e-2, 0.5
  };
  bool found[N_FRONT_THRESHOLDS] = {false, false, false, false};
  bool finished[N_FRONT_THRESHOLDS] = {false, false, false, false};
  int below[N_FRONT_THRESHOLDS] = {0, 0, 0, 0};
  double last_theta[N_FRONT_THRESHOLDS] = {0., 0., 0., 0.};
  double Cmax = 0.;

  // A few near-bridge samples may be invalid because their rays pass through
  // the initial overlap.  Permit the connected coating to start only inside
  // this small angular window; isolated tracer elsewhere is rejected.
  double start_window = max(0.08, 12.*theta_available/ntheta);

  for (int j = 0; j <= ntheta; j++) {
    double theta = theta_available*(double) j/ntheta;
    double alpha = pi - (theta_bridge + theta);
    double Csurface = 0.;
    bool valid = lower_surface_deficit_on_ray (alpha, &Csurface);
    if (valid && Csurface > Cmax)
      Cmax = Csurface;

    for (int q = 0; q < N_FRONT_THRESHOLDS; q++) {
      if (finished[q])
        continue;

      bool coated = valid && Csurface >= thresholds[q];
      if (!found[q]) {
        if (coated && theta <= start_window) {
          found[q] = true;
          last_theta[q] = theta;
        }
        else if (theta > start_window)
          finished[q] = true;
      }
      else if (coated) {
        last_theta[q] = theta;
        below[q] = 0;
      }
      else if (++below[q] >= gap_tolerance)
        finished[q] = true;
    }
  }

  SpreadingFront front;
  front.Cmax = Cmax;
  front.theta_bridge = theta_bridge;
  for (int q = 0; q < N_FRONT_THRESHOLDS; q++) {
    front.theta_front[q] = found[q] ? last_theta[q] : 0.;
    front.Lfront[q] = rl*front.theta_front[q];
  }
  return front;
}

static double spreading_Lhat (double Lnd)
{
  return Lnd*(sigma_r - 1.)/sq(Oh);
}

static double spreading_that (double tnd)
{
  return tnd*sq(sigma_r - 1.)/cube(Oh);
}

static void set_dimensionless_parameters (void)
{
  double tau1 = sqrt(RHO_PHYS*cube(R_PHYS)/SIGMA1_PHYS);
  double tau2 = sqrt(RHO_PHYS*cube(R_PHYS)/SIGMA2_PHYS);
  Oh = MU_PHYS/sqrt(RHO_PHYS*SIGMA1_PHYS*R_PHYS);
  Sc = MU_PHYS/(RHO_PHYS*DIFFUSIVITY_PHYS);
  tc_ms = 1.e3*tau1;
  tau2_over_tau1 = tau2/tau1;
  sigma_r = SIGMA2_PHYS/SIGMA1_PHYS;
}

int main (void)
{
  set_dimensionless_parameters();

  size (6.0);
  origin (-3.0, 0.0);
  init_grid (1 << MINLEVEL);

  rho1 = 1.0;
  rho2 = rho_ratio;
  mu1 = Oh;
  mu2 = mu_ratio*Oh;
  d.sigmaf = sigmaf;
  f.tracers = {comp};

  CFL = 0.25;
  DT = DTMAX;

  set_drop_centres();
  if (pid() == 0) {
    if (OUTPUT_PPM)
      system ("mkdir -p images output logs");
    else
      system ("mkdir -p output logs");
  }
  run();
}

event init (t = 0)
{
  if (!restore (file = "output/restart")) {
    // Pre-refine the analytic geometry before fraction().
    // The drop centres prescribe a finite initial bridge radius neck0.
    refine ((phis (x, y) > -sq(0.20) || phil (x, y) > -sq(0.20)) &&
            level < MAXLEVEL_LIQUID);
    refine (near_drop_interfaces (x, y, 0.04) &&
            level < INITLEVEL_INTERFACE);
    refine (near_initial_contact (x, y, 0.12) &&
            level < MAXLEVEL_INTERFACE);

    scalar fs[], fl[];
    fraction (fs, phis (x, y));
    fraction (fl, phil (x, y));

    foreach() {
      d[] = drop_distance (x, y);
      f[] = clamp(fs[] + fl[], 0., 1.);
      // Droplet 1 (x<0) has low sigma and comp=1; droplet 2 (x>0) has
      // high sigma and comp=0. Split the finite numerical bridge at x=0.
      comp[] = f[]*(x < 0. ? 1. : 0.);
      foreach_dimension()
        u.x[] = 0.;
    }
    boundary ({d, f, comp, u});
    update_sigmaf();
  }
  else
    update_sigmaf();
}

event logfile (i = 0)
{
  if (pid() == 0)
    fprintf (stderr,
             "# Hack2021 Fig12 We=0 gamma_tilde=%g R_um=%g "
             "rho=%g mu_mPa_s=%g D_m2_s=%g sigma1_mN_m=%g sigma2_mN_m=%g "
             "Oh1=%g Oh2=%g Sc=%g Dstar=%g rho_g/rho1=%g mu_g/mu1=%g "
             "L_scale_nd=Oh^2/(sigma_r-1)=%g "
             "t_scale_nd=Oh^3/(sigma_r-1)^2=%g "
             "front_sigma_rel_tol=%g theta_bridge=%g "
             "tau1_us=%g tau2_us=%g levels=(%d,%d,%d,%d,%d) neck_target_R=%g "
             "rs=%g rl=%g xs=%g xl=%g center_distance=%g "
             "tangent_distance=%g gap=%g\n",
             sigma_r - 1., 1.e6*R_PHYS, RHO_PHYS, 1.e3*MU_PHYS,
             DIFFUSIVITY_PHYS, 1.e3*SIGMA1_PHYS, 1.e3*SIGMA2_PHYS,
             Oh, Oh/sqrt(sigma_r), Sc, Oh/Sc, rho_ratio, mu_ratio,
             sq(Oh)/(sigma_r - 1.),
             cube(Oh)/sq(sigma_r - 1.),
             FRONT_SIGMA_REL_TOL, asin(clamp(neck0/rl, 0., 1.)),
             1.e3*tc_ms, 1.e3*tc_ms*tau2_over_tau1,
             MINLEVEL, MAXLEVEL_LIQUID,
             INITLEVEL_INTERFACE, MAXLEVEL_ADAPT, MAXLEVEL_INTERFACE,
             neck0, rs, rl, xs, xl, xl - xs, rs + rl,
             (xl - xs) - (rs + rl));
}

event tracer_diffusion (i++)
{
  scalar C[], theta[];
  face vector Dmix[];
  foreach() {
    double ff = clamp(f[], 0., 1.);
    C[] = composition_value (ff, comp[]);
    theta[] = max(ff, F_ERR);
  }
  boundary ({C, theta});

  foreach_face() {
    double fl = clamp(f[], 0., 1.);
    double fr = clamp(f[-1], 0., 1.);
    double Dl = fl*kstar*Oh/Sc;
    double Dright = fr*kstar*Oh/Sc;
    Dmix.x[] = fm.x[]*(Dl > 0. && Dright > 0. ?
                       2.*Dl*Dright/(Dl + Dright) : 0.);
  }
  boundary ((scalar *){Dmix});

  diffusion (C, dt, Dmix, theta = theta);

  foreach() {
    double ff = clamp(f[], 0., 1.);
    comp[] = ff*clamp(C[], 0., 1.);
  }
  boundary ({comp});
  update_sigmaf();
}

event properties (i++)
{
  face vector alphav = alpha;
  face vector muv = mu;

  foreach_face() {
    double ff = clamp(0.5*(f[] + f[-1]), 0., 1.);
    double fl = clamp(f[], 0., 1.);
    double fr = clamp(f[-1], 0., 1.);
    double wt = fl + fr;
    double C = wt > 1e-12 ?
      (fl*composition_value (fl, comp[]) +
       fr*composition_value (fr, comp[-1]))/wt : 0.;
    double rhof = ff*liquid_density(C) + (1. - ff)*rho_ratio;
    double muf = ff*liquid_viscosity(C) + (1. - ff)*mu_ratio*Oh;
    alphav.x[] = fm.x[]/rhof;
    muv.x[] = fm.x[]*muf;
  }

  foreach() {
    double ff = clamp(f[], 0., 1.);
    double C = composition_value (ff, comp[]);
    rho[] = cm[]*(ff*liquid_density(C) + (1. - ff)*rho_ratio);
  }
  boundary ({rho});
  update_sigmaf();
}

static void diagnostics (FILE * fp)
{
  double vliq = 0., small_mass = 0., mix_num = 0., mix_den = 0.;
  double ek = 0., c_inf = cube(rs)/(cube(rs) + cube(rl));

  foreach (reduction(+:vliq) reduction(+:small_mass)
           reduction(+:mix_num) reduction(+:mix_den) reduction(+:ek)) {
    double ff = clamp(f[], 0., 1.);
    double dvf = dv()*ff;
    double c = composition_value (ff, comp[]);
    double c0 = c > 0.5 ? 1. : 0.;

    vliq += dvf;
    small_mass += dv()*clamp(comp[], 0., 1.);
    mix_num += dvf*fabs(c - c_inf);
    mix_den += dvf*fabs(c0 - c_inf);
    ek += 0.5*(ff*liquid_density(c) + (1. - ff)*rho_ratio)*
      (sq(u.x[]) + sq(u.y[]))*dv();
  }

  double M = mix_den > 0. ? 1. - mix_num/mix_den : 0.;
  if (pid() == 0) {
    fprintf (fp, "%g %.12g %.12g %.12g %.12g %.12g\n",
             t, M, vliq, small_mass, ek, dt);
    fflush (fp);
  }
}

event mixing_index (t += 0.01; t <= TEND)
{
  static FILE * fp = NULL;
  if (pid() == 0 && !fp) {
    fp = fopen ("logs/mixing.dat", "w");
    fprintf (fp, "# t M liquid_volume small_drop_tracer kinetic_energy dt\n");
  }
  diagnostics (fp);
}

event adapt (i++)
{
  int maxlev = t < 0.1 ? MAXLEVEL_INTERFACE : MAXLEVEL_ADAPT;

  adapt_wavelet ({f, comp, u},
                 (double[]){1e-3, 1e-3, 2e-3, 2e-3},
                 maxlev, MINLEVEL);

  refine (near_initial_contact (x, y, 0.12) && t < 0.1 &&
          level < MAXLEVEL_INTERFACE);

  foreach() {
    double ff = clamp(f[], 0., 1.);
    comp[] = ff > 1e-14 ? clamp(comp[], 0., ff) : 0.;
  }
  boundary ({comp});
  update_sigmaf();
}

event progress (t += 0.1; t <= TEND)
{
  static FILE * fp = NULL;
  if (pid() == 0 && !fp) {
    fp = fopen ("logs/progress.log", "w");
    fprintf (fp, "# step t_over_tau1 t_over_tau2 t_us dt_nd ncells "
             "center_distance tangent_distance gap\n");
  }
  double t_us = 1000.*t*tc_ms;
  double ncells = 0.;
  foreach (reduction(+:ncells))
    ncells += 1.;
  if (pid() == 0) {
    fprintf (fp, "%d %.12g %.12g %.6f %.12g %.0f %.12g %.12g %.12g\n",
             i, t, t/tau2_over_tau1, t_us, dt, ncells, xl - xs, rs + rl,
             (xl - xs) - (rs + rl));
    fflush (fp);
    fprintf (stderr,
             "progress: step=%d t/tau1=%.6g t/tau2=%.6g t=%.3f us "
             "dt=%.3g cells=%.0f "
             "d=%.6g target=%.6g gap=%.3g\n",
             i, t, t/tau2_over_tau1, t_us, dt, ncells, xl - xs, rs + rl,
             (xl - xs) - (rs + rl));
  }
}

event neck_radius_log (t += 0.0025; t <= TEND)
{
  static FILE * fp = NULL;
  if (pid() == 0 && !fp) {
    fp = fopen ("logs/neck_radius.dat", "w");
    fprintf (fp, "# t_over_tau1 t_over_tau2 t_us "
             "r_neck_over_R d_neck_over_R r_neck_over_Rave\n");
  }

  double rneck = neck_radius_x0();
  double rave = 0.5*(rs + rl);
  if (pid() == 0) {
    fprintf (fp, "%.12g %.12g %.6f %.12g %.12g %.12g\n",
             t, t/tau2_over_tau1, 1000.*t*tc_ms,
             rneck, 2.*rneck, rneck/rave);
    fflush (fp);
  }
}

event spreading_length_log (i++)
{
  static FILE * fp = NULL;
  static double next_that = 0.;
  if (pid() == 0 && !fp) {
    fp = fopen ("logs/spreading_length.dat", "w");
    fprintf (fp,
             "# t_over_tau1 L_over_R t_hat L_hat "
             "Oh sigma_r Dr L_scale_nd t_scale_nd "
             "theta_front_rad theta_bridge_rad front_sigma_rel_tol "
             "L_Cgt1em4 L_primary L_Cgt1em2 L_Cgt0p5 "
             "Lhat_Cgt1em4 Lhat_primary Lhat_Cgt1em2 Lhat_Cgt0p5 "
             "Lhat_Hack_1p1t3over4 Lhat_over_Hack "
             "Lhat_Koldeweij_0p6t3over4 Lhat_over_Koldeweij "
             "Cmax_lower_surface\n");
    fprintf (fp,
             "# Hack2021 Eq8/Koldeweij definition: theta is measured on the "
             "initial high-sigma drop from the initial bridge edge; "
             "L_nd=R2*theta_front. L_nd uses front_sigma_rel_tol.\n");
    fprintf (fp,
             "# The continuum front is sigma<sigma2. Here "
             "(sigma2-sigma)/(sigma2-sigma1)=C is thresholded and only the "
             "connected coated interval from the bridge is retained.\n");
  }

  if (next_that <= 0.)
    next_that = SPREADING_LOG_TSTAR_MIN;

  double that_now = spreading_that(t);
  if (t <= TEND && that_now + 1e-9 >= next_that) {
    SpreadingFront front = spreading_front_hack();
    // Threshold order in spreading_front_hack(): 1e-4, primary, 1e-2, 0.5.
    double Lnd = front.Lfront[1];
    double Lhat_hack = 1.1*pow(that_now, 0.75);
    double Lhat_koldeweij = 0.6*pow(that_now, 0.75);
    double Lhat = spreading_Lhat(Lnd);
    double hack_ratio = Lhat_hack > 0. ? Lhat/Lhat_hack : 0.;
    double koldeweij_ratio = Lhat_koldeweij > 0. ?
      Lhat/Lhat_koldeweij : 0.;
    if (pid() == 0) {
      fprintf (fp,
               "%.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g "
               "%.12g %.12g %.12g "
               "%.12g %.12g %.12g %.12g "
               "%.12g %.12g %.12g %.12g "
               "%.12g %.12g %.12g %.12g %.12g\n",
               t, Lnd, that_now, Lhat,
               Oh, sigma_r, Dr, sq(Oh)/(sigma_r - 1.),
               cube(Oh)/sq(sigma_r - 1.),
               front.theta_front[1], front.theta_bridge,
               FRONT_SIGMA_REL_TOL,
               front.Lfront[0], front.Lfront[1],
               front.Lfront[2], front.Lfront[3],
               spreading_Lhat(front.Lfront[0]),
               spreading_Lhat(front.Lfront[1]),
               spreading_Lhat(front.Lfront[2]),
               spreading_Lhat(front.Lfront[3]),
               Lhat_hack, hack_ratio,
               Lhat_koldeweij, koldeweij_ratio, front.Cmax);
      fflush (fp);
    }

    do {
      next_that *= SPREADING_LOG_TSTAR_FACTOR;
    } while (next_that <= that_now + 1e-9);
  }
}

static void glyph5x7 (char ch, unsigned char rows[7])
{
  static const unsigned char digits[10][7] = {
    {14,17,19,21,25,17,14},
    { 4,12, 4, 4, 4, 4,14},
    {14,17, 1, 2, 4, 8,31},
    {30, 1, 1,14, 1, 1,30},
    { 2, 6,10,18,31, 2, 2},
    {31,16,16,30, 1, 1,30},
    {14,16,16,30,17,17,14},
    {31, 1, 2, 4, 8, 8, 8},
    {14,17,17,14,17,17,14},
    {14,17,17,15, 1, 1,14}
  };
  static const unsigned char m[7] = {17,27,21,21,17,17,17};
  static const unsigned char s[7] = {15,16,16,14, 1, 1,30};
  static const unsigned char space[7] = {0,0,0,0,0,0,0};

  const unsigned char *src = space;
  if (ch >= '0' && ch <= '9')
    src = digits[ch - '0'];
  else if (ch == 'm')
    src = m;
  else if (ch == 's')
    src = s;
  else if (ch == 'u') {
    static const unsigned char u[7] = {0,0,17,17,17,19,13};
    src = u;
  }

  for (int i = 0; i < 7; i++)
    rows[i] = src[i];
}

static int read_token (FILE * fp, char * token, int len)
{
  int c;
  do {
    c = fgetc (fp);
    if (c == '#')
      while (c != '\n' && c != EOF)
        c = fgetc (fp);
  } while (c != EOF &&
           (c == ' ' || c == '\n' || c == '\r' || c == '\t'));

  int n = 0;
  while (c != EOF &&
         !(c == ' ' || c == '\n' || c == '\r' || c == '\t') &&
         n < len - 1) {
    token[n++] = c;
    c = fgetc (fp);
  }
  token[n] = '\0';
  return n;
}

static int string_length (const char * s)
{
  int n = 0;
  while (s[n])
    n++;
  return n;
}

static bool is_p6_token (const char * s)
{
  return s[0] == 'P' && s[1] == '6' && s[2] == '\0';
}

static void draw_label (unsigned char * img, int w, int h,
                        const char * label)
{
  int scale = max(2, w/300);
  int charw = 6*scale;
  int textw = string_length(label)*charw - scale;
  int x0 = max(0, (w - textw)/2);
  int y0 = max(0, (44*scale/3 - 7*scale)/2);

  for (int j = 0; j < min(h, 44*scale/3); j++)
    for (int i = 0; i < w; i++) {
      unsigned char *p = img + 3*(j*w + i);
      p[0] = p[1] = p[2] = 255;
    }

  for (int c = 0; label[c]; c++) {
    unsigned char rows[7];
    glyph5x7 (label[c], rows);
    for (int gy = 0; gy < 7; gy++)
      for (int gx = 0; gx < 5; gx++)
        if (rows[gy] & (1 << (4 - gx)))
          for (int sy = 0; sy < scale; sy++)
            for (int sx = 0; sx < scale; sx++) {
              int x = x0 + c*charw + gx*scale + sx;
              int y = y0 + gy*scale + sy;
              if (x >= 0 && x < w && y >= 0 && y < h) {
                unsigned char *p = img + 3*(y*w + x);
                p[0] = p[1] = p[2] = 0;
              }
            }
  }
}

static void annotate_ppm (const char * raw, const char * name,
                          const char * label)
{
  FILE * in = fopen (raw, "rb");
  if (!in) {
    perror (raw);
    return;
  }

  char token[64];
  read_token (in, token, sizeof(token));
  if (!is_p6_token(token)) {
    fclose (in);
    rename (raw, name);
    return;
  }
  read_token (in, token, sizeof(token));
  int w = atoi(token);
  read_token (in, token, sizeof(token));
  int h = atoi(token);
  read_token (in, token, sizeof(token));
  int maxval = atoi(token);
  if (w <= 0 || h <= 0 || maxval != 255) {
    fclose (in);
    rename (raw, name);
    return;
  }

  int header = max(22, 44*w/1024);
  unsigned char * img = malloc ((size_t) 3*w*(h + header));
  if (!img) {
    fclose (in);
    rename (raw, name);
    return;
  }

  for (int j = 0; j < header; j++)
    for (int i = 0; i < w; i++) {
      unsigned char *p = img + 3*(j*w + i);
      p[0] = p[1] = p[2] = 255;
    }

  size_t n = fread (img + 3*w*header, 3, (size_t) w*h, in);
  fclose (in);
  if (n != (size_t) w*h) {
    free (img);
    rename (raw, name);
    return;
  }

  draw_label (img, w, h + header, label);

  FILE * out = fopen (name, "wb");
  if (!out) {
    perror (name);
    free (img);
    rename (raw, name);
    return;
  }
  fprintf (out, "P6\n%d %d\n255\n", w, h + header);
  fwrite (img, 3, (size_t) w*(h + header), out);
  fclose (out);
  free (img);
  remove (raw);
}

static void write_snapshot (double tau)
{
  // tau=t/tau1, with tau1=sqrt(rho1 R^3/sigma1).
  // Store tau*1000 in filenames so sub-unit snapshots do not overwrite.
  int tau_id = (int) round(1000.*tau);
  char name[80];

  if (OUTPUT_PPM) {
    scalar concentration[];
    foreach() {
      double ff = clamp(f[], 0., 1.);
      double c = 0.;
      if (ff > 1e-12)
        c = composition_value (ff, comp[]);
      concentration[] = c;
    }
    boundary ({concentration});

    char raw[80], label[80];
    sprintf (name, "%s/hack12-tau1-%04d.ppm", image_dir, tau_id);
    sprintf (raw, "%s/raw-hack12-tau1-%04d.ppm", image_dir, tau_id);
    sprintf (label, "%.3f", tau);

    FILE * fp = NULL;
    if (pid() == 0 && !(fp = fopen (raw, "wb"))) {
      perror (raw);
      exit (1);
    }

    double xmin = xs - rs - 0.20;
    double xmax = xl + rl + 0.20;
    // This is only the camera window; the computational domain remains L0.
    // The extra height keeps late-time capillary deformation in frame.
    double ymax = 1.75*max(rs, rl);
    output_ppm (concentration, fp = fp, n = 1024, min = -1e-6, max = 1. + 1e-6,
                linear = false, map = cool_warm,
                box = {{xmin, 0.}, {xmax, ymax}});
    if (pid() == 0) {
      fclose (fp);
      annotate_ppm (raw, name, label);
    }
  }

  sprintf (name, "%s/dump-hack12-tau1-%04d", output_dir, tau_id);
  dump (file = name);

  sprintf (name, "%s/fields-hack12-tau1-%04d.gfs", output_dir, tau_id);
  output_gfs (file = name);
}

event snapshot_initial (t = 0)
{
  write_snapshot (0.);
}

event snapshot_outputs (i++)
{
  static int next = 1;

  while (next*SNAPSHOT_DT <= TEND &&
         t + 0.5*dt >= next*SNAPSHOT_DT) {
    write_snapshot (next*SNAPSHOT_DT);
    next++;
  }
}

event end (t = TEND)
{
  dump (file = "output/restart");
}
