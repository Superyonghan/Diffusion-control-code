/**
 * Grid-convergence reproduction of Blanchette, PRL 105, 074501 (2010),
 * Fig. 2(b--d): coalescence of two equal, initially stationary drops with
 * solutal Marangoni stress.  This file selects one panel through FIG_CASE
 * and RSIGMA below.
 *
 * Reference:
 *   F. Blanchette, Phys. Rev. Lett. 105, 074501 (2010),
 *   https://doi.org/10.1103/PhysRevLett.105.074501
 *
 * Model scope: incompressible two-phase flow, conservative liquid scalar
 * advection/diffusion and solutal Marangoni stress only. The conservative
 * scalar q=f*C1 is used for transport and mixing diagnostics. A separate
 * liquid-side extension Csigma is used only to evaluate sigma(C1), avoiding
 * division by small VOF fractions in the Marangoni force. Csigma is extended
 * from robust liquid cells by solving n.grad(Csigma)=0 with a first-order
 * normal-upwind sweep. This does not average tangential neighbours and hence
 * removes the grid-dependent tangential filter used in the previous case.
 * No reaction,
 * energy equation, heat release or thermal Marangoni contribution is used.
 * The initial reagent transition is the exact one-dimensional diffusion
 * profile C1=0.5*[1+erf(x/C_WIDTH)] with a fixed physical C_WIDTH/R. This
 * removes the grid-scale Marangoni impulse of a discontinuous Heaviside IC.
 *
 * Nondimensionalisation (as in the paper):
 *   length  R
 *   time    sqrt(rho R^3/sigma_1)
 *   velocity sqrt(sigma_1/(rho R))
 *
 * Paper parameters reproduced here:
 *   Oh = mu/sqrt(rho sigma_1 R) = 0.02
 *   R_sigma = (sigma_1 - sigma_2)/sigma_1 = 0.04
 *   rho_outer = rho_drop = 1, mu_outer = mu_drop = Oh
 *   sigma(C1) = sigma_2 + (sigma_1 - sigma_2) C1
 *
 * The paper defines Sc=nu/kappa but does not report the value used for
 * Fig. 2.  SC is therefore an explicit grid-study parameter (default 100)
 * and must be held fixed when LEVEL is varied. Molecular diffusion is
 * confined to the drop liquid; the liquid/outer-fluid interface has zero
 * normal scalar flux.
 *
 * A fixed physical bridge radius BRIDGE/R=0.05 and concentration width
 * C_WIDTH/R=0.05 are the defaults for a clean grid study. C_WIDTH corresponds
 * to a pre-diffusion time C_WIDTH^2/(4*kappa). Hold both fixed when LEVEL is
 * varied.
 *
 * Reproducible output layout
 * --------------------------
 * Each (LEVEL, Sc, bridge) case is self-contained:
 *
 *   results_prl_<FIG_TAG>_minmod2_normalext_tight/
 *     L<LEVEL>_Sc<Sc>_Cw<C_WIDTH>_bridge<bridge>/
 *     output/   field snapshots, interface facets and final restart
 *     images/   still images, including the t=0 geometry check
 *     videos/   concentration/interface/adaptive-grid movie
 *     logs/     scalar-mixing and conservation histories
 *
 * This follows the organization of the companion drop.c cases while keeping
 * different grid levels isolated from one another.
 */

#include "axi.h"
#include "navier-stokes/centered.h"
#include "two-phase-clsvof.h"
#include "integral.h"
#include "diffusion.h"
#include "output.h"
#include "view.h"

#define F_EPS 1.e-12
#define F_DIAG 1.e-3
#define C_MIXED 0.5       // equal-volume drops: ideal homogeneous composition
#define CSIGMA_CORE_F 0.95 // only robust liquid cells seed Csigma
#define CSIGMA_BAND 3.5    // extension/refinement half-width in local cells
#define CSIGMA_PASSES 8    // normal sweeps spanning the integral.h band
#define NORMAL_EPS 1.e-12
#define FIG_CASE "2b"
#define FIG_TAG "fig2b"

/******************************************************************************
 * USER-EDITABLE CASE PARAMETERS
 *
 * Hold OH, RSIGMA, SC and BRIDGE fixed during a grid study; vary only LEVEL.
 * With L0=8R, R/Delta=2^LEVEL/8 (128, 256 and 512 for levels 10, 11 and 12).
 ******************************************************************************/

int LEVEL = 10;
int MINLEVEL = 5;
double OH = 0.02;
double RSIGMA = 0.04;
double SC = 100.;
double BRIDGE = 0.05;        // fixed initial bridge radius divided by R
double C_WIDTH = 0.05;       // fixed erf denominator divided by R
double TEND = 12.;
double OUTPUT_DT = 0.02;
double FIELD_DT = 1.;
double MOVIE_DT = 0.1;       // <= 0 disables video
double DOMAIN_SIZE = 8.;
double DTMAX = 5.e-3;

/* The interface and force-evaluation band are restored to LEVEL. In the bulk
   liquid, q=f*C1 and velocity errors control AMR; the whole liquid volume is
   not forced to LEVEL. Csigma is deliberately excluded from adapt_wavelet:
   it is a narrow-band auxiliary extension, not an independently transported
   physical field. */
double F_TOL = 5.e-5;
double C_TOL = 5.e-4;
double U_TOL = 1.e-3;
double DIFFUSION_TOL = 1.e-9;

/* -------------------------------------------------------------------- */

scalar comp[];          // conservative VOF tracer f*C1
scalar Csigma[];        // liquid-side C1 extension used only by sigma(C1)
scalar Cvis[];          // diagnostic/visualization concentration
scalar sigma_full[];    // complete sigma(C1), for output
scalar dsigmaf[];       // variable part R_sigma*Csigma, diagnostic only
scalar level_vis[];

double KAPPA;
double SIGMA_LOW;
double ZCENTER;
double T_PRE;
double CSIGMA_UNFILLED = 0.;
char OUTDIR[256];
char METRICS_NAME[320];

static FILE * metrics_fp = NULL;
static double volume0 = 0., mass0 = 0., variance0 = 0., std0 = 0.;
static double l1_deviation0 = 0.;
static double previous_t = 0., previous_variance = 0.;
static double previous_chi_mean = 0., cumulative_chi = 0.;
static bool budget_started = false;
static bool reference_initialized = false;
static double diffusion_mass_rel_last = 0.;
static double diffusion_mass_rel_max = 0.;

/* The outer boundaries are distant no-slip, zero-flux solid walls, matching
   the boundary description in the PRL. y=0 is the symmetry axis. */
u.n[left] = dirichlet (0.);
u.t[left] = dirichlet (0.);
u.n[right] = dirichlet (0.);
u.t[right] = dirichlet (0.);
u.n[top] = dirichlet (0.);
u.t[top] = dirichlet (0.);

static double upper_phi (double z, double r)
{
  return 1. - sqrt(sq(z - ZCENTER) + sq(r));
}

static double lower_phi (double z, double r)
{
  return 1. - sqrt(sq(z + ZCENTER) + sq(r));
}

static double union_distance (double z, double r)
{
  return max(upper_phi(z, r), lower_phi(z, r));
}

static double concentration (double ff, double fc)
{
  return ff > F_EPS ? clamp(fc/ff, 0., 1.) : 0.;
}

/* Construct the concentration used by the surface-force discretization.

   Seeds are taken only from robust liquid cells (f >= 0.95). In the present
   sign convention d>0 is the liquid and n=grad(d)/|grad(d)| points into the
   liquid. For every unknown narrow-band cell, the discretization

       n.grad(Csigma) = 0

   uses only the two coordinate neighbours lying along +n, with |n_x| and
   |n_y| as upwind weights. Repeated synchronous sweeps carry the liquid-side
   value across d=0 without mixing tangential neighbours. The transported
   conservative scalar comp is never filtered or modified. The extension
   width remains O(Delta) and vanishes under refinement. */
static void build_surface_concentration (void)
{
  scalar valid[], Cnext[], valid_next[];
  vector nd[];

  gradients ({d}, {nd});
  boundary ((scalar *){nd});

  foreach() {
    double ff = clamp(f[], 0., 1.);
    if (ff >= CSIGMA_CORE_F) {
      Csigma[] = concentration(ff, comp[]);
      valid[] = 1.;
    }
    else {
      Csigma[] = 0.;
      valid[] = 0.;
    }
  }
  boundary ({Csigma, valid});

  for (int pass = 0; pass < CSIGMA_PASSES; pass++) {
    foreach() {
      Cnext[] = Csigma[];
      valid_next[] = valid[];
      if (valid[] < 0.5 && fabs(d[]) < (CSIGMA_BAND + 1.)*Delta) {
        double gx = nd.x[], gy = nd.y[];
        double norm = sqrt(sq(gx) + sq(gy));
        double csum = 0., wsum = 0.;
        if (norm > NORMAL_EPS) {
          double nx = gx/norm, ny = gy/norm;

          /* Upwind here means toward increasing d, i.e. into the liquid.
             Restricting the stencil to these coordinate directions is the
             discrete counterpart of constant-along-normal extension. */
          if (nx > NORMAL_EPS && valid[1,0] > 0.5 &&
              d[1,0] > d[] - 0.05*Delta) {
            csum += nx*Csigma[1,0];
            wsum += nx;
          }
          else if (nx < -NORMAL_EPS && valid[-1,0] > 0.5 &&
                   d[-1,0] > d[] - 0.05*Delta) {
            csum -= nx*Csigma[-1,0];
            wsum -= nx;
          }
          if (ny > NORMAL_EPS && valid[0,1] > 0.5 &&
              d[0,1] > d[] - 0.05*Delta) {
            csum += ny*Csigma[0,1];
            wsum += ny;
          }
          else if (ny < -NORMAL_EPS && valid[0,-1] > 0.5 &&
                   d[0,-1] > d[] - 0.05*Delta) {
            csum -= ny*Csigma[0,-1];
            wsum -= ny;
          }
        }
        if (wsum > 0.) {
          Cnext[] = clamp(csum/wsum, 0., 1.);
          valid_next[] = 1.;
        }
      }
    }
    boundary ({Cnext, valid_next});
    foreach() {
      Csigma[] = Cnext[];
      valid[] = valid_next[];
    }
    boundary ({Csigma, valid});
  }

  /* Eight sweeps cover more than twice the requested half-band. If an
     unusually distorted stencil remains, copy the valid neighbour with the
     largest d (the most inward one). This is a one-sided nearest-inward
     fallback, not an isotropic average. */
  foreach() {
    Cnext[] = Csigma[];
    valid_next[] = valid[];
    if (valid[] < 0.5 && fabs(d[]) < CSIGMA_BAND*Delta) {
      double d0 = d[], Delta0 = Delta, best_d = -HUGE, best_c = 0.;
      bool found = false;
      foreach_neighbor(1)
        if (valid[] > 0.5 && d[] > d0 - 0.1*Delta0 && d[] > best_d) {
          best_d = d[];
          best_c = Csigma[];
          found = true;
        }
      if (found) {
        Cnext[] = clamp(best_c, 0., 1.);
        valid_next[] = 1.;
      }
      else {
        double ff = clamp(f[], 0., 1.);
        Cnext[] = ff > F_DIAG ? concentration(ff, comp[]) : 0.;
        valid_next[] = ff > F_DIAG;
      }
    }
    else if (valid[] < 0.5)
      Cnext[] = 0.;
  }
  boundary ({Cnext, valid_next});
  foreach() {
    Csigma[] = Cnext[];
    valid[] = valid_next[];
  }
  boundary ({Csigma, valid});

  double missing = 0.;
  foreach (reduction(+:missing))
    if (valid[] < 0.5 && fabs(d[]) < CSIGMA_BAND*Delta)
      missing += 1.;
  CSIGMA_UNFILLED = missing;
}

static void enforce_comp_bounds (void)
{
  foreach() {
    double ff = clamp(f[], 0., 1.);
    comp[] = ff > F_EPS ? clamp(comp[], 0., ff) : 0.;
  }
  boundary ({comp});
}

static void update_surface_tension (void)
{
  build_surface_concentration();
  foreach() {
    double c = clamp(Csigma[], 0., 1.);
    dsigmaf[] = RSIGMA*c;
    sigma_full[] = SIGMA_LOW + dsigmaf[];
  }
  boundary ({Csigma, dsigmaf, sigma_full});
}

static void parse_arguments (int argc, char ** argv)
{
  for (int j = 1; j < argc; j++) {
    if (sscanf(argv[j], "level=%d", &LEVEL) == 1) continue;
    if (sscanf(argv[j], "lmin=%d", &MINLEVEL) == 1) continue;
    if (sscanf(argv[j], "Sc=%lf", &SC) == 1) continue;
    if (sscanf(argv[j], "Oh=%lf", &OH) == 1) continue;
    if (sscanf(argv[j], "Rsigma=%lf", &RSIGMA) == 1) continue;
    if (sscanf(argv[j], "bridge=%lf", &BRIDGE) == 1) continue;
    if (sscanf(argv[j], "Cwidth=%lf", &C_WIDTH) == 1) continue;
    if (sscanf(argv[j], "tend=%lf", &TEND) == 1) continue;
    if (sscanf(argv[j], "outdt=%lf", &OUTPUT_DT) == 1) continue;
    if (sscanf(argv[j], "fielddt=%lf", &FIELD_DT) == 1) continue;
    if (sscanf(argv[j], "moviedt=%lf", &MOVIE_DT) == 1) continue;
    fprintf(stderr, "Unknown option: %s\n", argv[j]);
    exit(1);
  }

  if (LEVEL < 7 || LEVEL > 14 || SC <= 0. || OH <= 0. ||
      RSIGMA < 0. || RSIGMA >= 1. || BRIDGE < 0. || BRIDGE >= 1. ||
      C_WIDTH <= 0. || C_WIDTH >= 1.) {
    fprintf(stderr, "Invalid LEVEL/Sc/Oh/Rsigma/bridge/Cwidth.\n");
    exit(1);
  }
  MINLEVEL = min(LEVEL, max(4, MINLEVEL));
}

int main (int argc, char ** argv)
{
  parse_arguments(argc, argv);

  KAPPA = OH/SC;
  SIGMA_LOW = 1. - RSIGMA;
  T_PRE = sq(C_WIDTH)/(4.*KAPPA);
  /* Two overlapping unit spheres have a bridge radius BRIDGE at z=0.
     BRIDGE=0 recovers exactly tangent spheres centered at +/-R. */
  ZCENTER = sqrt(max(0., 1. - sq(BRIDGE)));

  size(DOMAIN_SIZE);
  origin(-0.5*L0, 0.);
  init_grid(1 << MINLEVEL);

  /* All three fluids have the same dimensionless rho and mu in the paper. */
  rho1 = rho2 = 1.;
  mu1 = mu2 = OH;

  f.tracers = {comp};
  /* A limited linear reconstruction reduces the first-order numerical
     diffusion of the conservative scalar without introducing new extrema. */
  comp.gradient = minmod2;

  /* Use one consistent integral formulation for the complete coefficient
     sigma(C1)=sigma_2+R_sigma*Csigma. Splitting the constant and variable
     parts between tension.h and integral.h gives two different curvature/
     force discretizations and can leave a grid-sensitive residual. */
  d.sigmaf = sigma_full;

  CFL = 0.25;
  DT = DTMAX;
  TOLERANCE = 1.e-8;

  snprintf(OUTDIR, sizeof(OUTDIR),
           "results_prl_" FIG_TAG "_minmod2_normalext_tight/"
           "L%d_Sc%.6g_Cw%.6g_bridge%.6g",
           LEVEL, SC, C_WIDTH, BRIDGE);
  snprintf(METRICS_NAME, sizeof(METRICS_NAME),
           "%s/logs/mixing_scalar_dissipation.tsv", OUTDIR);
  if (pid() == 0) {
    char command[1400];
    snprintf(command, sizeof(command),
             "mkdir -p '%s/output' '%s/images' '%s/videos' '%s/logs'",
             OUTDIR, OUTDIR, OUTDIR, OUTDIR);
    if (system(command) != 0) {
      fprintf(stderr, "Cannot create output directory %s\n", OUTDIR);
      return 1;
    }
  }

  fprintf(stderr,
          "# Blanchette PRL Fig.%s grid case\n"
          "# LEVEL=%d MINLEVEL=%d R/Delta=%g domain=%g\n"
          "# Oh=%g Rsigma=%g sigma2/sigma1=%g Sc=%g kappa=%g\n"
          "# sigma=full-integral Csigma=normal-upwind core_f=%g "
          "band/Delta=%g passes=%d\n"
          "# IC=erf Cwidth/R=%g equivalent_tpre=%g Cwidth/Delta=%g\n"
          "# reconstruction=minmod2 CFL=%g pressure_tol=%g "
          "diffusion_tol=%g AMR_tol=(%g,%g,%g)\n"
          "# bridge/R=%g center=+/-%.12g TEND=%g\n"
          "# output=%s\n",
          FIG_CASE, LEVEL, MINLEVEL, (1 << LEVEL)/DOMAIN_SIZE, DOMAIN_SIZE,
          OH, RSIGMA, SIGMA_LOW, SC, KAPPA,
          CSIGMA_CORE_F, CSIGMA_BAND, CSIGMA_PASSES,
          C_WIDTH, T_PRE, C_WIDTH*(1 << LEVEL)/DOMAIN_SIZE,
          CFL, TOLERANCE, DIFFUSION_TOL, F_TOL, C_TOL, U_TOL,
          BRIDGE, ZCENTER, TEND, OUTDIR);

  run();
}

event init (t = 0)
{
  /* Resolve the free surfaces, neck and the complete fixed-width erf layer
     before the first Marangoni-force evaluation. The concentration band is
     a physical O(C_WIDTH) region and does not shrink with Delta. */
  refine ((fabs(upper_phi(x, y)) < (CSIGMA_BAND + 1.)*Delta ||
           fabs(lower_phi(x, y)) < (CSIGMA_BAND + 1.)*Delta ||
           (fabs(x) < 2.5*C_WIDTH &&
            union_distance(x, y) > -2.5*Delta)) &&
          level < LEVEL);

  scalar fupper[], flower[];
  fraction(fupper, upper_phi(x, y));
  fraction(flower, lower_phi(x, y));

  foreach() {
    double fu = clamp(fupper[], 0., 1.);
    double fl = clamp(flower[], 0., 1.);
    f[] = clamp(fu + fl, 0., 1.);
    d[] = union_distance(x, y);
    /* Exact diffusion profile of an initially segregated planar step after
       t_pre=C_WIDTH^2/(4*KAPPA). Symmetry preserves the 50/50 inventory. */
    double c0 = 0.5*(1. + erf(x/C_WIDTH));
    comp[] = f[]*clamp(c0, 0., 1.);
    u.x[] = u.y[] = 0.;
  }
  boundary ({f, d, comp, u});

#if TREE
  comp.restriction = restriction_volume_average;
  Csigma.refine = Csigma.prolongation = refine_linear;
  sigma_full.refine = sigma_full.prolongation = refine_linear;
  dsigmaf.refine = dsigmaf.prolongation = refine_linear;
  Cvis.refine = Cvis.prolongation = refine_linear;
#endif

  enforce_comp_bounds();
  update_surface_tension();

  double volume = 0., mass = 0.;
  foreach (reduction(+:volume) reduction(+:mass)) {
    volume += f[]*dv();
    mass += comp[]*dv();
  }
  double mean = mass/(volume + SEPS), var = 0., l1_deviation = 0.;
  foreach (reduction(+:var) reduction(+:l1_deviation)) {
    double ff = clamp(f[], 0., 1.);
    if (ff > F_DIAG) {
      double c = concentration(ff, comp[]);
      var += ff*sq(concentration(ff, comp[]) - mean)*dv();
      l1_deviation += ff*fabs(c - C_MIXED)*dv();
    }
  }
  var /= volume + SEPS;

  volume0 = volume;
  mass0 = mass;
  variance0 = var;
  std0 = sqrt(max(var, 0.));
  l1_deviation0 = l1_deviation;
  previous_t = 0.;
  previous_variance = variance0;
}

/* ---------------- liquid-confined molecular diffusion --------------- */

event tracer_diffusion (i++)
{
  scalar C[], theta[];
  face vector Dface[];
  double mass_before = 0.;
  foreach (reduction(+:mass_before))
    mass_before += comp[]*dv();

  foreach() {
    double ff = clamp(f[], 0., 1.);
    /* VOF transports comp=f*C conservatively and boundedly. Do not clamp or
       remap it before diffusion: that would create a grid-dependent scalar
       inventory correction. */
    C[] = ff > F_EPS ? comp[]/ff : 0.;
    theta[] = cm[]*max(ff, F_EPS);
  }
  boundary ({C, theta});

  foreach_face() {
    double fl = clamp(f[], 0., 1.);
    double fr = clamp(f[-1], 0., 1.);
    double Dl = fl*KAPPA, Dr = fr*KAPPA;
    Dface.x[] = fm.x[]*(Dl > 0. && Dr > 0. ?
                         2.*Dl*Dr/(Dl + Dr) : 0.);
  }
  boundary ((scalar *){Dface});

  /* The diffusion solve needs a tighter residual than the pressure solve:
     M1 is sensitive to small scalar errors accumulated over many steps. */
  double pressure_tolerance = TOLERANCE;
  TOLERANCE = DIFFUSION_TOL;
  diffusion(C, dt, Dface, theta = theta);
  TOLERANCE = pressure_tolerance;

  foreach() {
    double ff = clamp(f[], 0., 1.);
    comp[] = ff > F_EPS ? ff*C[] : 0.;
  }
  boundary ({comp});

  double mass_after = 0.;
  foreach (reduction(+:mass_after))
    mass_after += comp[]*dv();
  diffusion_mass_rel_last =
    (mass_after - mass_before)/(fabs(mass_before) + SEPS);
  diffusion_mass_rel_max =
    max(diffusion_mass_rel_max, fabs(diffusion_mass_rel_last));
}

/* The centered solver schedules tracer_diffusion and properties before this
   event. Rebuild Csigma once here, immediately before integral.h evaluates
   the surface force. */
event acceleration (i++)
{
  update_surface_tension();
}

/* -------------------------- diagnostics ----------------------------- */

typedef struct {
  double volume, mass, mean, variance, stdnorm, mixing;
  double mixing_l1, l1_deviation;
  double chi_total, chi_mean, chi_max;
  double umax, dsigma, cells;
  double mixing_abs, mixing_l1_abs;
  double cmin_raw, cmax_raw;
} MixDiagnostics;

static MixDiagnostics diagnostics (void)
{
  scalar Cdiag[];
  /* Csigma equals comp/f in robust liquid cells and supplies a zero-normal-
     flux liquid-side extension at the free surface. Using it for the gradient
     avoids reintroducing small-f division noise into scalar dissipation. M1
     and M2 below still use the conservative comp field directly. */
  foreach()
    Cdiag[] = clamp(Csigma[], 0., 1.);
  boundary ({Cdiag});

  vector gradC[];
  gradients({Cdiag}, {gradC});

  double volume = 0., mass = 0., cells = 0.;
  double umax = 0.;
  foreach (reduction(+:volume) reduction(+:mass) reduction(+:cells)
           reduction(max:umax)) {
    volume += f[]*dv();
    mass += comp[]*dv();
    cells += 1.;
    umax = max(umax, sqrt(sq(u.x[]) + sq(u.y[])));
  }
  double mean = mass/(volume + SEPS);
  double variance = 0., l1_deviation = 0.;
  double chi_total = 0., chi_max = 0.;
  double cmin_raw = HUGE, cmax_raw = -HUGE;
  foreach (reduction(+:variance) reduction(+:l1_deviation)
           reduction(+:chi_total)
           reduction(max:chi_max)
           reduction(min:cmin_raw) reduction(max:cmax_raw)) {
    double ff = clamp(f[], 0., 1.);
    if (ff > F_DIAG) {
      double craw = comp[]/ff;
      double c = concentration(ff, comp[]);
      cmin_raw = min(cmin_raw, craw);
      cmax_raw = max(cmax_raw, craw);
      variance += ff*sq(c - mean)*dv();
      l1_deviation += ff*fabs(c - C_MIXED)*dv();
      double chi = 2.*KAPPA*(sq(gradC.x[]) + sq(gradC.y[]));
      chi_total += ff*chi*dv();
      chi_max = max(chi_max, chi);
    }
  }
  variance /= volume + SEPS;
  double stdnorm = sqrt(max(variance, 0.))/(std0 + SEPS);
  double mixing = 1. - stdnorm;
  double mixing_l1 = 1. - l1_deviation/(l1_deviation0 + SEPS);

  /* Common references for comparisons across different C_WIDTH values:
     variance=0.25 and integral |C-0.5|=0.5*V for two perfectly segregated,
     equal-volume reagents. Unlike mixing and mixing_l1, these diagnostics
     retain the finite amount of pre-mixing already present at t=0. */
  double mixing_abs = 1. - sqrt(max(variance, 0.))/0.5;
  double mixing_l1_abs =
    1. - l1_deviation/(0.5*volume0 + SEPS);

  double smin = HUGE, smax = -HUGE;
  foreach (reduction(min:smin) reduction(max:smax))
    if (f[] > 1.e-6 && f[] < 1. - 1.e-6) {
      smin = min(smin, sigma_full[]);
      smax = max(smax, sigma_full[]);
    }

  MixDiagnostics q = {volume, mass, mean, variance, stdnorm, mixing,
    mixing_l1, l1_deviation,
    2.*pi*chi_total, chi_total/(volume + SEPS), chi_max,
    umax, smax > smin ? smax - smin : 0., cells,
    mixing_abs, mixing_l1_abs, cmin_raw, cmax_raw};
  return q;
}

event metrics (t = 0; t += OUTPUT_DT; t <= TEND)
{
  MixDiagnostics q = diagnostics();

  /* Define the diagnostic reference after all chained i=0 CLSVOF events.
     This avoids comparing against the temporary pre-CLSVOF reconstruction. */
  if (!reference_initialized) {
    reference_initialized = true;
    volume0 = q.volume;
    mass0 = q.mass;
    variance0 = q.variance;
    std0 = sqrt(max(q.variance, 0.));
    l1_deviation0 = q.l1_deviation;
    q.stdnorm = 1.;
    q.mixing = 0.;
    q.mixing_l1 = 0.;
  }

  double dvar_dt = 0., budget_instant = 0.;
  double budget_integral = variance0 - q.variance - cumulative_chi;
  if (!budget_started) {
    budget_started = true;
    previous_t = t;
    previous_variance = q.variance;
    previous_chi_mean = q.chi_mean;
  }
  else if (t > previous_t) {
    double dtt = t - previous_t;
    dvar_dt = (q.variance - previous_variance)/dtt;
    budget_instant = dvar_dt + 0.5*(previous_chi_mean + q.chi_mean);
    cumulative_chi += 0.5*(previous_chi_mean + q.chi_mean)*dtt;
    budget_integral = variance0 - q.variance - cumulative_chi;
    previous_t = t;
    previous_variance = q.variance;
    previous_chi_mean = q.chi_mean;
  }

  if (pid() == 0) {
    if (!metrics_fp) {
      metrics_fp = fopen(METRICS_NAME, "w");
      if (!metrics_fp) {
        perror(METRICS_NAME);
        exit(1);
      }
      fprintf(metrics_fp,
              "# PRL105 Fig%s: Oh=%g Rsigma=%g Sc=%g kappa=%g "
              "bridge=%g LEVEL=%d R_per_Delta=%g\n",
              FIG_CASE, OH, RSIGMA, SC, KAPPA, BRIDGE, LEVEL,
              (1 << LEVEL)/DOMAIN_SIZE);
      fprintf(metrics_fp,
              "# sigma_method=full_integral "
              "Csigma_extension=normal_upwind Csigma_core_f=%g "
              "Csigma_band_cells=%g Csigma_passes=%d "
              "tracer_reconstruction=minmod2 CFL=%g pressure_tol=%g "
              "diffusion_tol=%g\n",
              CSIGMA_CORE_F, CSIGMA_BAND, CSIGMA_PASSES,
              CFL, TOLERANCE, DIFFUSION_TOL);
      fprintf(metrics_fp,
              "# initial_condition=erf Cwidth_R=%g equivalent_tpre=%g "
              "Cwidth_per_Delta=%g\n",
              C_WIDTH, T_PRE, C_WIDTH*(1 << LEVEL)/DOMAIN_SIZE);
      fprintf(metrics_fp,
              "# t dt volume volume_relerr Cmass Cmass_relerr Cmean "
              "variance std_normalized mixing_index mixing_index_L1 "
              "chi_total_3D "
              "chi_mean chi_max dvariance_dt variance_budget_inst "
              "variance_budget_integral umax delta_sigma_interface cells "
              "mixing_index_abs mixing_index_L1_abs Csigma_unfilled "
              "diffusion_mass_rel_last diffusion_mass_rel_max "
              "Cmin_raw Cmax_raw\n");
    }
    fprintf(metrics_fp,
            "%.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g "
            "%.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g "
            "%.12g %.12g %.12g %.0f %.12g %.12g %.0f "
            "%.12g %.12g %.12g %.12g\n",
            t, dt, q.volume, (q.volume - volume0)/(volume0 + SEPS),
            q.mass, (q.mass - mass0)/(mass0 + SEPS), q.mean,
            q.variance, q.stdnorm, q.mixing, q.mixing_l1,
            q.chi_total, q.chi_mean,
            q.chi_max, dvar_dt, budget_instant, budget_integral,
            q.umax, q.dsigma, q.cells,
            q.mixing_abs, q.mixing_l1_abs, CSIGMA_UNFILLED,
            diffusion_mass_rel_last, diffusion_mass_rel_max,
            q.cmin_raw, q.cmax_raw);
    fflush(metrics_fp);
  }
}

/* -------------------------- visualization --------------------------- */

static void render_frame (void)
{
  foreach() {
    double ff = clamp(f[], 0., 1.);
    Cvis[] = ff > 1.e-3 ? concentration(ff, comp[]) : nodata;
    level_vis[] = level;
  }
  boundary ({Cvis, level_vis});

  clear();
  view(fov = 15., tx = 0., ty = -0.25,
       width = 900, height = 1100, samples = 2, bg = {1,1,1});
  squares("Cvis", min = 0., max = 1., map = cool_warm, linear = false);
  draw_vof("f", lc = {0,0,0}, lw = 1.2);
  mirror({0,1}) {
    squares("Cvis", min = 0., max = 1., map = cool_warm, linear = false);
    cells(lw = 0.18);
    draw_vof("f", lc = {0,0,0}, lw = 1.2);
  }
  char label[160];
  MixDiagnostics q = diagnostics();
  snprintf(label, sizeof(label),
           "PRL Fig.%s  L=%d  t=%.3g  M2=%.3g  M1=%.3g  chi=%.3g",
           FIG_CASE, LEVEL, t, q.mixing, q.mixing_l1, q.chi_mean);
  draw_string(label, pos = 1, size = 45, lc = {0,0,0}, lw = 2);
}

event t0_ppm (t = 0)
{
  render_frame();
  char name[320];
  snprintf(name, sizeof(name), "%s/images/prl_" FIG_TAG "_t0.ppm", OUTDIR);
  save(name);
}

event movie (i++)
{
  if (MOVIE_DT <= 0.)
    return 0;
  static int next = 0;
  while (t + 0.5*dt >= next*MOVIE_DT &&
         next*MOVIE_DT <= TEND + 1.e-12) {
    render_frame();
    char name[320];
    snprintf(name, sizeof(name), "%s/videos/prl_" FIG_TAG "_L%d.mp4",
             OUTDIR, LEVEL);
    save(name);
    next++;
  }
}

event field_output (t = 0; t += FIELD_DT; t <= TEND)
{
  static int number = 0;
  char name[360];
  snprintf(name, sizeof(name), "%s/output/field-%05d.gfs", OUTDIR, number);
  output_gfs(file = name,
             list = {f, d, comp, Csigma, sigma_full, dsigmaf,
                     p, u.x, u.y});
  snprintf(name, sizeof(name), "%s/output/interface-%05d.dat",
           OUTDIR, number);
  FILE * fp = fopen(name, "w");
  if (!fp) {
    perror(name);
    exit(1);
  }
  output_facets(f, fp);
  fclose(fp);
  number++;
}

event adapt (i++)
{
  adapt_wavelet({f, comp, u.x, u.y},
                (double[]){F_TOL, C_TOL, U_TOL, U_TOL},
                LEVEL, MINLEVEL);

  /* Keep only the force-evaluation band fully resolved. The bulk liquid is
     adaptive and follows the transported comp field and velocity. Csigma is
     reconstructed after adaptation and is not itself an AMR criterion. */
  refine (((f[] > 1.e-6 && f[] < 1. - 1.e-6) ||
           fabs(d[]) < CSIGMA_BAND*Delta) && level < LEVEL);
  update_surface_tension();
}

event end (t = TEND)
{
  if (pid() == 0 && metrics_fp) {
    fclose(metrics_fp);
    metrics_fp = NULL;
  }
  char name[320];
  snprintf(name, sizeof(name), "%s/output/final.dump", OUTDIR);
  dump(file = name);
  return 1;
}
