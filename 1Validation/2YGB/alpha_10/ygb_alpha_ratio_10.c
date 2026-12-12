/**
 * Saini et al. (JCP 542, 2025), Fig. 11(b): YGB validation with
 * alpha_drop/alpha_outer = 10.
 *
 * A spherical drop of radius R is suspended in an otherwise quiescent,
 * unbounded fluid with the imposed far-field temperature
 *
 *     T_inf = T_center + G*x,
 *     sigma = sigma_0 - beta_T*(T - T_sigma_ref), beta_T > 0.
 *
 * Thus d sigma/dT < 0 and, for GRAD_T < 0, the drop migrates toward -x
 * (the hot direction).
 * In the creeping-flow, conduction-dominated and non-deforming limit,
 *
 *                 2 beta_T G R
 *   U_YGB = ---------------------------------,
 *           mu_o (2 + 3 lambda_mu)(2 + kappa)
 *
 * where lambda_mu=mu_d/mu_o and kappa=alpha_d/alpha_o.  The present
 * nondimensional setup uses equal volumetric heat capacities, so the
 * thermal-diffusivity ratio is also the conductivity ratio used by the
 * conservative diffusion operator.
 *
 * The numerical framework is the same as drop.c: axisymmetric centered
 * Navier--Stokes, two-phase CLSVOF and integral variable surface tension.
 * Unlike the Kirar liquid-pool cases, the YGB thermal problem necessarily
 * solves heat transport in both phases because kappa appears in the exact
 * solution.  Set YGB_SOLVE_TEMPERATURE=0 at compile time for the prescribed
 * linear-temperature (Marangoni-force-only) control.
 */

#include "axi.h"
#include "navier-stokes/centered.h"
#include "two-phase-clsvof.h"
#include "integral.h"
#include "diffusion.h"
#include "output.h"
#include "view.h"
#include <errno.h>
#include <sys/stat.h>

#ifndef YGB_MAXLEVEL
# define YGB_MAXLEVEL 10
#endif
#ifndef YGB_BASELEVEL
# define YGB_BASELEVEL 7
#endif
#ifndef YGB_SOLVE_TEMPERATURE
# define YGB_SOLVE_TEMPERATURE 1
#endif

#define YGB_REVISION "r20260831_JCP_Fig11b_alpha10_L10_sharpFluxTI"
#define ALPHA_RATIO_LABEL "10"

scalar temperature[];       // temperature in both phases
scalar interface_temperature[]; // normal extension of T at d=0
scalar sigmaf[];             // local interfacial tension for integral.h

/* -------------------- Canonical dimensionless case -------------------- */

const double R = 1.;
const double DOMAIN_SIZE = 16.;
/* Match the paper author's advective-diffusive setup: T=16 at the left
   boundary and T=0 at the right boundary.  T_SIGMA_REF fixes the additive
   surface-tension reference only; the Marangoni stress depends on GRAD_T. */
const double TREF = 8.;             // far-field temperature at x=0
/* Ca=mu_o*U0/sigma_0 in the paper uses sigma_0 at the reference
   temperature T0, i.e. at the initial drop centre. */
const double T_SIGMA_REF = TREF;
const double GRAD_T = -1.;

/* Phase 1 is the outer fluid (f=1), phase 2 is the drop (f=0). */
const double RHO_OUT = 1.;
const double RHO_RATIO = 1.;       // rho_drop/rho_outer
const double MU_OUT = 1.;
const double MU_RATIO = 1.;        // lambda_mu=mu_drop/mu_outer
const double ALPHA_RATIO = 10.;   // alpha_drop/alpha_outer (this folder)

/* Saini et al. Fig. 11(b): Re=0.066, Ma=1e-6 and Ca=0.6 based on
   U0=beta_T*G*R/mu_out.  With R=rho_out=mu_out=G=1, these give the
   parameters below and alpha_outer=U0*R/Ma=66000. */
const double RE_TARGET = 0.066;
const double MA_TARGET = 1.e-6;
const double CA_TARGET = 0.6;
const double BETA_T = 0.066;       // -d sigma/dT (>0)
const double SIGMA_0 = 0.11;
/* Tolerance for the Ma-scaled, dimensionless heat equation.  This is kept
   separate from the pressure/viscous tolerance used by centered.h. */
const double THERMAL_TOLERANCE = 1.e-8;

int MAXLEVEL = YGB_MAXLEVEL;
double U0, UYGB, RE0, MA0, CA0, ALPHA_OUT, ALPHA_DROP;
double T0_MIGRATION, TEND;
double progress_dt, movie_dt, snapshot_dt;

static char output_dir[256];
static char gfs_dir[288], image_dir[288], log_dir[288], video_dir[288];
static char movie_name[384];
static FILE * progress_fp = NULL;
static double initial_drop_volume = 0.;
static double previous_t = 0., previous_xcm = 0.;
static bool previous_center_valid = false;
static double terminal_velocity_sum = 0.;
static int terminal_velocity_samples = 0;

/* Keep the default symmetry/free-slip velocity conditions used by
   Basilisk's official test/marangoni.c: zero normal velocity and zero
   normal derivative of tangential velocity at the remote boundaries. */

/* Maintain the imposed far-field temperature gradient.  bottom is the
   axis of symmetry in the axisymmetric domain. */
temperature[left] = dirichlet (TREF - GRAD_T*DOMAIN_SIZE/2.);
temperature[right] = dirichlet (TREF + GRAD_T*DOMAIN_SIZE/2.);
temperature[top] = dirichlet (TREF + GRAD_T*x);
temperature[bottom] = neumann (0.);

static double sigma_from_temperature (double T)
{
  return SIGMA_0 - BETA_T*(T - T_SIGMA_REF);
}

/** Exact steady conduction field for a spherical inclusion. */
static double initial_conduction_temperature (double z, double r)
{
  double rr = sqrt(sq(z) + sq(r));
  double denominator = 2. + ALPHA_RATIO;
  if (rr <= R)
    return TREF + GRAD_T*z*3./denominator;
  double dipole = (1. - ALPHA_RATIO)/denominator*cube(R)/cube(rr);
  return TREF + GRAD_T*z*(1. + dipole);
}

#if !YGB_SOLVE_TEMPERATURE
static void impose_prescribed_temperature (void)
{
  foreach()
    temperature[] = TREF + GRAD_T*x;
  boundary ({temperature});
}
#endif

/** Create one output directory without assembling a shell command.  This
 * avoids GCC's -Wformat-truncation error and treats an existing directory as
 * success, like drop.c's `mkdir -p output images logs`. */
static bool ensure_directory (const char * path)
{
  if (mkdir (path, 0775) == 0)
    return true;
  if (errno == EEXIST) {
    struct stat info;
    if (stat (path, &info) == 0 && S_ISDIR (info.st_mode))
      return true;
  }
  perror (path);
  return false;
}

static inline bool same_distance_phase (double da, double db)
{
  return (da >= 0. && db >= 0.) || (da < 0. && db < 0.);
}

/** One-sided temperature gradients which never difference across the
 * conductivity jump. */
static inline double phase_gradient_x
  (Point point, scalar q, scalar distance)
{
  bool minus = same_distance_phase (distance[], distance[-1]);
  bool plus  = same_distance_phase (distance[], distance[1]);
  if (minus && plus)
    return (q[1] - q[-1])/(2.*Delta);
  if (plus)
    return (q[1] - q[])/Delta;
  if (minus)
    return (q[] - q[-1])/Delta;
  return 0.;
}

static inline double phase_gradient_y
  (Point point, scalar q, scalar distance)
{
  bool minus = same_distance_phase (distance[], distance[0,-1]);
  bool plus  = same_distance_phase (distance[], distance[0,1]);
  if (minus && plus)
    return (q[0,1] - q[0,-1])/(2.*Delta);
  if (plus)
    return (q[0,1] - q[])/Delta;
  if (minus)
    return (q[] - q[0,-1])/Delta;
  return 0.;
}

/** Reconstruct T at the closest point on d=0 from each phase, then average
 * the two reconstructions across crossing edges.  sigmaf is consequently
 * approximately constant in the interface-normal direction, as required
 * by the integral surface-tension interpolation. */
static void update_sigmaf (void)
{
  scalar interface_temperature_raw[];
  foreach() {
    double Ti = temperature[];
    if (fabs(d[]) <= 3.*Delta) {
      double nx = (d[1] - d[-1])/(2.*Delta);
      double ny = (d[0,1] - d[0,-1])/(2.*Delta);
      double norm = sqrt(sq(nx) + sq(ny));
      if (norm > 1e-12) {
        nx /= norm;
        ny /= norm;
        double qn = phase_gradient_x (point, temperature, d)*nx +
          phase_gradient_y (point, temperature, d)*ny;
        Ti = temperature[] - d[]*qn;
      }
    }
    interface_temperature_raw[] = Ti;
  }
  boundary ({interface_temperature_raw});

  foreach() {
    double sum = interface_temperature_raw[];
    double weight = 1.;
    if (d[]*d[1] < 0.)
      sum += interface_temperature_raw[1], weight += 1.;
    if (d[]*d[-1] < 0.)
      sum += interface_temperature_raw[-1], weight += 1.;
    if (d[]*d[0,1] < 0.)
      sum += interface_temperature_raw[0,1], weight += 1.;
    if (d[]*d[0,-1] < 0.)
      sum += interface_temperature_raw[0,-1], weight += 1.;
    interface_temperature[] = fabs(d[]) <= 3.*Delta ?
      sum/weight : temperature[];
    sigmaf[] = sigma_from_temperature (interface_temperature[]);
  }
  boundary ({interface_temperature, sigmaf});
}

int main (void)
{
  U0 = BETA_T*fabs(GRAD_T)*R/MU_OUT;
  ALPHA_OUT = U0*R/MA_TARGET;
  ALPHA_DROP = ALPHA_RATIO*ALPHA_OUT;
  RE0 = RHO_OUT*U0*R/MU_OUT;
  MA0 = U0*R/ALPHA_OUT;
  CA0 = MU_OUT*U0/SIGMA_0;
  /* Signed analytical velocity.  U0 remains the positive characteristic
     speed used for Re, Ma, Ca and the migration time scale. */
  UYGB = 2.*BETA_T*GRAD_T*R/MU_OUT/
    ((2. + 3.*MU_RATIO)*(2. + ALPHA_RATIO));
  T0_MIGRATION = R/U0;
  TEND = 3.*T0_MIGRATION;
  /* Same append-one-frame-at-a-time movie pattern as drop.c.  This gives
     151 frames over 0 <= t/t0 <= 3 (about six seconds at 25 fps). */
  progress_dt = 0.05*T0_MIGRATION;
  movie_dt = 0.02*T0_MIGRATION;
  snapshot_dt = 0.5*T0_MIGRATION;

  size (DOMAIN_SIZE);
  origin (-DOMAIN_SIZE/2., 0.);
  /* Start from a coarse tree and pre-refine only around the drop in init().
     MAXLEVEL is a local interface resolution, not a uniform-domain grid. */
  N = 1 << YGB_BASELEVEL;

  rho1 = RHO_OUT;
  rho2 = RHO_OUT*RHO_RATIO;
  mu1 = MU_OUT;
  mu2 = MU_OUT*MU_RATIO;
  d.sigmaf = sigmaf;

  /* Keep the CLSVOF/integral.h interface list exactly as in the official
     test: tracers={d}.  Temperature is transported independently below and
     must not be interpreted as an additional level-set interface. */
  temperature.gradient = minmod2;
#if TREE
  temperature.refine = refine_linear;
  temperature.restriction = restriction_volume_average;
  temperature.dirty = true;
#endif

  /* The alpha=10 YGB velocity is O(10^-3).  A 10^-4 solver tolerance
     would still represent several percent of the signal being measured. */
  TOLERANCE = 1e-6;
  /* A ceiling only; the capillary stability condition selects the smaller
     operative timestep at the resolved interface. */
  DT = 0.02;

  snprintf (output_dir, sizeof(output_dir),
            "ygb_validation/L%d_Re0p066_Ma1em6_Ca0p6_mu1_alpha%s_%s_%s",
            MAXLEVEL, ALPHA_RATIO_LABEL,
            YGB_SOLVE_TEMPERATURE ? "coupledT" : "prescribedT",
            YGB_REVISION);
  snprintf (gfs_dir, sizeof(gfs_dir), "%s/output", output_dir);
  snprintf (image_dir, sizeof(image_dir), "%s/images", output_dir);
  snprintf (log_dir, sizeof(log_dir), "%s/logs", output_dir);
  snprintf (video_dir, sizeof(video_dir), "%s/videos", output_dir);
  snprintf (movie_name, sizeof(movie_name), "%s/ygb_temperature.mp4",
            video_dir);
  int directory_error = 0;
  if (pid() == 0)
    if (!ensure_directory ("ygb_validation") ||
        !ensure_directory (output_dir) ||
        !ensure_directory (gfs_dir) ||
        !ensure_directory (image_dir) ||
        !ensure_directory (log_dir) ||
        !ensure_directory (video_dir)) {
      fprintf (stderr, "ERROR: cannot create %s\n", output_dir);
      directory_error = 1;
    }
#if _MPI
  MPI_Bcast (&directory_error, 1, MPI_INT, 0, MPI_COMM_WORLD);
#endif
  if (directory_error)
    return 1;

  run();
}

/* --------------------------- Initial state ---------------------------- */

event init (t = 0)
{
  refine (sq(x) + sq(y) < sq(2.5*R) && level < MAXLEVEL);
  foreach() {
    /* d>0 outside and d<0 inside: f=1 is the outer fluid. */
    d[] = sqrt(sq(x) + sq(y)) - R;
    temperature[] = initial_conduction_temperature (x, y);
    foreach_dimension()
      u.x[] = 0.;
  }
  boundary ({d, temperature, u});
#if !YGB_SOLVE_TEMPERATURE
  impose_prescribed_temperature();
#endif
  update_sigmaf();
}

event initialize_diagnostics (i = 0)
{
  double volume = 0., xmoment = 0.;
  foreach (reduction(+:volume) reduction(+:xmoment)) {
    double w = (1. - clamp(f[], 0., 1.))*dv();
    volume += w;
    xmoment += x*w;
  }
  initial_drop_volume = 2.*pi*volume;
  previous_xcm = volume > 0. ? xmoment/volume : 0.;
  previous_t = t;
  previous_center_valid = true;
}

event logfile (i = 0)
{
  if (pid() == 0)
    fprintf (stderr,
             "# YGB thermal-Marangoni validation (%s)\n"
             "# solver=axi+centered+CLSVOF+integral_variable_sigma\n"
             "# phase1=outer(f=1), phase2=drop(f=0), gravity=0\n"
             "# R=%g L0=%g baselevel=%d maxlevel=%d R/dxmin=%g\n"
             "# rho_ratio=%g mu_ratio=%g alpha_ratio=%g\n"
             "# alpha_outer=%g alpha_drop=%g equal_rho_cp=1\n"
             "# sigma=sigma0-betaT*(T-T_sigma_ref), sigma0_at_Tref: "
             "sigma0=%g betaT=%g G=%g T_sigma_ref=%g\n"
             "# U0=%g UYGB=%g UYGB/U0=%g Re0=%g Ma0=%g Ca0=%g\n"
             "# t0=R/U0=%g t_end/t0=3 progress_dt/t0=%g "
             "movie_dt/t0=%g snapshot_dt/t0=%g output=%s\n",
             YGB_SOLVE_TEMPERATURE ? "coupled two-phase heat" :
             "prescribed linear temperature",
             R, L0, YGB_BASELEVEL, MAXLEVEL,
             R*(1 << MAXLEVEL)/L0,
             RHO_RATIO, MU_RATIO, ALPHA_RATIO,
             ALPHA_OUT, ALPHA_DROP,
             SIGMA_0, BETA_T, GRAD_T, T_SIGMA_REF,
             U0, UYGB, UYGB/U0, RE0, MA0, CA0,
             T0_MIGRATION, progress_dt/T0_MIGRATION,
             movie_dt/T0_MIGRATION, snapshot_dt/T0_MIGRATION, output_dir);
}

/* ----------------------- Two-phase heat equation ---------------------- */

/* two-phase-clsvof.h reserves the global tracers list for the signed
   distance d.  Advect temperature separately with the same BCG operator and
   face velocity used by the official solver. */
event tracer_advection (i++)
{
#if YGB_SOLVE_TEMPERATURE
  advection ({temperature}, uf, dt);
  boundary ({temperature});
#else
  impose_prescribed_temperature();
#endif
}

event tracer_diffusion (i++)
{
#if YGB_SOLVE_TEMPERATURE
  scalar heat_capacity[];
  face vector thermal_conductivity[];

  foreach() {
    /* Divide the dimensional diffusion equation by ALPHA_OUT.  The
       resulting, mathematically identical equation has diffusivities 1 and
       ALPHA_RATIO and theta=Ma.  This prevents the absolute multigrid
       residual from being artificially amplified by 1/Ma=66000. */
    /* rho*cp is unity in both phases for this canonical case.  cm/fm add
       the axisymmetric metric to the diffusion operator. */
    heat_capacity[] = cm[]/ALPHA_OUT;
  }
  boundary ({heat_capacity});

  /* Sharp, flux-continuous conductivity.  When a centre-to-centre segment
     crosses d=0, xi is the fraction from the left centre to the interface
     and the face coefficient is the corresponding series resistance. */
  foreach_face() {
    double dl = d[-1], dr = d[];
    double kl = dl >= 0. ? 1. : ALPHA_RATIO;
    double kr = dr >= 0. ? 1. : ALPHA_RATIO;
    double kface;
    if (dl*dr < 0.) {
      double xi = clamp(dl/(dl - dr), 1e-6, 1. - 1e-6);
      kface = 1./(xi/kl + (1. - xi)/kr);
    }
    else
      kface = kl;
    thermal_conductivity.x[] = fm.x[]*kface;
  }
  boundary ((scalar *){thermal_conductivity});
  double flow_tolerance = TOLERANCE;
  TOLERANCE = THERMAL_TOLERANCE;
  diffusion (temperature, dt, thermal_conductivity,
             theta = heat_capacity);
  TOLERANCE = flow_tolerance;
  boundary ({temperature});
#else
  impose_prescribed_temperature();
#endif
}

event acceleration (i++)
{
#if !YGB_SOLVE_TEMPERATURE
  impose_prescribed_temperature();
#endif
  /* This event is declared after integral.h and therefore refreshes sigmaf
     immediately before integral.h evaluates the interfacial stress. */
  update_sigmaf();
}

/* ------------------------------ Output ------------------------------- */

typedef struct {
  double volume, xcm, umean, Tmin, Tmax, sigma_min, sigma_max, cells;
} YGBDiagnostics;

/** Add the temperature at a d=0 crossing of one cell edge.  This uses the
 * same linear interpolation to the interface as integral.h uses for
 * sigmaf, rather than reporting temperatures at mixed-cell centres. */
static inline void sample_interface_crossing
  (double d0, double d1, double T0, double T1,
   double * Tmin, double * Tmax, double * smin, double * smax)
{
  if (d0*d1 <= 0. && fabs(d0 - d1) > 1e-30) {
    double xi = d0/(d0 - d1);
    if (xi >= 0. && xi <= 1.) {
      double Ti = T0 + xi*(T1 - T0);
      double si = sigma_from_temperature (Ti);
      *Tmin = min(*Tmin, Ti);
      *Tmax = max(*Tmax, Ti);
      *smin = min(*smin, si);
      *smax = max(*smax, si);
    }
  }
}

static YGBDiagnostics diagnostics (void)
{
  double volume = 0., xmoment = 0., umoment = 0.;
  double Tmin = HUGE, Tmax = -HUGE;
  double smin = HUGE, smax = -HUGE;
  double cells = 0.;
  foreach (reduction(+:volume) reduction(+:xmoment)
           reduction(+:umoment) reduction(min:Tmin) reduction(max:Tmax)
           reduction(min:smin) reduction(max:smax) reduction(+:cells)) {
    double ff = clamp(f[], 0., 1.);
    double w = (1. - ff)*dv();
    volume += w;
    xmoment += x*w;
    umoment += u.x[]*w;
    cells += 1.;
    sample_interface_crossing
      (d[], d[1], interface_temperature[], interface_temperature[1],
       &Tmin, &Tmax, &smin, &smax);
    sample_interface_crossing
      (d[], d[0,1], interface_temperature[], interface_temperature[0,1],
       &Tmin, &Tmax, &smin, &smax);
  }
  YGBDiagnostics q = {
    2.*pi*volume,
    volume > 0. ? xmoment/volume : nodata,
    volume > 0. ? umoment/volume : nodata,
    Tmin == HUGE ? nodata : Tmin,
    Tmax == -HUGE ? nodata : Tmax,
    smin == HUGE ? nodata : smin,
    smax == -HUGE ? nodata : smax,
    cells
  };
  return q;
}

static void write_progress (void)
{
  YGBDiagnostics q = diagnostics();
  double ucenter = previous_center_valid && t > previous_t ?
    (q.xcm - previous_xcm)/(t - previous_t) : 0.;

  if (t >= 2.*T0_MIGRATION) {
    terminal_velocity_sum += q.umean;
    terminal_velocity_samples++;
  }

  if (pid() == 0) {
    if (!progress_fp) {
      char name[384];
      snprintf (name, sizeof(name), "%s/ygb_progress.csv", log_dir);
      progress_fp = fopen (name, "w");
      if (!progress_fp) {
        perror (name);
        exit (1);
      }
      fprintf (progress_fp,
               "# YGB: UYGB=%.17g U0=%.17g Re0=%.17g Ma0=%.17g "
               "Ca0=%.17g mu_ratio=%.17g alpha_ratio=%.17g "
               "alpha_outer=%.17g alpha_drop=%.17g\n",
               UYGB, U0, RE0, MA0, CA0, MU_RATIO, ALPHA_RATIO,
               ALPHA_OUT, ALPHA_DROP);
      fprintf (progress_fp,
               "t,t_over_t0,cells,dt,drop_volume,drop_volume_rel_error,"
               "x_center,u_center_fd,u_drop_volume_mean,u_over_UYGB,"
               "T_interface_min,T_interface_max,sigma_min,sigma_max\n");
    }
    fprintf (progress_fp,
             "%.12g,%.12g,%.0f,%.12g,%.12g,%+.12e,%.12g,%.12g,"
             "%.12g,%.12g,%.12g,%.12g,%.12g,%.12g\n",
             t, t/T0_MIGRATION, q.cells, dt, q.volume,
             initial_drop_volume > 0. ?
             (q.volume - initial_drop_volume)/initial_drop_volume : 0.,
             q.xcm, ucenter, q.umean, q.umean/UYGB,
             q.Tmin, q.Tmax, q.sigma_min, q.sigma_max);
    fflush (progress_fp);
    fprintf (stderr,
             "YGB t/t0=%.3f cells=%.0f x=%.6g U/UYGB=%.6g dV/V0=%+.3e\n",
             t/T0_MIGRATION, q.cells, q.xcm, q.umean/UYGB,
             initial_drop_volume > 0. ?
             (q.volume - initial_drop_volume)/initial_drop_volume : 0.);
  }

  previous_t = t;
  previous_xcm = q.xcm;
  previous_center_valid = true;
}

/** Use drop.c's iteration-event/next-output pattern rather than a three-part
 * time event.  Some cluster Basilisk versions reject
 * `(t = 0; t += dt; t <= end)` as containing multiple conditions. */
event progress (i++)
{
  static int next = 0;
  while (next*progress_dt <= TEND + 1e-12 &&
         t + 0.5*dt >= next*progress_dt) {
    write_progress();
    next++;
  }
}

static void render_snapshot (double tstar)
{
  clear();
  /* Rotate axial x into the vertical image direction and mirror r<0. */
  view (fov = 8., quat = {0., 0., -0.7071068, 0.7071068},
        width = 1000, height = 800, samples = 2, bg = {1,1,1});
  squares ("temperature", min = 0., max = 16., map = cool_warm,
           linear = true);
  draw_vof ("f", lc = {0,0,0}, lw = 1.5);
  mirror ({0,1}) {
    squares ("temperature", min = 0., max = 16., map = cool_warm,
             linear = true);
    draw_vof ("f", lc = {0,0,0}, lw = 1.5);
  }
  char label[192];
  snprintf (label, sizeof(label),
            "JCP Fig.11b  alpha_d/alpha_o=%g  t/t0=%.2f  UYGB/U0=%.6f",
            ALPHA_RATIO, tstar, UYGB/U0);
  draw_string (label, pos = 1, size = 42, lc = {0,0,0}, lw = 1.5);
}

/** Append frames directly to MP4, following drop.c's movie output.  Keep this
 * as an iteration event so frames are not skipped when an adaptive timestep
 * crosses a requested output time.  Rendering must be called collectively in
 * MPI; save() writes/encodes the movie on the root process. */
event movie (i++)
{
  static int next = 0;
  while (next*movie_dt <= TEND + 1e-12 &&
         t + 0.5*dt >= next*movie_dt) {
    render_snapshot (next*movie_dt/T0_MIGRATION);
    save (movie_name);
    next++;
  }
}

event snapshots (i++)
{
  static int next = 0;
  while (next*snapshot_dt <= TEND + 1e-12 &&
         t + 0.5*dt >= next*snapshot_dt) {
    double tstar = next*snapshot_dt/T0_MIGRATION;
    char name[384];
    render_snapshot (tstar);
    snprintf (name, sizeof(name), "%s/ygb_tstar_%04.2f.ppm",
              image_dir, tstar);
    save (name);
    snprintf (name, sizeof(name), "%s/ygb_tstar_%04.2f.gfs",
              gfs_dir, tstar);
    output_gfs (file = name);
    next++;
  }
}

event adapt (i++)
{
  /* Retain the strict alpha=100 refinement tolerances so that the comparison
     isolates the thermal-diffusivity ratio rather than changing the mesh. */
  adapt_wavelet ({f, u, temperature},
                 (double[]){1e-3, 1e-6, 1e-6, 1e-5},
                 MAXLEVEL);
#if !YGB_SOLVE_TEMPERATURE
  impose_prescribed_temperature();
#endif
  update_sigmaf();
}

event finalize (t = TEND)
{
  if (pid() == 0) {
    char name[384];
    snprintf (name, sizeof(name), "%s/ygb_summary.txt", log_dir);
    FILE * fp = fopen (name, "w");
    if (fp) {
      double mean = terminal_velocity_samples > 0 ?
        terminal_velocity_sum/terminal_velocity_samples : nodata;
      fprintf (fp,
               "U0 %.17g\nUYGB %.17g\nterminal_samples %d\n"
               "mean_U_tstar_2_to_3 %.17g\nmean_U_over_UYGB %.17g\n"
               "relative_error %.17g\n",
               U0, UYGB, terminal_velocity_samples, mean,
               mean/UYGB, (mean - UYGB)/UYGB);
      fclose (fp);
    }
    if (progress_fp) {
      fclose (progress_fp);
      progress_fp = NULL;
    }
  }
  char restart_name[320];
  snprintf (restart_name, sizeof(restart_name), "%s/ygb_final.dump",
            gfs_dir);
  dump (file = restart_name);
}
