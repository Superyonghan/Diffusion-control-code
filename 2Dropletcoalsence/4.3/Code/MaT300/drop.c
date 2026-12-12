/**
 * Section 4.3, MaT300. Stationary, equal-size TMEDA/WFNA droplets.
 * Axisymmetric CLSVOF, conserved Z and H, infinite-rate liquid chemistry.
 * The reference Weber number sets units only when the physical We is zero.
 * Run from this directory with sbatch run.sh.
 */

#define CASE_SECTION "4.3"
#define CASE_SIGMA_RATIO 1.0
#define CASE_MAT 300.0
#define CASE_TF0_K 318.0
#define CASE_TO0_K 298.0

#include "axi.h"
#include "navier-stokes/centered.h"
#include "two-phase-clsvof.h"
#include "integral.h"
#include "diffusion.h"
#include "output.h"
#include "tag.h"
#include "view.h"

#define F_ERR 1e-12

scalar comp[];              // f*C: passive small-droplet-origin marker (not a species)
scalar Zmix[];              // f*Z: transported reaction-invariant mixture fraction
scalar htotal[];            // f*[cp(T-T0)/qF+YF]: reduced total enthalpy
scalar YF[];                // f*Y_F: algebraically reconstructed diagnostic
scalar YO[];                // f*Y_O: algebraically reconstructed diagnostic
scalar temp[];              // f*T: algebraically reconstructed diagnostic
scalar omega_dt[];          // zero: local delta-sheet rate is not grid-resolved
scalar temperature[];       // diagnostic temperature field in K for output
scalar sigmaf[];            // variable surface tension field for integral.h
scalar mixture_fraction_vis[]; // visualization-only conserved mixture fraction Z
scalar temperature_vis[];   // visualization-only liquid temperature field

/* Physical inputs. Oxidizer properties define the reference scales. */
double We = 0.0;                    // physical collision Weber number
int ENERGY_MATCH_CONSTANT_DENSITY = 0; // irrelevant when both droplets are stationary
double We_reference = 60.9;         // preserves the original numerical unit system
double We_solver;                   // Weber number actually used by the solver
double collision_energy_factor;    // We_solver/We
double collision_energy_ratio;     // K_solver/K_real for the initialized pair
double Oh_input = 1.00e-2;          // match the We_0 reference, based on D_O
double DeltaR = 1.00;               // equal-size droplets: D_O = D_F

/* Solutal Marangoni is active when either sigma ratio differs from one. */
double sigmaF_over_sigmaO = CASE_SIGMA_RATIO; // sigma_F/sigma_O
double sigmaP_over_sigmaO = 1.0; // sigma_P/sigma_O
double rhoF_experiment_over_rhoO = 0.5166666667; // experimental energy mapping
double rhoF_over_rhoO = 1.0;              // model constant liquid density
double rhoP_over_rhoO = 1.0;              // constant liquid density
double muF_over_muO = 1.0;                // constant liquid viscosity
double muP_over_muO = 1.0;                // constant liquid viscosity

double DO_phys = 1.45e-3;           // m, WFNA diameter
double rhoO_phys = 1.50e3;          // kg/m^3, WFNA reference density
double sigmaO_phys = 5.86e-2;       // N/m, WFNA reference surface tension
double cpO_phys = 1.75e3;           // J/(kg K), common liquid value
double kO_phys = 0.35;              // W/(m K), common liquid value
double cpF_phys = 1.75e3;           // J/(kg K), set equal to cpO
double kF_phys = 0.35;              // W/(m K), set equal to kO
double cpP_phys = 1.75e3;           // J/(kg K), set equal to cpO
double kP_phys = 0.35;              // W/(m K), set equal to kO
double rhoG_phys = 3.00;            // kg/m^3, rho_g/rho_l = 1/500 as in We_0
double muG_phys = 1.80e-5;          // Pa s, ambient gas

double D_phys = 1.0e-9;             // m^2/s, D_F=D_O
double stoich_s = 1.0;              // simplified 1:1 oxidizer/fuel mass ratio
// Effective sensible heat excludes evaporation, decomposition and gas-phase losses.
double qF_phys = 5.0e5;            // J/kg reacted model fuel
double MaT_input = CASE_MAT;        // primary sweep parameter
// This is the Ma_T definition's temperature scale, not the initial temperature difference.
double DeltaT_Ma_phys = 1.0;       // K, same definition as the manuscript
double gammaT_phys;               // derived N/(m K): Ma_T*mu_O*alpha_O/(D_O*DeltaT_Ma)
double T0_phys = 298.0;            // K, ambient/reference temperature
// Section 4.3: identical initial temperature difference in all MaT cases.
double TF0_phys = CASE_TF0_K;      // K, initial pure-fuel stream
double TO0_phys = CASE_TO0_K;      // K, initial pure-oxidizer stream
double Tref_phys = 1.0;            // K; code stores absolute T/Tref numerically in K

/* Derived liquid properties. */
double rhoF_phys, rhoP_phys;
double muO_phys, muF_phys, muP_phys;
double sigmaF_phys, sigmaP_phys;
double Oh;

double D_code;                     // D_phys/(U_rel,solver*D_O)
double uref_phys, uref_experiment_phys, tref_phys;
double pref_phys, muref_phys, sigma_scale_phys;
double rhoG_code, muG_code;
double gammaT_code;                // gammaT*Tref/(rho_O*U_rel^2*D_O)
double LeO;                        // alpha_O/D, diagnostic; not forced to unity
double sigma_floor = 1.0e-8;       // nondimensional lower bound
double temperature_adapt_tol = 1.0; // K, wavelet tolerance for temp = f*T
double temperature_interface_f_threshold = 1e-3;
double temperature_max_f_threshold = 0.5;
double reaction_f_threshold = 1e-6;
int VALIDATION_MODE = 0;
double ignition_deltaT_threshold = 50.; // K, liquid thermal-trigger surrogate

double RF, RO = 0.5;         // radii nondimensionalised by D_O
double Urel = 0.;            // no imposed collision velocity for We = 0
double initial_gap = 0.;     // tangent droplets; numerical bridge comes from fS + fL
double x_small, x_large;
double v_small, v_large;
double contact_time;

double TEND_STAR = 15.0;     // covers Zhang IDTs up to about 47 ms
double TEND;
double DTMAX = 5.0e-4;
double dtout_mixing = 1.0e-2;
double dtout_movie = 2.0e-2;
double dtout_snapshot_star = 0.5;
double dtout_progress = 1.0e-2;

// Match the projection case. Filter-induced inventory changes are diagnosed
// separately and validation mode still disables the filter.
int FILTER_NUMERICAL_BUBBLES = 1;
int filter_interval = 10;
double filter_f_threshold = 1e-3;
double filter_min_liquid_volume = 2e-4;
double filter_min_gas_volume = 2e-3;

int MINLEVEL = 5;
int MAXLEVEL_LIQUID = 9;
int MAXLEVEL_INTERFACE = 11;
int MAXLEVEL_ADAPT = 11;

static double cumulative_reacted_fuel_mass = 0.;
static double cumulative_reacted_fuel_amount = 0.;
static double product_derived_reacted_fuel_amount = 0.;
static double cumulative_species_bound_correction = 0.;
static double cumulative_filter_Z_change = 0.;
static double cumulative_filter_enthalpy_change = 0.;
static double cumulative_filter_product_change = 0.;
static double initial_fuel_mass = 0.;
static double initial_oxidizer_mass = 0.;
static double initial_product_mass = 0.;
static double initial_total_enthalpy_inventory = 0.;
static double reacted_fuel_mass_step = 0.;
static double cumulative_enthalpy_transport_error = 0.;
static double max_enthalpy_transport_error = 0.;
static bool ignition_detected = false;
static double ignition_time_code = -1.;

u.n[left]   = neumann(0.);
u.t[left]   = neumann(0.);
p[left]     = neumann(0.);
pf[left]    = neumann(0.);

u.n[right]  = neumann(0.);
u.t[right]  = neumann(0.);
p[right]    = neumann(0.);
pf[right]   = neumann(0.);

u.n[top]    = neumann(0.);
u.t[top]    = neumann(0.);
p[top]      = neumann(0.);
pf[top]     = neumann(0.);

// y = 0 is the axis of symmetry.
u.n[bottom] = neumann(0.);
u.t[bottom] = neumann(0.);

static double tosc_code (void)
{
  // Zhang: t_osc=sqrt(rho_O*R_O^3/sigma_O), divided by D_O/U_rel,solver.
  return sqrt(We_solver/8.);
}

static double T_star (double tt)
{
  return (tt - contact_time)/tosc_code();
}

static void apply_user_parameters (void)
{
  rhoF_phys = rhoF_over_rhoO*rhoO_phys;
  rhoP_phys = rhoP_over_rhoO*rhoO_phys;
  sigmaF_phys = sigmaF_over_sigmaO*sigmaO_phys;
  sigmaP_phys = sigmaP_over_sigmaO*sigmaO_phys;
  muO_phys = Oh_input*sqrt(rhoO_phys*sigmaO_phys*DO_phys);
  muF_phys = muF_over_muO*muO_phys;
  muP_phys = muP_over_muO*muO_phys;
  double alphaO_phys = kO_phys/(rhoO_phys*cpO_phys);
  gammaT_phys = MaT_input*muO_phys*alphaO_phys/(DO_phys*DeltaT_Ma_phys);

  // Match the reference collision energy using the reduced masses.
  double beta = 1./cube(DeltaR);
  collision_energy_factor = rhoF_experiment_over_rhoO*(1. + beta)/
    (1. + rhoF_experiment_over_rhoO*beta);
  if (We > 0.)
    We_solver = ENERGY_MATCH_CONSTANT_DENSITY ?
      We*collision_energy_factor : We;
  else {
    // There is no collision velocity, but retaining the original reference
    // scale keeps all dimensional-to-code conversions and DTMAX unchanged.
    // We_solver is only a nondimensionalisation parameter in this branch.
    We_solver = We_reference*collision_energy_factor;
  }

  // Reduced masses with rho_O*V_O factored out.
  double mu_real = rhoF_experiment_over_rhoO*beta/
    (1. + rhoF_experiment_over_rhoO*beta);
  double mu_solver = beta/(1. + beta);
  collision_energy_ratio = We > 0. ?
    mu_solver*(We_solver/We)/mu_real : 1.;
}

static void set_physical_units (void)
{
  uref_experiment_phys = We > 0. ?
    sqrt(We*sigmaO_phys/(rhoO_phys*DO_phys)) : 0.;
  uref_phys = sqrt(We_solver*sigmaO_phys/(rhoO_phys*DO_phys));
  tref_phys = DO_phys/uref_phys;
  pref_phys = rhoO_phys*sq(uref_phys);
  muref_phys = rhoO_phys*uref_phys*DO_phys;
  sigma_scale_phys = pref_phys*DO_phys; // = We_solver*sigmaO_phys
  D_code = D_phys/(uref_phys*DO_phys);
  rhoG_code = rhoG_phys/rhoO_phys;
  muG_code = muG_phys/muref_phys;
  gammaT_code = gammaT_phys*Tref_phys/sigma_scale_phys;
  Oh = muO_phys/sqrt(rhoO_phys*sigmaO_phys*DO_phys);
  LeO = (kO_phys/(rhoO_phys*cpO_phys))/D_phys;
}

static void set_case_parameters (void)
{
  RF = RO/DeltaR;

  // Centre-of-mass placement used by the reference We=0 coalescence case.
  double mS = cube(RF), mL = cube(RO);
  v_small =  Urel*mL/(mS + mL);
  v_large = -Urel*mS/(mS + mL);

  double sep = RF + RO + initial_gap;
  x_small = -mL/(mS + mL)*sep;
  x_large =  mS/(mS + mL)*sep;
  contact_time = Urel > 0. ? initial_gap/Urel : 0.;
  TEND = contact_time + TEND_STAR*tosc_code();
}

static double phi_small (double xp, double yp)
{
  return sq(RF) - sq(xp - x_small) - sq(yp);
}

static double phi_large (double xp, double yp)
{
  return sq(RO) - sq(xp - x_large) - sq(yp);
}

static double drop_distance (double xp, double yp)
{
  double ds = sqrt(sq(xp - x_small) + sq(yp)) - RF;
  double dl = sqrt(sq(xp - x_large) + sq(yp)) - RO;
  return - min(ds, dl);
}

static bool near_drop_surface (double xp, double yp, double width)
{
  double ds = fabs(sqrt(sq(xp - x_small) + sq(yp)) - RF);
  double dl = fabs(sqrt(sq(xp - x_large) + sq(yp)) - RO);
  return ds < width || dl < width;
}

static bool in_drop_interior (double xp, double yp, double margin)
{
  double ds = sqrt(sq(xp - x_small) + sq(yp));
  double dl = sqrt(sq(xp - x_large) + sq(yp));
  return ds < RF + margin || dl < RO + margin;
}

#include "chemistry.h"
#include "diagnostics.h"
#include "filter.h"

int main (int argc, char * argv[])
{
  // argv: level TEND_STAR gap filter_gas filter_interval We_exp Delta qF_eff[J/kg]
  //       D[m2/s] MaT[dimensionless] T0[K] ignition_deltaT[K]
  //       temperature_adapt_tol[K] validation_mode energy_match[0|1]
  // Inspect the actual compiled case without allocating a grid or advancing time.
  int print_parameters = argc == 2 && !strcmp(argv[1], "--print-parameters");
  if (!print_parameters) {
    if (argc > 1) MAXLEVEL_INTERFACE = atoi(argv[1]);
    if (argc > 2) TEND_STAR          = atof(argv[2]);
    if (argc > 3) initial_gap        = atof(argv[3]);
    if (argc > 4) filter_min_gas_volume = atof(argv[4]);
    if (argc > 5) filter_interval = atoi(argv[5]);
    if (argc > 6) We = atof(argv[6]);
    if (argc > 7) DeltaR = atof(argv[7]);
    if (argc > 8) qF_phys = atof(argv[8]);
    if (argc > 9) D_phys = atof(argv[9]);
    if (argc > 10) MaT_input = atof(argv[10]);
    if (argc > 11) T0_phys = atof(argv[11]);
    if (argc > 12) ignition_deltaT_threshold = atof(argv[12]);
    if (argc > 13) temperature_adapt_tol = atof(argv[13]);
    if (argc > 14) VALIDATION_MODE = atoi(argv[14]);
    if (argc > 15) ENERGY_MATCH_CONSTANT_DENSITY = atoi(argv[15]);
  }
  if (!isfinite(TF0_phys) || !isfinite(TO0_phys) ||
      TF0_phys <= 0. || TO0_phys <= 0.) {
    fprintf(stderr, "Initial stream temperatures must be finite and positive.\n");
    return 2;
  }
  if (!isfinite(MaT_input) || MaT_input < 0.) {
    fprintf(stderr, "MaT must be finite and non-negative.\n");
    return 2;
  }

  MAXLEVEL_ADAPT = MAXLEVEL_INTERFACE;
  apply_user_parameters();
  set_physical_units();
  set_case_parameters();
  double actual_MaT = gammaT_phys*DO_phys*DeltaT_Ma_phys/
    (muO_phys*(kO_phys/(rhoO_phys*cpO_phys)));
  if (print_parameters) {
    if (pid() == 0)
      printf("{\"section\":\"%s\",\"sigma_star\":%.17g,"
             "\"MaT_input\":%.17g,\"MaT_actual\":%.17g,"
             "\"gammaT_N_per_m_K\":%.17g,\"Oh\":%.17g,"
             "\"mu_Pa_s\":%.17g,\"alpha_m2_s\":%.17g,"
             "\"D_m2_s\":%.17g,\"qF_J_kg\":%.17g,"
             "\"We\":%.17g,\"size_ratio\":%.17g,"
             "\"T0_K\":%.17g,\"DeltaT0_K\":%.17g,"
             "\"TEND_STAR\":%.17g,\"MAXLEVEL\":%d}\n",
             CASE_SECTION, sigmaF_over_sigmaO, MaT_input, actual_MaT,
             gammaT_phys, Oh, muO_phys, kO_phys/(rhoO_phys*cpO_phys),
             D_phys, qF_phys, We, DeltaR, T0_phys,
             TF0_phys - TO0_phys, TEND_STAR, MAXLEVEL_INTERFACE);
    return 0;
  }
  if (pid() == 0)
    fprintf(stderr, "# MaT sweep section=%s sigma_star=%g MaT_input=%.12g "
            "MaT_actual=%.12g gammaT=%.12g N/(m K) "
            "DeltaT_Ma=%g K DeltaT0=%g K Oh=%g\n",
            CASE_SECTION, sigmaF_over_sigmaO, MaT_input, actual_MaT,
            gammaT_phys, DeltaT_Ma_phys, TF0_phys - TO0_phys, Oh);

  if (VALIDATION_MODE) {
    // Uniform, motionless, single-liquid diffusion/reaction verification.
    MINLEVEL = min(MAXLEVEL_INTERFACE, 8);
    MAXLEVEL_LIQUID = MAXLEVEL_INTERFACE = MAXLEVEL_ADAPT = MINLEVEL;
    TEND = TEND_STAR;
    contact_time = 0.;
    FILTER_NUMERICAL_BUBBLES = 0;
    stokes = true;
  }

  size (10.);
  origin (-5., 0.);
  init_grid (1 << MINLEVEL);

  rho1 = 1.0;
  rho2 = rhoG_code;
  mu1 = muO_phys/muref_phys;
  mu2 = muG_code;
  d.sigmaf = sigmaf;
  // comp tracks liquid origin. Zmix and htotal determine species and temperature.
  f.tracers = {comp, Zmix, htotal};
  comp.gradient = minmod2;
  Zmix.gradient = zero;
  // Both conserved scalars use the same VOF reconstruction.
  htotal.gradient = zero;

  CFL = 0.25;
  DT = DTMAX;

  if (pid() == 0)
    system ("mkdir -p output images logs");

  run();
}

static void initialize_liquid_state (void)
{
  boundary ({d, f, comp, Zmix, htotal, omega_dt, u});
  reconstruct_conserved_fields();
  update_temperature_field();
  update_sigmaf();
  ChemistryDiagnostics q = chemistry_diagnostics();
  initial_fuel_mass = q.MF;
  initial_oxidizer_mass = q.MO;
  initial_product_mass = q.MP;
  initial_total_enthalpy_inventory = total_enthalpy_inventory();
}

event init (t = 0)
{
  if (VALIDATION_MODE) {
    foreach() {
      f[] = 1.;
      d[] = L0;
      comp[] = x < 0. ? 1. : 0.;
      Zmix[] = x < 0. ? 1. : 0.;
      htotal[] = x < 0. ? 1. : 0.;
      omega_dt[] = 0.;
      u.x[] = u.y[] = 0.;
    }
    initialize_liquid_state();
    return 0;
  }

  refine (in_drop_interior (x, y, 0.025) && level < MAXLEVEL_LIQUID);
  refine (near_drop_surface (x, y, 0.01) && level < MAXLEVEL_INTERFACE);

  // Superpose the two tangent VOF fields to form a grid-resolved bridge (Sun et al.).
  scalar fs[], fl[];
  fraction (fs, phi_small (x, y));
  fraction (fl, phi_large (x, y));

  // Include both chemical and sensible enthalpy at the initial stream temperatures.
  const double HF0 = conserved_enthalpy_from_state(1., 0., TF0_phys);
  const double HO0 = conserved_enthalpy_from_state(0., 1., TO0_phys);

  foreach() {
    double fS = clamp(fs[], 0., 1.);
    double fL = clamp(fl[], 0., 1.);
    double ff = clamp(fS + fL, 0., 1.);
    f[] = ff;
    d[] = drop_distance (x, y);

    // Small droplet: pure fuel at TF0. Large droplet: pure oxidizer at TO0.
    comp[] = fS;
    Zmix[] = fS;
    htotal[] = fS*HF0 + fL*HO0;
    omega_dt[] = 0.;
    u.x[] = ff > F_ERR ?
      (fS*v_small + fL*v_large)/max(ff, F_ERR) : 0.;
    u.y[] = 0.;
  }
  initialize_liquid_state();
}

event logfile (i = 0)
{
  write_run_header();
}

event tracer_diffusion (i++)
{
  diffuse_liquid_scalars();

  // The zero-thickness local rate is not represented on the grid. Integrated
  // reacted fuel is obtained from the algebraic product inventory.
  ChemistryDiagnostics qstate = chemistry_diagnostics();
  double reacted_now = max(0.,
    (qstate.MP - initial_product_mass - cumulative_filter_product_change)/
    (1. + stoich_s));
  product_derived_reacted_fuel_amount = reacted_now;
  reacted_fuel_mass_step =
    max(0., reacted_now - cumulative_reacted_fuel_amount);
  cumulative_reacted_fuel_amount =
    max(cumulative_reacted_fuel_amount, reacted_now);
  cumulative_reacted_fuel_mass = cumulative_reacted_fuel_amount;
  update_temperature_field();
  update_sigmaf();

  double Tmax_step = max_liquid_temperature();
  if (!ignition_detected && Tmax_step >= T0_phys + ignition_deltaT_threshold) {
    ignition_detected = true;
    ignition_time_code = t;
    if (pid() == 0)
      fprintf (stderr,
               "liquid thermal-trigger surrogate: t=%g, delay=%g s, Tmax=%g K\n",
               t, (t - contact_time)*tref_phys, Tmax_step);
  }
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
    double yf = wt > 1e-12 ?
      (fl*species_value(fl, YF[]) + fr*species_value(fr, YF[-1]))/wt : 0.;
    double yo = wt > 1e-12 ?
      (fl*species_value(fl, YO[]) + fr*species_value(fr, YO[-1]))/wt : 0.;
    double rhof = ff + (1. - ff)*rhoG_code;
    double muf = ff*liquid_viscosity(yf, yo) + (1. - ff)*muG_code;
    alphav.x[] = fm.x[]/rhof;
    muv.x[] = fm.x[]*muf;
  }

  foreach() {
    double ff = clamp(f[], 0., 1.);
    rho[] = cm[]*(ff + (1. - ff)*rhoG_code);
  }
  boundary ({rho});
  update_sigmaf();
}

event mixing_output (t += dtout_mixing; t <= TEND)
{
  if (!VALIDATION_MODE) {
    write_mixing_sample (i);
    write_sigma_monitor (i);
  }
}

event chemistry_output (t += dtout_progress; t <= TEND)
{
  write_chemistry_sample (i);
  write_reaction_heat_sample (i);
}

event movie (i++)
{
  if (VALIDATION_MODE)
    return 0;
  static int next = 0;
  while (t + 0.5*dt >= next*dtout_movie &&
         next*dtout_movie <= TEND + 1e-12) {
    render_view (298., 450.);
    save (movie_name_T450);
    render_view (298., 320.);
    save (movie_name_T320);
    next++;
  }
}

event snapshots (i++)
{
  if (VALIDATION_MODE)
    return 0;
  static int next = 0;
  while (next*dtout_snapshot_star <= TEND_STAR + 1e-12) {
    double tstar = next*dtout_snapshot_star;
    double tout = contact_time + tstar*tosc_code();
    if (t + 0.5*dt < tout)
      break;

    int tstar10 = (int) round(10.*tstar);
    char name[256], stamp[32];
    sprintf (stamp, "%03dp%d", tstar10/10, tstar10%10);
    update_temperature_field();
    sprintf (name, "images/zhang2016_tmeda_wfna_tstar%s.ppm", stamp);
    render_view (T0_phys, 400.);
    save (name);
    sprintf (name, "output/zhang2016_tmeda_wfna_tstar%s.gfs", stamp);
    output_gfs (file = name);
    next++;
  }
}

event progress (t += dtout_progress; t <= TEND)
{
  write_progress (i);
}

event adapt (i++)
{
  if (VALIDATION_MODE)
    return 0;

  // Use the same physical-field refinement criteria as the projection case,
  // so differences are not caused by the two methods selecting different
  // adaptive meshes. Zmix and htotal are still prolonged/restricted as the
  // transported VOF tracers when the grid changes.
  reconstruct_conserved_fields();
  adapt_wavelet ({f, comp, YF, YO, temp, u},
                 (double[]){5e-4, 5e-4, 5e-4, 5e-4,
                            temperature_adapt_tol, 2e-3, 2e-3},
                 MAXLEVEL_ADAPT, MINLEVEL);

  foreach() {
    double ff = clamp(f[], 0., 1.);
    comp[] = ff > F_ERR ? clamp(comp[], 0., ff) : 0.;
    if (ff <= F_ERR)
      Zmix[] = htotal[] = 0.;
  }
  boundary ({comp, Zmix, htotal});
  enforce_species_bounds ("post-adapt");
  update_temperature_field();
  update_sigmaf();
}

event numerical_filter (i += filter_interval)
{
  if (FILTER_NUMERICAL_BUBBLES)
    filter_phase_islands();
}

event end (t = TEND)
{
  finish_run();
}
