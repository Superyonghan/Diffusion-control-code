/**
 * PRF 2021 Fig. 3(c) validation case using the paper definitions:
 * water/ethanol equal-radius droplet collision with gamma_tilde = 2.17,
 * We = 0.40, Bo = 1.3e-4 and Oh = 2.0e-2.
 *
 * Scales follow Hack et al.:
 *   length:   Rbar, the average droplet radius
 *   density:  rhobar = (rho_water + rho_ethanol)/2
 *   tension:  gamma2 = gamma_water
 *   time:     sqrt(rhobar Rbar^3/gamma_water)
 *   velocity: sqrt(gamma_water/(rhobar Rbar))
 *
 * Coalescence of two miscible droplets with
 * composition-dependent properties, diffusion and Marangoni stresses.
 *
 * Here comp = 1 is the low-surface-tension ethanol droplet and comp = 0
 * is the high-surface-tension water droplet. This matches the paper's
 * composition c: c = 0 for pure water and c = 1 for pure ethanol.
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

scalar comp[];             // composition: 1 in ethanol, 0 in water
scalar sigmaf[];           // variable surface tension field for integral.h

double Oh = 2.0e-2;        // PRF 2021 Fig. 3(c), based on water viscosity
double DeltaR = 1.0;       // R_water/R_ethanol
double rho_ratio = 1.;     // set from physical constants in main()
double mu_ratio = 1.;      // set from physical constants in main()
double rho21 = 1.;         // retained for diagnostics compatibility
double mu21 = 1.;          // retained for diagnostics compatibility
double gamma_tilde = 1.27; // (gamma_water - gamma_ethanol)/gamma_ethanol
double sigma_ratio = 1./3.17; // gamma_ethanol/gamma_water at pure endpoints
double We = 2.27;          // collisional Weber number
double Bo = 1.5e-4;        // reported but negligible in this axisymmetric setup
double Sc = 1000.;         // unused by paper-fit diffusion; retained for argv
double kstar = 1.;         // unused by paper-fit diffusion; retained for argv
double tc_ms = 1.0;        // set from Bo-derived physical time scale in main()
double TEND = 1.;          // reset in main() after t_contact is known
double DTMAX = 2.0e-3;
double neck0 = 0.01;       // pre-connected bridge radius, avoids trapped gas
double initial_gap = 0.;   // kept for argv compatibility; not used if neck0 > 0
static const double snapshot_us[] = {
  0.0, 3.5, 7.0, 10.0, 12.5, 15.0, 17.0, 20.5, 24.0, 27.0
};
#define NSNAPSHOT_US ((int) (sizeof(snapshot_us)/sizeof(snapshot_us[0])))

int MINLEVEL = 4;
int MAXLEVEL_LIQUID = 8;
int MAXLEVEL_ADAPT = 10;
int MAXLEVEL_INTERFACE = 12;
int INITLEVEL_INTERFACE = 10;
int OUTPUT_PPM = 1;

static double xs, xl, rs, rl;
static double Urel = 0., t_contact = 0.;
static const char * image_dir = "images";
static const char * output_dir = "output";

static const double rho_water_phys = 997.0;
static const double rho_ethanol_phys = 789.0;
static const double rho_air_phys = 1.2;
static const double eta_air_phys = 1.8e-5;
static const double gravity_phys = 9.81;
static double rhobar_phys = 893.0;
static double gamma_water_phys = 0.0725;
static double Rbar_phys = 35e-6;
static double tau_phys = 1e-6;
static double eta_scale_phys = 1.;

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
  rs = 1.;
  rl = DeltaR;

  if (neck0 > 0.) {
    if (neck0 >= min(rs, rl)) {
      fprintf (stderr,
               "Error: neck0=%g must be smaller than the droplet radii\n",
               neck0);
      exit (1);
    }
    xs = -sqrt(sq(rs) - sq(neck0));
    xl =  sqrt(sq(rl) - sq(neck0));
  }
  else {
    xs = -(rs + 0.5*initial_gap);
    xl =  (rl + 0.5*initial_gap);
  }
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
  return ff > 1e-12 ? clamp(cc/ff, 0., 1.) : 0.;
}

static double liquid_density (double C)
{
  C = clamp(C, 0., 1.);
  return (997.0 - 208.0*(0.660*C + 0.340*sq(C)))/rhobar_phys;
}

static double liquid_viscosity (double C)
{
  C = clamp(C, 0., 1.);
  double eta = 0.000923 + 0.00821*C - 0.0111*sq(C) + 0.00314*C*sq(C);
  return eta/eta_scale_phys;
}

static double liquid_sigma (double C)
{
  C = clamp(C, 0., 1.);
  return (0.016367 + 0.007399/(C + 0.131824))/gamma_water_phys;
}

static double liquid_diffusivity (double C)
{
  C = clamp(C, 0., 1.);
  double D = 1.25e-9*(1.0 - 2.78*C + 2.72*sq(C));
  return D*tau_phys/sq(Rbar_phys);
}

static void set_physical_scales (void)
{
  gamma_water_phys = 0.016367 + 0.007399/0.131824;
  rhobar_phys = 0.5*(rho_water_phys + rho_ethanol_phys);
  Rbar_phys = sqrt(Bo*gamma_water_phys/
                   ((rhobar_phys - rho_air_phys)*gravity_phys));
  tau_phys = sqrt(rhobar_phys*cube(Rbar_phys)/gamma_water_phys);
  eta_scale_phys = sqrt(rhobar_phys*gamma_water_phys*Rbar_phys);
  sigma_ratio = liquid_sigma(1.);
  rho_ratio = rho_air_phys/rhobar_phys;
  mu_ratio = eta_air_phys/eta_scale_phys;
  rho21 = liquid_density(0.)/liquid_density(1.);
  mu21 = liquid_viscosity(0.)/liquid_viscosity(1.);
  tc_ms = 1000.*tau_phys;
  Urel = sqrt(We);
  t_contact = (neck0 <= 0. && Urel > 0.) ? initial_gap/Urel : 0.;
  TEND = t_contact + snapshot_us[NSNAPSHOT_US - 1]*1e-6/tau_phys + 0.5*DTMAX;
}

static double extended_composition (Point point)
{
  double ff = clamp(f[], 0., 1.);
  if (ff > 1e-10)
    return composition_value (ff, comp[]);

  double csum = 0., wsum = 0.;
  foreach_neighbor(1) {
    double fn = clamp(f[], 0., 1.);
    if (fn > 1e-10) {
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
  double yprev = 0.;
  double gprev = interpolate (f, 0., yprev) - 0.5;

  for (double yy = dy; yy <= 0.4; yy += dy) {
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

int main (int argc, char * argv[])
{
  if (argc > 1) Oh                  = atof(argv[1]);
  if (argc > 2) DeltaR              = atof(argv[2]);
  if (argc > 3) rho_ratio           = atof(argv[3]);
  if (argc > 4) mu_ratio            = atof(argv[4]);
  if (argc > 5) MAXLEVEL_INTERFACE  = atoi(argv[5]);
  if (argc > 6) MAXLEVEL_LIQUID     = atoi(argv[6]);
  if (argc > 7) TEND                = atof(argv[7]);
  if (argc > 8) tc_ms               = atof(argv[8]);
  if (argc > 9) sigma_ratio         = atof(argv[9]);
  if (argc > 10) rho21              = atof(argv[10]);
  if (argc > 11) mu21               = atof(argv[11]);
  if (argc > 12) Sc                 = atof(argv[12]);
  if (argc > 13) neck0              = atof(argv[13]);
  if (argc > 14) gamma_tilde        = atof(argv[14]);
  if (argc > 15) We                 = atof(argv[15]);
  if (argc > 16) Bo                 = atof(argv[16]);
  if (argc > 17) initial_gap        = atof(argv[17]);

  set_physical_scales();

  size (7.0);
  origin (-2.5, 0.0);
  init_grid (1 << MINLEVEL);

  rho1 = liquid_density(1.);
  rho2 = rho_ratio;
  mu1 = liquid_viscosity(1.);
  mu2 = mu_ratio;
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
    // The paper reconnects interfaces once the gap is within 1% of Rbar.
    // To avoid resolving/trapping an air film, this case starts from the
    // already-reconnected geometry with a small resolved neck.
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
      comp[] = clamp(fs[], 0., f[]);
      double ff = clamp(f[], 0., 1.);
      double feth = clamp(fs[], 0., 1.);
      double fwat = clamp(fl[], 0., 1.);
      u.x[] = ff > 1e-12 ? 0.5*Urel*(feth - fwat)/ff : 0.;
      u.y[] = 0.;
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
             "# Oh=%g Delta=%g rho_g/rho_l=%g mu_g/mu_l=%g "
             "rho2/rho1=%g mu2/mu1=%g sigma2/sigma1=%g "
             "gamma_tilde=%g We=%g Urel=%g Bo=%g Sc=%g "
             "Rbar_m=%g tau_us=%g neck0_R=%g initial_gap_R=%g "
             "t_contact_nd=%g dx_min_R=%g neck_cells=%g tc_ms=%g "
             "levels=(%d,%d,%d,%d,%d) neck_target=%g "
             "rs=%g rl=%g xs=%g xl=%g center_distance=%g "
             "tangent_distance=%g gap=%g\n",
             Oh, DeltaR, rho_ratio, mu_ratio,
             rho21, mu21, sigma_ratio, gamma_tilde, We, Urel, Bo, Sc,
             Rbar_phys, 1e6*tau_phys, neck0, initial_gap, t_contact,
             L0/(1 << MAXLEVEL_INTERFACE),
             neck0/(L0/(1 << MAXLEVEL_INTERFACE)), tc_ms,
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
    theta[] = max(ff, 1e-12);
  }
  boundary ({C, theta});

  foreach_face() {
    double ff = clamp(0.5*(f[] + f[-1]), 0., 1.);
    double fl = clamp(f[], 0., 1.);
    double fr = clamp(f[-1], 0., 1.);
    double wt = fl + fr;
    double C = wt > 1e-12 ?
      (fl*composition_value (fl, comp[]) +
       fr*composition_value (fr, comp[-1]))/wt : 0.;
    Dmix.x[] = fm.x[]*ff*liquid_diffusivity(C);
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
    double muf = ff*liquid_viscosity(C) + (1. - ff)*mu_ratio;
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
  double ek = 0., c_inf = 1./(1. + DeltaR*DeltaR*DeltaR);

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

event progress (t += 1./tc_ms; t <= TEND)
{
  static FILE * fp = NULL;
  if (pid() == 0 && !fp) {
    fp = fopen ("logs/progress.log", "w");
    fprintf (fp, "# step t_nd t_ms dt_nd ncells center_distance tangent_distance gap\n");
  }
  double t_ms = t*tc_ms;
  double ncells = 0.;
  foreach (reduction(+:ncells))
    ncells += 1.;
  if (pid() == 0) {
    fprintf (fp, "%d %.12g %.6f %.12g %.0f %.12g %.12g %.12g\n",
             i, t, t_ms, dt, ncells, xl - xs, rs + rl,
             (xl - xs) - (rs + rl));
    fflush (fp);
    fprintf (stderr,
             "progress: step=%d T=%.6g t=%.3f ms dt=%.3g cells=%.0f "
             "d=%.6g target=%.6g gap=%.3g\n",
             i, t, t_ms, dt, ncells, xl - xs, rs + rl,
             (xl - xs) - (rs + rl));
  }
}

event neck_radius_log (t += 0.0025; t <= TEND)
{
  static FILE * fp = NULL;
  if (pid() == 0 && !fp) {
    fp = fopen ("logs/neck_radius.dat", "w");
    fprintf (fp, "# t_nd t_ms t_us r_neck_over_DS d_neck_over_DS R_over_Rave\n");
  }

  double rneck = neck_radius_x0();
  double rave = 0.5*(rs + rl);
  if (pid() == 0) {
    fprintf (fp, "%.12g %.6f %.3f %.12g %.12g %.12g\n",
             t, t*tc_ms, 1000.*t*tc_ms, rneck, 2.*rneck, rneck/rave);
    fflush (fp);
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

static void us_label (double us, char * label)
{
  sprintf (label, "%07.3f", us);
  for (char * c = label; *c; c++)
    if (*c == '.')
      *c = 'p';
}

static void write_snapshot (double us)
{
  char name[128], tag[32];

  us_label (us, tag);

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

    char raw[128], label[80];
    sprintf (name, "%s/comp-us%s.ppm", image_dir, tag);
    sprintf (raw, "%s/raw-us%s.ppm", image_dir, tag);
    sprintf (label, "%04.1fus", us);

    FILE * fp = NULL;
    if (pid() == 0 && !(fp = fopen (raw, "wb"))) {
      perror (raw);
      exit (1);
    }

    double xmin = xs - rs - 0.20;
    double xmax = xl + rl + 0.20;
    double ymax = 1.25*max(rs, rl);
    output_ppm (concentration, fp = fp, n = 1024, min = -1e-6, max = 1. + 1e-6,
                linear = false, map = cool_warm,
                box = {{xmin, 0.}, {xmax, ymax}});

    if (pid() == 0) {
      fclose (fp);
      annotate_ppm (raw, name, label);
    }
  }

  sprintf (name, "%s/dump-us%s", output_dir, tag);
  dump (file = name);

  sprintf (name, "%s/fields-us%s.gfs", output_dir, tag);
  output_gfs (file = name);
}

event snapshot_outputs (i++)
{
  static int next = 0;

  while (next < NSNAPSHOT_US &&
         t + 0.5*dt >= t_contact + snapshot_us[next]*1e-6/tau_phys) {
    write_snapshot (snapshot_us[next]);
    next++;
  }
}


event end (t = TEND)
{
  dump (file = "output/restart");
}
