/**
 * User-code conserved scalar H = YF + cp*(T - Tref)/q applied to the
 * Poinsot unsteady planar diffusion-flame validation (Le = 1).
 *
 * Physics:
 *   F + s O -> (1 + s) P + q,   Da -> infinity
 *   u = 0, rho = const, D_T = D_F = D_O = D_P = D
 *
 * Unlike the projection program, this code advances only the reaction-free
 * variables Z and H.  Here H is exactly the variable used by the droplet code,
 * not the alternative normalized Liñán enthalpy used in the sibling case:
 *
 *   theta = cp*(T - TO)/q,  H = YF + theta.
 *
 * YF, YO, YP and T are reconstructed algebraically from the
 * Burke--Schumann equilibrium state.  The air-stream inert fraction is kept
 * explicitly in the product reconstruction.
 *
 * At Le = 1:
 *   dZ/dt = D laplacian(Z)
 *   dH/dt = D laplacian(H)
 *
 * Build:
 *   qcc -O2 user_h_conserved_scalar_le1.c -o user_h_conserved_scalar_le1 -lm
 * Run:
 *   ./user_h_conserved_scalar_le1 LEVEL TEND DT_FACTOR
 */

#include "grid/multigrid.h"
#include "run.h"
#include "diffusion.h"
#include "output.h"

scalar Z[], H[], YF[], YO[], YP[], Temp[];
face vector diffusivity[];

const double rho_const = 1.;
const double D_const = 1.e-5;
const double cp_const = 1400.;
const double q_fuel = 50.1e6;
const double s_mass = 4.;
const double YF_stream = 1.;
const double YO_stream = 0.23;
const double TF_stream = 300.;
const double TO_stream = 600.;

int grid_level = 9;
int aspect_x = 8;
double domain_length = 0.24;
double domain_height;
double final_time = 20.;
double dt_factor = 0.1;
double S_ratio, z_st, H_fuel, eta_f;
int movie_frames = 101;
static const double profile_times[] =
  {0.1, 0.25, 0.5, 1., 2., 4., 6., 8., 10., 12., 15., 20.};
static const int profile_time_count =
  sizeof(profile_times)/sizeof(profile_times[0]);

Z[left]  = dirichlet (1.);
Z[right] = dirichlet (0.);
H[left]  = dirichlet (H_fuel);
H[right] = dirichlet (0.);

Z[top] = neumann (0.); Z[bottom] = neumann (0.);
H[top] = neumann (0.); H[bottom] = neumann (0.);

static double inverse_erf_bisection (double target)
{
  double lo = -8., hi = 8.;
  for (int k = 0; k < 120; k++) {
    double mid = 0.5*(lo + hi);
    if (erf(mid) < target)
      lo = mid;
    else
      hi = mid;
  }
  return 0.5*(lo + hi);
}

static double exact_z (double xp, double tt)
{
  if (tt <= 0.)
    return xp < 0. ? 1. : 0.;
  return 0.5*erfc (xp/(2.*sqrt(D_const*tt)));
}

static double exact_h (double xp, double tt)
{
  return H_fuel*exact_z (xp, tt);
}

static void reconstruct_state (double z, double h,
                               double * yf, double * yo, double * yp,
                               double * temperature)
{
  z = clamp (z, 0., 1.);
  double yf_hat, yo_hat;
  if (z > z_st) {
    yf_hat = (z - z_st)/(1. - z_st);
    yo_hat = 0.;
  }
  else {
    yf_hat = 0.;
    yo_hat = 1. - z/z_st;
  }

  *yf = YF_stream*yf_hat;
  *yo = YO_stream*yo_hat;

  /* Air contains an inert mass fraction 1 - YO_stream.  With the same
   * diffusivity, its conserved profile is YI = (1 - YO_stream)*(1 - Z).
   * This prevents the initial nitrogen from being misidentified as product. */
  double yi = (1. - YO_stream)*(1. - z);
  *yp = max(0., 1. - *yf - *yo - yi);

  /* User-code definition: H = YF + cp*(T - TO)/q. */
  *temperature = TO_stream + q_fuel*(h - *yf)/cp_const;
}

static void exact_fields (double xp, double tt,
                          double * z, double * h,
                          double * yf, double * yo, double * yp,
                          double * temperature)
{
  *z = exact_z (xp, tt);
  *h = exact_h (xp, tt);
  reconstruct_state (*z, *h, yf, yo, yp, temperature);
}

static void reconstruct_all (void)
{
  boundary ({Z, H});
  foreach()
    reconstruct_state (Z[], H[], &YF[], &YO[], &YP[], &Temp[]);
  boundary ({YF, YO, YP, Temp});
}

/** Write fixed-scale temperature and mixture-fraction movies.  Only the
 * highest-resolution validation run calls this function, so the lower-grid
 * convergence cases do not generate duplicate videos. */
static void write_movie_frame (const char * directory)
{
  boundary ({Z, Temp});

  double h_st = H_fuel*z_st;
  double yf_st, yo_st, yp_st, Tmax;
  reconstruct_state (z_st, h_st, &yf_st, &yo_st, &yp_st, &Tmax);
  double Tmin = min (TF_stream, TO_stream);

  char temperature_name[512], z_name[512];
  sprintf (temperature_name, "%s/temperature.mp4", directory);
  sprintf (z_name, "%s/mixture_fraction_Z.mp4", directory);

  output_ppm (Temp, file = temperature_name, n = 1024,
              min = Tmin, max = Tmax, linear = true, map = jet,
              box = {{X0, Y0},
                     {X0 + domain_length, Y0 + domain_height}},
              opt = "-r 20");
  output_ppm (Z, file = z_name, n = 1024,
              min = 0., max = 1., linear = true, map = cool_warm,
              box = {{X0, Y0},
                     {X0 + domain_length, Y0 + domain_height}},
              opt = "-r 20");
}

static double flux_prefactor (void)
{
  return YF_stream/(2.*(1. - z_st))*sqrt(D_const/pi)*exp(-sq(eta_f));
}

static double exact_flux (double tt)
{
  return tt > 0. ? flux_prefactor()/sqrt(tt) : HUGE;
}

/* Centerline fuel flux into the sheet.  The reaction sheet is the interval
 * where the two neighboring Z samples straddle Zst. */
static double numerical_sheet_flux (double * xf)
{
  double dx = domain_length/N;
  double ym = Y0 + 0.5*domain_height;
  double zl = interpolate (Z, X0 + 0.5*dx, ym);
  for (int k = 1; k < N; k++) {
    double xl = X0 + (k - 0.5)*dx;
    double xr = X0 + (k + 0.5)*dx;
    double zr = interpolate (Z, xr, ym);
    if (zl >= z_st && zr < z_st) {
      double fraction = (zl - z_st)/(zl - zr);
      *xf = xl + fraction*dx;
      return rho_const*D_const*YF_stream/(1. - z_st)*
        fabs((zr - zl)/dx);
    }
    zl = zr;
  }
  *xf = HUGE;
  return 0.;
}

typedef struct {
  double l1z, l2z, l1h, l2h;
  double l1f, l2f, l1o, l2o, l1p, l2p, l1t, l2t;
  double transverse_max;
} Errors;

static Errors centerline_errors (double tt)
{
  boundary ({Z, H, YF, YO, YP, Temp});
  double dx = domain_length/N;
  double ym = Y0 + 0.5*domain_height;
  double l1z=0.,l2z=0.,l1h=0.,l2h=0.;
  double l1f=0.,l2f=0.,l1o=0.,l2o=0.,l1p=0.,l2p=0.,l1t=0.,l2t=0.;

  for (int k = 0; k < N; k++) {
    double xp = X0 + (k + 0.5)*dx;
    double az,ah,af,ao,ap,at;
    exact_fields (xp,tt,&az,&ah,&af,&ao,&ap,&at);
    double nz=interpolate(Z,xp,ym), nh=interpolate(H,xp,ym);
    double nf=interpolate(YF,xp,ym), no=interpolate(YO,xp,ym);
    double np=interpolate(YP,xp,ym), nt=interpolate(Temp,xp,ym);
    l1z+=fabs(nz-az)*dx; l2z+=sq(nz-az)*dx;
    l1h+=fabs(nh-ah)*dx; l2h+=sq(nh-ah)*dx;
    l1f+=fabs(nf-af)*dx; l2f+=sq(nf-af)*dx;
    l1o+=fabs(no-ao)*dx; l2o+=sq(no-ao)*dx;
    l1p+=fabs(np-ap)*dx; l2p+=sq(np-ap)*dx;
    l1t+=fabs(nt-at)*dx; l2t+=sq(nt-at)*dx;
  }

  double transverse_max=0.;
  foreach (reduction(max:transverse_max)) {
    double nz=interpolate(Z,x,ym), nh=interpolate(H,x,ym);
    transverse_max=max(transverse_max,max(fabs(Z[]-nz),fabs(H[]-nh)));
  }

  Errors e={l1z,sqrt(l2z),l1h,sqrt(l2h),
            l1f,sqrt(l2f),l1o,sqrt(l2o),l1p,sqrt(l2p),
            l1t,sqrt(l2t),transverse_max};
  return e;
}

static double numerical_reacted_fuel (void)
{
  double product=0.;
  foreach (reduction(+:product))
    product += rho_const*YP[]*dv();
  return product/(domain_height*(1. + s_mass));
}

static void write_centerline_file (const char * directory,
                                   const char * filename, double tt)
{
  char name[512];
  sprintf (name, "%s/%s", directory, filename);
  FILE * fp=fopen(name,"w");
  if (!fp) { perror(name); exit(1); }
  fprintf(fp,"# x eta Z_num Z_exact H_num H_exact YF_num YF_exact "
          "YO_num YO_exact YP_num YP_exact T_num_K T_exact_K\n");
  double dx=domain_length/N, ym=Y0+0.5*domain_height;
  for (int k=0;k<N;k++) {
    double xp=X0+(k+0.5)*dx,az,ah,af,ao,ap,at;
    exact_fields(xp,tt,&az,&ah,&af,&ao,&ap,&at);
    fprintf(fp,"%.15g %.15g %.15g %.15g %.15g %.15g %.15g %.15g "
            "%.15g %.15g %.15g %.15g %.15g %.15g\n",
            xp,xp/(2.*sqrt(D_const*tt)),
            interpolate(Z,xp,ym),az,interpolate(H,xp,ym),ah,
            interpolate(YF,xp,ym),af,interpolate(YO,xp,ym),ao,
            interpolate(YP,xp,ym),ap,interpolate(Temp,xp,ym),at);
  }
  fclose(fp);
}

static void write_centerline (const char * directory, double tt)
{
  write_centerline_file (directory, "centerline.dat", tt);
}

static void write_time_profile (const char * directory, double tt)
{
  char subdirectory[512], filename[128];
  sprintf (subdirectory, "%s/time_profiles", directory);
  sprintf (filename, "centerline_t%05dms.dat", (int)lround(1000.*tt));
  write_centerline_file (subdirectory, filename, tt);
}

static void write_fields (const char * directory, double tt)
{
  char name[512];
  sprintf (name, "%s/fields_2d.dat", directory);
  FILE * fp=fopen(name,"w");
  if (!fp) { perror(name); exit(1); }
  fprintf(fp,"# x y Z_num H_num YF_num YO_num YP_num T_num_K "
          "Z_exact H_exact YF_exact YO_exact YP_exact T_exact_K\n");
  foreach() {
    double az,ah,af,ao,ap,at;
    exact_fields(x,tt,&az,&ah,&af,&ao,&ap,&at);
    fprintf(fp,"%.15g %.15g %.15g %.15g %.15g %.15g %.15g %.15g "
            "%.15g %.15g %.15g %.15g %.15g %.15g\n",
            x,y,Z[],H[],YF[],YO[],YP[],Temp[],
            az,ah,af,ao,ap,at);
  }
  fclose(fp);
}

int main (int argc, char ** argv)
{
  if (argc>1) grid_level=atoi(argv[1]);
  if (argc>2) final_time=atof(argv[2]);
  if (argc>3) dt_factor=atof(argv[3]);
  if (grid_level<5 || final_time<=0. || dt_factor<=0.) {
    fprintf(stderr,"usage: %s LEVEL(>=5) TEND DT_FACTOR\n",argv[0]);
    return 2;
  }

  S_ratio=s_mass*YF_stream/YO_stream;
  z_st=1./(1.+S_ratio);
  H_fuel=YF_stream+cp_const*(TF_stream-TO_stream)/q_fuel;
  eta_f=inverse_erf_bisection(1.-2.*z_st);

  domain_height=domain_length/aspect_x;
  dimensions(nx=aspect_x,ny=1);
  size(domain_length);
  origin(-0.5*domain_length,-0.5*domain_height);
  init_grid(1<<grid_level);
  TOLERANCE=1.e-10;
  NITERMAX=120;

  foreach_face()
    diffusivity.x[]=D_const;
  boundary((scalar *){diffusivity});

  foreach() {
    Z[]=x<0. ? 1. : 0.;
    H[]=x<0. ? H_fuel : 0.;
  }
  boundary({Z,H});
  reconstruct_all();

  char directory[256],command[384],name[512];
  sprintf(directory,"results/user_h_ch4_air_N%04d",N);
  sprintf(command,"mkdir -p %s",directory);
  if (system(command)!=0) {
    fprintf(stderr,"cannot create %s\n",directory);
    return 1;
  }
  sprintf(command,"mkdir -p %s/time_profiles",directory);
  if (system(command)!=0) {
    fprintf(stderr,"cannot create %s/time_profiles\n",directory);
    return 1;
  }
  sprintf(name,"%s/history.dat",directory);
  FILE * history=fopen(name,"w");
  if (!history) { perror(name); return 1; }
  fprintf(history,"# step t dt xf_num xf_exact J_num J_exact "
          "reacted_num reacted_exact heat_release_num_J_per_m2 "
          "heat_release_exact_J_per_m2 max_YFYO\n");

  double dx=domain_length/N;
  double dt_nominal=dt_factor*sq(dx)/D_const;
  double time_now=0.;
  bool write_movies = grid_level == 9;
  double movie_dt = final_time/(movie_frames - 1.);
  double next_movie_time = 0.;
  if (write_movies) {
    write_movie_frame(directory);
    next_movie_time += movie_dt;
  }
  int profile_index = 0;
  int step=0;
  while(time_now<final_time-1.e-14*max(final_time,1.)) {
    double dt_step=min(dt_nominal,final_time-time_now);
    if (profile_index < profile_time_count &&
        profile_times[profile_index] <= final_time &&
        profile_times[profile_index] > time_now + 1.e-14)
      dt_step=min(dt_step,profile_times[profile_index]-time_now);
    diffusion(Z,dt_step,diffusivity);
    diffusion(H,dt_step,diffusivity);
    time_now+=dt_step;
    step++;
    reconstruct_all();

    while (profile_index < profile_time_count &&
           profile_times[profile_index] <= final_time &&
           time_now >= profile_times[profile_index] -
           1.e-12*max(1.,profile_times[profile_index])) {
      write_time_profile(directory,profile_times[profile_index]);
      profile_index++;
    }

    if (write_movies)
      while (next_movie_time <= final_time + 1.e-14 &&
             time_now >= next_movie_time - 1.e-14) {
        write_movie_frame(directory);
        next_movie_time += movie_dt;
      }

    double xf_num,J_num=numerical_sheet_flux(&xf_num);
    double reacted_num=numerical_reacted_fuel();
    double reacted_exact=2.*flux_prefactor()*sqrt(time_now);
    double overlap=0.;
    foreach(reduction(max:overlap))
      overlap=max(overlap,YF[]*YO[]);
    fprintf(history,"%d %.15g %.15g %.15g %.15g %.15g %.15g "
            "%.15g %.15g %.15g %.15g %.15g\n",
            step,time_now,dt_step,xf_num,
            2.*eta_f*sqrt(D_const*time_now),J_num,exact_flux(time_now),
            reacted_num,reacted_exact,q_fuel*reacted_num,
            q_fuel*reacted_exact,overlap);
  }
  fclose(history);

  write_centerline(directory,time_now);
  write_fields(directory,time_now);
  Errors e=centerline_errors(time_now);
  double xf_num,J_num=numerical_sheet_flux(&xf_num);
  double reacted_num=numerical_reacted_fuel();
  double reacted_exact=2.*flux_prefactor()*sqrt(time_now);
  double final_overlap=0.;
  foreach(reduction(max:final_overlap))
    final_overlap=max(final_overlap,YF[]*YO[]);

  sprintf(name,"%s/summary.dat",directory);
  FILE * fp=fopen(name,"w");
  if (!fp) { perror(name); return 1; }
  fprintf(fp,"# level Nx Ny dx t S zst Hfuel eta_f xf_num xf_exact "
          "J_num J_exact J_rel reacted_num reacted_exact reacted_rel "
          "heat_num_J_per_m2 heat_exact_J_per_m2 "
          "L1_Z L2_Z L1_H L2_H L1_YF L2_YF L1_YO L2_YO "
          "L1_YP L2_YP L1_T L2_T transverse_max max_YFYO\n");
  fprintf(fp,"%d %d %d %.15g %.15g %.15g %.15g %.15g %.15g "
          "%.15g %.15g %.15g %.15g %.15g %.15g %.15g %.15g "
          "%.15g %.15g %.15g %.15g %.15g %.15g %.15g %.15g "
          "%.15g %.15g %.15g %.15g %.15g %.15g %.15g %.15g\n",
          grid_level,N,N/aspect_x,dx,time_now,S_ratio,z_st,H_fuel,eta_f,
          xf_num,2.*eta_f*sqrt(D_const*time_now),
          J_num,exact_flux(time_now),(J_num-exact_flux(time_now))/exact_flux(time_now),
          reacted_num,reacted_exact,(reacted_num-reacted_exact)/reacted_exact,
          q_fuel*reacted_num,q_fuel*reacted_exact,
          e.l1z,e.l2z,e.l1h,e.l2h,e.l1f,e.l2f,e.l1o,e.l2o,
          e.l1p,e.l2p,e.l1t,e.l2t,e.transverse_max,final_overlap);
  fclose(fp);

  fprintf(stderr,
    "User-H conserved-scalar case N=%d x %d t=%g Zst=%.8g\n"
    "  sheet x: numerical=%.8g exact=%.8g m\n"
    "  fuel flux: numerical=%.8g exact=%.8g kg/(m2 s), rel=%+.3e\n"
    "  reacted fuel: numerical=%.8g exact=%.8g kg/m2, rel=%+.3e\n"
    "  L1: Z=%.3e H=%.3e YF=%.3e YO=%.3e YP=%.3e T=%.3e\n",
    N,N/aspect_x,time_now,z_st,xf_num,
    2.*eta_f*sqrt(D_const*time_now),J_num,exact_flux(time_now),
    (J_num-exact_flux(time_now))/exact_flux(time_now),
    reacted_num,reacted_exact,(reacted_num-reacted_exact)/reacted_exact,
    e.l1z,e.l1h,e.l1f,e.l1o,e.l1p,e.l1t);
  /* The custom time loop bypasses Basilisk run(); this closes the movie
   * encoder pipes and writes the MP4 trailers. */
  free_solver();
  return 0;
}
