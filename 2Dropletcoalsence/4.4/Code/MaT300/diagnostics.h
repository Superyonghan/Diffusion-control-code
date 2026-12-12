#ifndef DROP_DIAGNOSTICS_H
#define DROP_DIAGNOSTICS_H

/* Conservation histories, mixing metrics, rendering and restart output. */

static FILE * sigma_monitor_fp = NULL;
static FILE * progress_fp = NULL;
static FILE * mixing_fp = NULL;
static FILE * chemistry_fp = NULL;
static FILE * reaction_heat_fp = NULL;
static char movie_name_T450[80] = "zhang2016_tmeda_wfna_T298_450.mp4";
static char movie_name_T320[80] = "zhang2016_tmeda_wfna_T298_320.mp4";
static char mixing_dat_name[80] = "mixing_zhang2016_tmeda_wfna.dat";
static double mixing_cumulative = 0.;
static double article_mixing_cumulative = 0.;
static double mixing_prev_t = 0.;
static double mixing_prev_index = 0.;
static double article_mixing_prev_index = 0.;
static bool mixing_started = false;

/**
 * Mixing index Phi in [0,1].  Uses phi = low-sigma liquid fraction (1 above).
 * Phi = 1 - sqrt( volume-weighted mean of (2*phi-1)^2 ) over liquid cells.
 */
static double mixing_index (void)
{
  double volume = 0., variance = 0.;
  foreach (reduction(+:volume) reduction(+:variance)) {
    double ff = clamp(f[], 0., 1.);
    if (ff > F_ERR) {
      double phi = low_sigma_liquid_fraction (ff, comp[]);
      double vol = dv()*ff;
      volume += vol;
      variance += vol*sq(2.*phi - 1.);
    }
  }
  return volume > 0. ? 1. - sqrt(max(variance/volume, 0.)) : 0.;
}

/**
 * Interminglement index used in the IJMF manuscript:
 *
 *   Ms = 1 - integral |C - C_infinity| dV_l
 *            / integral |C_0 - C_infinity| dV_l.
 *
 * The two equal-size droplets start from C_0 = 0 and 1, and their perfectly
 * mixed value is C_infinity = 0.5.  With dV_l = f dV, this reduces to
 *
 *   Ms = 1 - 2 integral f |C - 0.5| dV / integral f dV.
 *
 * VOF weighting retains the interfacial liquid fraction and is the
 * axisymmetric counterpart of the manuscript's liquid-domain integral.
 */
static double article_mixing_index (void)
{
  double liquid_volume = 0., absolute_deviation = 0.;
  foreach (reduction(+:liquid_volume) reduction(+:absolute_deviation)) {
    double ff = clamp(f[], 0., 1.);
    if (ff > F_ERR) {
      double C = composition_value (ff, comp[]);
      double dVl = dv()*ff;
      liquid_volume += dVl;
      absolute_deviation += dVl*fabs(C - 0.5);
    }
  }
  if (liquid_volume <= 0.)
    return 0.;
  return clamp(1. - absolute_deviation/(0.5*liquid_volume), 0., 1.);
}

static double max_liquid_temperature (void)
{
  reconstruct_conserved_fields();
  double Tmax = T0_phys;
  foreach (reduction(max:Tmax)) {
    double ff = clamp(f[], 0., 1.);
    if (ff > temperature_max_f_threshold)
      Tmax = max(Tmax, temperature_value (ff, temp[]));
  }
  return Tmax;
}

static double total_enthalpy_inventory (void)
{
  double total = 0.;
  foreach (reduction(+:total))
    total += htotal[]*dv();
  return total;
}

static double total_mixture_fraction_inventory (void)
{
  double total = 0.;
  foreach (reduction(+:total))
    total += Zmix[]*dv();
  return total;
}

static double total_product_inventory (void)
{
  double total = 0.;
  foreach (reduction(+:total)) {
    double ff = clamp(f[], 0., 1.);
    if (ff > reaction_f_threshold) {
      double z = conserved_mixture_fraction_value(ff, Zmix[]);
      double yf, yo;
      equilibrium_species(z, &yf, &yo);
      total += ff*product_value(yf, yo)*dv();
    }
  }
  return total;
}

typedef struct {
  double MF, MO, MP;
  double minYF, maxYF, minYO, maxYO, minYP, maxYP;
  double max_overlap, closure_error;
  double Tmax, Tmean, sensible_code;
  double product_width, thermal_width;
  double chi_integral, chi_max, vorticity_max;
} ChemistryDiagnostics;

static ChemistryDiagnostics chemistry_diagnostics (void)
{
  reconstruct_conserved_fields();
  double MF = 0., MO = 0., MP = 0.;
  double minYF = HUGE, maxYF = -HUGE;
  double minYO = HUGE, maxYO = -HUGE;
  double minYP = HUGE, maxYP = -HUGE;
  double max_overlap = 0., closure_error = 0.;
  double Tmax = -HUGE, thermal_mass = 0., thermal_temperature = 0.;
  double sensible_code = 0.;
  double p0 = 0., p1 = 0., p2 = 0.;
  double h0 = 0., h1 = 0., h2 = 0.;
  double chi_integral = 0., chi_max = 0., vorticity_max = 0.;

  foreach (reduction(+:MF) reduction(+:MO) reduction(+:MP)
           reduction(min:minYF) reduction(max:maxYF)
           reduction(min:minYO) reduction(max:maxYO)
           reduction(min:minYP) reduction(max:maxYP)
           reduction(max:max_overlap) reduction(max:closure_error)
           reduction(max:Tmax) reduction(+:thermal_mass)
           reduction(+:thermal_temperature) reduction(+:sensible_code)
           reduction(+:p0) reduction(+:p1) reduction(+:p2)
           reduction(+:h0) reduction(+:h1) reduction(+:h2)
           reduction(+:chi_integral) reduction(max:chi_max)
           reduction(max:vorticity_max)) {
    double ff = clamp(f[], 0., 1.);
    if (ff > reaction_f_threshold) {
      double yf = species_value (ff, YF[]);
      double yo = species_value (ff, YO[]);
      double yp = product_value (yf, yo);
      double rhol = 1.; // rho_l/rho_O under the constant-density closure
      double cpcode = liquid_cp_phys(yf, yo)/cpO_phys;
      double TT = temperature_value (ff, temp[]);
      double vol = dv();

      // These inventories match the solved conservative variables fY.
      MF += YF[]*vol;
      MO += YO[]*vol;
      MP += ff*yp*vol;
      minYF = min(minYF, yf); maxYF = max(maxYF, yf);
      minYO = min(minYO, yo); maxYO = max(maxYO, yo);
      minYP = min(minYP, yp); maxYP = max(maxYP, yp);
      max_overlap = max(max_overlap, yf*yo);
      closure_error = max(closure_error, fabs(yf + yo + yp - 1.));
      Tmax = max(Tmax, TT);
      thermal_mass += rhol*ff*vol;
      thermal_temperature += rhol*ff*TT*vol;
      sensible_code += rhol*cpcode*ff*(TT - T0_phys)*vol;
      double pw = ff*yp*vol;
      double hw = rhol*ff*max(TT - T0_phys, 0.)*vol;
      p0 += pw; p1 += x*pw; p2 += sq(x)*pw;
      h0 += hw; h1 += x*hw; h2 += sq(x)*hw;

      if (f[1,0] > reaction_f_threshold && f[-1,0] > reaction_f_threshold &&
          f[0,1] > reaction_f_threshold && f[0,-1] > reaction_f_threshold) {
        double gx = (species_value(f[1,0], YF[1,0]) -
                     species_value(f[-1,0], YF[-1,0]))/(2.*Delta);
        double gy = (species_value(f[0,1], YF[0,1]) -
                     species_value(f[0,-1], YF[0,-1]))/(2.*Delta);
        double chi = 2.*D_code*(sq(gx) + sq(gy));
        chi_integral += ff*chi*vol;
        chi_max = max(chi_max, chi);
      }
      double vort = fabs((u.y[1,0] - u.y[-1,0] -
                          u.x[0,1] + u.x[0,-1])/(2.*Delta));
      vorticity_max = max(vorticity_max, vort);
    }
  }

  ChemistryDiagnostics q = {MF, MO, MP,
    minYF == HUGE ? 0. : minYF, maxYF == -HUGE ? 0. : maxYF,
    minYO == HUGE ? 0. : minYO, maxYO == -HUGE ? 0. : maxYO,
    minYP == HUGE ? 0. : minYP, maxYP == -HUGE ? 0. : maxYP,
    max_overlap, closure_error,
    Tmax == -HUGE ? T0_phys : Tmax,
    thermal_mass > 0. ? thermal_temperature/thermal_mass : T0_phys,
    sensible_code,
    p0 > 0. ? sqrt(max(p2/p0 - sq(p1/p0), 0.)) : 0.,
    h0 > 0. ? sqrt(max(h2/h0 - sq(h1/h0), 0.)) : 0.,
    chi_integral, chi_max, vorticity_max};
  return q;
}

static void synchronize_initial_conserved_interface (void)
{
  reconstruct_conserved_fields();
  foreach() {
    double ff = clamp(f[], 0., 1.);
    if (ff > F_ERR) {
      double yf = species_value(ff, YF[]);
      double yo = species_value(ff, YO[]);
      double TT = temperature_value(ff, temp[]);
      Zmix[] = ff*mixture_fraction(yf, yo);
      htotal[] = ff*conserved_enthalpy_from_state(yf, yo, TT);
    }
    else
      Zmix[] = htotal[] = 0.;
  }
  boundary ({Zmix, htotal});
  reconstruct_conserved_fields();
}

static void write_chemistry_sample (int iter)
{
  ChemistryDiagnostics q = chemistry_diagnostics();
  // CLSVOF may make a final geometric consistency update after init().
  // Define conservation baselines from the first post-initialization sample.
  if (iter == 0) {
    synchronize_initial_conserved_interface();
    q = chemistry_diagnostics();
    initial_fuel_mass = q.MF;
    initial_oxidizer_mass = q.MO;
    initial_product_mass = q.MP;
    initial_total_enthalpy_inventory = total_enthalpy_inventory();
    cumulative_reacted_fuel_amount = 0.;
    cumulative_reacted_fuel_mass = 0.;
    product_derived_reacted_fuel_amount = 0.;
    cumulative_filter_Z_change = 0.;
    cumulative_filter_enthalpy_change = 0.;
    cumulative_filter_product_change = 0.;
    cumulative_enthalpy_transport_error = 0.;
    max_enthalpy_transport_error = 0.;
    reacted_fuel_mass_step = 0.;
  }
  // dv() in axi.h omits the constant 2*pi; restore it for SI masses/energy.
  double mass_ref_phys = 2.*pi*rhoO_phys*cube(DO_phys);
  double reacted_mass_phys = mass_ref_phys*cumulative_reacted_fuel_mass;
  double Q_release_phys = qF_phys*reacted_mass_phys;
  double heat_release_rate_phys = qF_phys*mass_ref_phys*
    reacted_fuel_mass_step/max(dt*tref_phys, 1e-30);
  double sensible_phys = cpO_phys*mass_ref_phys*q.sensible_code*Tref_phys;
  double fuel_balance = q.MF + product_derived_reacted_fuel_amount -
    initial_fuel_mass;
  double oxidizer_balance = q.MO +
    stoich_s*product_derived_reacted_fuel_amount -
    initial_oxidizer_mass;
  double product_balance = q.MP -
    (1. + stoich_s)*product_derived_reacted_fuel_amount -
    initial_product_mass;
  double enthalpy_inventory = total_enthalpy_inventory();
  double enthalpy_relative_error = initial_total_enthalpy_inventory != 0. ?
    (enthalpy_inventory - initial_total_enthalpy_inventory)/
    initial_total_enthalpy_inventory : 0.;
  double enthalpy_filter_corrected_relative_error =
    initial_total_enthalpy_inventory != 0. ?
    (enthalpy_inventory - initial_total_enthalpy_inventory -
     cumulative_filter_enthalpy_change)/
    initial_total_enthalpy_inventory : 0.;
  double mixture_fraction_inventory = total_mixture_fraction_inventory();
  double initial_mixture_fraction_inventory =
    initial_fuel_mass + initial_product_mass/(1. + stoich_s);
  double mixture_fraction_relative_error =
    initial_mixture_fraction_inventory != 0. ?
    (mixture_fraction_inventory - initial_mixture_fraction_inventory)/
    initial_mixture_fraction_inventory : 0.;
  double mixture_fraction_filter_corrected_relative_error =
    initial_mixture_fraction_inventory != 0. ?
    (mixture_fraction_inventory - initial_mixture_fraction_inventory -
     cumulative_filter_Z_change)/
    initial_mixture_fraction_inventory : 0.;

  if (pid() == 0) {
    if (!chemistry_fp) {
      chemistry_fp = fopen (VALIDATION_MODE ?
                             "logs/chemistry_validation.dat" :
                             "logs/chemistry_conservation.dat", "w");
      if (!chemistry_fp) {
        perror ("chemistry diagnostics");
        exit (1);
      }
      fprintf (chemistry_fp,
               "# transported: Zmix=f*Z and "
               "htotal=f*[cp(T-T0)/qF+YF]; YF,YO,YP,T are reconstructed\n"
               "# infinite-rate sheet: YF*YO=0; local omega is not resolved\n"
               "# MF/MO/MP are reconstructed inventories (axisymmetric, without 2*pi)\n"
               "# columns: i t t_phys_s t_star MF MO MP Mreact_amount Mreact_mass "
               "bound_repair_L1 "
               "Q_release_J Qdot_W "
               "maxYFYO minYF maxYF minYO maxYO minYP maxYP closure "
               "Tmax_K Tmean_K sensible_J product_width thermal_width "
               "chi_int chi_max vorticity_max tign_liquid_s balF balO balP "
               "Mreact_product H_inventory H_relative_error "
               "Z_inventory Z_relative_error filter_cumulative_dZ "
               "filter_cumulative_dH transport_cumulative_abs_dH "
               "transport_max_abs_dH filter_cumulative_dP "
               "H_filter_corrected_relative_error "
               "Z_filter_corrected_relative_error\n");
    }
    fprintf (chemistry_fp,
             "%d %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g "
             "%.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g "
             "%.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g "
             "%.12g %.12g %.12g %.12g %.12g %.12g "
             "%.12g %.12g %.12g %.12g %.12g %.12g %.12g "
             "%.12g %.12g %.12g %.12g %.12g\n",
             iter, t, t*tref_phys, VALIDATION_MODE ? t : T_star(t),
             q.MF, q.MO, q.MP, cumulative_reacted_fuel_amount,
             cumulative_reacted_fuel_mass, cumulative_species_bound_correction,
             Q_release_phys, heat_release_rate_phys,
             q.max_overlap, q.minYF, q.maxYF, q.minYO, q.maxYO,
             q.minYP, q.maxYP, q.closure_error, q.Tmax, q.Tmean,
             sensible_phys, q.product_width, q.thermal_width,
             q.chi_integral, q.chi_max, q.vorticity_max,
             ignition_detected ? (ignition_time_code - contact_time)*tref_phys : -1.,
             fuel_balance, oxidizer_balance, product_balance,
             product_derived_reacted_fuel_amount,
             enthalpy_inventory, enthalpy_relative_error,
             mixture_fraction_inventory, mixture_fraction_relative_error,
             cumulative_filter_Z_change,
             cumulative_filter_enthalpy_change,
             cumulative_enthalpy_transport_error,
             max_enthalpy_transport_error,
             cumulative_filter_product_change,
             enthalpy_filter_corrected_relative_error,
             mixture_fraction_filter_corrected_relative_error);
    fflush (chemistry_fp);
  }
}

/**
 * Compact history for plotting cumulative heat release and reacted fuel.
 * The dimensional fuel mass follows the constant-density model closure,
 * i.e. rho_l = rho_O.  Because qF is constant, reacted-fuel fraction and
 * released-heat fraction are identical; both are written for clear labels.
 */
static void write_reaction_heat_sample (int iter)
{
  double mass_ref_phys = 2.*pi*rhoO_phys*cube(DO_phys);
  double initial_fuel_mass_phys = mass_ref_phys*initial_fuel_mass;
  double reacted_fuel_mass_phys =
    mass_ref_phys*cumulative_reacted_fuel_mass;
  double product_reacted_fuel_mass_phys =
    mass_ref_phys*product_derived_reacted_fuel_amount;
  double reacted_fraction = initial_fuel_mass > 0. ?
    cumulative_reacted_fuel_mass/initial_fuel_mass : 0.;
  double product_reacted_fraction = initial_fuel_mass > 0. ?
    product_derived_reacted_fuel_amount/initial_fuel_mass : 0.;
  double heat_release_phys = qF_phys*reacted_fuel_mass_phys;
  double maximum_heat_release_phys = qF_phys*initial_fuel_mass_phys;
  double heat_fraction = maximum_heat_release_phys > 0. ?
    heat_release_phys/maximum_heat_release_phys : 0.;

  if (pid() == 0) {
    if (!reaction_heat_fp) {
      reaction_heat_fp = fopen ("logs/reaction_heat_history.dat", "w");
      if (!reaction_heat_fp) {
        perror ("reaction heat history");
        exit (1);
      }
      fprintf (reaction_heat_fp,
               "# cumulative reaction history; constant-density model mass "
               "rho_l=rho_O\n"
               "# initial_model_fuel_kg=%.12g Qmax_J=%.12g qF_J_per_kg=%.12g\n"
               "# columns: i t_code t_star t_phys_ms t_after_contact_ms "
               "reacted_fuel_kg reacted_fuel_fraction "
               "Q_release_J Q_fraction product_reacted_fuel_kg "
               "product_reacted_fraction\n",
               initial_fuel_mass_phys, maximum_heat_release_phys, qF_phys);
    }
    fprintf (reaction_heat_fp,
             "%d %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g "
             "%.12g %.12g\n",
             iter, t, VALIDATION_MODE ? t : T_star(t),
             1e3*t*tref_phys, 1e3*(t - contact_time)*tref_phys,
             reacted_fuel_mass_phys, reacted_fraction,
             heat_release_phys, heat_fraction,
             product_reacted_fuel_mass_phys, product_reacted_fraction);
    fflush (reaction_heat_fp);
  }
}

static void write_mixing_sample (int iter)
{
  if (t + 0.5*dt < contact_time)
    return;

  double Phi = mixing_index();
  double Ms = article_mixing_index();
  double tt = max(t, contact_time);
  if (!mixing_started) {
    mixing_started = true;
    mixing_prev_t = contact_time;
    mixing_prev_index = 0.;
    article_mixing_prev_index = 0.;
  }
  if (tt > mixing_prev_t) {
    double interval = tt - mixing_prev_t;
    mixing_cumulative += 0.5*(mixing_prev_index + Phi)*interval;
    article_mixing_cumulative +=
      0.5*(article_mixing_prev_index + Ms)*interval;
  }
  mixing_prev_t = tt;
  mixing_prev_index = Phi;
  article_mixing_prev_index = Ms;

  double ncells = 0.;
  foreach (reduction(+:ncells))
    ncells += 1.;

  if (pid() == 0) {
    if (!mixing_fp) {
      mixing_fp = fopen (mixing_dat_name, "w");
      if (!mixing_fp) {
        perror (mixing_dat_name);
        exit (1);
      }
      fprintf (mixing_fp,
               "# We=0 stationary bridge, physical_We=%g "
               "We_reference_code=%g Delta=%g Oh=%g\n",
               We, We_solver, DeltaR, Oh);
      fprintf (mixing_fp,
               "# columns: i t t_star Phi_L2 Phi_L2_c "
               "Ms_article_L1 Ms_article_L1_c dt cells\n");
      fprintf (mixing_fp,
               "# *_c is integrated over t_star from first contact.\n");
      fprintf (mixing_fp,
               "# Ms_article_L1 = 1 - int(f*abs(C-0.5)dV)"
               "/(0.5*int(f)dV).\n");
    }

    fprintf (mixing_fp,
             "%d %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.0f\n",
             iter, t, T_star(t), Phi, mixing_cumulative/tosc_code(),
             Ms, article_mixing_cumulative/tosc_code(), dt, ncells);
    fflush (mixing_fp);
  }
}

static void write_run_header (void)
{
  if (pid() == 0) {
    fprintf(stderr, "# section 4.4 combined contrast: sigma_F/sigma_O=%g, "
            "TF0=%g K TO0=%g K DeltaT0=%g K; "
            "MaT reference DeltaT=%g K\n",
            sigmaF_over_sigmaO,
            TF0_phys, TO0_phys, TF0_phys - TO0_phys, DeltaT_Ma_phys);
    fprintf (stderr,
             "# We=0 stationary TMEDA/WFNA bridge: physical_We=%g We_reference_code=%g "
             "Delta=D_O/D_F=%g Oh=%g\n"
             "# physical collision velocity is zero; the retained reference scale "
             "keeps the original dimensional-to-code conversion; "
             "Oh=mu_O/sqrt(rho_O*sigma_O*D_O)\n"
             "# constant-density closure: rho_l=rho_O=%g kg/m3 "
             "energy_match=%d reference_scale_factor=%g "
             "zero_energy_ratio_convention=%g Urel_physical=%g m/s Uref=%g m/s\n"
             "# reference density mapping: experimental rho_F/rho_O=%g; "
             "model rho_F/rho_O=1\n"
             "# user ratios: Oh_input=%g sigma_F/O=%g sigma_P/O=%g "
             "rho_F/O=%g rho_P/O=%g mu_F/O=%g mu_P/O=%g "
             "solutal_Ma=%s thermal_Ma=%s\n"
             "# geometry(code): RF=%g RO=%g Urel=%g gap=%g contact=%g "
             "tosc=%g TEND_STAR=%g TEND=%g\n"
             "# references: D_O=%g m rho_O=%g kg/m3 Uref=%g m/s "
             "tref=D_O/Uref=%g s pressure_ref=%g Pa sigma_scale=%g N/m\n"
             "# WFNA: mu=%g Pa.s sigma=%g N/m cp=%g J/kg/K k=%g W/m/K\n"
             "# TMEDA: rho=%g kg/m3 mu=%g Pa.s sigma=%g N/m cp=%g k=%g\n"
             "# product inputs: rho=%g mu=%g sigma=%g cp=%g k=%g\n"
             "# caloric closure: constant cp_F=cp_O=cp_P=%g J/(kg K)\n"
             "# code pure sigma: sigma_F=%g sigma_O=%g sigma_P=%g "
             "(sigma_O must equal 1/We_solver=%g)\n"
             "# reaction: TMEDA + s WFNA -> product; s=%g qF_eff=%g J/kg "
             "Da=infinity, Linan conserved-scalar reconstruction\n"
             "# transported chemistry: Zmix=f*Z, "
             "htotal=f*[cp(T-T0)/qF+YF]; local omega is not solved\n"
             "# enthalpy diffusion: conservative implicit split, "
             "d0=min(D,alpha), corrections on theta_T and YF\n"
             "# transport: D=%g m2/s Dcode=%g alpha_O=%g m2/s Le_O=%g\n"
             "# thermal: T0=%g K gammaT=%g N/(m K) ignition surrogate dT=%g K\n"
             "# numerical: reaction_fmin=%g sigma_floor=%g temp_tol=%g K "
             "global_solver_tol=%g "
             "T_if_fmin=%g T_max_fmin=%g filter=%d filter_gas_volume=%g\n"
             "# validation_mode=%d domain: x in [%g,%g], y in [0,%g], "
             "levels=(%d,%d,%d)\n",
             We, We_solver, DeltaR, Oh,
             rhoO_phys, ENERGY_MATCH_CONSTANT_DENSITY,
             collision_energy_factor, collision_energy_ratio,
             uref_experiment_phys, uref_phys,
             rhoF_experiment_over_rhoO,
             Oh_input, sigmaF_over_sigmaO, sigmaP_over_sigmaO,
             rhoF_over_rhoO, rhoP_over_rhoO,
             muF_over_muO, muP_over_muO,
             (fabs(sigmaF_over_sigmaO - 1.) > 1e-12 ||
              fabs(sigmaP_over_sigmaO - 1.) > 1e-12) ? "on" : "off",
             fabs(gammaT_phys) > 0. ? "on" : "off",
             RF, RO, Urel, initial_gap, contact_time,
             tosc_code(), TEND_STAR, TEND,
             DO_phys, rhoO_phys, uref_phys, tref_phys, pref_phys,
             sigma_scale_phys,
             muO_phys, sigmaO_phys, cpO_phys, kO_phys,
             rhoF_phys, muF_phys, sigmaF_phys, cpF_phys, kF_phys,
             rhoP_phys, muP_phys, sigmaP_phys, cpP_phys, kP_phys,
             cpO_phys,
             sigmaF_phys/sigma_scale_phys, sigmaO_phys/sigma_scale_phys,
             sigmaP_phys/sigma_scale_phys, 1./We_solver,
             stoich_s, qF_phys,
             D_phys, D_code, kO_phys/(rhoO_phys*cpO_phys), LeO,
             T0_phys, gammaT_phys, ignition_deltaT_threshold,
             reaction_f_threshold, sigma_floor, temperature_adapt_tol,
             TOLERANCE,
             temperature_interface_f_threshold, temperature_max_f_threshold,
             FILTER_NUMERICAL_BUBBLES, filter_min_gas_volume,
             VALIDATION_MODE, X0, X0 + L0, L0, MINLEVEL, MAXLEVEL_LIQUID,
             MAXLEVEL_INTERFACE);

      progress_fp = fopen ("logs/zhang2016_tmeda_wfna_progress.dat", "w");
    if (progress_fp) {
      fprintf (progress_fp,
               "# columns: i t t_star dt cells Phi_L2 Phi_L2_c "
               "Ms_article_L1 Ms_article_L1_c x_small x_large "
               "v_small v_large T_liq_max\n");
      fflush (progress_fp);
    }
  }
}

static void render_view (double temp_min, double temp_max)
{
  foreach() {
    double ff = clamp(f[], 0., 1.);
    double yf = species_value(ff, YF[]), yo = species_value(ff, YO[]);
    mixture_fraction_vis[] = ff > 1e-3 ? mixture_fraction(yf, yo) : nodata;
    temperature_vis[] = ff > 1e-3 ? temperature_value (ff, temp[]) : nodata;
  }
  boundary ({mixture_fraction_vis, temperature_vis});

  clear();
  view (fov = 8., tx = 0., ty = 0.,
        width = 1280, height = 720, samples = 2, bg = {1,1,1});

  // Avoid interpolating between liquid values and gas-side nodata, which
  // otherwise creates a coloured one-pixel halo on the initial VOF surface.
  squares ("mixture_fraction_vis", min = 0., max = 1., linear = false);
  draw_vof ("f", lc = {0,0,0}, lw = 0.8);

  mirror ({0,1}) {
    squares ("temperature_vis", min = temp_min, max = temp_max, linear = false);
    draw_vof ("f", lc = {0,0,0}, lw = 0.8);
  }

  char label[224];
  sprintf (label, "We=%.0f  stationary bridge  Delta=%.2f  t=%.4g  t*=%.4g  Phi=%.4g  Ms=%.4g  Zst=%.3f  T=%.0f-%.0fK",
           We, DeltaR, t, T_star(t), mixing_index(), article_mixing_index(),
           1./(1. + stoich_s),
           temp_min, temp_max);
  draw_string (label, pos = 1, size = 45, lc = {0,0,0}, lw = 2);
}


/* Read-only diagnostic on the same narrow band used by update_sigmaf().
 * Cell counts are mesh counts, NOT interface-area or liquid-volume fractions.
 * This samples output times; it does not claim to detect every intermediate clipping event.
 */
static void write_sigma_monitor (int iter)
{
  double raw_min = HUGE, raw_max = -HUGE;
  double band_Tmin = HUGE, band_Tmax = -HUGE, max_deficit = 0.;
  long band_cells = 0, floor_cells = 0;
  foreach (reduction(min:raw_min) reduction(max:raw_max)
           reduction(min:band_Tmin)
           reduction(max:band_Tmax) reduction(max:max_deficit)
           reduction(+:band_cells) reduction(+:floor_cells)) {
    if (fabs(d[]) < 2.*Delta) {
      double yf, yo, TT;
      consistent_interfacial_state(point, &yf, &yo, &TT);
      double raw = liquid_sigma_raw_phys(yf, yo, TT);
      raw_min = min(raw_min, raw);
      raw_max = max(raw_max, raw);
      band_Tmin = min(band_Tmin, TT);
      band_Tmax = max(band_Tmax, TT);
      band_cells++;
      if (raw/sigma_scale_phys < sigma_floor) {
        floor_cells++;
        max_deficit = max(max_deficit, sigma_floor*sigma_scale_phys - raw);
      }
    }
  }
  if (pid() == 0) {
    if (!sigma_monitor_fp) {
      sigma_monitor_fp = fopen("surface_tension_monitor.dat", "w");
      if (!sigma_monitor_fp) { perror("surface_tension_monitor.dat"); exit(1); }
      fprintf(sigma_monitor_fp,
              "# Narrow-band cell counts; not area fractions; sampled at mixing-output times.\n"
              "# i t t_star sigma_raw_min_N_m sigma_raw_max_N_m "
              "sigma_raw_min_over_sigmaO sigma_floor_N_m band_Tmin_K "
              "band_Tmax_K "
              "band_cells floor_cells max_floor_deficit_N_m\n");
    }
    if (!band_cells)
      raw_min = raw_max = band_Tmin = band_Tmax = 0.;
    fprintf(sigma_monitor_fp,
            "%d %.12g %.12g %.12g %.12g %.12g %.12g %.12g %.12g "
            "%ld %ld %.12g\n",
            iter, t, T_star(t), raw_min, raw_max, raw_min/sigmaO_phys,
            sigma_floor*sigma_scale_phys, band_Tmin, band_Tmax, band_cells,
            floor_cells, max_deficit);
    fflush(sigma_monitor_fp);
  }
}

static void write_progress (int iteration)
{
  double ncells = 0.;
  foreach (reduction(+:ncells))
    ncells += 1.;
  double Phi = mixing_index();
  double Ms = article_mixing_index();
  double Tmax = max_liquid_temperature();

  if (pid() == 0) {
    if (progress_fp) {
      fprintf (progress_fp, "%d %.12g %.12g %.12g %.0f %.12g %.12g "
               "%.12g %.12g %.12g %.12g %.12g %.12g %.12g\n",
               iteration, t, T_star(t), dt, ncells, Phi,
               mixing_cumulative/tosc_code(), Ms,
               article_mixing_cumulative/tosc_code(), x_small, x_large,
               v_small, v_large, Tmax);
      fflush (progress_fp);
    }
    fprintf (stderr,
             "progress: step=%d t=%.6g t*=%.6g dt=%.3g cells=%.0f "
             "Phi=%.6g Ms=%.6g Tmax=%.6g K\n",
             iteration, t, T_star(t), dt, ncells, Phi, Ms, Tmax);
  }
}

static void finish_run (void)
{
  update_temperature_field();
  dump (file = "output/zhang2016_tmeda_wfna_restart");
  double hfinal = total_enthalpy_inventory();
  double hraw_relative = initial_total_enthalpy_inventory != 0. ?
    (hfinal - initial_total_enthalpy_inventory)/
    initial_total_enthalpy_inventory : 0.;
  double hcorrected_relative = initial_total_enthalpy_inventory != 0. ?
    (hfinal - initial_total_enthalpy_inventory -
     cumulative_filter_enthalpy_change)/
    initial_total_enthalpy_inventory : 0.;
  if (pid() == 0)
    fprintf (stderr,
             "Linan enthalpy inventory: initial=%.15g final=%.15g "
             "raw_relative_change=%+.6e "
             "filter_corrected_relative_change=%+.6e\n",
             initial_total_enthalpy_inventory, hfinal,
             hraw_relative, hcorrected_relative);
  if (pid() == 0 && sigma_monitor_fp) {
    fclose (sigma_monitor_fp);
    sigma_monitor_fp = NULL;
  }
  if (pid() == 0 && progress_fp) {
    fclose (progress_fp);
    progress_fp = NULL;
  }
  if (pid() == 0 && mixing_fp) {
    fclose (mixing_fp);
    mixing_fp = NULL;
  }
  if (pid() == 0 && chemistry_fp) {
    fclose (chemistry_fp);
    chemistry_fp = NULL;
  }
  if (pid() == 0 && reaction_heat_fp) {
    fclose (reaction_heat_fp);
    reaction_heat_fp = NULL;
  }
}

#endif
