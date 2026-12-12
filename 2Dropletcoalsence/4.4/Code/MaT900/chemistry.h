#ifndef DROP_CHEMISTRY_H
#define DROP_CHEMISTRY_H

/* Liquid properties, equilibrium reconstruction, interface tension and diffusion. */

static double composition_value (double ff, double cc)
{
  return ff > F_ERR ? clamp(cc/ff, 0., 1.) : 0.;
}

static double species_value (double ff, double fY)
{
  return ff > F_ERR ? fY/ff : 0.;
}

/** Keep projected species within their physical interval. */
static double checked_species_value (double value, const char * name)
{
  (void) name;
  return clamp(value, 0., 1.);
}

static void reconstruct_conserved_fields (void);
static double total_mixture_fraction_inventory (void);
static double total_enthalpy_inventory (void);
static double total_product_inventory (void);

/**
 * Geometric VOF advection can leave small local inconsistencies between f and
 * a VOF concentration.  Only the transported mixture fraction needs a
 * physical [0,f] bound.  htotal is left conservative and unbounded because a
 * hard energy clamp would create or remove heat.
 */
static void enforce_species_bounds (const char * stage)
{
  double correction = 0., max_correction = 0.;
  foreach (reduction(+:correction) reduction(max:max_correction)) {
    double ff = clamp(f[], 0., 1.);
    double oldZ = Zmix[];
    Zmix[] = ff > F_ERR ? clamp(oldZ, 0., ff) : 0.;
    if (ff <= F_ERR)
      htotal[] = 0.;
    double local = fabs(Zmix[] - oldZ);
    max_correction = max(max_correction, local);
    correction += local*dv();
  }
  cumulative_species_bound_correction += correction;
  boundary ({Zmix, htotal});
  reconstruct_conserved_fields();
  (void) max_correction;
  (void) stage;
}

static void reset_liquid_diffusion_theta (scalar theta)
{
  foreach()
    theta[] = cm[]*max(clamp(f[], 0., 1.), F_ERR);
  boundary ({theta});
}

static double product_value (double yf, double yo)
{
  return clamp(1. - yf - yo, 0., 1.);
}

static double temperature_value (double ff, double tt)
{
  return ff > F_ERR ? tt/ff : T0_phys;
}

/** Diagnostic liquid-origin marker only; never used by the physical model. */
static double low_sigma_liquid_fraction (double ff, double cc)
{
  return 1. - composition_value (ff, cc);
}

static double liquid_viscosity (double yf, double yo)
{
  double yp = product_value (yf, yo);
  double mu_phys = exp(yf*log(muF_phys) + yo*log(muO_phys) +
                       yp*log(muP_phys));
  return mu_phys/muref_phys;
}

static double liquid_cp_phys (double yf, double yo)
{
  (void) yf;
  (void) yo;
  return cpO_phys;
}

/* Recover Z from equilibrium mass fractions for output and island repair. */
static double mixture_fraction (double yf, double yo)
{
  return clamp((stoich_s*yf - yo + 1.)/(1. + stoich_s), 0., 1.);
}

static double liquid_k_phys (double yf, double yo)
{
  double yp = product_value (yf, yo);
  return yf*kF_phys + yo*kO_phys + yp*kP_phys;
}

/**
 * Burke--Schumann equilibrium mapping for pure fuel and pure oxidizer feed
 * streams.  This is where Da -> infinity enters the liquid-drop model.
 */
static void equilibrium_species (double z, double * yf, double * yo)
{
  double zst = 1./(1. + stoich_s);
  z = clamp(z, 0., 1.);
  if (z > zst) {
    *yf = (z - zst)/(1. - zst);
    *yo = 0.;
  }
  else {
    *yf = 0.;
    *yo = 1. - z/zst;
  }
  *yf = checked_species_value(*yf, "YF/equilibrium");
  *yo = checked_species_value(*yo, "YO/equilibrium");
}

/**
 * Reaction-invariant total specific energy.  Sensible enthalpy is measured
 * from T0; qF*YF is the chemical energy remaining in unreacted fuel.
 */
static double conserved_enthalpy_from_state (double yf, double yo, double TT)
{
  return liquid_cp_phys(yf, yo)*(TT - T0_phys)/qF_phys + yf;
}

static double conserved_enthalpy_value (double ff, double fh)
{
  return ff > F_ERR ? fh/ff : 0.;
}

static double conserved_mixture_fraction_value (double ff, double fz)
{
  return ff > F_ERR ? fz/ff : 0.;
}

static double temperature_from_conserved (double z, double h,
                                          double * yf, double * yo)
{
  equilibrium_species(z, yf, yo);
  double cp = liquid_cp_phys(*yf, *yo);
  return T0_phys + qF_phys*(h - *yf)/max(cp, 1e-30);
}

/** Reconstruct all physical fields; YF*YO is zero to roundoff everywhere. */
static void reconstruct_conserved_fields (void)
{
  foreach() {
    double ff = clamp(f[], 0., 1.);
    if (ff > F_ERR) {
      // Zmix and htotal are VOF-conservative f*q tracers.  Their physical
      // liquid concentrations are the local ratios q=(f*q)/f.  Neighbor
      // extension is deliberately not used here: writing an extended value
      // back into f*q would change its global conservative inventory.
      double z = clamp(conserved_mixture_fraction_value(ff, Zmix[]), 0., 1.);
      double h = conserved_enthalpy_value(ff, htotal[]), yf, yo;
      double TT = temperature_from_conserved(z, h, &yf, &yo);
      YF[] = ff*yf;
      YO[] = ff*yo;
      temp[] = ff*TT;
    }
    else
      YF[] = YO[] = temp[] = omega_dt[] = 0.;
  }
  boundary ({YF, YO, temp, omega_dt});
}

/* Unclipped constitutive tension, in N/m; also used by the high-MaT diagnostic. */
static double liquid_sigma_raw_phys (double yf, double yo, double TT)
{
  double yp = product_value (yf, yo);
  return yf*sigmaF_phys + yo*sigmaO_phys + yp*sigmaP_phys -
    gammaT_phys*(TT - T0_phys);
}

static double liquid_sigma (double yf, double yo, double TT)
{
  return max(liquid_sigma_raw_phys(yf, yo, TT)/sigma_scale_phys, sigma_floor);
}

/**
 * Thermodynamically consistent state used by the interfacial force.
 *
 * Zmix and htotal are the two independently transported conservative
 * variables.  Extend these two variables together and reconstruct YF, YO and
 * T only once.  Extending YF, YO and T separately can combine values from
 * different neighbours, violate YF + YO + YP = 1 and create a spurious
 * surface-tension impulse at the initial bridge.
 */
static void consistent_interfacial_state (Point point,
                                           double * yf, double * yo,
                                           double * TT)
{
  double ff = clamp(f[], 0., 1.);
  double z_state = 0., h_state = 0.;

  if (ff > temperature_interface_f_threshold) {
    z_state = conserved_mixture_fraction_value(ff, Zmix[]);
    h_state = conserved_enthalpy_value(ff, htotal[]);
  }
  else {
    double zsum = 0., hsum = 0., wsum = 0.;
    foreach_neighbor(1) {
      double fn = clamp(f[], 0., 1.);
      if (fn > temperature_interface_f_threshold) {
        zsum += Zmix[];
        hsum += htotal[];
        wsum += fn;
      }
    }
    if (wsum > 0.) {
      z_state = zsum/wsum;
      h_state = hsum/wsum;
    }
  }

  z_state = clamp(z_state, 0., 1.);
  *TT = temperature_from_conserved(z_state, h_state, yf, yo);
}

static void update_temperature_field (void)
{
  foreach() {
    double ff = clamp(f[], 0., 1.);
    temperature[] = ff > temperature_interface_f_threshold ?
      temperature_value (ff, temp[]) : T0_phys;
  }
  boundary ({temperature});
}

static void update_sigmaf (void)
{
  foreach() {
    if (fabs(d[]) < 2.*Delta) {
      double yf, yo, T;
      consistent_interfacial_state (point, &yf, &yo, &T);
      sigmaf[] = liquid_sigma (yf, yo, T);
    }
    else
      sigmaf[] = 0.;
  }
  boundary ({sigmaf});
}

static void diffuse_liquid_scalars (void)
{
  /**
   * This overload occupies centered.h's tracer_diffusion slot: VOF and all
   * f-weighted tracers have already been advected, while properties and
   * interfacial forcing have not yet been updated.
   */
  scalar C[], zm[], h[], yf[], yo[], T[], theta[], auxiliary[], auxiliary_old[];
  face vector Dspecies[], Dcommon[], Dthermal_extra[], Dfuel_extra[];
  enforce_species_bounds ("post-advection");
  foreach() {
    double ff = clamp(f[], 0., 1.);
    C[] = composition_value (ff, comp[]);
    // Advance the actual local concentrations represented by the conservative
    // VOF tracers.  Do not replace interface-cell values with neighboring
    // liquid values: that remapping is not conservative.
    zm[] = ff > F_ERR ?
      conserved_mixture_fraction_value(ff, Zmix[]) : 0.;
    h[] = ff > F_ERR ? conserved_enthalpy_value(ff, htotal[]) : 0.;
    T[] = temperature_from_conserved(zm[], h[], &yf[], &yo[]);
    theta[] = cm[]*max(ff, F_ERR);
  }
  boundary ({C, zm, h, yf, yo, T, theta});

  foreach_face() {
    double fl = clamp(f[], 0., 1.);
    double fr = clamp(f[-1], 0., 1.);
    double Dl = fl*D_code, Dr = fr*D_code;
    double Dface = Dl > 0. && Dr > 0. ? 2.*Dl*Dr/(Dl + Dr) : 0.;

    double yfl = species_value(fl, YF[]);
    double yol = species_value(fl, YO[]);
    double yfr = species_value(fr, YF[-1]);
    double yor = species_value(fr, YO[-1]);
    double al = fl*liquid_k_phys(yfl, yol)/
      (rhoO_phys*cpO_phys*uref_phys*DO_phys);
    double ar = fr*liquid_k_phys(yfr, yor)/
      (rhoO_phys*cpO_phys*uref_phys*DO_phys);
    double alphaface = al > 0. && ar > 0. ? 2.*al*ar/(al + ar) : 0.;

    double common = min(Dface, alphaface);
    Dspecies.x[] = fm.x[]*Dface;
    Dcommon.x[] = fm.x[]*common;
    Dthermal_extra.x[] = fm.x[]*max(alphaface - common, 0.);
    Dfuel_extra.x[] = fm.x[]*max(Dface - common, 0.);
  }
  boundary ((scalar *){Dspecies, Dcommon, Dthermal_extra, Dfuel_extra});

  // D_F = D_O = D, so Z is the reaction-free species coordinate.
  // diffusion() modifies theta internally, so rebuild it before every solve.
  // Use the same unmodified Basilisk global tolerance as the projection case.
  reset_liquid_diffusion_theta (theta);
  diffusion (C,  dt, Dspecies, theta = theta);
  reset_liquid_diffusion_theta (theta);
  diffusion (zm, dt, Dspecies, theta = theta);

  /**
   * Reaction-free total-enthalpy equation:
   *
   *   Dh/Dt = div[(k/(rho*qF)) grad(T) + D grad(YF)]
   *
   * Define theta_T=cp*(T-T0)/qF=h-YF and d0=min(D,alpha). Then
   *
   *   grad-flux(H) =
   *     d0 grad(H) + (alpha-d0) grad(theta_T)
   *                  + (D-d0) grad(YF).
   *
   * Each non-negative contribution is advanced with diffusion(), so its
   * f-weighted global inventory is conservative across adaptive coarse/fine
   * faces.  Reaction is still absent from the transported equations and is
   * imposed only through the Burke--Schumann algebraic reconstruction.
   *
   * This is first-order operator splitting in time, consistent with the
   * projection case's diffusion/reaction split, but all three diffusion
   * substeps are implicit and conservative.
   */
  double H_before_transport = total_enthalpy_inventory();

  reset_liquid_diffusion_theta (theta);
  diffusion (h, dt, Dcommon, theta = theta);

  // Differential thermal diffusion: diffuse theta_T and add only its change
  // to H, leaving the equilibrium species coordinate Z unchanged.
  foreach() {
    T[] = temperature_from_conserved(zm[], h[], &yf[], &yo[]);
    auxiliary[] = h[] - yf[];
    auxiliary_old[] = auxiliary[];
  }
  boundary ({zm, h, yf, yo, T, auxiliary, auxiliary_old});
  reset_liquid_diffusion_theta (theta);
  diffusion (auxiliary, dt, Dthermal_extra, theta = theta);
  foreach()
    h[] += auxiliary[] - auxiliary_old[];
  boundary ({h});

  // General Le<1 branch. It is identically zero for the present Le>1 case,
  // but keeps the formulation correct if D is later made larger than alpha.
  foreach() {
    temperature_from_conserved(zm[], h[], &yf[], &yo[]);
    auxiliary[] = yf[];
    auxiliary_old[] = auxiliary[];
  }
  boundary ({yf, yo, auxiliary, auxiliary_old});
  reset_liquid_diffusion_theta (theta);
  diffusion (auxiliary, dt, Dfuel_extra, theta = theta);
  foreach()
    h[] += auxiliary[] - auxiliary_old[];
  boundary ({h});

  foreach() {
    double ff = clamp(f[], 0., 1.);
    comp[] = ff > F_ERR ? ff*clamp(C[], 0., 1.) : 0.;
    Zmix[] = ff > F_ERR ? ff*zm[] : 0.;
    htotal[] = ff > F_ERR ? ff*h[] : 0.;
    omega_dt[] = 0.;
  }
  boundary ({comp, Zmix, htotal, omega_dt});
  enforce_species_bounds ("post-diffusion");
  double H_after_transport = total_enthalpy_inventory();
  double transport_error = H_after_transport - H_before_transport;
  cumulative_enthalpy_transport_error += fabs(transport_error);
  max_enthalpy_transport_error =
    max(max_enthalpy_transport_error, fabs(transport_error));
}

#endif
