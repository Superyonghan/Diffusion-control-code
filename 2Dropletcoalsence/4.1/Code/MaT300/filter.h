#ifndef DROP_FILTER_H
#define DROP_FILTER_H

/* Remove isolated phase islands and account for changes to scalar inventories. */

static double local_liquid_temperature (Point point)
{
  double tsum = 0., wsum = 0.;
  foreach_neighbor(1) {
    double ff = clamp(f[], 0., 1.);
    if (ff > filter_f_threshold) {
      tsum += temp[];
      wsum += ff;
    }
  }
  return wsum > 0. ? tsum/wsum : T0_phys;
}

static double local_liquid_fraction (Point point, scalar fY)
{
  double ysum = 0., wsum = 0.;
  foreach_neighbor(1) {
    double ff = clamp(f[], 0., 1.);
    if (ff > filter_f_threshold) {
      ysum += fY[];
      wsum += ff;
    }
  }
  return wsum > 0. ? clamp(ysum/wsum, 0., 1.) : 0.;
}

/**
 * Conservative cleanup for grid-scale phase islands, adapted from the Tang
 * collision setup.  Boundary-connected gas is preserved; only small isolated
 * liquid fragments and tiny enclosed gas pockets are modified.
 */
static void filter_phase_islands (void)
{
  double Z_before = total_mixture_fraction_inventory();
  double H_before = total_enthalpy_inventory();
  double P_before = total_product_inventory();

  scalar liquid_tag[];
  foreach()
    liquid_tag[] = f[] > filter_f_threshold;
  int nl = tag (liquid_tag);

  if (nl > 0) {
    double volume[nl];
    for (int j = 0; j < nl; j++)
      volume[j] = 0.;

    foreach (serial)
      if (liquid_tag[] > 0)
        volume[(int)liquid_tag[] - 1] += dv()*clamp(f[], 0., 1.);

#if _MPI
    MPI_Allreduce (MPI_IN_PLACE, volume, nl, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
#endif

    double vmax = 0.;
    int main_tag = -1;
    for (int j = 0; j < nl; j++)
      if (volume[j] > vmax) {
        vmax = volume[j];
        main_tag = j + 1;
      }

    int removed = 0;
    double removed_volume = 0.;
    foreach (reduction(+:removed) reduction(+:removed_volume)) {
      if (liquid_tag[] > 0) {
        int j = (int)liquid_tag[] - 1;
        if (liquid_tag[] != main_tag && volume[j] < filter_min_liquid_volume) {
          removed_volume += dv()*clamp(f[], 0., 1.);
          f[] = 0.;
          comp[] = 0.;
          Zmix[] = htotal[] = 0.;
          YF[] = YO[] = 0.;
          temp[] = 0.;
          omega_dt[] = 0.;
          d[] = -fabs(d[]);
          foreach_dimension()
            u.x[] = 0.;
          removed++;
        }
      }
    }

    if (pid() == 0 && removed > 0)
      fprintf (stderr,
               "filter: removed %d tiny liquid cells, volume=%g at t=%g\n",
               removed, removed_volume, t);
  }

  scalar gas_tag[];
  foreach()
    gas_tag[] = f[] < 1. - filter_f_threshold;
  int ng = tag (gas_tag);

  if (ng > 0) {
    double volume[ng];
    int touches_boundary[ng];
    for (int j = 0; j < ng; j++) {
      volume[j] = 0.;
      touches_boundary[j] = 0;
    }

    foreach (serial)
      if (gas_tag[] > 0) {
        int j = (int)gas_tag[] - 1;
        double gas_fraction = 1. - clamp(f[], 0., 1.);
        volume[j] += dv()*gas_fraction;
        if (x <= X0 + Delta || x >= X0 + L0 - Delta ||
            y >= Y0 + L0 - Delta)
          touches_boundary[j] = 1;
      }

#if _MPI
    MPI_Allreduce (MPI_IN_PLACE, volume, ng, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce (MPI_IN_PLACE, touches_boundary, ng, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
#endif

    int filled = 0;
    double filled_volume = 0.;
    foreach (reduction(+:filled) reduction(+:filled_volume)) {
      if (gas_tag[] > 0) {
        int j = (int)gas_tag[] - 1;
        if (!touches_boundary[j] && volume[j] < filter_min_gas_volume) {
          double C = local_liquid_fraction (point, comp);
          double T = local_liquid_temperature (point);
          double yf = local_liquid_fraction (point, YF);
          double yo = local_liquid_fraction (point, YO);
          filled_volume += dv()*(1. - clamp(f[], 0., 1.));
          f[] = 1.;
          comp[] = C;
          Zmix[] = mixture_fraction(yf, yo);
          htotal[] = conserved_enthalpy_from_state(yf, yo, T);
          YF[] = yf;
          YO[] = yo;
          temp[] = T;
          d[] = fabs(d[]);
          filled++;
        }
      }
    }

    if (pid() == 0 && filled > 0)
      fprintf (stderr,
               "filter: filled %d tiny gas cells, volume=%g at t=%g\n",
               filled, filled_volume, t);
  }

  foreach() {
    f[] = clamp(f[], 0., 1.);
    comp[] = f[] > F_ERR ? clamp(comp[], 0., f[]) : 0.;
    if (f[] <= F_ERR)
      Zmix[] = htotal[] = 0.;
  }
  boundary ({d, f, comp, Zmix, htotal, u});
  enforce_species_bounds ("phase-filter");
  update_temperature_field();
  update_sigmaf();

  double delta_Z = total_mixture_fraction_inventory() - Z_before;
  double delta_H = total_enthalpy_inventory() - H_before;
  double delta_P = total_product_inventory() - P_before;
  cumulative_filter_Z_change += delta_Z;
  cumulative_filter_enthalpy_change += delta_H;
  cumulative_filter_product_change += delta_P;
  if (pid() == 0 && (fabs(delta_Z) > 1e-14 || fabs(delta_H) > 1e-14 ||
                     fabs(delta_P) > 1e-14)) {
    fprintf (stderr,
             "filter inventory change: dZ=%+.6e dH=%+.6e dP=%+.6e "
             "cumulative_dZ=%+.6e cumulative_dH=%+.6e "
             "cumulative_dP=%+.6e at t=%g\n",
             delta_Z, delta_H, delta_P, cumulative_filter_Z_change,
             cumulative_filter_enthalpy_change,
             cumulative_filter_product_change, t);
  }
}

#endif
