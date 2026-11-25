/* Check of the -rhovs_ideal_gas option (2026-11-25): calls the solver's own RhoVS_I in both modes.
 *   1. ideal-gas mode equals m_w P_vs(T)/(k_B T), with P_vs(T) taken from the default mode's mixing ratio
 *      (P_vs = r Patm/(rho_air*0.62 + r), r = default rho_vs), to 1e-12 relative;
 *   2. each mode's analytic d rho_vs/dT equals a central difference (h = 1e-3 K) to 1e-6 relative;
 *   3. prints both laws and their ratio at -80, -60, -40, -20, -10, 0 C.
 * Build and run: bash studies/rhovs_ideal_gas/verification/check_rhovs.sh (exit 0 = pass). */
#include "NASA_types.h"
#include "material_properties.h"
#include <stdio.h>
#include <string.h>

int main(void)
{
  AppCtx user;
  memset(&user, 0, sizeof(user));
  user.rho_air = 1.341;
  const double Ts[] = {-80.0, -60.0, -40.0, -20.0, -10.0, 0.0};
  int fail = 0;
  printf("%8s %14s %14s %10s %12s %12s\n", "T [C]", "rho_vs mix", "rho_vs ideal", "mix/ideal", "dFD err mix", "dFD err ideal");
  for (int i = 0; i < 6; i++) {
    double T = Ts[i], r[2], d[2], rp[2], rm[2], h = 1e-3, err[2];
    for (int m = 0; m < 2; m++) {
      user.rhovs_ideal_gas = m ? PETSC_TRUE : PETSC_FALSE;
      PetscScalar a, b, c, e;
      RhoVS_I(&user, T, &a, &b); r[m] = a; d[m] = b;
      RhoVS_I(&user, T + h, &c, NULL); rp[m] = c;
      RhoVS_I(&user, T - h, &e, NULL); rm[m] = e;
      double fd = (rp[m] - rm[m]) / (2 * h);
      err[m] = fabs(fd - d[m]) / fabs(d[m]);
      if (err[m] > 1e-6) fail = 1;
    }
    double Patm = 101325.0, Pvs = r[0] * Patm / (user.rho_air * 0.62 + r[0]);
    double ideal = M_H2O_KG * Pvs / (K_BOLTZ * (T + 273.15));
    if (fabs(r[1] - ideal) / ideal > 1e-12) fail = 1;
    printf("%8.1f %14.6e %14.6e %10.4f %12.2e %12.2e\n", T, r[0], r[1], r[0] / r[1], err[0], err[1]);
  }
  printf(fail ? "FAIL\n" : "PASS\n");
  return fail;
}
