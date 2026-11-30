#ifndef GEN_MODEL_H
#define GEN_MODEL_H

/* A model written as data (scripts/model_development/codegen/model.schema.json) and compiled by codegen.py into
 * src/generated/gen_<name>.c. The point loop in src/assembly_generated.c runs any of them behind
 * -residual_model generated -generated_model <name>. Nothing here depends on a particular model.
 *
 * Kernel arrays (nf fields, na aux fields, 3 space components always; components beyond the run's dimension are
 * zero on input and ignored on output):
 *   u[nf], ut[nf], gu[nf*3] (gu[3i+m] = d u_i / dx_m), aux[na], gaux[na*3], par[npar], X[3] (point), t
 *   F0[nf], F1[nf*3]                         R_ai = N_a F0_i + sum_l dN_a/dx_l F1_il
 *   J0u[nf*nf], J0ut[nf*nf]                  dF0_i/du_j, dF0_i/dut_j          at [i*nf + j]
 *   J0g[nf*nf*3]                             dF0_i/d(du_j/dx_m)               at [(i*nf + j)*3 + m]
 *   J1u[nf*3*nf], J1ut[nf*3*nf]              dF1_il/du_j, dF1_il/dut_j        at [(i*3 + l)*nf + j]
 *   J1g[nf*3*nf*3]                           dF1_il/d(du_j/dx_m)              at [((i*3 + l)*nf + j)*3 + m]
 *   c[4]                                     contract: ice_fraction, gas_fraction, T, rho_v */

#include "NASA_types.h"

#define GEN_MAX_FIELDS 16
#define GEN_MAX_AUX    8
#define GEN_MAX_PARAMS 256
#define GEN_NCONTRACT  4

typedef struct {
    const char *name;
    const char *sha256;                  /* of the model.json the kernels were generated from */
    PetscInt nf, naux, npar;
    const char *const *field_names;
    const char *const *field_units;
    const char *const *aux_names;
    const PetscReal *aux_default;
    const char *const *param_names;
    const char *compare_with;            /* "A1" or "" */
    void (*fill_params)(const AppCtx *user, PetscReal *par);
    void (*point)(const PetscReal *par, const PetscReal *X, PetscReal t, const PetscReal *u, const PetscReal *ut,
                  const PetscReal *gu, const PetscReal *aux, const PetscReal *gaux, PetscReal *F0, PetscReal *F1);
    void (*point_jac)(const PetscReal *par, const PetscReal *X, PetscReal t, const PetscReal *u,
                      const PetscReal *ut, const PetscReal *gu, const PetscReal *aux, const PetscReal *gaux,
                      PetscReal *J0u, PetscReal *J0ut, PetscReal *J0g,
                      PetscReal *J1u, PetscReal *J1ut, PetscReal *J1g);
    void (*to_contract)(const PetscReal *par, const PetscReal *X, const PetscReal *u, const PetscReal *aux,
                        PetscReal *c);
    void (*from_contract)(const PetscReal *par, const PetscReal *X, const PetscReal *c, const PetscReal *aux,
                          PetscReal *u);
    /* lo/hi: domain-error bounds (+-PETSC_INFINITY for none); tlo/thi/rate: -test_generated state ranges */
    void (*ranges)(const PetscReal *par, PetscReal *lo, PetscReal *hi, PetscReal *tlo, PetscReal *thi,
                   PetscReal *rate);
    /* Per-field absolute Newton tolerances (nf values) from the model's <model>.solver.json, or NULL; the driver's
     * default when -gen_atol_fields is not given (2026-11-29, user: per-field tolerances are the default). */
    const PetscReal *newton_atol;
} GenModel;

/* src/generated/gen_registry.c (written by codegen.py): every compiled model, NULL-terminated. */
extern const GenModel *const gen_registry[];

#endif /* GEN_MODEL_H */
