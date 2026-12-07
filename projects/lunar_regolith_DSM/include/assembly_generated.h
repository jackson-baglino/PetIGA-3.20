#ifndef ASSEMBLY_GENERATED_H
#define ASSEMBLY_GENERATED_H

/* -residual_model generated: the generic point loop (src/assembly_generated.c) and its run driver
 * (src/generated_driver.c) for any model compiled from model.json by scripts/model_development/codegen/. */

#include <petsc/private/tsimpl.h>
#include <petsc/private/snesimpl.h>
#include "petiga.h"
#include "gen_model.h"

typedef struct {
    AppCtx         *user;
    const GenModel *model;
    IGA             iga, iga_aux;       /* iga_aux: same mesh, dof = naux */
    Vec             aux_g, aux_l;       /* aux fields, global and ghosted local */
    const PetscScalar *aux_arr;         /* ghosted local array of aux_l, held for the run */
    PetscBool       aux_from_file;
    PetscReal       par[GEN_MAX_PARAMS];
    PetscReal       lo[GEN_MAX_FIELDS], hi[GEN_MAX_FIELDS];      /* domain-error bounds */
    PetscReal       tlo[GEN_MAX_FIELDS], thi[GEN_MAX_FIELDS], rate[GEN_MAX_FIELDS];
    SNES            snes;               /* for SNESSetFunctionDomainError; NULL in the self-test */
    PetscReal       norm0[GEN_MAX_FIELDS];
    PetscViewer     evo_view, ssa_view;
    PetscReal       t_out, t_interv;
    PetscInt        outp;
    IGA             iga_c;              /* dof = 4, for the contract snapshots */
    PetscReal atol_field[GEN_MAX_FIELDS]; /* -gen_atol_fields: absolute residual tolerance per field (default:
                                 the SNES atol for every field), 2026-11-29 */
    PetscReal rtol_field;     /* -gen_rtol_fields: per-field relative tolerance against a step's first residual */
    PetscBool monitor_fields; /* -gen_monitor_fields: print each field's residual and update norms at every
                                 Newton iteration (2026-11-29, energy-drift diagnosis) */
    PetscReal bounds_margin;  /* -gen_bounds_margin: allowed overshoot of a field's bounds, as a fraction of
                                * their span (2026-11-29; the hand-written solver allows phi in [-0.05, 1.05]) */
} GenCtx;

/* Mesh, time and output settings that lunar_main.c has already parsed. */
typedef struct {
    PetscInt  dim, p, C, Nx, Ny, Nz, periodic;
    PetscReal Lx, Ly, Lz;
    char      geom_file[PETSC_MAX_PATH_LEN];
    char      initial_cond[PETSC_MAX_PATH_LEN];
    PetscReal delt_t, t_final, t_start, dt_start, dtmin, dtmax, factor;
    PetscInt  adap, NRmin, NRmax, max_rej;
    PetscBool restarting, test;
} GenRunOpts;

PetscErrorCode Residual_G(IGAPoint pnt, PetscReal shift, const PetscScalar *V, PetscReal t, const PetscScalar *U,
                          PetscScalar *Re, void *ctx);
PetscErrorCode Jacobian_G(IGAPoint pnt, PetscReal shift, const PetscScalar *V, PetscReal t, const PetscScalar *U,
                          PetscScalar *Je, void *ctx);
/* Integrands for IGAComputeScalar: the 4 contract quantities, gas_fraction*rho_v, then F1 (nf*3, u_t = 0). */
PetscErrorCode Scalars_G(IGAPoint pnt, const PetscScalar *U, PetscInt n, PetscScalar *S, void *ctx);

PetscErrorCode GenRun(AppCtx *user, const GenRunOpts *o);

/* lunar_main.c: the TS residual wrapper that makes a SNES domain error collective. */
PetscErrorCode SNESTSFormFunction_DomainErrSync(SNES snes, Vec X, Vec F, void *ctx);

#endif /* ASSEMBLY_GENERATED_H */
