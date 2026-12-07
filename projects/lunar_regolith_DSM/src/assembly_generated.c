#include "assembly_generated.h"

/* The generic point loop for models compiled from model.json (scripts/model_development/codegen/). It knows
 * nothing about any model: the kernels give F0, F1 and their exact derivatives at a point, and this file turns
 * them into the weak residual
 *     R_ai = w ( N_a F0_i + sum_l dN_a/dx_l F1_il ),     w = r (the y coordinate) with -axisym, else 1,
 * and its Jacobian
 *     J_aibj = w ( N_a [dF0_i/du_j N_b + shift dF0_i/dut_j N_b + sum_m dF0_i/dg_jm dN_b/dx_m]
 *                + sum_l dN_a/dx_l [dF1_il/du_j N_b + shift dF1_il/dut_j N_b + sum_m dF1_il/dg_jm dN_b/dx_m] ).
 * Any number of fields (up to GEN_MAX_FIELDS), dimension 1 to 3. Boundaries are natural only (the driver
 * registers no boundary forms), plus whatever Dirichlet values the driver sets. */

/* Fields, time derivatives and gradients at the point; gradients padded to 3 components. */
static PetscErrorCode FormFields(IGAPoint pnt, PetscInt nf, const PetscScalar *U, const PetscScalar *V,
                                 PetscReal *u, PetscReal *ut, PetscReal *gu)
{
    PetscScalar val[GEN_MAX_FIELDS], g[GEN_MAX_FIELDS * 3];
    const PetscInt dim = pnt->dim;
    PetscErrorCode ierr;
    ierr = IGAPointFormValue(pnt, U, val); CHKERRQ(ierr);
    for (PetscInt i = 0; i < nf; i++) u[i] = PetscRealPart(val[i]);
    if (V) {
        ierr = IGAPointFormValue(pnt, V, val); CHKERRQ(ierr);
        for (PetscInt i = 0; i < nf; i++) ut[i] = PetscRealPart(val[i]);
    } else {
        for (PetscInt i = 0; i < nf; i++) ut[i] = 0.0;
    }
    ierr = IGAPointFormGrad(pnt, U, g); CHKERRQ(ierr);   /* layout [nf][dim] */
    for (PetscInt i = 0; i < nf; i++)
        for (PetscInt m = 0; m < 3; m++) gu[3 * i + m] = (m < dim) ? PetscRealPart(g[i * dim + m]) : 0.0;
    return 0;
}

/* Aux fields and their gradients at the point, from the ghosted local aux array and the element's node map
 * (the same map PetIGA uses for U: aux_iga is a clone of the solution IGA). */
static void FormAux(IGAPoint pnt, const GenCtx *g, PetscReal *aux, PetscReal *gaux)
{
    const PetscInt na = g->model->naux, dim = pnt->dim;
    for (PetscInt k = 0; k < na; k++) {
        aux[k] = g->model->aux_default[k];
        for (PetscInt m = 0; m < 3; m++) gaux[3 * k + m] = 0.0;
    }
    if (!g->aux_from_file) return;
    const PetscInt  *map = pnt->parent->mapping;
    const PetscReal *N0 = pnt->shape[0], *N1 = pnt->shape[1];
    for (PetscInt k = 0; k < na; k++) aux[k] = 0.0;
    for (PetscInt a = 0; a < pnt->nen; a++) {
        const PetscScalar *va = g->aux_arr + map[a] * na;
        for (PetscInt k = 0; k < na; k++) {
            const PetscReal v = PetscRealPart(va[k]);
            aux[k] += N0[a] * v;
            for (PetscInt m = 0; m < dim; m++) gaux[3 * k + m] += N1[a * dim + m] * v;
        }
    }
}

/* Physical point X and the integration weight: r = y with -axisym (the 2 pi cancels), else 1. */
static PetscErrorCode PointWeight(IGAPoint pnt, const GenCtx *g, PetscReal *X, PetscReal *w)
{
    PetscErrorCode ierr;
    X[0] = X[1] = X[2] = 0.0;
    ierr = IGAPointFormPoint(pnt, X); CHKERRQ(ierr);
    *w = g->user->axisym ? X[1] : 1.0;
    return 0;
}

PetscErrorCode Residual_G(IGAPoint pnt, PetscReal shift, const PetscScalar *V, PetscReal t, const PetscScalar *U,
                          PetscScalar *Re, void *ctx)
{
    GenCtx *g = (GenCtx *)ctx;
    const GenModel *M = g->model;
    const PetscInt nf = M->nf, dim = pnt->dim, nen = pnt->nen;
    (void)shift;
    if (pnt->atboundary) return 0;

    PetscReal u[GEN_MAX_FIELDS], ut[GEN_MAX_FIELDS], gu[GEN_MAX_FIELDS * 3];
    PetscReal aux[GEN_MAX_AUX], gaux[GEN_MAX_AUX * 3], X[3];
    PetscReal F0[GEN_MAX_FIELDS], F1[GEN_MAX_FIELDS * 3];
    PetscReal w;
    PetscErrorCode ierr;
    ierr = FormFields(pnt, nf, U, V, u, ut, gu); CHKERRQ(ierr);
    for (PetscInt i = 0; i < nf; i++) {
        /* Out-of-bounds trial state: the line search backs off. A round-off margin of 1e-12 of the bound's size
         * (2026-11-29): B-spline bases sum to 1 only to round-off, so a field held exactly at a bound (run 3's
         * psi_s = 1 in the pore) reads 1 + 2e-16 at quadrature points, and run 3's first test failed every
         * step with DIVERGED_FUNCTION_DOMAIN at Newton iteration 0. */
        const PetscReal span = (PetscIsInfReal(g->lo[i]) || PetscIsInfReal(g->hi[i])) ? 0.0 : g->hi[i] - g->lo[i];
        const PetscReal tol_lo = 1e-12 * PetscMax(1.0, PetscAbsReal(g->lo[i])) + g->bounds_margin * span;
        const PetscReal tol_hi = 1e-12 * PetscMax(1.0, PetscAbsReal(g->hi[i])) + g->bounds_margin * span;
        if (u[i] < g->lo[i] - tol_lo || u[i] > g->hi[i] + tol_hi) {
            if (g->snes) SNESSetFunctionDomainError(g->snes);
            return 0;
        }
    }
    FormAux(pnt, g, aux, gaux);
    ierr = PointWeight(pnt, g, X, &w); CHKERRQ(ierr);
    M->point(g->par, X, t, u, ut, gu, aux, gaux, F0, F1);

    const PetscReal *N0 = pnt->shape[0], *N1 = pnt->shape[1];
    for (PetscInt a = 0; a < nen; a++) {
        for (PetscInt i = 0; i < nf; i++) {
            PetscReal r = N0[a] * F0[i];
            for (PetscInt l = 0; l < dim; l++) r += N1[a * dim + l] * F1[3 * i + l];
            Re[a * nf + i] = w * r;
        }
    }
    return 0;
}

PetscErrorCode Jacobian_G(IGAPoint pnt, PetscReal shift, const PetscScalar *V, PetscReal t, const PetscScalar *U,
                          PetscScalar *Je, void *ctx)
{
    GenCtx *g = (GenCtx *)ctx;
    const GenModel *M = g->model;
    const PetscInt nf = M->nf, dim = pnt->dim, nen = pnt->nen;
    if (pnt->atboundary) return 0;

    PetscReal u[GEN_MAX_FIELDS], ut[GEN_MAX_FIELDS], gu[GEN_MAX_FIELDS * 3];
    PetscReal aux[GEN_MAX_AUX], gaux[GEN_MAX_AUX * 3], X[3];
    PetscReal J0u[GEN_MAX_FIELDS * GEN_MAX_FIELDS], J0ut[GEN_MAX_FIELDS * GEN_MAX_FIELDS];
    PetscReal J0g[GEN_MAX_FIELDS * GEN_MAX_FIELDS * 3];
    PetscReal J1u[GEN_MAX_FIELDS * 3 * GEN_MAX_FIELDS], J1ut[GEN_MAX_FIELDS * 3 * GEN_MAX_FIELDS];
    PetscReal J1g[GEN_MAX_FIELDS * 3 * GEN_MAX_FIELDS * 3];
    PetscReal A0[GEN_MAX_FIELDS * GEN_MAX_FIELDS], A1[GEN_MAX_FIELDS * 3 * GEN_MAX_FIELDS];
    PetscReal w;
    PetscErrorCode ierr;
    ierr = FormFields(pnt, nf, U, V, u, ut, gu); CHKERRQ(ierr);
    FormAux(pnt, g, aux, gaux);
    ierr = PointWeight(pnt, g, X, &w); CHKERRQ(ierr);
    M->point_jac(g->par, X, t, u, ut, gu, aux, gaux, J0u, J0ut, J0g, J1u, J1ut, J1g);

    const PetscReal *N0 = pnt->shape[0], *N1 = pnt->shape[1];
    for (PetscInt b = 0; b < nen; b++) {
        /* Everything that depends on b: A0[i][j] (tested by N_a) and A1[i][l][j] (tested by dN_a/dx_l). */
        for (PetscInt i = 0; i < nf; i++) {
            for (PetscInt j = 0; j < nf; j++) {
                const PetscInt ij = i * nf + j;
                PetscReal s = (J0u[ij] + shift * J0ut[ij]) * N0[b];
                for (PetscInt m = 0; m < dim; m++) s += J0g[ij * 3 + m] * N1[b * dim + m];
                A0[ij] = s;
                for (PetscInt l = 0; l < dim; l++) {
                    const PetscInt k = (i * 3 + l) * nf + j;
                    PetscReal q = (J1u[k] + shift * J1ut[k]) * N0[b];
                    for (PetscInt m = 0; m < dim; m++) q += J1g[k * 3 + m] * N1[b * dim + m];
                    A1[k] = q;
                }
            }
        }
        for (PetscInt a = 0; a < nen; a++) {
            for (PetscInt i = 0; i < nf; i++) {
                for (PetscInt j = 0; j < nf; j++) {
                    PetscReal s = N0[a] * A0[i * nf + j];
                    for (PetscInt l = 0; l < dim; l++) s += N1[a * dim + l] * A1[(i * 3 + l) * nf + j];
                    Je[((a * nf + i) * nen + b) * nf + j] += w * s;
                }
            }
        }
    }
    return 0;
}

PetscErrorCode Scalars_G(IGAPoint pnt, const PetscScalar *U, PetscInt n, PetscScalar *S, void *ctx)
{
    GenCtx *g = (GenCtx *)ctx;
    const GenModel *M = g->model;
    const PetscInt nf = M->nf;
    PetscReal u[GEN_MAX_FIELDS], ut[GEN_MAX_FIELDS], gu[GEN_MAX_FIELDS * 3];
    PetscReal aux[GEN_MAX_AUX], gaux[GEN_MAX_AUX * 3], X[3], c[GEN_NCONTRACT];
    PetscReal F0[GEN_MAX_FIELDS], F1[GEN_MAX_FIELDS * 3];
    (void)n;
    PetscReal w;
    PetscErrorCode ierr;
    ierr = FormFields(pnt, nf, U, NULL, u, ut, gu); CHKERRQ(ierr);
    FormAux(pnt, g, aux, gaux);
    ierr = PointWeight(pnt, g, X, &w); CHKERRQ(ierr);
    M->to_contract(g->par, X, u, aux, c);
    M->point(g->par, X, 0.0, u, ut, gu, aux, gaux, F0, F1);
    for (PetscInt k = 0; k < GEN_NCONTRACT; k++) S[k] = w * c[k];
    S[GEN_NCONTRACT] = w * c[1] * c[3];                    /* gas_fraction * rho_v */
    for (PetscInt k = 0; k < 3 * nf; k++) S[GEN_NCONTRACT + 1 + k] = w * F1[k];
    return 0;
}
