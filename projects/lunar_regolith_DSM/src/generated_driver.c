#include "NASA_main.h"
#include "assembly_generated.h"

/* Run driver for -residual_model generated (see src/assembly_generated.c for the point loop and
 * studies/codegen/README.md for use). lunar_main.c calls GenRun() after it has parsed every option and computed
 * every derived parameter (eps, mob_sub, alph_sub, rhovs0, ...), and before it builds its own 3-field problem;
 * GenRun builds an IGA with the model's number of fields on the same mesh options and runs it to the end.
 *
 * Options read here:
 *   -generated_model <name>     which compiled model (default: the only one, if only one is compiled)
 *   -gen_<param> <value>        override any model parameter
 *   -aux_file <file> | -psi_file <file>
 *                               aux fields (PETSc binary vector, aux fields interleaved, natural node order;
 *                               scripts/model_development/codegen/write_state.py aux). Default: aux defaults.
 *   -gen_dirichlet "T:x0=-20.5,T:x1=-19.5"
 *                               Dirichlet values: field:<axis x|y|z><side 0|1>=value, comma separated
 *   -gen_init_contract ice,gas,T,rho_v
 *                               initial state from these contract values via from_contract (default:
 *                               0, psi, temp0, hum0*rhovs0). -initial_cond <sol file> reads a state instead.
 *   -test_generated 1           self-test, then exit
 * Output (in $folder): igasol.dat and aux.dat at step 0; sol_NNNNN.dat (the fields) and contract_NNNNN.dat
 * (ice_fraction, gas_fraction, T, rho_v at the nodes: to_contract of the nodal values) at each snapshot;
 * gen_evo.dat (integrals, one row per step); SSA_evo.dat (the solver's 8-column layout, for restarts);
 * gen_info.txt (model, sha256, parameter values, file layout). */

static PetscErrorCode FindModel(const GenModel **out)
{
    char      name[64] = "";
    PetscBool set = PETSC_FALSE;
    PetscInt  n = 0;
    PetscErrorCode ierr;
    PetscFunctionBegin;
    ierr = PetscOptionsGetString(NULL, NULL, "-generated_model", name, sizeof(name), &set); CHKERRQ(ierr);
    *out = NULL;
    for (PetscInt k = 0; gen_registry[k]; k++) {
        n++;
        if (set && !strcmp(gen_registry[k]->name, name)) *out = gen_registry[k];
    }
    if (!set && n == 1) *out = gen_registry[0];
    if (!*out) {
        ierr = PetscPrintf(PETSC_COMM_WORLD, "Compiled models:"); CHKERRQ(ierr);
        for (PetscInt k = 0; gen_registry[k]; k++) {
            ierr = PetscPrintf(PETSC_COMM_WORLD, " %s", gen_registry[k]->name); CHKERRQ(ierr);
        }
        ierr = PetscPrintf(PETSC_COMM_WORLD, "\n"); CHKERRQ(ierr);
        SETERRQ(PETSC_COMM_WORLD, PETSC_ERR_ARG_WRONG, "-generated_model %s: not compiled (or not given)",
                set ? name : "(unset)");
    }
    PetscFunctionReturn(0);
}

/* The same mesh as lunar_main.c would build: -geom_file, or a uniform tensor patch. */
static PetscErrorCode SetupIGA(const GenRunOpts *o, PetscInt dof, IGA *out)
{
    IGA iga;
    PetscErrorCode ierr;
    PetscFunctionBegin;
    ierr = IGACreate(PETSC_COMM_WORLD, &iga); CHKERRQ(ierr);
    ierr = IGASetDim(iga, o->dim); CHKERRQ(ierr);
    ierr = IGASetDof(iga, dof); CHKERRQ(ierr);
    if (o->geom_file[0] != '\0') {
        ierr = IGARead(iga, o->geom_file); CHKERRQ(ierr);
    } else {
        const PetscInt  N[3] = {o->Nx, o->Ny, o->Nz};
        const PetscReal L[3] = {o->Lx, o->Ly, o->Lz};
        for (PetscInt d = 0; d < o->dim; d++) {
            IGAAxis axis;
            ierr = IGAGetAxis(iga, d, &axis); CHKERRQ(ierr);
            if (o->periodic == 1) { ierr = IGAAxisSetPeriodic(axis, PETSC_TRUE); CHKERRQ(ierr); }
            ierr = IGAAxisSetDegree(axis, o->p); CHKERRQ(ierr);
            ierr = IGAAxisInitUniform(axis, N[d], 0.0, L[d], o->C); CHKERRQ(ierr);
        }
    }
    ierr = IGASetFromOptions(iga); CHKERRQ(ierr);
    ierr = IGASetUp(iga); CHKERRQ(ierr);
    *out = iga;
    PetscFunctionReturn(0);
}

/* Greville abscissa of node A on axis d (parametric; equal to the physical coordinate on a uniform patch). */
static PetscErrorCode Greville(IGA iga, PetscInt d, PetscInt A, PetscReal *x)
{
    IGAAxis    axis;
    PetscInt   m, p;
    PetscReal *U;
    PetscErrorCode ierr;
    PetscFunctionBegin;
    ierr = IGAGetAxis(iga, d, &axis); CHKERRQ(ierr);
    ierr = IGAAxisGetKnots(axis, &m, &U); CHKERRQ(ierr);
    ierr = IGAAxisGetDegree(axis, &p); CHKERRQ(ierr);
    *x = 0.0;
    if (p < 1) PetscFunctionReturn(0);
    for (PetscInt k = 1; k <= p && A + k <= m; k++) *x += U[A + k];
    *x /= (PetscReal)p;
    PetscFunctionReturn(0);
}

/* Owned node box of the global vectors: start and width per axis (unused axes: 0 and 1). */
static void OwnedBox(IGA iga, PetscInt dim, PetscInt s[3], PetscInt w[3])
{
    for (PetscInt d = 0; d < 3; d++) {
        s[d] = (d < dim) ? iga->node_lstart[d] : 0;
        w[d] = (d < dim) ? iga->node_lwidth[d] : 1;
    }
}

static PetscErrorCode ReadAux(GenCtx *g)
{
    char      file[PETSC_MAX_PATH_LEN] = "";
    PetscBool set_a = PETSC_FALSE, set_p = PETSC_FALSE;
    const PetscInt na = g->model->naux;
    PetscErrorCode ierr;
    PetscFunctionBegin;
    ierr = IGAClone(g->iga, na, &g->iga_aux); CHKERRQ(ierr);
    ierr = IGACreateVec(g->iga_aux, &g->aux_g); CHKERRQ(ierr);
    ierr = PetscOptionsGetString(NULL, NULL, "-aux_file", file, sizeof(file), &set_a); CHKERRQ(ierr);
    if (!set_a) { ierr = PetscOptionsGetString(NULL, NULL, "-psi_file", file, sizeof(file), &set_p); CHKERRQ(ierr); }
    if (set_a || set_p) {
        ierr = IGAReadVec(g->iga_aux, g->aux_g, file); CHKERRQ(ierr);
        g->aux_from_file = PETSC_TRUE;
        for (PetscInt k = 0; k < na; k++) {
            PetscReal amin, amax;
            ierr = VecStrideMin(g->aux_g, k, NULL, &amin); CHKERRQ(ierr);
            ierr = VecStrideMax(g->aux_g, k, NULL, &amax); CHKERRQ(ierr);
            ierr = PetscPrintf(PETSC_COMM_WORLD, "   aux %s from %s: range [%.6g, %.6g]\n",
                               g->model->aux_names[k], file, (double)amin, (double)amax); CHKERRQ(ierr);
        }
    } else {
        for (PetscInt k = 0; k < na; k++) {
            ierr = VecStrideSet(g->aux_g, k, g->model->aux_default[k]); CHKERRQ(ierr);
            ierr = PetscPrintf(PETSC_COMM_WORLD, "   aux %s = %g everywhere (no -aux_file/-psi_file)\n",
                               g->model->aux_names[k], (double)g->model->aux_default[k]); CHKERRQ(ierr);
        }
    }
    ierr = IGAGetLocalVecArray(g->iga_aux, g->aux_g, &g->aux_l, &g->aux_arr); CHKERRQ(ierr);
    PetscFunctionReturn(0);
}

/* -gen_dirichlet "T:x0=-20.5,T:x1=-19.5" */
static PetscErrorCode ApplyDirichlet(GenCtx *g, PetscInt dim)
{
    char      spec[1024] = "";
    PetscBool set = PETSC_FALSE;
    PetscErrorCode ierr;
    PetscFunctionBegin;
    ierr = PetscOptionsGetString(NULL, NULL, "-gen_dirichlet", spec, sizeof(spec), &set); CHKERRQ(ierr);
    if (!set) PetscFunctionReturn(0);
    char *save = NULL;
    for (char *tok = strtok_r(spec, ",", &save); tok; tok = strtok_r(NULL, ",", &save)) {
        char *colon = strchr(tok, ':'), *eq = strchr(tok, '=');
        while (*tok == ' ') tok++;
        if (!colon || !eq || eq < colon + 3)
            SETERRQ(PETSC_COMM_WORLD, PETSC_ERR_ARG_WRONG, "-gen_dirichlet item '%s': expected field:x0=value", tok);
        *colon = '\0';
        PetscInt field = -1;
        for (PetscInt i = 0; i < g->model->nf; i++)
            if (!strcmp(tok, g->model->field_names[i])) field = i;
        const char ax = colon[1], sd = colon[2];
        const PetscInt axis = (ax == 'x') ? 0 : (ax == 'y') ? 1 : (ax == 'z') ? 2 : -1;
        const PetscInt side = (sd == '0') ? 0 : (sd == '1') ? 1 : -1;
        char *end = NULL;
        const double val = strtod(eq + 1, &end);
        if (field < 0 || axis < 0 || axis >= dim || side < 0 || end == eq + 1)
            SETERRQ(PETSC_COMM_WORLD, PETSC_ERR_ARG_WRONG, "-gen_dirichlet: bad item '%s:%s'", tok, colon + 1);
        ierr = IGASetBoundaryValue(g->iga, axis, side, field, (PetscScalar)val); CHKERRQ(ierr);
        ierr = PetscPrintf(PETSC_COMM_WORLD, "   Dirichlet %s = %.10g on %c%c\n", tok, val, ax, sd); CHKERRQ(ierr);
    }
    PetscFunctionReturn(0);
}

/* U at every owned node from contract values via from_contract. */
static PetscErrorCode InitialState(GenCtx *g, PetscInt dim, Vec U)
{
    const GenModel *M = g->model;
    const PetscInt nf = M->nf, na = M->naux;
    PetscReal cin[GEN_NCONTRACT] = {0.0, -1.0, g->user->temp0, g->user->hum0 * g->user->rhovs0};
    PetscInt  nc = GEN_NCONTRACT;
    PetscBool set = PETSC_FALSE;
    PetscInt  s[3], w[3];
    PetscScalar *u;
    const PetscScalar *a;
    PetscErrorCode ierr;
    PetscFunctionBegin;
    ierr = PetscOptionsGetRealArray(NULL, NULL, "-gen_init_contract", cin, &nc, &set); CHKERRQ(ierr);
    if (set && nc != GEN_NCONTRACT)
        SETERRQ(PETSC_COMM_WORLD, PETSC_ERR_ARG_SIZ, "-gen_init_contract needs 4 values: ice,gas,T,rho_v");
    ierr = PetscPrintf(PETSC_COMM_WORLD, "   initial state from contract: ice %g, gas %s, T %g, rho_v %g\n",
                       (double)cin[0], set ? "(given)" : "psi", (double)cin[2], (double)cin[3]); CHKERRQ(ierr);
    OwnedBox(g->iga, dim, s, w);
    ierr = VecGetArray(U, &u); CHKERRQ(ierr);
    ierr = VecGetArrayRead(g->aux_g, &a); CHKERRQ(ierr);
    for (PetscInt k = 0; k < w[2]; k++)
        for (PetscInt j = 0; j < w[1]; j++)
            for (PetscInt i = 0; i < w[0]; i++) {
                const PetscInt node = (k * w[1] + j) * w[0] + i, idx[3] = {s[0] + i, s[1] + j, s[2] + k};
                PetscReal X[3] = {0.0, 0.0, 0.0}, aux[GEN_MAX_AUX], c[GEN_NCONTRACT], val[GEN_MAX_FIELDS];
                for (PetscInt d = 0; d < dim; d++) { ierr = Greville(g->iga, d, idx[d], &X[d]); CHKERRQ(ierr); }
                for (PetscInt q = 0; q < na; q++) aux[q] = PetscRealPart(a[node * na + q]);
                for (PetscInt q = 0; q < GEN_NCONTRACT; q++) c[q] = cin[q];
                if (!set) c[1] = aux[0];        /* psi is aux 0 or not: the default gas is the first aux */
                M->from_contract(g->par, X, c, aux, val);
                for (PetscInt f = 0; f < nf; f++) u[node * nf + f] = val[f];
            }
    ierr = VecRestoreArrayRead(g->aux_g, &a); CHKERRQ(ierr);
    ierr = VecRestoreArray(U, &u); CHKERRQ(ierr);
    PetscFunctionReturn(0);
}

/* Contract fields at the nodes: to_contract of the nodal (control) values. Exact as a field for maps linear in
 * the fields; otherwise a nodal approximation. */
static PetscErrorCode ContractVec(GenCtx *g, PetscInt dim, Vec U, Vec Cv)
{
    const GenModel *M = g->model;
    const PetscInt nf = M->nf, na = M->naux;
    PetscInt s[3], w[3];
    const PetscScalar *u, *a;
    PetscScalar *c;
    PetscErrorCode ierr;
    PetscFunctionBegin;
    OwnedBox(g->iga, dim, s, w);
    ierr = VecGetArrayRead(U, &u); CHKERRQ(ierr);
    ierr = VecGetArrayRead(g->aux_g, &a); CHKERRQ(ierr);
    ierr = VecGetArray(Cv, &c); CHKERRQ(ierr);
    for (PetscInt k = 0; k < w[2]; k++)
        for (PetscInt j = 0; j < w[1]; j++)
            for (PetscInt i = 0; i < w[0]; i++) {
                const PetscInt node = (k * w[1] + j) * w[0] + i, idx[3] = {s[0] + i, s[1] + j, s[2] + k};
                PetscReal X[3] = {0.0, 0.0, 0.0}, aux[GEN_MAX_AUX], val[GEN_MAX_FIELDS], cc[GEN_NCONTRACT];
                for (PetscInt d = 0; d < dim; d++) { ierr = Greville(g->iga, d, idx[d], &X[d]); CHKERRQ(ierr); }
                for (PetscInt q = 0; q < na; q++) aux[q] = PetscRealPart(a[node * na + q]);
                for (PetscInt f = 0; f < nf; f++) val[f] = PetscRealPart(u[node * nf + f]);
                M->to_contract(g->par, X, val, aux, cc);
                for (PetscInt q = 0; q < GEN_NCONTRACT; q++) c[node * GEN_NCONTRACT + q] = cc[q];
            }
    ierr = VecRestoreArray(Cv, &c); CHKERRQ(ierr);
    ierr = VecRestoreArrayRead(g->aux_g, &a); CHKERRQ(ierr);
    ierr = VecRestoreArrayRead(U, &u); CHKERRQ(ierr);
    PetscFunctionReturn(0);
}

static const char *OutDir(void)
{
    const char *dir = getenv("folder");
    return dir ? dir : ".";
}

static PetscErrorCode GenMonitor(TS ts, PetscInt step, PetscReal t, Vec U, void *ctx)
{
    GenCtx *g = (GenCtx *)ctx;
    const GenModel *M = g->model;
    const PetscInt nf = M->nf, ns = GEN_NCONTRACT + 1 + 3 * nf;
    PetscScalar S[GEN_NCONTRACT + 1 + 3 * GEN_MAX_FIELDS];
    PetscReal dt;
    char fname[PETSC_MAX_PATH_LEN];
    PetscErrorCode ierr;
    PetscFunctionBegin;
    ierr = TSGetTimeStep(ts, &dt); CHKERRQ(ierr);
    /* S: integrals of ice, gas, T, rho_v, gas*rho_v, then of F1 per field and direction (Scalars_G). */
    ierr = IGAComputeScalar(g->iga, U, ns, S, Scalars_G, g); CHKERRQ(ierr);
    const PetscReal ice = PetscRealPart(S[0]), gas = PetscRealPart(S[1]), gasrv = PetscRealPart(S[4]);
    if (!g->evo_view) {
        ierr = PetscSNPrintf(fname, sizeof(fname), "%s/gen_evo.dat", OutDir()); CHKERRQ(ierr);
        ierr = PetscViewerASCIIOpen(PETSC_COMM_WORLD, fname, &g->evo_view); CHKERRQ(ierr);
        ierr = PetscViewerASCIIPrintf(g->evo_view, "# step t dt int_ice_fraction int_gas_fraction int_T int_rho_v "
                                      "int_gas_fraction_rho_v"); CHKERRQ(ierr);
        for (PetscInt i = 0; i < nf; i++)
            for (PetscInt l = 0; l < 3; l++) {
                ierr = PetscViewerASCIIPrintf(g->evo_view, " int_F1_%s_%c", M->field_names[i], "xyz"[l]); CHKERRQ(ierr);
            }
        ierr = PetscViewerASCIIPrintf(g->evo_view, "\n"); CHKERRQ(ierr);
        ierr = PetscSNPrintf(fname, sizeof(fname), "%s/SSA_evo.dat", OutDir()); CHKERRQ(ierr);
        ierr = PetscViewerASCIIOpen(PETSC_COMM_WORLD, fname, &g->ssa_view); CHKERRQ(ierr);
    }
    ierr = PetscViewerASCIIPrintf(g->evo_view, "%d %.16e %.16e", (int)step, (double)t, (double)dt); CHKERRQ(ierr);
    for (PetscInt k = 0; k < ns; k++) {
        ierr = PetscViewerASCIIPrintf(g->evo_view, " %.16e", (double)PetscRealPart(S[k])); CHKERRQ(ierr);
    }
    ierr = PetscViewerASCIIPrintf(g->evo_view, "\n"); CHKERRQ(ierr);
    ierr = PetscViewerFlush(g->evo_view); CHKERRQ(ierr);
    /* SSA_evo.dat in the solver's layout (no interface measure here, so column 0 is 0): the restart path
     * (RestartStateFromLog) reads t and dt from it. */
    ierr = PetscViewerASCIIPrintf(g->ssa_view, "%e %e %.16e %d %.16e %e %e %e\n", 0.0, (double)ice, (double)t,
                                  (int)step, (double)dt, (double)gas, (double)gasrv,
                                  (double)(g->user->rho_ice * ice + gasrv)); CHKERRQ(ierr);
    ierr = PetscViewerFlush(g->ssa_view); CHKERRQ(ierr);
    ierr = PetscPrintf(PETSC_COMM_WORLD, "GEN step %5d  t %.6e  dt %.4e  int(ice) %.6e  int(T) %.6e\n",
                       (int)step, (double)t, (double)dt, (double)ice, (double)PetscRealPart(S[2])); CHKERRQ(ierr);

    /* Snapshots: steps 0 and 1 always, then every -outp steps, or every t_interv when -outp 0. */
    PetscBool print = (step <= 1) ? PETSC_TRUE : PETSC_FALSE;
    if (!print) print = (g->outp > 0) ? (PetscBool)(step % g->outp == 0) : (PetscBool)(t >= g->t_out);
    if (step == 0) {
        ierr = PetscSNPrintf(fname, sizeof(fname), "%s/igasol.dat", OutDir()); CHKERRQ(ierr);
        ierr = IGAWrite(g->iga, fname); CHKERRQ(ierr);
        ierr = PetscSNPrintf(fname, sizeof(fname), "%s/aux.dat", OutDir()); CHKERRQ(ierr);
        ierr = IGAWriteVec(g->iga_aux, g->aux_g, fname); CHKERRQ(ierr);
    }
    if (print) {
        Vec Cv;
        while (g->t_out <= t) g->t_out += g->t_interv;
        ierr = PetscSNPrintf(fname, sizeof(fname), "%s/sol_%05d.dat", OutDir(), (int)step); CHKERRQ(ierr);
        ierr = IGAWriteVec(g->iga, U, fname); CHKERRQ(ierr);
        ierr = IGACreateVec(g->iga_c, &Cv); CHKERRQ(ierr);
        ierr = ContractVec(g, g->iga->dim, U, Cv); CHKERRQ(ierr);
        ierr = PetscSNPrintf(fname, sizeof(fname), "%s/contract_%05d.dat", OutDir(), (int)step); CHKERRQ(ierr);
        ierr = IGAWriteVec(g->iga_c, Cv, fname); CHKERRQ(ierr);
        ierr = VecDestroy(&Cv); CHKERRQ(ierr);
    }
    PetscFunctionReturn(0);
}

/* Per-field convergence, as SNESDOFConvergence (snes_convergence.c) but for any number of fields: never at
 * iteration 0; each field must meet rtol (against its own iteration-0 norm), atol, or stol. */
static PetscErrorCode GenConverged(SNES snes, PetscInt it, PetscReal xnorm, PetscReal gnorm, PetscReal fnorm,
                                   SNESConvergedReason *reason, void *ctx)
{
    GenCtx *g = (GenCtx *)ctx;
    const PetscInt nf = g->model->nf;
    Vec F, X, dX;
    PetscReal atol, rtol, stol;
    PetscInt maxit, maxf;
    PetscErrorCode ierr;
    PetscFunctionBegin;
    (void)xnorm; (void)gnorm;
    *reason = SNES_CONVERGED_ITERATING;
    if (PetscIsInfOrNanReal(fnorm)) { *reason = SNES_DIVERGED_FNORM_NAN; PetscFunctionReturn(0); }
    ierr = SNESGetTolerances(snes, &atol, &rtol, &stol, &maxit, &maxf); CHKERRQ(ierr);
    ierr = SNESGetFunction(snes, &F, NULL, NULL); CHKERRQ(ierr);
    ierr = SNESGetSolution(snes, &X); CHKERRQ(ierr);
    ierr = SNESGetSolutionUpdate(snes, &dX); CHKERRQ(ierr);
    PetscBool all = PETSC_TRUE;
    for (PetscInt i = 0; i < nf; i++) {
        PetscReal nF, nX, ndX;
        ierr = VecStrideNorm(F, i, NORM_2, &nF); CHKERRQ(ierr);
        ierr = VecStrideNorm(X, i, NORM_2, &nX); CHKERRQ(ierr);
        ierr = VecStrideNorm(dX, i, NORM_2, &ndX); CHKERRQ(ierr);
        if (it == 0) g->norm0[i] = (nF < 1.0e-30) ? 1.0 : nF;
        /* Per-field mode (a per-field tolerance from -gen_atol_fields or the model): a field converges when its
         * residual is below its own absolute tolerance (or 1e-12 of its first residual); the SNES rtol, atol and
         * stol are not used. stol with T in kelvin accepted 2.5e-4 K updates, and atol 1e-6 was above every
         * residual of run 3's model (energy drift 3.5 % of the latent heat in 20 s; 2026-11-29). */
        PetscBool ok;
        if (g->atol_field[i] >= 0.0)
            ok = (PetscBool)(nF < g->atol_field[i] || nF <= g->rtol_field * g->norm0[i] ||
                             (it >= 1 && ndX <= 1e-12 * nX));   /* Newton no longer moves the field: round-off floor */
        else ok = (PetscBool)(nF <= rtol * g->norm0[i] || nF < atol || ndX <= stol * nX);
        if (g->monitor_fields) {
            ierr = PetscPrintf(PETSC_COMM_WORLD, "  GENMON it %d field %d |F| %.6e |F|/|F0| %.3e |dX|/|X| %.3e ok %d\n",
                               (int)it, (int)i, (double)nF, (double)(nF / g->norm0[i]),
                               (double)(nX > 0 ? ndX / nX : ndX), (int)ok); CHKERRQ(ierr);
        }
        if (!ok) all = PETSC_FALSE;
    }
    if (it >= 1 && all) *reason = SNES_CONVERGED_FNORM_RELATIVE;
    else if (it >= maxit) *reason = SNES_DIVERGED_MAX_IT;
    PetscFunctionReturn(0);
}

/* ||a - b|| / ||a|| per field of the vectors (largest over calls in worst[]). */
static PetscErrorCode WorstRel(Vec a, Vec b, PetscInt nf, PetscReal *worst)
{
    Vec d;
    PetscErrorCode ierr;
    PetscFunctionBegin;
    ierr = VecDuplicate(a, &d); CHKERRQ(ierr);
    ierr = VecWAXPY(d, -1.0, b, a); CHKERRQ(ierr);
    for (PetscInt f = 0; f < nf; f++) {
        PetscReal nd, na;
        ierr = VecStrideNorm(d, f, NORM_2, &nd); CHKERRQ(ierr);
        ierr = VecStrideNorm(a, f, NORM_2, &na); CHKERRQ(ierr);
        const PetscReal r = (na > 0.0) ? nd / na : nd;
        if (r > worst[f]) worst[f] = r;
    }
    ierr = VecDestroy(&d); CHKERRQ(ierr);
    PetscFunctionReturn(0);
}

/* A random vector: field f uniform in [lo_f, hi_f] (lo = -hi for a direction). */
static PetscErrorCode RandomFields(Vec v, PetscRandom rnd, PetscInt nf, const PetscReal *lo, const PetscReal *hi)
{
    PetscInt n;
    PetscScalar *x;
    PetscErrorCode ierr;
    PetscFunctionBegin;
    ierr = VecGetLocalSize(v, &n); CHKERRQ(ierr);
    ierr = VecGetArray(v, &x); CHKERRQ(ierr);
    for (PetscInt k = 0; k < n; k++) {
        PetscReal r;
        ierr = PetscRandomGetValueReal(rnd, &r); CHKERRQ(ierr);
        x[k] = lo[k % nf] + (hi[k % nf] - lo[k % nf]) * r;
    }
    ierr = VecRestoreArray(v, &x); CHKERRQ(ierr);
    PetscFunctionReturn(0);
}

/* -test_generated: on a random state (each field uniform in its test_range, away from kinks) with a random
 * U_t of size rate_scale,
 *   1. if the model says compare_with A1: per field ||F_gen - F_A1|| / ||F_A1||;
 *   2. per field, worst over 3 random directions v of ||J v - FD|| / ||J v||, central differences with h = 1e-6
 *      (h_t = 1 for U_t alone: exact for F up to quadratic in U_t; v of size test_range width):
 *        "U"     J(shift 0) v                      vs [F(U + h v, V) - F(U - h v, V)] / 2h
 *        "U_t"   [J(shift s) - J(shift 0)] v / s   vs [F(U, V + h_t v) - F(U, V - h_t v)] / 2h_t, s = 1e4
 *                (s large so the stiffness part, which cancels, leaves little round-off)
 *        "both"  J(shift a) v, a = 10              vs [F(U + h v, V + a h v) - F(U - h v, V - a h v)] / 2h
 * Prints the numbers (lines start with TEST_GENERATED) and returns; studies/codegen/tests/check_selftest.py
 * grades them. */
static PetscErrorCode SelfTest(GenCtx *g, const GenRunOpts *o)
{
    const GenModel *M = g->model;
    const PetscInt nf = M->nf;
    /* Finite-difference step for U and "both": 1e-6 since 2026-11-28 (1e-7 before). On run 3b's model (T in kelvin)
     * the 1e-7 check missed 1e-6 by round-off alone: the error scaled as 1/h, 1.48e-5, 1.48e-6, 1.48e-7 at
     * h = 1e-8, 1e-7, 1e-6, with no truncation floor. 1e-6 is near the optimal central step (3 eps)^(1/3) ~ 7e-6
     * for v of the size of the test range; the user approved it. -test_generated_h overrides it. */
    PetscReal h = 1.0e-6;
    const PetscReal h_t = 1.0, s_t = 1.0e4, a_shift = 10.0, t = 0.0;
    PetscErrorCode ierr0 = PetscOptionsGetReal(NULL, NULL, "-test_generated_h", &h, NULL); CHKERRQ(ierr0);
    PetscReal nlo[GEN_MAX_FIELDS] = {0.0}, nhi[GEN_MAX_FIELDS] = {0.0}, vlo[GEN_MAX_FIELDS] = {0.0}, vhi[GEN_MAX_FIELDS] = {0.0};
    Vec U, V, F, Fa, Fp, Fm, Up, Vp, v, Jv, Jv1;
    Mat J0, J1, Ja;
    PetscRandom rnd;
    PetscErrorCode ierr;
    PetscFunctionBegin;
    for (PetscInt f = 0; f < nf; f++) {
        nlo[f] = -g->rate[f]; nhi[f] = g->rate[f];
        vhi[f] = g->thi[f] - g->tlo[f]; vlo[f] = -vhi[f];
    }
    ierr = IGACreateVec(g->iga, &U); CHKERRQ(ierr);
    ierr = VecDuplicate(U, &V); CHKERRQ(ierr);
    ierr = VecDuplicate(U, &F); CHKERRQ(ierr);
    ierr = VecDuplicate(U, &Fa); CHKERRQ(ierr);
    ierr = VecDuplicate(U, &Fp); CHKERRQ(ierr);
    ierr = VecDuplicate(U, &Fm); CHKERRQ(ierr);
    ierr = VecDuplicate(U, &Up); CHKERRQ(ierr);
    ierr = VecDuplicate(U, &Vp); CHKERRQ(ierr);
    ierr = VecDuplicate(U, &v); CHKERRQ(ierr);
    ierr = VecDuplicate(U, &Jv); CHKERRQ(ierr);
    ierr = VecDuplicate(U, &Jv1); CHKERRQ(ierr);
    ierr = IGACreateMat(g->iga, &J0); CHKERRQ(ierr);
    ierr = IGACreateMat(g->iga, &J1); CHKERRQ(ierr);
    ierr = IGACreateMat(g->iga, &Ja); CHKERRQ(ierr);
    ierr = PetscRandomCreate(PETSC_COMM_WORLD, &rnd); CHKERRQ(ierr);
    ierr = PetscRandomSetType(rnd, PETSCRAND48); CHKERRQ(ierr);
    ierr = PetscRandomSetInterval(rnd, 0.0, 1.0); CHKERRQ(ierr);
    ierr = PetscRandomSetSeed(rnd, 20261123UL); CHKERRQ(ierr);
    ierr = PetscRandomSeed(rnd); CHKERRQ(ierr);

    ierr = RandomFields(U, rnd, nf, g->tlo, g->thi); CHKERRQ(ierr);
    ierr = RandomFields(V, rnd, nf, nlo, nhi); CHKERRQ(ierr);
    if (o->initial_cond[0] != '\0') {
        /* The state of a real run (2026-11-29): -initial_cond with -test_generated checks the Jacobian at that
         * state, with U_t = 0, instead of at a random interior state (run 3's first test could not take a step
         * from a state the random self-test never reaches: sharp grains, pure pore, phi at 0 and 1). */
        ierr = IGAReadVec(g->iga, U, o->initial_cond); CHKERRQ(ierr);
        ierr = VecZeroEntries(V); CHKERRQ(ierr);
        ierr = PetscPrintf(PETSC_COMM_WORLD, " TEST_GENERATED state from %s, U_t = 0\n", o->initial_cond); CHKERRQ(ierr);
        /* Fields of a real state sit on their bounds (psi_s = 1 in the pore, phi = 0 and 1), and the bounds check
         * zeroes the residual at any point a perturbation pushes out of bounds, which would make the finite
         * differences meaningless. The derivative check is of the expressions, so bounds are off here. */
        for (PetscInt f = 0; f < nf; f++) { g->lo[f] = PETSC_NINFINITY; g->hi[f] = PETSC_INFINITY; }
    }
    ierr = PetscPrintf(PETSC_COMM_WORLD, "\n TEST_GENERATED model %s sha256 %s fields %d aux_file %d\n", M->name,
                       M->sha256, (int)nf, (int)g->aux_from_file); CHKERRQ(ierr);
    for (PetscInt f = 0; f < nf; f++) {
        ierr = PetscPrintf(PETSC_COMM_WORLD, " TEST_GENERATED range %-8s [%.6e, %.6e]  rate %.3e\n",
                           M->field_names[f], (double)g->tlo[f], (double)g->thi[f], (double)g->rate[f]); CHKERRQ(ierr);
    }
    ierr = IGAComputeIFunction(g->iga, a_shift, V, t, U, F); CHKERRQ(ierr);

    if (!strcmp(M->compare_with, "A1")) {
        PetscReal rel[GEN_MAX_FIELDS] = {0.0};
        ierr = IGASetFormIFunction(g->iga, Residual_A1, g->user); CHKERRQ(ierr);
        ierr = IGAComputeIFunction(g->iga, a_shift, V, t, U, Fa); CHKERRQ(ierr);
        ierr = IGASetFormIFunction(g->iga, Residual_G, g); CHKERRQ(ierr);
        ierr = WorstRel(Fa, F, nf, rel); CHKERRQ(ierr);
        for (PetscInt f = 0; f < nf; f++) {
            PetscReal na;
            ierr = VecStrideNorm(Fa, f, NORM_2, &na); CHKERRQ(ierr);
            ierr = PetscPrintf(PETSC_COMM_WORLD, " TEST_GENERATED residual_vs_A1 %-8s ||F_A1|| = %.6e  rel = %.6e\n",
                               M->field_names[f], (double)na, (double)rel[f]); CHKERRQ(ierr);
        }
    }

    ierr = IGAComputeIJacobian(g->iga, 0.0, V, t, U, J0); CHKERRQ(ierr);
    ierr = IGAComputeIJacobian(g->iga, s_t, V, t, U, J1); CHKERRQ(ierr);
    ierr = IGAComputeIJacobian(g->iga, a_shift, V, t, U, Ja); CHKERRQ(ierr);
    const char *mode[3] = {"U", "U_t", "both"};
    for (PetscInt md = 0; md < 3; md++) {
        PetscReal worst[GEN_MAX_FIELDS] = {0.0};
        for (PetscInt k = 0; k < 3; k++) {
            ierr = RandomFields(v, rnd, nf, vlo, vhi); CHKERRQ(ierr);
            /* U_t alone: the gradient terms make |F| >> |dF/dU_t v|, so a small step drowns in their round-off
             * (1e-7: 3e-6 relative on A1, worse on heat_psi). A central difference is exact for F up to
             * quadratic in U_t, so this mode uses h_t = 1 (v is already of the size of the test range). */
            const PetscReal hm = (md == 1) ? h_t : h;
            const PetscReal su = (md == 1) ? 0.0 : hm, sv = (md == 0) ? 0.0 : (md == 1 ? hm : a_shift * hm);
            ierr = VecWAXPY(Up, su, v, U); CHKERRQ(ierr);
            ierr = VecWAXPY(Vp, sv, v, V); CHKERRQ(ierr);
            ierr = IGAComputeIFunction(g->iga, a_shift, Vp, t, Up, Fp); CHKERRQ(ierr);
            ierr = VecWAXPY(Up, -su, v, U); CHKERRQ(ierr);
            ierr = VecWAXPY(Vp, -sv, v, V); CHKERRQ(ierr);
            ierr = IGAComputeIFunction(g->iga, a_shift, Vp, t, Up, Fm); CHKERRQ(ierr);
            ierr = VecAXPY(Fp, -1.0, Fm); CHKERRQ(ierr);
            ierr = VecScale(Fp, 1.0 / (2.0 * hm)); CHKERRQ(ierr);
            if (md == 0) { ierr = MatMult(J0, v, Jv); CHKERRQ(ierr); }
            else if (md == 2) { ierr = MatMult(Ja, v, Jv); CHKERRQ(ierr); }
            else {
                ierr = MatMult(J1, v, Jv); CHKERRQ(ierr);
                ierr = MatMult(J0, v, Jv1); CHKERRQ(ierr);
                ierr = VecAXPY(Jv, -1.0, Jv1); CHKERRQ(ierr);
                ierr = VecScale(Jv, 1.0 / s_t); CHKERRQ(ierr);
            }
            ierr = WorstRel(Jv, Fp, nf, worst); CHKERRQ(ierr);
        }
        for (PetscInt f = 0; f < nf; f++) {
            ierr = PetscPrintf(PETSC_COMM_WORLD, " TEST_GENERATED jacobian %-4s %-8s worst ||Jv-FD||/||Jv|| = %.6e\n",
                               mode[md], M->field_names[f], (double)worst[f]); CHKERRQ(ierr);
        }
    }
    ierr = PetscRandomDestroy(&rnd); CHKERRQ(ierr);
    ierr = MatDestroy(&J0); CHKERRQ(ierr);
    ierr = MatDestroy(&J1); CHKERRQ(ierr);
    ierr = MatDestroy(&Ja); CHKERRQ(ierr);
    Vec *all[11] = {&U, &V, &F, &Fa, &Fp, &Fm, &Up, &Vp, &v, &Jv, &Jv1};
    for (PetscInt k = 0; k < 11; k++) { ierr = VecDestroy(all[k]); CHKERRQ(ierr); }
    PetscFunctionReturn(0);
}

static PetscErrorCode WriteInfo(GenCtx *g)
{
    const GenModel *M = g->model;
    char fname[PETSC_MAX_PATH_LEN];
    PetscViewer vw;
    PetscErrorCode ierr;
    PetscFunctionBegin;
    ierr = PetscSNPrintf(fname, sizeof(fname), "%s/gen_info.txt", OutDir()); CHKERRQ(ierr);
    ierr = PetscViewerASCIIOpen(PETSC_COMM_WORLD, fname, &vw); CHKERRQ(ierr);
    ierr = PetscViewerASCIIPrintf(vw, "model %s\nsha256 %s\nfields", M->name, M->sha256); CHKERRQ(ierr);
    for (PetscInt i = 0; i < M->nf; i++) { ierr = PetscViewerASCIIPrintf(vw, " %s", M->field_names[i]); CHKERRQ(ierr); }
    ierr = PetscViewerASCIIPrintf(vw, "\naux"); CHKERRQ(ierr);
    for (PetscInt k = 0; k < M->naux; k++) { ierr = PetscViewerASCIIPrintf(vw, " %s", M->aux_names[k]); CHKERRQ(ierr); }
    ierr = PetscViewerASCIIPrintf(vw, "\naux_from_file %d\ncontract ice_fraction gas_fraction T rho_v\n",
                                  (int)g->aux_from_file); CHKERRQ(ierr);
    for (PetscInt k = 0; k < M->npar; k++) {
        ierr = PetscViewerASCIIPrintf(vw, "param %s %.17g\n", M->param_names[k], (double)g->par[k]); CHKERRQ(ierr);
    }
    ierr = PetscViewerASCIIPrintf(vw,
        "files sol_NNNNN.dat (fields, dof %d), contract_NNNNN.dat (dof 4), aux.dat (dof %d), igasol.dat (mesh); "
        "PETSc binary, natural node order, x fastest, dof interleaved\n", (int)M->nf, (int)M->naux); CHKERRQ(ierr);
    ierr = PetscViewerDestroy(&vw); CHKERRQ(ierr);
    PetscFunctionReturn(0);
}

PetscErrorCode GenRun(AppCtx *user, const GenRunOpts *o)
{
    GenCtx g;
    PetscErrorCode ierr;
    PetscFunctionBegin;
    ierr = PetscMemzero(&g, sizeof(g)); CHKERRQ(ierr);
    g.user = user;
    ierr = FindModel(&g.model); CHKERRQ(ierr);
    const GenModel *M = g.model;
    if (M->nf > GEN_MAX_FIELDS || M->naux > GEN_MAX_AUX || M->npar > GEN_MAX_PARAMS)
        SETERRQ(PETSC_COMM_WORLD, PETSC_ERR_SUP, "model %s exceeds the compiled limits", M->name);

    /* Parameters: the model's values, then -gen_<name> overrides. */
    M->fill_params(user, g.par);
    for (PetscInt k = 0; k < M->npar; k++) {
        char opt[96];
        ierr = PetscSNPrintf(opt, sizeof(opt), "-gen_%s", M->param_names[k]); CHKERRQ(ierr);
        ierr = PetscOptionsGetReal(NULL, NULL, opt, &g.par[k], NULL); CHKERRQ(ierr);
        /* A run condition or resolution length has no value in the model (2026-11-25): the run must set it. */
        if (PetscIsNanReal(g.par[k]))
            SETERRQ(PETSC_COMM_WORLD, PETSC_ERR_USER_INPUT, "model %s: parameter %s has no value; set it with -gen_%s",
                    M->name, M->param_names[k], M->param_names[k]);
    }
    M->ranges(g.par, g.lo, g.hi, g.tlo, g.thi, g.rate);
    g.bounds_margin = 0.0;
    ierr = PetscOptionsGetReal(NULL, NULL, "-gen_bounds_margin", &g.bounds_margin, NULL); CHKERRQ(ierr);
    /* The model's newton_atol values are residual densities: a residual norm scales with sqrt(number of nodes) times
     * the element measure (each basis function's residual is an integral over its support), so the absolute tolerance
     * is density x sqrt(nodes) x measure. A fixed absolute value set on run 3's 2D water box was unreachable on the
     * 1D grain-vapor test (2026-12-01). -gen_atol_fields still gives absolute values. */
    PetscReal atol_scale = 1.0;
    {
        PetscInt n_d[3] = {o->Nx, o->Ny, o->Nz};
        PetscReal L_d[3] = {o->Lx, o->Ly, o->Lz};
        PetscReal nodes = 1.0, measure = 1.0;
        for (PetscInt k = 0; k < o->dim; k++) { nodes *= (PetscReal)(n_d[k] * (o->p - o->C) + o->C + 1); measure *= L_d[k] / (PetscReal)n_d[k]; }
        atol_scale = PetscSqrtReal(nodes) * measure;
    }
    g.rtol_field = 1e-5;
    ierr = PetscOptionsGetReal(NULL, NULL, "-gen_rtol_fields", &g.rtol_field, NULL); CHKERRQ(ierr);
    for (PetscInt i = 0; i < GEN_MAX_FIELDS; i++)
        g.atol_field[i] = (M->newton_atol && i < M->nf && M->newton_atol[i] >= 0.0) ? M->newton_atol[i] * atol_scale : -1.0;
    {
        PetscInt na = GEN_MAX_FIELDS;
        PetscBool set;
        PetscReal given[GEN_MAX_FIELDS];
        ierr = PetscOptionsGetRealArray(NULL, NULL, "-gen_atol_fields", given, &na, &set); CHKERRQ(ierr);
        if (set) for (PetscInt i = 0; i < na; i++) g.atol_field[i] = given[i];
    }
    ierr = PetscPrintf(PETSC_COMM_WORLD, " Newton tolerances (relative %.0e of the first residual of a step, or):", (double)g.rtol_field); CHKERRQ(ierr);
    for (PetscInt i = 0; i < M->nf; i++) {
        if (g.atol_field[i] >= 0.0) { ierr = PetscPrintf(PETSC_COMM_WORLD, " %s atol %.1e", M->field_names[i], (double)g.atol_field[i]); CHKERRQ(ierr); }
        else { ierr = PetscPrintf(PETSC_COMM_WORLD, " %s SNES rtol/atol/stol", M->field_names[i]); CHKERRQ(ierr); }
    }
    ierr = PetscPrintf(PETSC_COMM_WORLD, "%s\n", M->newton_atol ? " (model default)" : " (no per-field default in this model)"); CHKERRQ(ierr);
    g.monitor_fields = PETSC_FALSE;
    ierr = PetscOptionsGetBool(NULL, NULL, "-gen_monitor_fields", &g.monitor_fields, NULL); CHKERRQ(ierr);

    ierr = PetscPrintf(PETSC_COMM_WORLD,
                       "\n================================================================================\n"
                       " GENERATED MODEL %s  (model.json sha256 %s)\n   fields:", M->name, M->sha256); CHKERRQ(ierr);
    for (PetscInt i = 0; i < M->nf; i++) {
        ierr = PetscPrintf(PETSC_COMM_WORLD, " %s [%s]", M->field_names[i], M->field_units[i]); CHKERRQ(ierr);
    }
    ierr = PetscPrintf(PETSC_COMM_WORLD, "\n"); CHKERRQ(ierr);
    for (PetscInt k = 0; k < M->npar; k++) {
        ierr = PetscPrintf(PETSC_COMM_WORLD, "   param %-14s = %.10e\n", M->param_names[k], (double)g.par[k]); CHKERRQ(ierr);
    }

    ierr = SetupIGA(o, M->nf, &g.iga); CHKERRQ(ierr);
    for (PetscInt i = 0; i < M->nf; i++) { ierr = IGASetFieldName(g.iga, i, M->field_names[i]); CHKERRQ(ierr); }
    ierr = IGASetFormIFunction(g.iga, Residual_G, &g); CHKERRQ(ierr);
    ierr = IGASetFormIJacobian(g.iga, Jacobian_G, &g); CHKERRQ(ierr);
    ierr = ReadAux(&g); CHKERRQ(ierr);
    ierr = IGAClone(g.iga, GEN_NCONTRACT, &g.iga_c); CHKERRQ(ierr);
    ierr = PetscPrintf(PETSC_COMM_WORLD, "   dim %d, %s%s\n", (int)o->dim, user->axisym ? "axisymmetric (weight r = y)"
                       : "planar", o->periodic == 1 ? ", periodic" : ""); CHKERRQ(ierr);

    if (o->test) {
        ierr = SelfTest(&g, o); CHKERRQ(ierr);
    } else {
        Vec U;
        TS ts;
        SNES snes;
        ierr = ApplyDirichlet(&g, o->dim); CHKERRQ(ierr);
        ierr = IGACreateVec(g.iga, &U); CHKERRQ(ierr);
        if (o->initial_cond[0] != '\0') {
            ierr = PetscPrintf(PETSC_COMM_WORLD, "   initial state from %s; t = %.6e s, dt = %.6e s\n",
                               o->initial_cond, (double)o->t_start, (double)o->dt_start); CHKERRQ(ierr);
            ierr = IGAReadVec(g.iga, U, o->initial_cond); CHKERRQ(ierr);
        } else {
            ierr = InitialState(&g, o->dim, U); CHKERRQ(ierr);
        }
        ierr = WriteInfo(&g); CHKERRQ(ierr);
        g.outp = user->outp;
        g.t_interv = user->t_interv;
        g.t_out = o->t_start;

        ierr = IGACreateTS(g.iga, &ts); CHKERRQ(ierr);
        ierr = TSSetMaxTime(ts, o->t_final); CHKERRQ(ierr);
        if (o->t_start > 0.0) { ierr = TSSetTime(ts, o->t_start); CHKERRQ(ierr); }
        ierr = TSSetExactFinalTime(ts, TS_EXACTFINALTIME_MATCHSTEP); CHKERRQ(ierr);
        ierr = TSSetTimeStep(ts, (o->restarting && o->dt_start > 0.0) ? o->dt_start : o->delt_t); CHKERRQ(ierr);
        ierr = TSSetType(ts, TSALPHA); CHKERRQ(ierr);
        ierr = TSAlphaSetRadius(ts, 0.5); CHKERRQ(ierr);
        ierr = TSMonitorSet(ts, GenMonitor, &g, NULL); CHKERRQ(ierr);
        ierr = TSSetFromOptions(ts); CHKERRQ(ierr);
        ts->adap = o->adap;
        ts->NRmin = o->NRmin;
        ts->NRmax = o->NRmax;
        ts->factor = o->factor;
        ts->dtmax = o->dtmax;
        ts->dtmin = o->dtmin;
        ts->max_reject = o->max_rej;
        ts->max_snes_failures = -1;
        ierr = TSGetSNES(ts, &snes); CHKERRQ(ierr);
        ierr = SNESSetConvergenceTest(snes, GenConverged, &g, NULL); CHKERRQ(ierr);
        ierr = SNESSetFunction(snes, NULL, SNESTSFormFunction_DomainErrSync, ts); CHKERRQ(ierr);
        g.snes = snes;

        ierr = TSSolve(ts, U); CHKERRQ(ierr);
        ierr = PetscPrintf(PETSC_COMM_WORLD, "Solution completed. \n"); CHKERRQ(ierr);
        ierr = TSDestroy(&ts); CHKERRQ(ierr);
        ierr = VecDestroy(&U); CHKERRQ(ierr);
    }
    if (g.evo_view) { ierr = PetscViewerDestroy(&g.evo_view); CHKERRQ(ierr); }
    if (g.ssa_view) { ierr = PetscViewerDestroy(&g.ssa_view); CHKERRQ(ierr); }
    ierr = IGARestoreLocalVecArray(g.iga_aux, g.aux_g, &g.aux_l, &g.aux_arr); CHKERRQ(ierr);
    ierr = VecDestroy(&g.aux_g); CHKERRQ(ierr);
    ierr = IGADestroy(&g.iga_c); CHKERRQ(ierr);
    ierr = IGADestroy(&g.iga_aux); CHKERRQ(ierr);
    ierr = IGADestroy(&g.iga); CHKERRQ(ierr);
    PetscFunctionReturn(0);
}
