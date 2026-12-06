"""Build choice.json. Quotes are pulled verbatim from inputs/*_claims.json by claim id;
every cited claim must have quote_check.ok == True (asserted)."""
import json, glob, re

CL = {}
for f in glob.glob("inputs/*_claims.json"):
    for c in json.load(open(f))["claims"]:
        CL[c["id"]] = c


def q(cid):
    c = CL[cid]
    assert c["quote_check"]["ok"] is True, cid
    return f'[{cid}] "{c["quote"]}"'


def S(score, why, claims=()):
    for cid in claims:
        assert CL[cid]["quote_check"]["ok"] is True, cid
    # insert quotes for every {id} placeholder
    def rep(m):
        cid = m.group(1)
        assert cid in claims, (cid, claims)
        return q(cid)
    text = re.sub(r"\{([a-z0-9_]+-c\d{3})\}", rep, why)
    for cid in claims:
        assert cid in why, ("claim cited but not quoted", cid)
    return {"score": score, "claims": list(claims), "why": text}


HC = ("Heat capacity: the chosen model uses C = psi*phi*C_i + psi*(1-phi)*C_a + (1-psi)*C_g "
      "(volume-fraction sum of rho*c, J m^-3 K^-1). The current model uses the blended product "
      "[phi*rho_i+(1-phi)*rho_a]*[phi*c_i+(1-phi)*c_a]. At psi = 1 the blended product minus the "
      "volume-fraction sum is -phi*(1-phi)*(rho_i-rho_a)*(c_i-c_a) (checked in scratch/check.py, check_s3). "
      "It is zero in the bulk phases (phi = 0 or 1) and differs only inside the interface. With "
      "parameters.json values (c_i = C_i/rho_i, c_a = C_a/rho_a) and phi = 1/2, the blended product is "
      "about 23 % lower than the volume-fraction sum (6.91e5 vs 9.01e5 J m^-3 K^-1; computed by check_s3). "
      "We keep the volume-fraction sum because only it makes the stored energy additive over phases, so "
      "that energy is conserved through the interface (brief section 4).")

cands = []

# (a) current two-phase model, grains as domain boundary
cands.append({
    "name": "A_two_phase_grain_as_boundary",
    "description": ("Current model: two-phase ice-gas Allen-Cahn phase field phi coupled to T and rho_v "
                    "(Kaempfer & Plapp 2009 calibration, Moure & Fu 2024 time scaling). A grain exists only as "
                    "the edge of the computational domain, with a contact-angle boundary condition there."),
    "scores": {
        "1": S(1, "The ice surface is a diffuse phi interface between ice and air only: {kaempfer_plapp_2009-c011}. "
                  "There is no grain field, so a grain surface can only be the mesh boundary (brief section 3). "
                  "No grain can sit inside the domain, so pore geometry is limited. Score 1.",
               ["kaempfer_plapp_2009-c011"]),
        "2": S(2, "Water: vapor obeys a conservation equation whose source is the phase change, {moure_fu_2024-c006}. "
                  "So ice plus vapor is conserved in the continuous equations. Energy: the paper says energy is not "
                  "exactly conserved, {moure_fu_2024-c010}. In addition the blended rho*c product does not conserve "
                  "energy in the interface (brief section 4). Score 2.",
               ["moure_fu_2024-c006", "moure_fu_2024-c010"]),
        "3": S(3, "Kaempfer & Plapp: {kaempfer_plapp_2009-c001}. The phase-field parameters map to d0: "
                  "{kaempfer_plapp_2009-c015}. In Moure & Fu's dry runs, {moure_fu_2024-c025}. The mapping is argued "
                  "by analogy, not by a full expansion: {kaempfer_plapp_2009-c014}. The brief (section 3) reports "
                  "good recovery at alpha_c = 1e-3. Score 3.",
               ["kaempfer_plapp_2009-c001", "kaempfer_plapp_2009-c015", "moure_fu_2024-c025",
                "kaempfer_plapp_2009-c014"]),
        "4": S(1, "A contact angle is imposed only as a boundary condition at the domain edge (brief section 3), as "
                  "in geometric wetting conditions on a wall: {zhang_2016_4685-c011}. A wall-type solid is "
                  "{zhang_2016_4685-c015}. An interior grain cannot carry an angle. Score 1.",
               ["zhang_2016_4685-c011", "zhang_2016_4685-c015"]),
        "5": S(3, "This is the current model, so it reduces to itself. The heat-capacity difference is that of the "
                  "current code (blended product), which is not a volume-fraction sum. Score 3.", []),
        "6": S(3, "Each equation has the form F0 - div F1 = 0. For phi: F0 = tau*dphi/dt - (phi - phi^3) - "
                  "lambda*(u-u_eq)*(1-phi^2)^2 and F1 = W^2 grad phi, from {kaempfer_plapp_2009-c013}. Water and "
                  "energy are in divergence form (Moure & Fu, {moure_fu_2024-c024}). Score 3.",
               ["kaempfer_plapp_2009-c013", "moure_fu_2024-c024"]),
        "7": S(3, "It already exists and runs (brief section 3), with three fields and no new method. Score 3.", []),
    },
})

# (b) smoothed boundary / diffuse domain with fixed psi
cands.append({
    "name": "B_smoothed_boundary_two_phase_in_pore",
    "description": ("Smoothed-boundary (diffuse-domain) method: the fixed grain field psi (1 pore, 0 grain) is "
                    "embedded in the current two-phase ice-gas phase field. phi is the ice fraction of the pore "
                    "space, so ice = psi*phi, gas = psi*(1-phi), grain = 1-psi. The phi and water equations are "
                    "psi-weighted (no-flux at the grain is built in). The contact angle enters through a "
                    "|grad psi| wetting term. Heat conducts through all three phases with psi-dependent k and C."),
    "scores": {
        "1": S(2, "The grain surface is the fixed diffuse edge of psi. The SBM {chadwick_2018_c8fb-c003}, and the "
                  "solid can be {yang_2023_b568-c001}. Only two phases (ice, gas) evolve inside the pore, so no third "
                  "phase or gas film can be generated between ice and grain; the grain fraction 1-psi is fixed. In "
                  "the diffuse model, the factor {yang_2023_b568-c010}. Not 3: no paper shows this with a moving "
                  "ice surface, and Chadwick reports a corner artifact, {chadwick_2018_c8fb-c047}. Score 2.",
               ["chadwick_2018_c8fb-c003", "yang_2023_b568-c001", "yang_2023_b568-c010", "chadwick_2018_c8fb-c047"]),
        "2": S(3, "The SBM transport equation (Chadwick Eq. 16) times psi is in conservation form, because psi does "
                  "not depend on time (d(psi c)/dt = psi dc/dt; check_s2). The no-flux condition at the grain is "
                  "built in: {chadwick_2018_c8fb-c012} and {chadwick_2018_c8fb-c013}. Total water "
                  "psi*[rho_i*phi + (1-phi)*rho_v] is conserved with the source structure of {moure_fu_2024-c006}. "
                  "Energy is conserved when written with the volume-fraction heat capacity and the latent-heat "
                  "storage inside d/dt. Chadwick does not state mass conservation for Eq. 16 itself; we show the "
                  "conservation form. Score 3.",
               ["chadwick_2018_c8fb-c012", "chadwick_2018_c8fb-c013", "moure_fu_2024-c006"]),
        "3": S(3, "Away from the grain (psi = 1, grad psi = 0) the equations are the current model's, so the "
                  "calibration carries over: {kaempfer_plapp_2009-c001}; {kaempfer_plapp_2009-c015}. Within an "
                  "interface width of a grain, the psi weighting changes the local balance; that region is the "
                  "contact zone, governed by criterion 4. Score 3.",
               ["kaempfer_plapp_2009-c001", "kaempfer_plapp_2009-c015"]),
        "4": S(3, "Yang et al. add a wetting term to the chemical potential: {yang_2023_b568-c002}. Recast as "
                  "{yang_2023_b568-c004}, the final model is {yang_2023_b568-c007}. Measured angles: "
                  "{yang_2023_b568-c017}. The term is local in phi, psi and |grad psi|. For theta = 90 deg "
                  "(parameters.json) cos(theta) = 0 and the natural psi-weighted no-flux condition alone sets the "
                  "angle. Caveats: {yang_2023_b568-c014}, and {yang_2023_b568-c015}. Transferring the term from "
                  "Cahn-Hilliard to our Allen-Cahn phi is a derivation step. Score 3.",
               ["yang_2023_b568-c002", "yang_2023_b568-c004", "yang_2023_b568-c007", "yang_2023_b568-c017",
                "yang_2023_b568-c014", "yang_2023_b568-c015"]),
        "5": S(3, "At psi = 1, grad psi = 0: all psi weights are 1 and the wetting term vanishes, which gives the "
                  "current model exactly (check_s4), except for the heat capacity. " + HC + " Score 3 (difference "
                  "stated and justified).", []),
        "6": S(3, "Every term depends on fields, psi and grad psi only. For phi: F0 contains psi*tau*dphi/dt and "
                  "the |grad psi| wetting term, and F1 = psi*W^2*grad phi. For water: F0 = "
                  "d/dt{psi*[rho_i*phi + (1-phi)*rho_v]} and F1 = -(psi-weighted vapor flux). For energy: F0 = "
                  "C(phi,psi)*dT/dt + latent term and F1 = -k(phi,psi) grad T. All are second order in space. "
                  "The SBM equations are {chadwick_2018_c8fb-c014}. Open item for the derivation: inside the "
                  "grain (psi = 0) the phi and water equations degenerate. They need a non-degenerate time term "
                  "there, for example tau*dphi/dt without the psi factor, so that phi stays fixed in the grain. "
                  "Score 3.",
               ["chadwick_2018_c8fb-c014"]),
        "7": S(3, "The same three unknowns as now (phi, T, rho_v) plus the given psi; one generic solver loop. "
                  "{yang_2023_b568-c008}. Score 3.",
               ["yang_2023_b568-c008"]),
    },
})

# (c) three-phase ice-gas-grain phase field
cands.append({
    "name": "C_three_phase_ice_gas_grain",
    "description": ("Ternary / modified multiphase phase field with ice, gas and grain as three phases (Moure & Fu "
                    "tri-phase structure; Oktasendra et al. fixed solid component C1 = 1 - psi). Contact angle from "
                    "the pairwise surface energies. This type was built and abandoned in this project (brief "
                    "section 3)."),
    "scores": {
        "1": S(1, "Ternary phase fields can create a third phase along a two-phase boundary: "
                  "{moure_fu_2024-c019}. Also, {yang_2023_b568-c012}. Oktasendra see {oktasendra_2025_acc8-c021}. "
                  "The project's own build produced a spurious gas film between ice and grain (brief section 3). "
                  "Score 1.",
               ["moure_fu_2024-c019", "yang_2023_b568-c012", "oktasendra_2025_acc8-c021"]),
        "2": S(2, "Water: vapor equation with phase-change source, {moure_fu_2024-c006}. Energy is not exact: "
                  "{moure_fu_2024-c010}. Phase sums are kept only approximately when Lagrange multipliers are "
                  "used (Yang, cited under criterion 1). Score 2.",
               ["moure_fu_2024-c006", "moure_fu_2024-c010"]),
        "3": S(2, "Gibbs-Thomson only in some regimes: {moure_fu_2024-c018}. A spurious third phase degrades the "
                  "equilibrium interface (criterion 1). Calibration was hard in the project's build (brief "
                  "section 3). Score 2.",
               ["moure_fu_2024-c018"]),
        "4": S(3, "The contact angle follows from the pairwise energies: {oktasendra_2025_acc8-c014}, "
                  "{oktasendra_2025_acc8-c018}. Measured: {oktasendra_2025_acc8-c019}. Score 3.",
               ["oktasendra_2025_acc8-c014", "oktasendra_2025_acc8-c018", "oktasendra_2025_acc8-c019"]),
        "5": S(2, "With the third phase absent, the tri-phase model reduces to the two-phase one: "
                  "{moure_fu_2024-c024}. The ternary potential and multiplier terms still differ inside the "
                  "interface unless they are made to vanish, and the heat capacity differs as stated for "
                  "candidate B. Score 2.",
               ["moure_fu_2024-c024"]),
        "6": S(3, "It can be written in the form. With the grain component fixed to 1 - psi, "
                  "{oktasendra_2025_acc8-c040}. Allen-Cahn tri-phase equations are second order, and a "
                  "Cahn-Hilliard variant splits into two second-order equations. Score 3.",
               ["oktasendra_2025_acc8-c040"]),
        "7": S(1, "It was built and abandoned for spurious films and hard calibration (brief section 3). Fixing it "
                  "needs extra terms (multipliers, a Lambda term) and recalibration. Score 1.", []),
    },
})

# (d) interfacially consistent sintering-type model
cands.append({
    "name": "D_interfacially_consistent_sintering",
    "description": ("Yang et al. 2023 Model II: a conserved Cahn-Hilliard field C (solid vs vapor) plus Allen-Cahn "
                    "fields eta_i labeling solids (here ice and grain), with the grain-boundary energy weighted by "
                    "N(C) so that no void (gas) can form where solids touch. The ice-grain contact plays the role of "
                    "a grain boundary."),
    "scores": {
        "1": S(2, "{yang_2023_0890-c001}. At C = 1: {yang_2023_0890-c018}. Numerically, {yang_2023_0890-c021}. This "
                  "is exactly the protection against a gas film at ice-grain contact. But the paper's solids all "
                  "move. A stationary grain is not treated, and {yang_2023_0890-c027}. Score 2.",
               ["yang_2023_0890-c001", "yang_2023_0890-c018", "yang_2023_0890-c021", "yang_2023_0890-c027"]),
        "2": S(1, "C evolves by Cahn-Hilliard: {yang_2023_0890-c014}. But the paper does not claim exact "
                  "conservation, {yang_2023_0890-c015}. It has no vapor field and no energy equation, so the "
                  "solid changes by surface diffusion, not by sublimation; water and energy balance would have to "
                  "be invented. Score 1.",
               ["yang_2023_0890-c014", "yang_2023_0890-c015"]),
        "3": S(1, "The model is CH plus AC with no vapor: {yang_2023_0890-c037}. No vapor-density Gibbs-Thomson "
                  "condition exists in it. It would need the Kaempfer & Plapp coupling grafted on, uncalibrated. "
                  "Score 1.",
               ["yang_2023_0890-c037"]),
        "4": S(2, "The angle emerges from the energy ratio: {yang_2023_0890-c039}. Validated: "
                  "{yang_2023_0890-c026}. It is a symmetric dihedral angle with one surface energy for all solids. A "
                  "prescribed asymmetric Young angle between ice and grain would need separate surface energies. "
                  "Score 2.",
               ["yang_2023_0890-c039", "yang_2023_0890-c026"]),
        "5": S(0, "At psi = 1 it is a conserved Cahn-Hilliard sintering model of ice alone, without vapor diffusion "
                  "or a Gibbs-Thomson source. That is a different physics from the current model, and the "
                  "difference cannot be justified for vapor-driven ice growth. Score 0.", []),
        "6": S(3, "It can be written in the form: the fourth-order equation is split, {yang_2023_0890-c037}, and "
                  "the Allen-Cahn eta_i equations are second order. N(C) is local. Score 3.",
               ["yang_2023_0890-c037"]),
        "7": S(1, "It needs C, mu_C, eta_ice, plus T and rho_v (and a fixed eta_grain), plus a new sublimation "
                  "coupling that no paper gives. That is too much new model for tonight. Score 1.", []),
    },
})

# (e) volume-conserving Allen-Cahn (kinetic-limited)
cands.append({
    "name": "E_volume_conserving_allen_cahn",
    "description": ("Bouvet et al. 2022 Snow3D: a kinetic-limited Allen-Cahn mean-curvature flow of a two-phase "
                    "ice-air field with a global Lagrange multiplier for ice volume, and no vapor field."),
    "scores": {
        "1": S(0, "There is no grain or fixed solid: {bouvet_2022_d195-c014}. Score 0.",
               ["bouvet_2022_d195-c014"]),
        "2": S(1, "Ice volume is conserved only through a global multiplier, {bouvet_2022_d195-c011}. Yet "
                  "{bouvet_2022_d195-c020}. There is no vapor or energy equation. Score 1.",
               ["bouvet_2022_d195-c011", "bouvet_2022_d195-c020"]),
        "3": S(1, "{bouvet_2022_d195-c001}. Gibbs-Thomson enters only through mean-curvature flow with a fixed "
                  "ambient value. Score 1.",
               ["bouvet_2022_d195-c001"]),
        "4": S(0, "No solid, hence no contact angle: {bouvet_2022_d195-c014}. Score 0.", ["bouvet_2022_d195-c014"]),
        "5": S(0, "It has no T and no rho_v, so it cannot reduce to the current model. Score 0.", []),
        "6": S(0, "It fails the solver form. The multiplier is a ratio of domain integrals: "
                  "{bouvet_2022_d195-c012}. That is nonlocal and cannot be written as F0 - div F1 = 0 in local "
                  "fields, psi and grad psi. Score 0: cannot be chosen.",
               ["bouvet_2022_d195-c012"]),
        "7": S(1, "Simple, but needs a global integral that the generic loop does not have. Score 1.", []),
    },
})

choice = {
    "candidates": cands,
    "chosen": "B_smoothed_boundary_two_phase_in_pore",
    "reason": ("B is the only candidate that scores at least 2 on every criterion, and it passes the hard "
               "criterion 6 (scores A 16, B 20, C 14, D 10, E 3; computed by check_choice). It keeps the current, "
               "calibrated two-phase ice-gas physics (Gibbs-Thomson via Kaempfer & Plapp, exactly recovered at "
               "psi = 1). It places grains anywhere in the domain through the fixed psi without adding a phase, so "
               "no gas film between ice and grain can be generated by the model's structure. It conserves water "
               "and energy in divergence form because psi is time-independent. It imposes the contact angle "
               "with a local |grad psi| term. It needs no new fields beyond phi, T, rho_v. A ranks next but cannot "
               "place grains inside the domain. C was already tried and failed in this project. D's "
               "interfacial-consistency idea is relevant but would need new physics. E fails the solver form."),
    "fields": [
        {"name": "phi", "units": "1",
         "meaning": "ice fraction of the pore space (1 ice, 0 gas); ice volume fraction = psi*phi, gas volume fraction = psi*(1-phi)"},
        {"name": "T", "units": "degC", "meaning": "temperature (degrees C, as in the solver), defined in ice, gas and grain"},
        {"name": "rho_v", "units": "kg m^-3", "meaning": "water vapor density in the gas"},
        {"name": "psi", "units": "1",
         "meaning": "given fixed grain field (1 pore, 0 grain); not an unknown; grain volume fraction = 1-psi"},
    ],
    "equations": [
        ("Phase-field equation for phi: the Kaempfer & Plapp / Moure & Fu Allen-Cahn equation multiplied by psi "
         "(gradient flux psi*W^2*grad phi), with a |grad psi| wetting term for the contact angle theta. It needs "
         "a non-degenerate time term inside the grain so that phi is frozen there."),
        ("Water equation per unit volume: d/dt{psi*[rho_i*phi + (1-phi)*rho_v]} - div(psi-weighted vapor diffusion "
         "flux) = 0, so ice plus vapor is conserved and the grain is impermeable by construction. It needs a "
         "non-degenerate storage term for rho_v inside the grain, and keeps the Moure & Fu time-scaling factor "
         "as a separate, stated choice."),
        ("Energy equation per unit volume: C(phi,psi)*dT/dt with C = psi*phi*C_i + psi*(1-phi)*C_a + (1-psi)*C_g, "
         "plus the latent-heat term rho_i*L*psi*dphi/dt, minus div(k(phi,psi) grad T) with k a volume-fraction "
         "interpolation of k_i, k_a, k_g. This gives exact energy conservation through phase change."),
        ("Contract translation: ice = psi*phi, gas = psi*(1-phi), T and rho_v unchanged; inverse phi = "
         "ice/psi where psi > 0 (with a stated value where psi = 0)."),
    ],
}

json.dump(choice, open("choice.json", "w"), indent=1, ensure_ascii=False)
print("wrote choice.json;", len(cands), "candidates")
