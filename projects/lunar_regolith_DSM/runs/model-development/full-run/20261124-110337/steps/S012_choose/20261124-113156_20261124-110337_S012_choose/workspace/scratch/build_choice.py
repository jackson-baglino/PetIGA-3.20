"""Build choice.json. Quotes are inserted verbatim from the claims files by id: [[id]] -> "quote" (id)."""
import json, re, glob

claims = {}
for f in glob.glob('inputs/*_claims.json'):
    for c in json.load(open(f))['claims']:
        claims[c['id']] = c

KP, MF, OK, CH, YS, YB, BO, FR = ('kaempfer_plapp_2009', 'moure_fu_2024', 'oktasendra_2025_acc8',
                                  'chadwick_2018_c8fb', 'yang_2023_0890', 'yang_2023_b568',
                                  'bouvet_2022_d195', 'frank_2017_c434')


def S(score, why, *ids):
    used = re.findall(r'\[\[([^\]]+)\]\]', why)
    assert set(used) == set(ids), (used, ids)
    for i in ids:
        assert claims[i]['quote_check']['ok'] is True, i

    def rep(m):
        return '"' + claims[m.group(1)]['quote'] + '" (' + m.group(1) + ')'
    return {"score": score, "claims": list(ids), "why": re.sub(r'\[\[([^\]]+)\]\]', rep, why)}


A = {
 "name": "A: two-phase ice/vapor phase field, grains only at the domain boundary",
 "description": "The current model (Kaempfer & Plapp 2009, time scaling of Moure & Fu 2024): unknowns phi (ice/gas), T and rho_v; "
                "a grain is only the edge of the mesh, carrying a contact-angle boundary condition (brief section 3).",
 "scores": {
  "1": S(1, "Ice and gas only; any solid wall is a domain boundary. K&P impose walls as domain conditions: [[%s-c047]]. "
            "No spurious film can form, but a grain cannot sit inside the domain, so pore geometry is limited to what the mesh edge can follow (brief section 3)." % KP, f"{KP}-c047"),
  "2": S(2, "Water is conserved by construction of the u equation: [[%s-c014]] (Eq. 35, a divergence plus -1/2 dphi/dt, which with the u definition Eq. 32 is the "
            "time derivative of a total water density). Energy uses C(phi) dT/dt plus a latent source: [[%s-c029]]; C(phi) dT/dt is not the time derivative of an energy density "
            "when C varies with phi, so energy is not exactly conserved inside the interface (brief section 4 states the same for the current code's blended rho times blended c)." % (KP, KP),
            f"{KP}-c014", f"{KP}-c029"),
  "3": S(3, "Sharp-interface target: [[%s-c005]]. Parameters follow from cited thin-interface results: [[%s-c017]]; [[%s-c018]]. "
            "Numerical 1D check: [[%s-c023]]. The brief (section 3) reports that the current model recovers Gibbs-Thomson well at alpha_c = 1e-3." % (KP, KP, KP, KP),
            f"{KP}-c005", f"{KP}-c017", f"{KP}-c018", f"{KP}-c023"),
  "4": S(1, "A contact angle exists only as a boundary condition on the mesh edge (brief section 3). Neither K&P nor M&F treat a substrate; M&F set junction angles only through "
            "surface tensions between ice, water and air: [[%s-c047]]." % MF, f"{MF}-c047"),
  "5": S(3, "It is the current model, so the reduction is the identity. Moure & Fu also reduce to it when water is absent: [[%s-c015]]." % MF, f"{MF}-c015"),
  "6": S(3, "Three second-order equations, first order in time, with divergence-form fluxes: K&P's own summary [[%s-c029]]. The current code already uses this form." % KP, f"{KP}-c029"),
  "7": S(3, "Exists and is calibrated (brief section 3); nothing new to build, but it cannot represent the demonstration case of two interior grains (brief section 8).")
 }
}

B = {
 "name": "B: three-phase field (ice, gas, grain as a phase)",
 "description": "Multi-phase-field Allen-Cahn system with a triple-well potential in which the grain is a third phase (made immobile), as in the ternary ice/water/air model of "
                "Moure & Fu 2024 with water replaced by grain. This is the approach the brief (section 3) reports as built, verified and abandoned.",
 "scores": {
  "1": S(1, "Brief section 3: it produced a spurious thin film of gas between ice and grain. Moure & Fu report that their ternary model is [[%s-c036]] triple-junction dynamics, and that "
            "[[%s-c047]] surface tensions, i.e. no prescribed handling of the stationary/moving meeting point." % (MF, MF), f"{MF}-c036", f"{MF}-c047"),
  "2": S(1, "Moure & Fu obtain [[%s-c005]] (an approximation); their energy equation uses [[%s-c011]], which they state introduces mass and energy conservation errors." % (MF, MF),
            f"{MF}-c005", f"{MF}-c011"),
  "3": S(1, "Gibbs-Thomson is recovered only in some regimes: [[%s-c019]]; [[%s-c028]]; and [[%s-c015]]." % (MF, MF, MF), f"{MF}-c019", f"{MF}-c028", f"{MF}-c015"),
  "4": S(2, "The angle at a triple junction follows from the three surface tensions (Young): [[%s-c047]]; it is set indirectly through Sigma parameters, not as a separate condition." % MF, f"{MF}-c047"),
  "5": S(2, "When one phase is absent it is stated to reduce to the two-phase model under conditions: [[%s-c015]]. With psi = 1 the grain phase is absent, but the triple-well and "
            "constraint terms still differ in form from the current model." % MF, f"{MF}-c015"),
  "6": S(2, "Second-order Allen-Cahn equations, first order in time: [[%s-c021]]. The piecewise-constant mobility [[%s-c013]] is non-smooth, which is awkward for the Jacobian check." % (MF, MF),
            f"{MF}-c021", f"{MF}-c013"),
  "7": S(1, "Brief section 3: it was built and verified, then abandoned, being hard to calibrate; one more phase field plus the triple-well terms.")
 }
}

C = {
 "name": "C: fixed grain field psi in a two-phase ice/vapor phase field (smoothed-boundary / diffuse-solid) with a wetting term",
 "description": "Keep the current unknowns phi (ice fraction of the pore space), T and rho_v. The fixed field psi (1 in pore, 0 in grain) multiplies the phase-field, water and energy fluxes "
                "inside the divergence (smoothed boundary method), the grain enters the heat capacity and conductivity by volume fractions, and a wetting term proportional to |grad psi| cos(theta) "
                "imposes the contact angle. Volume fractions: ice = psi phi, gas = psi (1 - phi), grain = 1 - psi.",
 "scores": {
  "1": S(3, "The grain is a fixed field, not an evolving phase: [[%s-c002]]; [[%s-c001]]. The moving fields are solved everywhere: [[%s-c003]]. Because phi only splits the pore space into ice and gas, "
            "no third phase exists in the unknowns, so no gas film between ice and grain can be created by the equations. Reported defect at the contact line: [[%s-c044]] "
            "(negligible for the angle measurement). The diffuse solid also avoids staircase pinning: [[%s-c047]]." % (OK, YB, YB, OK, OK),
            f"{OK}-c002", f"{YB}-c001", f"{YB}-c003", f"{OK}-c044", f"{OK}-c047"),
  "2": S(3, "The smoothed boundary method puts psi inside the divergence of the fluxes: [[%s-c003]], so a no-flux condition on the grain surface is built in: [[%s-c005]]. "
            "Written with psi multiplying the stored quantity (not dividing the flux by psi as Chadwick does), the water equation d/dt[psi(rho_i phi + rho_v (1-phi))] = div(psi (1-phi) D_v grad rho_v) "
            "is exactly conservative, and the energy equation can be written the same way for an enthalpy density. A wetting boundary energy does not change the mass balance: [[%s-c009]]. "
            "The exact conservation of both is a derivation step still to be shown." % (CH, CH, FR),
            f"{CH}-c003", f"{CH}-c005", f"{FR}-c009"),
  "3": S(3, "Where psi = 1 the phi equation is the Kaempfer-Plapp equation, so the same sharp-interface target [[%s-c005]] and thin-interface parameter relations [[%s-c018]] apply to the free ice surface. "
            "Near the grain the psi terms change the equation within a few epsilon of the contact line only; no paper read gives a thin-interface analysis there (a question below)." % (KP, KP),
            f"{KP}-c005", f"{KP}-c018"),
  "4": S(3, "A contact-angle penalty proportional to |grad phi_0| cos(theta) enters the chemical potential: [[%s-c007]]; measured angles match the prescribed ones: [[%s-c012]]. "
            "For the diffuse-solid ternary energy the authors write [[%s-c046]] 2 degrees. For theta = 90 degrees (parameters.json) the wall term vanishes: [[%s-c009]] no-flux condition." % (YB, YB, OK, FR),
            f"{YB}-c007", f"{YB}-c012", f"{OK}-c046", f"{FR}-c009"),
  "5": S(3, "With psi = 1, grad psi = 0 every psi term drops and the equations are the current model; Oktasendra's diffuse-solid energy likewise reduces to the binary fluid energy when the solid is absent: "
            "[[%s-c037]]. Stated difference (brief section 4): the heat capacity is the volume-fraction sum of rho c, not blended rho times blended c, so the energy equation differs inside the interface." % OK,
            f"{OK}-c037"),
  "6": S(3, "Each equation is F0(u, du/dt, grad u, psi, grad psi) - div F1(u, grad u, psi, grad psi): psi multiplies the fluxes inside the divergence [[%s-c003]] and the wetting and "
            "source terms contain only |grad psi| and local fields [[%s-c008]]. No auxiliary or nonlocal field is needed." % (CH, CH), f"{CH}-c003", f"{CH}-c008"),
  "7": S(2, "Same three unknowns as the current model plus the given psi; no new numerical method. Open point: inside the grain (psi = 0) the phi and rho_v equations degenerate; "
            "Chadwick discards those values: [[%s-c009]]. A regularization must be chosen (question below)." % CH, f"{CH}-c009")
 }
}

D = {
 "name": "D: interfacially consistent multi-phase formulation (sintering type, Yang et al. 2023 Model II)",
 "description": "A conserved field C separates solid (grain plus ice) from vapor by Cahn-Hilliard dynamics, non-conserved fields eta_i label grain and ice, and the grain-boundary energy is multiplied "
                "by an interpolation N(C) so that no driving force for voids exists in dense regions.",
 "scores": {
  "1": S(2, "Interfacial consistency is defined as [[%s-c001]] and Model II has [[%s-c020]]; numerically [[%s-c014]]. This is proven for junctions inside a dense solid, "
            "not for a moving ice surface meeting a fixed grain in vapor, and keeping the grain fixed is not part of the model." % (YS, YS, YS), f"{YS}-c001", f"{YS}-c020", f"{YS}-c014"),
  "2": S(1, "C obeys a divergence-form Cahn-Hilliard equation: [[%s-c022]], so C is conserved; there is no vapor field and no energy equation, so water (ice plus vapor) and energy are not addressed." % YS,
            f"{YS}-c022"),
  "3": S(1, "Surface energy is set by the parameter map [[%s-c037]], which gives curvature-driven surface motion, but there is no vapor field and no Gibbs-Thomson condition on rho_v with d0." % YS,
            f"{YS}-c037"),
  "4": S(2, "Angles at junctions follow from the energy ratio, not a prescribed contact angle: [[%s-c041]]; checked numerically: [[%s-c042]]." % (YS, YS), f"{YS}-c041", f"{YS}-c042"),
  "5": S(1, "Without grains it is a single-solid Cahn-Hilliard/Allen-Cahn model, not the Kaempfer-Plapp model; ice kinetics would change from attachment-limited Allen-Cahn to Cahn-Hilliard."),
  "6": S(2, "The fourth-order Cahn-Hilliard equation must be split into two second-order equations with the chemical potential as an extra field ([[%s-c045]]); that fits the form, at the cost of one more field." % YS,
            f"{YS}-c045"),
  "7": S(0, "Needs C, its chemical potential, grain and ice order parameters, T and rho_v, and a new coupling of sublimation to a conserved C that no paper read provides; not buildable tonight.")
 }
}

E = {
 "name": "E: compound-droplet multi-component Cahn-Hilliard with a fixed solid component (Yang et al. 2023, compound droplets)",
 "description": "N-component Cahn-Hilliard system in which one component phi_0 is the fixed solid; fluids evolve with mobility (1 - phi_0), a local Lagrange multiplier keeps the sum 1, "
                "and a |grad phi_0| cos(theta) penalty sets the contact angles. Here ice and gas would be the fluid components.",
 "scores": {
  "1": S(1, "No mechanism against spurious phases is given; the authors note [[%s-c018]], and the sum of phase fields drifts: [[%s-c031]]." % (YB, YB), f"{YB}-c018", f"{YB}-c031"),
  "2": S(1, "Divergence form with (1 - phi_0) mobility [[%s-c024]], but the paper gives no conservation statement [[%s-c030]] and no energy law: [[%s-c010]]. No vapor or heat transport." % (YB, YB, YB),
            f"{YB}-c024", f"{YB}-c030", f"{YB}-c010"),
  "3": S(0, "Isothermal fluid model based on Young's equality: [[%s-c021]]; no phase change, so no Gibbs-Thomson condition with d0." % YB, f"{YB}-c021"),
  "4": S(3, "Contact angle through the penalty term: [[%s-c007]]; agreement with prescribed angles: [[%s-c012]]." % (YB, YB), f"{YB}-c007", f"{YB}-c012"),
  "5": S(1, "Without the solid it is a standard multi-component Cahn-Hilliard model, not the Kaempfer-Plapp Allen-Cahn model."),
  "6": S(2, "Second order after splitting into phi_l and mu_l: [[%s-c026]]; the multiplier is local. One extra field per component." % YB, f"{YB}-c026"),
  "7": S(1, "Needs a chemical-potential field per component and a new coupling of sublimation and heat; the paper needed a stabilization term: [[%s-c015]]." % YB, f"{YB}-c015")
 }
}

F = {
 "name": "F: kinetic-limited volume-conserving Allen-Cahn with a nonlocal Lagrange multiplier (Bouvet et al. 2022)",
 "description": "A single phase function u driven by mean curvature (Gibbs-Thomson in the kinetic limit) with a global Lagrange multiplier for ice volume; no vapor or temperature field.",
 "scores": {
  "1": S(1, "Ice and air only; no grain or substrate is represented: [[%s-c001]]." % BO, f"{BO}-c001"),
  "2": S(1, "Ice volume only, through a Lagrange multiplier [[%s-c031]] with an O(epsilon^2) error; vapor is not a field [[%s-c027]], and density drifts: [[%s-c040]]." % (BO, BO, BO),
            f"{BO}-c031", f"{BO}-c027", f"{BO}-c040"),
  "3": S(2, "Matched to Gibbs-Thomson in the sharp-interface limit: [[%s-c011]], with d0 in the Kelvin relation [[%s-c006]], but only in the kinetic limit, without vapor diffusion." % (BO, BO),
            f"{BO}-c011", f"{BO}-c006"),
  "4": S(0, "No contact angle or solid surface treated (the paper's own scope, [[%s-c001]])." % BO, f"{BO}-c001"),
  "5": S(1, "Without grains it is still a different model from the current one: no T or rho_v."),
  "6": S(0, "Hard constraint fails: the multiplier is a ratio of integrals over the whole domain, [[%s-c032]], so the equation is not local in u and cannot be written as F0 - div F1. "
            "Score 0; cannot be chosen." % BO, f"{BO}-c032"),
  "7": S(0, "Excluded by criterion 6.")
 }
}

choice = {
 "candidates": [A, B, C, D, E, F],
 "chosen": C["name"],
 "reason": "C is the only type that scores at least 2 on every criterion and passes the solver-form constraint with nothing beyond the generic loop. It keeps the current, calibrated "
           "Kaempfer-Plapp equations exactly where psi = 1 (criteria 3 and 5), so the existing Gibbs-Thomson and kinetics calibration carries over. It represents interior grains "
           "by the given field psi without adding a phase, so no gas film can be created between ice and grain (criterion 1, the failure of B). It conserves water and energy "
           "when psi multiplies the stored quantities and fluxes (criterion 2), and it imposes the contact angle by a |grad psi| cos(theta) term that vanishes at the parameter value "
           "theta = 90 degrees (criterion 4). A scores high but cannot place grains inside the domain; D and E would replace the ice kinetics with Cahn-Hilliard dynamics and add fields; "
           "F fails criterion 6.",
 "fields": [
  {"name": "phi", "units": "1", "meaning": "ice fraction of the pore space (1 ice, 0 gas); ice volume fraction = psi*phi"},
  {"name": "T", "units": "degC", "meaning": "temperature (solver unit, degrees C), in pore and grain"},
  {"name": "rho_v", "units": "kg m^-3", "meaning": "water vapor mass density in the gas"},
  {"name": "psi", "units": "1", "meaning": "given fixed grain field, 1 in pore space and 0 in grain (not an unknown); grain volume fraction = 1 - psi"}
 ],
 "equations": [
  "Phase-field equation for phi in smoothed-boundary form: psi tau dphi/dt = div(psi eps^2 grad phi) - psi f'(phi) + psi lambda g(phi) (rho_v - rho_vs(T)) / rho_i + a wetting term eps |grad psi| cos(theta) h'(phi), reducing to the current phi equation at psi = 1.",
  "Water equation in conservation form: d/dt[psi (rho_i phi + rho_v (1 - phi))] - div(psi (1 - phi) D_v(T) grad rho_v) = 0, whose F1 is the vapor mass flux.",
  "Energy equation in conservation form for an enthalpy density built from the volume-fraction heat capacity psi(phi C_i + (1 - phi) C_a) + (1 - psi) C_g and the latent heat L of sublimation, with heat flux -k grad T.",
  "Thermal conductivity as the volume-fraction sum k = psi(phi k_i + (1 - phi) k_a) + (1 - psi) k_g.",
  "Thin-interface relations giving lambda and tau as formulas in eps, d0, beta and the diffusivities for this form of the phi equation, checked against a1 and a2 of the current code at psi = 1.",
  "Wetting term: the |grad psi| cos(theta) term from a grain-surface energy, shown to give the Young angle and to vanish at theta = 90 degrees.",
  "Reduction at psi = 1: every psi term vanishes and the system equals the current model except the stated heat-capacity difference.",
  "Contract translation: ice fraction = psi phi, gas fraction = psi (1 - phi), and back phi = ice/(ice + gas) where psi > 0, with the rule for psi = 0 still to be fixed."
 ]
}

json.dump(choice, open('choice.json', 'w'), indent=1)
for c in choice['candidates']:
    print(c['name'][:60], [c['scores'][k]['score'] for k in '1234567'], sum(c['scores'][k]['score'] for k in '1234567'))
