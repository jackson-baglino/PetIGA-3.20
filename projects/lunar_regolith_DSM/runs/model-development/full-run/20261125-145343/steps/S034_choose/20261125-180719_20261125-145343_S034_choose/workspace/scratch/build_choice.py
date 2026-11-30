"""Build choice.json. Every cited claim must exist with quote_check.ok true; its verbatim
quote is appended to the reason text automatically, so no quote is retyped by hand."""
import os, json

CL = {}
for f in sorted(os.listdir('inputs')):
    if f.endswith('claims.json'):
        d = json.load(open(os.path.join('inputs', f)))
        for c in d['claims']:
            CL[c['id']] = c


def S(score, claims, why):
    for cid in claims:
        assert cid in CL, cid
        assert CL[cid].get('quote_check', {}).get('ok') is True, cid
    q = ' '.join('[%s] "%s"' % (cid, CL[cid]['quote']) for cid in claims)
    full = why + ((' Quotes: ' + q) if claims else '')
    return {"score": score, "claims": claims, "why": full}

KP = 'kaempfer_plapp_2009-'
ST = 'strachota_2025_9226-'
CH = 'chadwick_2018_c8fb-'
ZH = 'zhang_2016_4685-'
KA = 'karma_1996_a842-'
PL = 'plapp_2011-'
YA = 'yang_2023_0890-'
B22 = 'bouvet_2022_d195-'
B24 = 'bouvet_2024_3aa7-'
BR = 'braun_2024_cdcd-'
F1 = 'fourteau_2021_fe26-'
PZ = 'pinzer_2012_6753-'

A = {
 "name": "A: thin-interface ice-vapor phase field with smoothed-boundary grains",
 "description": "One non-conserved phase field phi for ice versus pore gas (Kaempfer-Plapp type), coupled to a temperature field and a vapor-density field. Grains enter only through the known field pore_mask (psi), used as a smoothed-boundary weight: vapor diffuses only where psi > 0, heat is conducted everywhere with psi- and phi-blended properties, ice is confined to the pore space, and the wetting condition at the grain surface enters through the psi-gradient boundary term. Phase-field coefficients are fixed by the thin-interface limit so that the Gibbs-Thomson and Hertz-Knudsen conditions of the brief are recovered with d_0 and beta_sub at the local temperature; an antitrapping flux corrects the one-sided vapor diffusion.",
 "scores": {
  "1": S(2, [KP+'c006', KP+'c038', KA+'c009', PL+'c041', KP+'c016'],
     "Gibbs-Thomson is recovered in the sharp/thin-interface limit, with the capillary length fixed by the phase-field coupling (d_0' = a_1 W/lambda). The local-temperature dependence of d_0 and rho_vs can be carried by a temperature-dependent coupling, but the full matched-asymptotic analysis for this specific (one-sided, nonisothermal) model was not done in the papers read, so the error must be derived here."),
  "2": S(2, [KP+'c019', KA+'c012', KA+'c027', KP+'c036', KP+'c023'],
     "The thin-interface analysis gives the corrected kinetic coefficient beta' = a_1(tau/(W lambda) - a_2 W/D); tau can be chosen to give any beta' >= 0, including the vanishing value (Karma), so the whole alpha_c range 1e-4 to 1 is reachable in principle. Kaempfer and Plapp warn that only a range of kinetics is affordable, and the antitrapping correction for one-sided diffusion was only tested, not derived, for ice."),
  "3": S(3, [KP+'c012', KP+'c015', ST+'c033', PL+'c063'],
     "Latent heat enters the heat equation as a source matched by a sink in the vapor equation, so writing total water (ice plus vapor) and total enthalpy (sensible plus latent) per unit volume gives two equations in exact divergence form; the antitrapping current also sits inside the divergence. Exact conservation of the continuous equations follows by construction in the F_0 - div F_1 format."),
  "4": S(3, [ST+'c001', ST+'c029', CH+'c001', CH+'c006', CH+'c003'],
     "A fixed smoothed indicator of the grains (Strachota) or the smoothed-boundary method (Chadwick) embeds arbitrary grain shapes in a regular grid, with boundary conditions built into the equations, and takes exactly the kind of gridded pore_mask the brief supplies."),
  "5": S(2, [ST+'c008', ST+'c009', ST+'c014', CH+'c008'],
     "An indicator that vanishes in the grain keeps ice out of the grains (Strachota needed zeta = 2). Strachota's Dirichlet condition phi = liquid at the grain would create exactly the spurious layer the brief forbids, so the chosen variant must use the natural (flux/contact-angle) condition instead, under which ice touches the grain with no gas layer; this must be shown in the derivation."),
  "6": S(1, [ZH+'c002', ZH+'c027', CH+'c019'],
     "A geometric wetting condition that sets the normal gradient of the phase field from the prescribed angle is validated for a flat, grid-aligned wall (Zhang), but the smoothed-boundary papers read impose no contact angle. Extending the condition to the diffuse grain boundary is plausible but not covered by checked claims (literature gap)."),
  "7": S(2, [KP+'c059', KP+'c005', KP+'c032'],
     "The model keeps the strong temperature dependence of rho_vs, the origin of the gradient-driven transport; Kaempfer and Plapp froze the other properties at one T_0, whereas here d_0, beta_sub and rho_vs are evaluated at the local T. The bounds on W vary with temperature and alpha_c and must be shown over -80 C to 0 C."),
  "8": S(2, [ST+'c025', ST+'c040', ST+'c053'],
     "Phase-field variants can overshoot (phi > 1 in Strachota's GradP model); interpolations and limiters that confine phase change to the interface worked reliably. Fractions psi h(phi) and psi(1-h(phi)) lie in [0,1] if phi stays in its range, and vapor is consumed only where rho_v exceeds the saturation value; this positivity must be shown, not assumed."),
  "9": S(2, [KP+'c030', KP+'c033', KP+'c034', CH+'c014', ST+'c048'],
     "The model introduces the interface width W (and the grain-boundary smoothing width). The papers give the form of the bounds (W small against the kinetic lengths D beta', against curvature radii, and the relaxation condition W << d_0/(beta_0 v_n)) and mesh rules (4 to 6 grid points per interface; W proportional to cell size), so requirement 9 can be met by derivation."),
  "10": S(2, [KP+'c048', KP+'c045', B22+'c055', ST+'c064'],
     "Kaempfer and Plapp used W = 1e-6 m with h = 5e-7 m. For 90 um x 48 um with W = 1 um and four nodes per W, there are about 7e4 nodes and 2.1e5 unknowns for three fields, within 8 x 1e5 (check_affordability). Diffusion times are about 1e-9 of the interface times, so implicit stepping with adaptive steps is essential; 3D cost was the limitation noted for this model, and the cost lies in the number of time steps."),
  "11": S(3, [KP+'c068', ST+'c042', CH+'c013'],
     "No-flux, Dirichlet temperature, Dirichlet vapor density and periodic boundaries are the natural and essential conditions of the diffusion-type equations; the initial ice volume fraction maps to phi on the mesh."),
  "12": S(2, [KP+'c012', KP+'c066', PL+'c063'],
     "All three equations are first order in time and second order in space (Allen-Cahn plus two diffusion equations) and fit F_0 - div F_1 with pore_mask and its gradient. The antitrapping flux contains d phi/dt, which F_1 may not contain, so it needs an auxiliary field equal to d phi/dt (allowed: any number of fields). The papers solved it with finite differences, not FE/IGA, and the large coupling lambda makes the system stiff; it is still solvable implicitly on a fixed spline mesh."),
 }}

B = {
 "name": "B: grand-potential phase field with smoothed-boundary grains",
 "description": "Plapp's grand-potential formulation: fields phi and the water chemical potential mu (plus temperature), the vapor density obtained from mu through the bulk grand potentials, interface properties decoupled from bulk thermodynamics. Grains through pore_mask as in A.",
 "scores": {
  "1": S(2, [PL+'c041', PL+'c053', PL+'c044'],
     "The capillary length from the phase-field parameters equals the thermodynamic definition, and the interface equation is independent of bulk thermodynamics. But the formulation is worked out only for isothermal solidification, so local-temperature Gibbs-Thomson is not shown."),
  "2": S(2, [PL+'c040', PL+'c066', PL+'c069'],
     "The kinetic coefficient follows from tau, lambda, W and D, and can be adjusted (even eliminated) by choice of tau; ice-specific Hertz-Knudsen was not tested."),
  "3": S(3, [PL+'c056', PL+'c057', PL+'c063'],
     "Number density obeys a continuity equation with the flux driven by grad mu, and the antitrapping current stays inside the divergence: exact water conservation. Energy is as in A."),
  "4": S(3, [ST+'c001', CH+'c001'],
     "Grain treatment is independent of the ice formulation; same smoothed-boundary embedding as A."),
  "5": S(2, [ST+'c008', ST+'c009'],
     "Same mechanism and caveat as A."),
  "6": S(1, [ZH+'c002', CH+'c019'],
     "Same gap as A: no checked claim for a contact angle at a diffuse grain boundary."),
  "7": S(1, [PL+'c044', PL+'c060'],
     "Only isothermal; the nonisothermal extension is anticipated, not demonstrated, so the -80 C to 0 C range with gradients is unproven."),
  "8": S(2, [PL+'c005', PL+'c016'],
     "Density follows from mu; with an exponential (dilute) relation the vapor density is positive by construction, but phase fractions have the same issue as A."),
  "9": S(2, [PL+'c046', PL+'c047', PL+'c026'],
     "W is enlarged artificially; rescaling is simpler when bulk and interface are separated, but spurious trapping grows with W and must be bounded."),
  "10": S(1, [PL+'c019'],
     "The mu equation carries nonlinear prefactors chi(phi, mu) even with constant diffusivity, a computational disadvantage over a composition (density) equation; the ice susceptibility is near zero, which makes the equation degenerate in ice."),
  "11": S(3, [CH+'c013', KP+'c068'],
     "Same boundary types as A; the vapor-density Dirichlet condition becomes a condition on mu."),
  "12": S(2, [PL+'c019', PL+'c057'],
     "Second order in space, first in time, fits F_0 - div F_1, but the degenerate susceptibility in ice (and in grains) needs a regularization before it can be solved on a fixed mesh."),
 }}

C = {
 "name": "C: sharp-interface front tracking or level set",
 "description": "Heat conduction in ice, air and grains and vapor diffusion in the pores, with the ice surface a sharp moving boundary carrying the Stefan, energy-balance and Hertz-Knudsen/Gibbs-Thomson (Robin) conditions; the interface is tracked explicitly or as the zero level of a level-set function.",
 "scores": {
  "1": S(3, [BR+'c006', BR+'c024', KP+'c006'],
     "The generalized Gibbs-Thomson condition is imposed directly at the interface, with no approximation beyond the brief's."),
  "2": S(3, [B24+'c004', B24+'c005', BR+'c030'],
     "Hertz-Knudsen enters as a Robin condition, exact over the whole alpha range; validated against an analytic shell solution for a range of alpha."),
  "3": S(3, [KP+'c063', B24+'c043', B24+'c044'],
     "Two Stefan conditions enforce mass and energy balance at the interface exactly."),
  "4": S(2, [BR+'c027', F1+'c018', PZ+'c008'],
     "FE meshes of tomography microstructures are routine, but every grain and the moving ice must be meshed body-fitted, and remeshed as the ice moves."),
  "5": S(3, [],
     "Phases are 0 or 1 by definition; no intermediate phase can appear."),
  "6": S(1, [ZH+'c032'],
     "Moving contact lines with a prescribed angle at a sharp ice-grain-gas junction are not treated in any paper read."),
  "7": S(3, [B24+'c023', BR+'c032'],
     "Pore-scale sharp models were run for alpha from 1e-10 to 1 and for alpha from 1e-3 to 1; temperature dependence enters only through rho_vs(T)."),
  "8": S(3, [],
     "Fractions are 0 or 1 by definition, and the vapor diffusion equation with a Robin condition keeps rho_v positive."),
  "9": S(3, [BR+'c029'],
     "No numerical length beyond the mesh; doubling the elements changed growth rates by about 10%."),
  "10": S(2, [BR+'c028', BR+'c029'],
     "Affordable as quasi-static solves per geometry, but transient coupled evolution needs remeshing at every step."),
  "11": S(2, [BR+'c022'],
     "Boundary types are standard; topology changes (necks forming between touching ice, particles vanishing) need level-set or surgery, and the initial state must be converted from a volume fraction to a surface."),
  "12": S(0, [BR+'c027', BR+'c028', B22+'c053'],
     "Hard constraint fails. The sharp model needs a body-fitted, remeshed mesh, or interface conditions imposed on a surface cutting through a fixed mesh (cut cells, Nitsche). Neither is expressible as field equations F_0 - div F_1 on a fixed structured spline mesh, and level-set reinitialization is not a PDE of that form. Regularizing the interface to make it so turns it into a diffuse-interface model (candidate A)."),
 }}

D = {
 "name": "D: multi-phase-field with grain, ice and gas as separate phases",
 "description": "Three phase fields (grain, ice, gas) with a sum constraint, ternary Cahn-Hilliard or Allen-Cahn dynamics, Young's law from the three pairwise surface energies; the grain field is pinned to pore_mask; vapor and heat equations as in A.",
 "scores": {
  "1": S(2, [ZH+'c020', YA+'c012'],
     "Pairwise surface energies follow from the parameters and the sharp-interface limit is approached as the Cahn number vanishes, but no Gibbs-Thomson/vapor-diffusion thin-interface analysis exists for the three-phase case."),
  "2": S(1, [YA+'c032'],
     "Mobilities in these models are tied to surface, volume and grain-boundary diffusion; no attachment-kinetics (Hertz-Knudsen) coupling is shown."),
  "3": S(3, [YA+'c040', CH+'c023'],
     "Cahn-Hilliard dynamics in divergence form conserve each phase exactly."),
  "4": S(2, [CH+'c002', ST+'c001'],
     "The grain phase must be held fixed to pore_mask, which removes the point of evolving it; arbitrary shapes are representable."),
  "5": S(1, [YA+'c003', YA+'c004', YA+'c017', YA+'c023'],
     "Multi-phase free energies can create spurious phases at two-phase interfaces and junctions; suppressing them needs specially built interpolations or third-order terms whose coefficients need care."),
  "6": S(2, [ZH+'c008', ZH+'c009', ZH+'c014', YA+'c052'],
     "Young's law follows from the three surface tensions, and equilibrium angles were reproduced (errors below 1%, dihedral 120 and 83 degrees); the strength of this family."),
  "7": S(1, [YA+'c026'],
     "Only isothermal demonstrations; non-isothermal operation is future work."),
  "8": S(1, [CH+'c033', CH+'c028'],
     "The sum of fields is only approximately unity, and an infiltration artifact into the solid phase was reported."),
  "9": S(2, [YA+'c044', ZH+'c020', ZH+'c033'],
     "Several interface widths (one per pair) are numerical lengths; their mapping to material properties is known and convergence with Cn = h is reported."),
  "10": S(1, [YA+'c015', CH+'c016'],
     "Fourth-order Cahn-Hilliard must be split into extra fields; with three phases plus T and vapor, the unknown count is about twice A's, and sharp interfaces made convergence prohibitively expensive in one case."),
  "11": S(2, [ZH+'c022', CH+'c013'],
     "Standard boundary types; the wetting condition acts at walls; initial ice volume fraction maps to the ice field."),
  "12": S(2, [YA+'c015', YA+'c047'],
     "After splitting by the chemical potential every equation is second order in space and fits F_0 - div F_1; papers used finite differences with explicit time stepping, not FE/IGA."),
 }}

E = {
 "name": "E: kinetic-limited Allen-Cahn mean-curvature flow (Snow3D type)",
 "description": "Single Allen-Cahn phase field moving the ice surface by Hertz-Knudsen with curvature, vapor density far from the interface assumed uniform (no vapor transport), isothermal, volume kept by a Lagrange multiplier.",
 "scores": {
  "1": S(1, [B22+'c039', B22+'c042'],
     "Gibbs-Thomson enters only through a velocity law linearized about the mean curvature, with no local vapor field."),
  "2": S(1, [B22+'c041', B22+'c043'],
     "Hertz-Knudsen is used, but vapor transport is not described, so the diffusion-limited regime (alpha_c >~ 1e-3) is missed."),
  "3": S(1, [B22+'c050', B22+'c070'],
     "Volume kept only to O(eps^2) by a Lagrange multiplier; density drifted by 1-3%; no energy equation."),
  "4": S(0, [B22+'c061', B22+'c052'],
     "No grain phase: dust voxels were converted to air; input is a binary ice/air image."),
  "5": S(0, [B22+'c061'],
     "With no grain phase, nothing prevents ice from entering grains."),
  "6": S(0, [B22+'c061'],
     "No grain surface, hence no contact angle."),
  "7": S(0, [B22+'c064', B22+'c065', B22+'c069'],
     "Isothermal and calibrated at -2 C only; no temperature gradients."),
  "8": S(2, [B22+'c049'],
     "Phase function bounded by Allen-Cahn dynamics in practice; no vapor field to keep positive."),
  "9": S(2, [B22+'c059'],
     "Introduces epsilon (3 voxels); bounds not derived in the paper."),
  "10": S(3, [B22+'c053', B22+'c054'],
     "Very efficient; large 3D images."),
  "11": S(1, [B22+'c056'],
     "Periodic boundaries only; no temperature or vapor-density boundaries exist in the model."),
  "12": S(3, [B22+'c049'],
     "One Allen-Cahn equation: first order in time, second in space, directly in F_0 - div F_1 form."),
 }}

choice = {
 "candidates": [A, B, C, D, E],
 "chosen": A["name"],
 "reason": ("Candidate A is the only approach that meets every requirement in principle and is solvable under the hard constraint 12 (score 2). "
            "C (sharp interface) scores highest on requirements 1-11 but scores 0 on criterion 12: on a fixed structured spline mesh its interface conditions can only be imposed after diffuse regularization, which is candidate A. A recovers C's Gibbs-Thomson and Hertz-Knudsen conditions in the thin-interface limit (Kaempfer-Plapp, Karma), with errors derivable as functions of W. "
            "B is A with a grand-potential driving force, but is shown only for isothermal systems and is degenerate in ice. Its useful idea (interface properties independent of bulk thermodynamics; antitrapping inside the divergence) can be borrowed by A's derivation through the local-supersaturation equivalence (plapp_2011-c073). "
            "D gets wetting from three surface energies but risks spurious third phases, the failure requirement 5 forbids, and costs about twice the unknowns. "
            "E has no vapor transport, no grains and no temperature dependence. "
            "A's weak points are flagged for the derivation: the contact-angle condition at a smoothed grain boundary (no checked claim), the thin-interface/antitrapping analysis for one-sided vapor diffusion with temperature-dependent rho_vs, the auxiliary field for d phi/dt in the antitrapping flux, and the stiffness from the large coupling lambda = a_1 W/d_0' (d_0' = d_0 rho_vs/rho_i)."),
 "fields": [
  {"name": "phi", "units": "1", "meaning": "ice phase field: 1 in ice, 0 (or -1, per the derivation's convention) in pore gas; ice volume fraction = pore_mask * h(phi); inside grains it has no physical meaning and is held at its gas value by the indicator."},
  {"name": "T", "units": "K", "meaning": "temperature, defined everywhere (ice, gas, grains)."},
  {"name": "rho_v", "units": "kg m^-3", "meaning": "water vapor mass density in the pore gas; no physical meaning in ice and grains, where its value is set by continuity (smoothed-boundary method) and stated in the output contract."},
  {"name": "phi_t (auxiliary, if the antitrapping flux is kept)", "units": "s^-1", "meaning": "auxiliary field equal to d phi/dt, so that the antitrapping flux in F_1 contains no time derivative."}
 ],
 "equations": [
  "Phase-field equation for phi: Allen-Cahn relaxation weighted by pore_mask, driven by the departure of rho_v from the curvature-free saturation density rho_vs(T), with W, tau(T) and the coupling lambda(T) fixed by the thin-interface limit so that rho_v = rho_vs(T)(1 + d_0 chi) + rho_i beta_sub v_n holds at the interface with d_0 and beta_sub at the local T.",
  "Water mass balance: the time derivative of the total water density pore_mask[rho_i h(phi) + rho_v (1 - h(phi))] equals minus the divergence of the vapor flux -pore_mask (1 - h(phi)) D_v(T, p) grad rho_v plus the antitrapping flux, in exact conservation form.",
  "Energy balance: the time derivative of the enthalpy density (sensible heat of ice, air and grain blended by pore_mask and h(phi), plus L_sub times the vapor mass per volume) equals minus the divergence of the conductive flux -k(pore_mask, phi) grad T, in exact conservation form.",
  "Wetting condition at the grain surface: the pore_mask-gradient boundary term in the phi equation that imposes Young's angle theta between the ice-gas interface and the grain surface, with no gas layer at ice-grain contact.",
  "Constitutive relations: the saturation density rho_vs(T) over flat ice (law from a cited source), the vapor diffusivity D_v(T, p) in air (cited law), the pore-air density from the ideal gas law with M_a, and d_0(T), beta_sub(T) from parameters.json.",
  "Auxiliary equation phi_t - d phi/dt = 0, if the antitrapping flux is retained."
 ],
 "lengths": [
  "W, the width of the diffuse ice-gas interface: bounded above by the thin-interface conditions (small against curvature radii of ice and pores, against the kinetic lengths D_v beta_sub and kappa beta-type thermal lengths, and the relaxation condition W << d_0/(beta_sub-scaled v_n)) over -80 C to 0 C and alpha_c from 1e-4 to 1; resolved by a fixed number of mesh spacings per W; bounds to be derived.",
  "The width of the smoothed grain boundary in pore_mask (the transition from 1 to 0, set by the data resolution or by smoothing); bounded by the accuracy of the wetting angle and of the heat and vapor fluxes through grain-pore layers; resolved by the mesh; to be derived.",
  "The regularization length that keeps the interface normals grad(phi)/|grad phi| and grad(psi)/|grad psi| defined where the gradients vanish (needed by the antitrapping flux and the wetting term); to be derived."
 ],
 "literature_gaps": [
  {"topic": "Saturation vapor density (pressure) over ice, -80 C to 0 C, with coefficients",
   "why": "Checked claims give only a Wexler-type form whose coefficients are not in the claims (kaempfer_plapp_2009-c052), Clausius-Clapeyron fits with a single reference point and constant latent heat (fourteau_2021_70f7-c004/c005, bouvet_2024_3aa7-c020, braun_2024_cdcd-c025), and pointers to Murphy and Koop (2005), Goff-Gratch and Koop et al. (2000), which were not read. A constant-latent-heat fit may not hold to the accuracy the Gibbs-Thomson and gradient tests need down to 193 K.",
   "what to add": "Murphy and Koop (2005) 'Review of the vapour pressures of ice and supercooled water for atmospheric applications' (QJRMS); optionally Wagner et al. (2011) IAPWS sublimation-pressure equation; search terms: saturation vapor pressure ice formulation, sublimation pressure ice IAPWS."},
  {"topic": "Diffusivity of water vapor in air as a function of temperature and pressure",
   "why": "Checked claims give a constant 2e-5 m^2/s (fourteau_2021_fe26-c004, fourteau_2021_70f7-c001), 22e-6 m^2/s (jafari_2020_51fe-c001), and a power law with exponent 1.81 whose reference value is not in the claim (kaempfer_plapp_2009-c055); Pinzer cites Massman (1998), which was not read.",
   "what to add": "Massman (1998) 'A review of the molecular diffusivities of H2O, CO2, CH4, CO, O3, SO2, NH3, N2O, NO, and NO2 in air, O2 and N2 near STP' (Atmos. Environ.); search terms: binary diffusion coefficient water vapor air temperature dependence."},
  {"topic": "Contact angle (wetting) boundary condition at a diffuse or smoothed solid boundary in a phase-field model",
   "why": "Requirement 6 for the chosen approach. Checked claims cover a geometric wetting condition only at a flat grid-aligned wall with ghost cells (zhang_2016_4685-c002, c027), and the smoothed-boundary papers impose no contact angle (chadwick_2018_c8fb-c019).",
   "what to add": "Smoothed-boundary method papers with wetting/contact angle (Yu, Chen, Thornton and coworkers, e.g. 'Extended smoothed boundary method for solving partial differential equations with general boundary conditions on complex boundaries', MSMSE 2012); Li, Lowengrub, Raetz, Voigt 'Solving PDEs in complex geometries: a diffuse domain approach' (2009); phase-field contact-angle conditions (Jacqmin 2000; Ding and Spelt 2007); search terms: diffuse domain contact angle, smoothed boundary method wetting, phase field wetting boundary condition complex geometry."},
  {"topic": "Thin-interface asymptotics and antitrapping for one-sided diffusion with asymmetric heat conduction",
   "why": "Requirements 1, 2 and 9 need the error of the chosen model as a function of W. Kaempfer and Plapp did not carry out the analysis for their model (kaempfer_plapp_2009-c016, c040); Karma (1996) treats the symmetric case; Plapp (2011) reuses earlier results without giving the antitrapping coefficient (plapp_2011-c028).",
   "what to add": "Karma (2001) 'Phase-field formulation for quantitative modeling of alloy solidification' (PRL); Echebarria, Folch, Karma, Plapp (2004) 'Quantitative phase-field model of alloy solidification' (PRE); Ramirez, Beckermann, Karma, Diepers (2004) thermosolutal phase-field (PRE); Karma and Rappel (1998) (PRE)."},
  {"topic": "Phase-field models solved with isogeometric analysis / PetIGA, implicit time stepping",
   "why": "Criterion 12 and requirement 10: no checked claim shows a phase-field model solved with FE/IGA; all claims solve with finite differences or finite volumes (kaempfer_plapp_2009-c066, strachota_2025_9226-c045, yang_2023_0890-c047), so the cost and time-step estimates rest on scaling arguments only.",
   "what to add": "Gomez, Calo, Bazilevs, Hughes (2008) 'Isogeometric analysis of the Cahn-Hilliard phase-field model' (CMAME); Dalcin, Collier, Vignal, Cortes, Calo (2016) 'PetIGA: a framework for high-performance isogeometric analysis' (CMAME); Vignal et al. on energy-stable time integration of phase-field models in PetIGA."},
  {"topic": "Phase-field or diffuse-interface vapor deposition/sublimation of ice in a porous medium with fixed grains (frost, ice in regolith or soils)",
   "why": "No paper read combines ice-vapor phase change with fixed impermeable grains; Strachota treats freezing of liquid water among glass beads (strachota_2025_9226-c006), not vapor deposition.",
   "what to add": "Search terms: phase field frost growth porous, pore-scale ice sublimation regolith, vapor deposition phase field complex geometry, ice in lunar regolith pore scale."}
 ]
}

json.dump(choice, open('choice.json', 'w'), indent=1)
for c in choice['candidates']:
    s = [c['scores'][str(k)]['score'] for k in range(1, 13)]
    print(c['name'][:2], s, 'sum1-11 =', sum(s[:11]), 'c12 =', s[11])
