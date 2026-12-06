"""Build choice.json. Quotes are pulled verbatim from the claims files by id;
a placeholder [[ALIAS:cNNN]] in a 'why' text becomes '"quote" (paper-cNNN)'."""
import os, re, json

ALIAS = {
    'KP': 'kaempfer_plapp_2009', 'B22': 'bouvet_2022_d195', 'B24': 'bouvet_2024_3aa7',
    'EB': 'echebarria_2004_5e35', 'KA01': 'karma_2001_01ba', 'KA96': 'karma_1996_a842',
    'GO': 'gomez_2008_70b8', 'LI': 'li_2009', 'YU': 'yu_chen_thornton_2012',
    'ZH': 'zhang_2016_4685', 'YA': 'yang_2023_b568', 'MK': 'murphy_2005_322a',
    'F70': 'fourteau_2021_70f7', 'FFE': 'fourteau_2021_fe26',
}
CLAIMS = {}
for f in os.listdir('inputs'):
    if f.endswith('claims.json'):
        d = json.load(open('inputs/' + f))
        for c in d['claims']:
            CLAIMS[c['id']] = c

PAT = re.compile(r'\[\[([A-Z0-9]+):(c\d+)\]\]')


def expand(text):
    ids = []

    def rep(m):
        cid = ALIAS[m.group(1)] + '-' + m.group(2)
        c = CLAIMS[cid]
        assert c['quote_check']['ok'] is True, cid
        ids.append(cid)
        return '"' + c['quote'] + '" (' + cid + ')'
    return PAT.sub(rep, text), ids


def S(score, why):
    w, ids = expand(why)
    seen = []
    for i in ids:
        if i not in seen:
            seen.append(i)
    return {'score': score, 'claims': seen, 'why': w}


SB_GRAINS = ("Grains enter as a smoothed domain parameter built from the gridded mask: "
             "[[YU:c061]]; [[YU:c044]]; [[LI:c003]]. The pore_mask field of the model format is exactly such a "
             "characteristic function, so any number and shape of grains anywhere is input data, not mesh geometry.")
SB_SPURIOUS = ("The grain is not a phase: ice and vapor equations are multiplied by the domain parameter, and "
               "[[YU:c143]], so no ice enters grains. Ice touches the grain through a wetting condition, not through a "
               "third phase, so no gas layer is built into the equations: [[YU:c021]]. No read paper shows the absence "
               "of a gas layer for growing ice against a smoothed boundary; the derivation must show it (score 2, not 3).")
SB_WET = ("[[YU:c021]]; [[YU:c133]]; [[YU:c116]]. The tested angles in the read papers do not span 20 to 160 degrees, "
          "and the error versus the two widths is only partly reported: [[YU:c115]].")
SAT = ("The saturation law is evaluated at the local temperature from a law valid over the range: [[MK:c004]]. "
       "No read paper gives a temperature and pressure law for the vapor diffusivity in air (literature gap), which "
       "holds for every candidate.")
IGA = ("Phase-field equations are solved with smooth splines and implicit time stepping: [[GO:c015]]; [[GO:c010]]; "
       "and the diffuse-domain form needs no special finite-element machinery: [[LI:c004]].")

cands = []

cands.append({
    'name': 'PF-KP-SB',
    'description': ('Phase-field model of Kaempfer and Plapp type for ice and vapor (phase field, vapor density, '
                    'temperature, latent heat source pair), without thin-interface corrections, with the grains as a '
                    'fixed smoothed (diffuse) domain from pore_mask (smoothed boundary / diffuse domain method).'),
    'scores': {
        '1': S(2, "Gibbs-Thomson is recovered only by analogy with solidification: [[KP:c001]]; [[KP:c029]]. "
                  "Coefficients were evaluated at one temperature: [[KP:c010]], though they can be made local."),
        '2': S(1, "Without a kinetic correction the interface width adds its own kinetics, so: [[KP:c046]]; "
                  "[[KP:c042]]. For alpha_c near 1 (small beta_sub) the required width is not affordable."),
        '3': S(3, "The continuous equations follow the Stefan conditions for mass and energy: [[KP:c012]]; "
                  "[[KP:c064]]; [[KP:c081]]. Written per unit volume with the domain parameter inside the time "
                  "derivative and flux, the no-flux grain form stays conservative: [[YU:c013]]."),
        '4': S(3, SB_GRAINS),
        '5': S(2, SB_SPURIOUS),
        '6': S(2, SB_WET),
        '7': S(2, SAT + " The model as published assumes small temperature variations: [[KP:c075]]."),
        '8': S(2, "Phase-field profiles on smooth splines can be monotone: [[GO:c036]], but positivity of the "
                  "vapor and boundedness of the fractions are not guaranteed by the published form; they must be "
                  "built into the variables."),
        '9': S(2, "Bounds on the width come from dimensional arguments: [[KP:c038]]; [[KP:c042]]."),
        '10': S(1, "[[KP:c057]]; the paper ran at [[KP:c055]]. Respecting the sharp-interface limit at alpha_c near "
                   "1 would need widths far below the mesh affordable for 90 x 48 micrometres."),
        '11': S(3, "All boundary types and an initial state on the mesh are expressible: [[LI:c047]]; "
                   "[[KP:c095]]."),
        '12': S(3, IGA),
    },
})

cands.append({
    'name': 'PF-TI-AT-SB',
    'description': ('Quantitative phase-field model for ice and vapor with a thin-interface analysis and an '
                    'anti-trapping current (Karma; Echebarria et al.), coupled to heat conduction with latent heat, '
                    'all written in conservation form per unit volume, with the grains as a fixed smoothed domain '
                    'from pore_mask (smoothed boundary / diffuse domain method) and a contact-angle condition for the '
                    'ice phase field at the grain surface.'),
    'scores': {
        '1': S(3, "The thin-interface analysis gives a solvability condition [[EB:c063]], and with anti-trapping "
                  "[[KA01:c012]]. The error is controlled by the width over the local radius: [[EB:c094]]. The "
                  "coupling constant is a function of d_0(T) at the local temperature; that extension must be derived."),
        '2': S(3, "The kinetic coefficient is a free parameter down to zero: [[EB:c003]]; [[EB:c028]]; [[KA96:c003]]. "
                  "So beta_sub over alpha_c from 1e-4 to 1 is reachable at a width much larger than the kinetic "
                  "length: [[KA01:c016]]."),
        '3': S(3, "[[EB:c030]]; the anti-trapping current sits inside the divergence of the conserved quantity, and "
                  "[[KP:c081]], so water and enthalpy (including the latent heat held by the vapor) are conserved "
                  "exactly by construction; the grain no-flux form keeps this: [[YU:c013]]."),
        '4': S(3, SB_GRAINS),
        '5': S(2, SB_SPURIOUS),
        '6': S(2, SB_WET),
        '7': S(2, SAT + " The kinetic correction can be made to hold at all temperatures: [[EB:c100]]."),
        '8': S(2, "[[GO:c036]]. Bounds on the fractions and positivity of the vapor are not automatic; they must be "
                  "built into the choice of variables and interpolation functions in the derivation."),
        '9': S(3, "The width bounds are stated and derivable: [[EB:c094]]; [[EB:c091]]; [[KA01:c015]]. The grain "
                  "width error and mesh rule: [[YU:c034]]; [[YU:c139]]; and for splines [[GO:c064]]."),
        '10': S(2, "The thin-interface form allows a width far above d_0: [[KA96:c014]]; [[KA01:c035]]; and adaptive "
                   "implicit steps: [[GO:c026]]. Estimate (check_cost): 5 fields at 8 x 1e5 unknowns give a spacing "
                   "of about 0.16 micrometre on 90 x 48 micrometres, so a width of 4 to 5 spacings, about 0.7 "
                   "micrometre; the 30-minute limit is not yet shown."),
        '11': S(3, "All boundary types and an initial state on the mesh are expressible: [[LI:c047]]; [[LI:c004]]; "
                   "the initial ice volume fraction maps to the phase field inside the pore."),
        '12': S(3, IGA + " The anti-trapping flux contains the rate of the phase field, which the format forbids in "
                   "F_1; an auxiliary field equal to that rate removes this, at the cost of one more unknown."),
    },
})

cands.append({
    'name': 'MP-DI',
    'description': ('Multi-phase diffuse-interface (Cahn-Hilliard type) model with three phases: grain as a fixed '
                    'phase, ice and gas as evolving phases, wetting by weighted contact angles or a penalty term '
                    '(Yang et al. 2023; Zhang et al. 2016), coupled to vapor and heat.'),
    'scores': {
        '1': S(1, "Only a vanishing-width limit is stated: [[ZH:c003]]; and [[YA:c039]]. No thin-interface analysis "
                  "recovers Gibbs-Thomson with a vapor field."),
        '2': S(1, "No read paper treats attachment kinetics in this framework; it is built for fluids with no phase "
                  "change, so the kinetic coefficient has no known mapping."),
        '3': S(2, "Conservation relies on a modified Lagrange multiplier: [[YA:c011]], and a suppression term "
                  "[[YA:c012]]; the sum of the phases drifts in tests."),
        '4': S(3, "[[YA:c003]]; [[YA:c009]]."),
        '5': S(1, "[[YA:c025]]; [[YA:c050]]."),
        '6': S(2, "[[YA:c033]]; [[YA:c048]]; [[ZH:c016]]. Only a few angles were tested."),
        '7': S(2, SAT),
        '8': S(1, "[[YA:c050]]."),
        '9': S(1, "Only a grid rule and a Cahn number are given, no bounds tied to the physics: [[ZH:c021]]; "
                  "[[YA:c046]]; [[ZH:c026]]."),
        '10': S(1, "Fourth-order equations need chemical-potential fields for each phase: [[GO:c056]]."),
        '11': S(2, "[[YA:c027]]; boundaries are expressible, but the initial state needs three consistent phase "
                   "fields."),
        '12': S(2, "Splines handle the fourth-order operator: [[GO:c001]]; [[GO:c015]]; in the second-order format "
                   "it needs a mixed form with extra fields."),
    },
})

cands.append({
    'name': 'SI-LS',
    'description': ('Sharp-interface formulation: vapor diffusion and heat conduction in each region, the Stefan '
                    'conditions and the generalized Gibbs-Thomson/Hertz-Knudsen condition on the moving ice surface '
                    '(Kaempfer and Plapp Eq. 6, 11; Bouvet et al. 2024; Fourteau et al. 2021), with the surface '
                    'tracked by a level set or a moving mesh.'),
    'scores': {
        '1': S(3, "Imposed exactly as a boundary condition: [[KP:c066]]."),
        '2': S(3, "Imposed exactly as a Robin condition: [[F70:c014]]; [[B24:c018]]."),
        '3': S(3, "[[KP:c012]]; [[KP:c064]]."),
        '4': S(1, "The read pore-scale works mesh fixed microstructures: [[FFE:c012]]; grains of any shape on a fixed "
                  "structured mesh need cut cells or body-fitted meshes, which the read papers do not describe."),
        '5': S(3, "By construction: phases are sharp sets, with no third phase and no layer at the grain."),
        '6': S(1, "Young's law at a moving contact line on an embedded grain needs special treatment that no read "
                  "paper gives for this setting."),
        '7': S(2, SAT),
        '8': S(3, "Phase fractions are 0 or 1; the vapor obeys a diffusion equation with a Robin condition, so it "
                  "stays non-negative in the continuous problem."),
        '9': S(2, "The continuous model has no numerical length, but a level set or embedded grain adds one, with no "
                  "bounds in the read papers."),
        '10': S(1, "Remeshing or cut-cell integration for a moving surface in a granular pore space; no cost data in "
                   "the read papers."),
        '11': S(2, "Boundaries are expressible, but an initial ice volume fraction must first be turned into a sharp "
                   "surface."),
        '12': S(0, "The required format is F_0 - div F_1 = 0 on a fixed structured spline mesh, with no terms on a "
                   "moving surface; the Stefan and Gibbs-Thomson jump conditions cannot be imposed there without an "
                   "interface-fitted mesh or cut integration, and smearing them with a level-set delta function makes "
                   "the model diffuse, not sharp. Hard constraint fails, so it cannot be chosen."),
    },
})

cands.append({
    'name': 'PF-KL',
    'description': ('Kinetics-limited curvature-driven phase-field model with no vapor transport and no heat '
                    'equation, at one uniform temperature (Bouvet et al. 2022).'),
    'scores': {
        '1': S(1, "[[B22:c003]]; [[B22:c007]]; but only at one uniform temperature: [[B22:c020]]."),
        '2': S(1, "[[B22:c005]]; but [[B22:c001]]; diffusion-limited growth at alpha_c near 1 is missing."),
        '3': S(1, "[[B22:c008]]; there is no vapor or energy balance."),
        '4': S(0, "Grains are not represented: [[B22:c014]]."),
        '5': S(0, "No grains, so no grain contact: [[B22:c014]]."),
        '6': S(0, "No wetting condition."),
        '7': S(1, "[[B22:c041]]."),
        '8': S(2, "A single bounded phase field; no vapor field to keep positive."),
        '9': S(1, "[[B22:c035]]; the width of 3 voxels comes without bounds."),
        '10': S(3, "[[B22:c048]]; [[B22:c049]]."),
        '11': S(1, "No temperature or vapor field, so the held-temperature and held-vapor boundaries and the "
                   "initial vapor state cannot be expressed: [[B22:c001]]."),
        '12': S(3, "A second-order phase-field equation with implicit steps fits the format: [[GO:c015]]."),
    },
})

reason, _ = expand(
    "PF-TI-AT-SB has the highest total (31 of 36), no criterion below 2, and meets the hard constraint. Against "
    "PF-KP-SB it wins on the kinetics and cost criteria: the thin-interface kinetic correction lets alpha_c reach 1 "
    "at a width of about 0.7 micrometre, which the uncorrected model cannot, since [[KP:c046]]. Vapor diffuses only "
    "in the gas, a one-sided case where [[KP:c036]], and [[EB:c080]]. SI-LS scores well on the physics but fails "
    "criterion 12 (score 0), so it cannot be chosen; MP-DI risks spurious phases and has no kinetic analysis; PF-KL "
    "lacks vapor, heat and grains. Risks carried into the derivation: (i) the thin-interface analysis must be "
    "extended to this model (vapor only in gas, density jump, two-sided heat conduction, temperature-dependent d_0 "
    "and beta_sub, smoothed grains); (ii) the anti-trapping flux needs the phase-field rate in F_1, handled by an "
    "auxiliary field; (iii) contact angle over 20 to 160 degrees and no gas layer must be shown; (iv) a vapor "
    "diffusivity law must still come from a cited source. A dimensionless regularization of the domain parameter in "
    "denominators is also needed: [[YU:c016]].")

choice = {
    'candidates': cands,
    'chosen': 'PF-TI-AT-SB',
    'reason': reason,
    'fields': [
        {'name': 'psi', 'units': '1', 'meaning': 'smoothed pore indicator built from pore_mask: 1 in the pore space, 0 in a grain, a diffuse band of width xi at the grain surface (fixed in time)'},
        {'name': 'phi', 'units': '1', 'meaning': 'ice phase field inside the pore space: 1 in ice, 0 in gas; local ice volume fraction psi*h(phi), gas fraction psi*(1 - h(phi)); value in grains: carried by the wetting/extension equation, no physical meaning there'},
        {'name': 'rho_v', 'units': 'kg m^-3', 'meaning': 'water vapor mass density in the pore gas; no physical meaning in ice or grain, where its equation extends it smoothly'},
        {'name': 'T', 'units': 'K', 'meaning': 'temperature, continuous through ice, gas and grain'},
        {'name': 'phi_t', 'units': 's^-1', 'meaning': 'auxiliary field equal to the time derivative of phi, so that the anti-trapping flux in F_1 contains no time derivative'},
    ],
    'equations': [
        'A time-independent smoothing equation for psi from pore_mask, giving a diffuse grain surface of width xi resolved by the mesh.',
        'The ice phase-field equation, weighted by psi, with coefficients from the thin-interface analysis that recover Gibbs-Thomson with d_0(T) and Hertz-Knudsen with beta_sub(T, alpha_c) at the local temperature, and with the smoothed-boundary contact-angle condition at the grain surface.',
        'Water mass conservation per unit volume: time derivative of psi*(rho_i*h(phi) + rho_v*(1 - h(phi))) equals minus the divergence of the vapor flux (diffusion in the gas plus anti-trapping current), with no flux into grains.',
        'Thermal energy conservation per unit volume in enthalpy form, including the latent heat held by the vapor, with heat conduction through ice, gas and grain and the latent heat carried by the vapor flux.',
        'The auxiliary equation phi_t - d(phi)/dt = 0.',
    ],
    'lengths': [
        'The ice-gas interface width W: bounded above by the thin-interface conditions (W much smaller than local radii of curvature and the diffusion and thermal lengths, over the range of T and alpha_c), resolved by about 4 to 5 mesh spacings, chosen as the smallest affordable value for the sample.',
        'The grain smoothing width xi of psi: bounded so that the smoothed-boundary error in flux, Gibbs-Thomson and contact angle stays within tolerance, resolved by 3 to 5 mesh spacings, chosen with the mesh.',
    ],
    'literature_gaps': [
        {'topic': 'Diffusivity of water vapor in air as a function of temperature and pressure',
         'why': 'No read paper gives a law; Bouvet 2024 and Fourteau 2021 use a constant near -10 C, and the brief requires a cited law over -80 to 0 C at 1 atm.',
         'what to add': 'Massman (1998), the review of molecular diffusivities of H2O in air cited by Bouvet et al. 2024; or search terms "diffusion coefficient water vapor air temperature pressure dependence".'},
        {'topic': 'Thin-interface analysis for a deposition/sublimation phase-field model with one-sided vapor diffusion, a large density jump and two-sided heat conduction',
         'why': 'Kaempfer and Plapp state the expansion is beyond their scope; Echebarria et al. and Karma treat dilute alloys, not vapor-solid growth with unequal conductivities and temperature-dependent d_0 and beta_sub.',
         'what to add': 'Karma and Rappel (1998), quantitative phase-field modeling of dendritic growth; Almgren (1999), second-order phase-field asymptotics for unequal conductivities; Ohno and Matsuura (2009), quantitative phase-field modeling with diffusion in the solid; Plapp (2011), grand-potential phase-field models; search terms "quantitative phase field vapor deposition thin interface".'},
        {'topic': 'Contact angle for a non-conserved (Allen-Cahn) phase field at a smoothed or diffuse solid boundary over 20 to 160 degrees, and absence of a gas layer',
         'why': 'Yu, Chen and Thornton test a conserved order parameter at few angles; Zhang 2016 and Yang 2023 are fluid models with limited angle sets; no paper tests a growing solid phase against an embedded wall.',
         'what to add': 'The Warren et al. paper on phase-field heterogeneous nucleation cited by Yu, Chen and Thornton for the contact-angle condition; Ding and Spelt (2007), wetting condition in diffuse-interface simulations; search terms "phase field wetting boundary condition Allen-Cahn diffuse domain contact angle".'},
    ],
}

json.dump(choice, open('choice.json', 'w'), indent=1, ensure_ascii=False)
for c in cands:
    print(c['name'], sum(v['score'] for v in c['scores'].values()), [c['scores'][str(k)]['score'] for k in range(1, 13)])
