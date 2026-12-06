import json, math, glob, re

P = json.load(open('inputs/parameters.json'))['parameters']


def check_inputs_have_s025():
    """Look for S025's model.json or any choice.json among the inputs."""
    files = sorted(glob.glob('inputs/**/*', recursive=True)) + sorted(glob.glob('*.json'))
    print('files:', files)
    print('model.json present:', any(f.endswith('model.json') for f in files))
    print('choice.json present:', any(f.endswith('choice.json') for f in files))
    hits = []
    for f in files:
        if f.endswith('.json') or f.endswith('.md'):
            txt = open(f).read()
            for key in ['S025', 'cos_theta', '3.141592653589793', '"to_contract"']:
                if key in txt:
                    hits.append((f, key, txt.count(key)))
    print('mentions:', hits)


def check_route_a():
    """Route (a): parameters.json gives theta in radians and its cosine."""
    theta = P['theta']['value']
    theta_rad = P['theta_rad']['value']
    cos_t = P['cos_theta']['value']
    old = math.cos(theta * 3.141592653589793 / 180)  # S025 form as described in the task
    new_rad = math.cos(theta_rad)
    print('theta_rad entry present:', 'theta_rad' in P, P['theta_rad']['units'])
    print('cos_theta entry present:', 'cos_theta' in P, P['cos_theta']['units'])
    print('S025 form cos(theta*pi/180) =', repr(old))
    print('cos(theta_rad) =', repr(new_rad), 'equal bitwise:', old == new_rad)
    print('cos_theta param =', repr(cos_t), '|diff| =', abs(old - cos_t))
    print('theta_rad == theta*pi/180:', theta_rad == theta * math.pi / 180)


if __name__ == '__main__':
    check_inputs_have_s025()
    check_route_a()
