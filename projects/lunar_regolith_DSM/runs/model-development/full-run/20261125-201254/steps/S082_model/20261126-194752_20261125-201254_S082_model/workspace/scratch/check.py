"""Checks for S082 (model file). The citation audit blocks the file."""
import json, glob

NEEDED = {
    'b0': ['9.550426'],
    'b1': ['5723.265'],
    'b2': ['3.53068'],
    'b3': ['0.00728332'],
    'D01': ['0.2178', '2.178'],   # 0.2178 cm^2/s = 2.178e-5 m^2/s
    'n_D': ['1.81'],
    'T_abs': ['273.15'],
}
ALLOWED = {
    'b0': ['S080'], 'b1': ['S080'], 'b2': ['S080'], 'b3': ['S080'],
    'D01': ['S055', 'S053', 'S034', 'S076'],
    'n_D': ['S060'],
    'T_abs': ['S080', 'S055', 'S053', 'S034', 'S076', 'S060'],
}


def load():
    out = []
    for f in sorted(glob.glob('inputs/*_claims.json')):
        step = f.split('/')[-1].split('_')[0]
        d = json.load(open(f))
        for c in d['claims']:
            out.append((step, c['id'], bool(c.get('quote_check', {}).get('ok')), c['quote']))
    return out


def check_s1():
    """parameters.json: does it hold 273.15 or any of the literature numbers?"""
    txt = open('inputs/parameters.json').read()
    hits = {k: [n for n in v if n in txt] for k, v in NEEDED.items()}
    print('S1: numbers found in parameters.json:', hits)


def check_s2():
    """For each number: passing claims in the allowed steps whose quote contains it."""
    claims = load()
    for k, nums in NEEDED.items():
        passing = [f'{s}:{cid}' for s, cid, ok, q in claims
                   if ok and s in ALLOWED[k] and any(n in q for n in nums)]
        failing = [f'{s}:{cid}' for s, cid, ok, q in claims
                   if (not ok) and s in ALLOWED[k] and any(n in q for n in nums)]
        print(f'S2: {k}: passing {passing} ; quote has number but check failed {failing}')


if __name__ == '__main__':
    check_s1()
    check_s2()
