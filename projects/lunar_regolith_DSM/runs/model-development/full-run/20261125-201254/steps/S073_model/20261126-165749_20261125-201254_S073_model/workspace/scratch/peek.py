import json, sys
IDS = open('scratch/peek_ids.txt').read().split()
for sid in IDS:
    d = json.load(open(f'inputs/{sid}_answer.json'))
    print('=====', sid, d.get('status'))
    print('LATEX:', d.get('result_latex'))
    print('EXPR:', d.get('result_expr')[:2500])
    for s in d.get('symbols', []):
        print('  SYM', s['name'], '|', s['units'], '|', s['typical'], '|', s['meaning'][:220])
    for st in d.get('steps', []):
        print('  STEP', st['id'], st['title'], '::', st['latex'][:500])
    for a in d.get('assumptions_used', []):
        print('  ASM', a[:300])
    for q in d.get('questions', []):
        print('  Q', (q if isinstance(q, str) else q['text'])[:400])
