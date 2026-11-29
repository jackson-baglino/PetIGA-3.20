import json, sys, io
IDS = open('scratch/peek_ids.txt').read().split()
out = io.StringIO()
for sid in IDS:
    d = json.load(open(f'inputs/{sid}_answer.json'))
    print('=====', sid, d.get('status'), file=out)
    print('LATEX:', d.get('result_latex'), file=out)
    print('EXPR:', d.get('result_expr'), file=out)
    for s in d.get('symbols', []):
        print('  SYM', s['name'], '|', s['units'], '|', s['typical'], '|', s['meaning'], file=out)
    for st in d.get('steps', []):
        print('  STEP', st['id'], st['title'], '::', st['why'], '::', st['latex'], file=out)
        print('     CHECK', st['check']['printed'][:600], file=out)
    for a in d.get('assumptions_used', []):
        print('  ASM', a, file=out)
    for q in d.get('questions', []):
        print('  Q', (q if isinstance(q, str) else q['text']), file=out)
open('scratch/peek_out.txt', 'w').write(out.getvalue())
print(len(out.getvalue()))
