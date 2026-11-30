import re
s = open('inputs/S152_answer.json').read()
for pat in ['1.7e-3', '1.7\\\\times10^{-3}', '0.0017', '1.7 \\\\times', '1.02', '2.78', 'S19', 'S17']:
    idx = [m.start() for m in re.finditer(re.escape(pat), s)]
    print(pat, len(idx))
    for i in idx[:3]:
        print('   ', s[max(0, i-150):i+150].replace('\n', ' '))
