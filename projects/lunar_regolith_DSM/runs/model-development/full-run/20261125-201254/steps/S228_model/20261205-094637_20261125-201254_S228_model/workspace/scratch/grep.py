import json, re, sys
files = ['S087']
pats = open('scratch/pats.txt').read().strip().splitlines()
maxhits = 3
for f in files:
    txt = open(f'inputs/{f}_answer.json').read()
    for p in pats:
        n = 0
        for m in re.finditer(p, txt):
            n += 1
            if n > maxhits:
                break
            s = max(0, m.start() - 150); e = min(len(txt), m.end() + 150)
            print(f'--- {f} [{p}]:', txt[s:e].replace('\n', ' '))
        print(f'=== {f} [{p}] total hits:', len(re.findall(p, txt)))
