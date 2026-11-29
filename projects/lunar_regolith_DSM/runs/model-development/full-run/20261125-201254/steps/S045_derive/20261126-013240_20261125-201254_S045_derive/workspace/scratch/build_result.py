import json
s = json.load(open('inputs/S043_answer.json'))['result_expr'].strip()
assert s[0] == '(' and s[-1] == ')'
body = s[1:-1]
parts, depth, cur = [], 0, ''
for ch in body:
    if ch == '(':
        depth += 1
    elif ch == ')':
        depth -= 1
    if ch == ',' and depth == 0:
        parts.append(cur.strip())
        cur = ''
    else:
        cur += ch
parts.append(cur.strip())
print('number of residuals in S043:', len(parts))
wet = (' - 2**(1/2)*W*cos_theta*phi(x, y, z, t)*(1 - phi(x, y, z, t))*(Derivative(psi(x, y, z, t), x)**2'
       ' + Derivative(psi(x, y, z, t), y)**2 + Derivative(psi(x, y, z, t), z)**2)**(1/2)')
parts[2] = parts[2] + wet
res = '(' + ', '.join(parts) + ')'
json.dump({'result_expr': res}, open('scratch/answer_result.json', 'w'))
print(len(res))
print(parts[2])
