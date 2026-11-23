"""Compare two blind equation transcriptions after removing typesetting-only differences."""
import json, re, sys
def norm(s):
    s = re.sub(r"\\(text|mathrm|mathit|operatorname|mathbf)\{([^{}]*)\}", r"\2", s)
    s = re.sub(r"\\(left|right|big|Big|bigg|Bigg)", "", s)
    s = re.sub(r"\\[,;:! ]|~|\\quad|\\qquad|\\displaystyle|\\dfrac", lambda m: "\\frac" if m.group(0)=="\\dfrac" else "", s)
    s = re.sub(r"\[\s*(unitless|\\%/\\mu m)[^\]]*\]", "", s)
    s = s.replace("\\varphi", "\\phi").replace("\\vartheta","\\theta").replace("\\Theta","\\theta").replace("\\bar{c}","c")
    s = re.sub(r"\\overline\{H\}|\\bar\{H\}", "H", s)
    s = re.sub(r"\s+", "", s)
    s = s.replace("{", "").replace("}", "")
    return s
a = {i["claim_id"]: i for i in json.load(open(sys.argv[1]))["result"]["items"]}
b = {i["claim_id"]: i for i in json.load(open(sys.argv[2]))["result"]["items"]}
same = diff = 0
for k in sorted(a):
    x, y = a[k].get("latex", ""), b.get(k, {}).get("latex", "")
    if norm(x) == norm(y): same += 1
    else:
        diff += 1; print(f"--- {k}\n  A: {x}\n  B: {y}")
print(f"agree after normalization: {same}; differ: {diff}")
