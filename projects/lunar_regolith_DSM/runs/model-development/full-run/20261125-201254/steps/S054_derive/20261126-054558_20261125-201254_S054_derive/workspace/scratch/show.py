import json
args = open("scratch/args.txt").read().split()
f = args[0]
mode = args[1] if len(args) > 1 else "steps"
d = json.load(open("inputs/" + f))
if mode == "steps":
    for s in d.get("steps", []):
        print("##", s["id"], s["title"])
        print("why:", s["why"])
        print("latex:", s["latex"])
        print("check:", s["check"]["printed"][:600])
        print()
elif mode == "q":
    for q in d.get("questions", []):
        print("Q:", q if isinstance(q, str) else q["text"])
    for a in d.get("assumptions_used", []):
        print("A:", a)
    for n in d.get("neglected", []):
        print("N:", n)
elif mode == "keys":
    print(list(d.keys()))
    for k, v in d.items():
        print(k, ":", str(v)[:3000])
        print()
