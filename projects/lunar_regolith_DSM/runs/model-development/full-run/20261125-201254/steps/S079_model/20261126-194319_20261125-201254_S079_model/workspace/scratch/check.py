"""Check which literature numbers needed by model.json have a passing quote that contains them."""
import json

NEEDED = {
    "b0": ("S075", ["9.550426"]),
    "b1": ("S075", ["5723.265"]),
    "b2": ("S075", ["3.53068"]),
    "b3": ("S075", ["0.00728332"]),
    "D01": ("S076", ["0.2178"]),
    "T0": ("S076", ["273.15"]),
    "alpha_D": ("S060", ["1.81"]),
}


def load(step):
    with open(f"inputs/{step}_claims.json") as f:
        return json.load(f)["claims"]


def check_quotes():
    allclaims = {s: load(s) for s in ("S060", "S075", "S076")}
    for name, (step, nums) in NEEDED.items():
        for num in nums:
            hits_any = []
            for s, claims in allclaims.items():
                for c in claims:
                    if num in c["quote"]:
                        hits_any.append((s, c["id"], c["quote_check"]["ok"]))
            passing_in_step = [h for h in hits_any if h[0] == step and h[2]]
            passing_any = [h for h in hits_any if h[2]]
            print(f"{name} = {num}: cited step {step}; quotes containing it: {hits_any}; "
                  f"passing in {step}: {len(passing_in_step)}; passing anywhere: {len(passing_any)}")


if __name__ == "__main__":
    check_quotes()
