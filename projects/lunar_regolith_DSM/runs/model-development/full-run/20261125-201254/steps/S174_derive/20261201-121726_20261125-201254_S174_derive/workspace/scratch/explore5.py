from explore4 import run
for th in [20, 90, 160]:
    for dt in [0.01, 0.05, 0.2, 1.0, 5.0]:
        print(th, dt, "S164", run(th, 0.0, dt, ext=False)["max_ctrl"], run(th, 0.0, dt, ext=False)["min_ctrl"],
              " new", run(th, 1e-2, dt)["max_ctrl"], run(th, 1e-2, dt)["min_ctrl"])
