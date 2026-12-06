import time
t0 = time.time()
while time.time() - t0 < 580:
    s = open("scratch/check_out.txt").read()
    if "== check_s6" in s:
        break
    time.sleep(10)
print(open("scratch/check_out.txt").read()[-3000:])
