import time, check
for f in [check.check_schema, check.check_names, check.check_sources, check.check_units]:
    t = time.time()
    print('==', f.__name__, flush=True)
    f()
    print('   time %.1f s' % (time.time() - t), flush=True)
