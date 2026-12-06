import time, signal, check

def handler(s, f):
    raise TimeoutError('over 100 s')
signal.signal(signal.SIGALRM, handler)
for f in [check.check_schema, check.check_names, check.check_sources, check.check_units,
          check.check_s180_identity, check.check_s200_forms, check.check_rates, check.check_qc_relation,
          check.check_roundtrip, check.check_test_ranges]:
    t = time.time()
    print('==', f.__name__, flush=True)
    signal.alarm(100)
    try:
        f()
    except TimeoutError as e:
        print('   TIMEOUT', e)
    signal.alarm(0)
    print('   time %.1f s' % (time.time() - t), flush=True)
