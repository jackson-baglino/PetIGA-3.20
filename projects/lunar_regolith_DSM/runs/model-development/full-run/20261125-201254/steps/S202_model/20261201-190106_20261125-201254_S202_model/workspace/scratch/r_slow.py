import time, signal, check

def handler(s, f):
    raise TimeoutError('over 60 s')
signal.signal(signal.SIGALRM, handler)
for f in [check.check_qc_relation, check.check_roundtrip, check.check_test_ranges, check.check_rates,
          check.check_s200_forms, check.check_s180_identity]:
    t = time.time()
    print('==', f.__name__, flush=True)
    signal.alarm(60)
    try:
        f()
    except TimeoutError as e:
        print('   TIMEOUT', e)
    signal.alarm(0)
    print('   time %.1f s' % (time.time() - t), flush=True)
