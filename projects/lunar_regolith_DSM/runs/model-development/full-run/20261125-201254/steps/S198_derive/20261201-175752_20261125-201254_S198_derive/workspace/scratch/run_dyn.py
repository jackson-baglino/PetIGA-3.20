import check
for name in ['check_s9', 'check_s11', 'check_s7', 'check_s10', 'check_s8']:
    print('==', name, flush=True)
    getattr(check, name)()
