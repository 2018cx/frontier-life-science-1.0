import os, signal, sys
targets = sys.argv[1:]
for pid in os.listdir('/proc'):
    if not pid.isdigit():
        continue
    try:
        argv = open('/proc/%s/cmdline' % pid, 'rb').read().decode(errors='replace').split('\x00')
    except Exception:
        continue
    if len(argv) < 2:
        continue
    if any(os.path.basename(argv[1]) == t for t in targets):
        print("killing", pid, argv[:3])
        try:
            os.kill(int(pid), signal.SIGKILL)
        except Exception as e:
            print("err", e)
