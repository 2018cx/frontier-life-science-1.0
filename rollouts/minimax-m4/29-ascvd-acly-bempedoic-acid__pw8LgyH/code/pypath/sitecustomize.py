import sys
sys.path.insert(0, "/app/analysis/scripts")
try:
    import netutil
    netutil.install()
except Exception as e:
    sys.stderr.write("sitecustomize: %s\n" % e)
