import sys
sys.path.insert(0,'/app/analysis')
try:
    import netutil; netutil.install()
except Exception as e:
    pass
