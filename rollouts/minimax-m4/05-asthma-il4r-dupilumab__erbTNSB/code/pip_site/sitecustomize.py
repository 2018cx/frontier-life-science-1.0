import sys
sys.path.insert(0,'/app/analysis')
try:
    from net_dns import install
    install()
except Exception:
    pass
