import sys,runpy
sys.path.insert(0,'/app/analysis/scripts')
from netutil import install_dns_map
print(install_dns_map({'pypi.org':'0.0.0.0','files.pythonhosted.org':'0.0.0.0'}),file=sys.stderr)
sys.argv=['pip']+sys.argv[1:]
runpy.run_module('pip',run_name='__main__')
