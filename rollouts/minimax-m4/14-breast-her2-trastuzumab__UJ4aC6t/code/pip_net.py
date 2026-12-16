import sys,runpy,os
sys.path.insert(0,os.path.dirname(__file__)); import netutil
sys.argv=['pip']+sys.argv[1:]
runpy.run_module('pip',run_name='__main__')
