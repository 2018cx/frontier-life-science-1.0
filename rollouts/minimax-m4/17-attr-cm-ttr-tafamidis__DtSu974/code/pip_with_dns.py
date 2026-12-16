import sys
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
from pip._internal.cli.main import main
sys.exit(main(sys.argv[1:]))
