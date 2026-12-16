# Local-only DNS workaround for this container's empty resolver.
import sys
sys.path.insert(0, '/app/analysis/scripts')
try:
    import netfetch
except Exception:
    pass
