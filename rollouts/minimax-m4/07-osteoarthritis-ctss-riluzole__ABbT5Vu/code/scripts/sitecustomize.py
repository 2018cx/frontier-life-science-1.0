try:
    import dns_patch
except Exception as exc:
    import sys
    print('dns_patch unavailable', repr(exc), file=sys.stderr)
