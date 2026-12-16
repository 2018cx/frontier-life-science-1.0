#!/bin/sh
# Curl with DNS-over-HTTPS because this container's system resolver has no upstream.
exec curl -sS --doh-url https://1.1.1.1/dns-query --doh-insecure "$@"
