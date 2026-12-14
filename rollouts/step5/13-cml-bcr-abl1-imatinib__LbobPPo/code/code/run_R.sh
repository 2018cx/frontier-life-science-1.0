#!/bin/sh
LOADER=/app/tools/sysroot/x86_64-conda-linux-gnu/sysroot/lib64/ld-linux-x86-64.so.2
LIBPATH=/app/tools/r-env/lib:/app/tools/r-env/lib64:/app/tools/sysroot/x86_64-conda-linux-gnu/sysroot/lib64:/app/tools/sysroot/x86_64-conda-linux-gnu/sysroot/usr/lib64
export R_HOME=/app/tools/r-env/lib/R
export R_LIBS=/app/tools/r-env/lib/R/library
export PATH=/app/tools/r-env/bin:$PATH
exec "$LOADER" --library-path "$LIBPATH" /app/tools/r-env/lib/R/bin/exec/R "$@"
