#!/bin/sh
export LD_LIBRARY_PATH=/app/analysis/bin/libboost_pkg/lib:$LD_LIBRARY_PATH
exec /app/analysis/bin/vina_pkg/bin/vina "$@"
