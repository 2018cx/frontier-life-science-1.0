#!/bin/sh
u="$1"; o="$2"
for i in 1 2 3 4 5; do
  curl -L -C - --max-time 45 --retry 0 -o "$o" "$u" && exit 0
done
exit 1
