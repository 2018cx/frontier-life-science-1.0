#!/usr/bin/env python3
import sys
acc=sys.argv[1]
n=int(acc[4:])
if n < 90000000:
 lo=((n-1)//1000)*1000+1; hi=lo+999
else:
 lo=((n-1)//1000)*1000+1; hi=lo+999
print(f'GCST{lo:08d}-GCST{hi:08d}' if n>=90000000 else f'GCST{lo:06d}-GCST{hi:06d}')
