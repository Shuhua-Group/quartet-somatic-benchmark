#!/usr/bin/env python3
import sys

total = 0
count = 0
for line in sys.stdin:
    fields = line.rstrip().split("\t")
    if len(fields) >= 3:
        total += int(fields[2])
        count += 1
if count == 0:
    raise SystemExit("no depth rows received")
print(f"{total}\t{count}")
