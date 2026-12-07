#!/bin/bash
# rdesc.sh KIND n r START STOP SECONDS
cd ~/covering-codes
M=$4
while [ $M -ge $5 ]; do
  f=/tmp/ccruns/R$3_$(echo $1 | tr a-z A-Z)_Q$2_$M.txt
  res=$(nice -n 19 ./idlsr $1 $2 $3 $M $((M*17+$2*3+$3)) $6 $f 2>/dev/null)
  echo "$res" >> /tmp/ccruns/rdesc.out
  if [[ $res == FOUND* ]]; then M=$((M-1)); else break; fi
done
