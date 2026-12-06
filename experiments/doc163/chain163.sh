#!/bin/bash
while pgrep -f runA163.sh > /dev/null; do sleep 20; done
./runBC163.sh
