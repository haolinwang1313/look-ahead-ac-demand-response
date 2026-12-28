#!/bin/sh
set -eu
for check in checks/*_check.py checks/two_plans_example.py; do
    echo "$check"
    if [ "$check" = checks/air_descriptions_check.py ]; then
        python "$check" inputs/history.npz
    else
        python "$check"
    fi
done
