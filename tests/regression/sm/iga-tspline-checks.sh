#!/usr/bin/env bash
# Reject missing, short and oversized T-spline weight arrays before using them.
# Run as: bash iga-tspline-checks.sh <oofem executable> [oofem options]

OOFEM=$1
shift
case "$OOFEM" in
    /* | ?:*) ;;
    *) OOFEM="$PWD/$OOFEM" ;;
esac
SOURCE=$(cd -- "$(dirname -- "$0")" && pwd)/iga-tspline-nip.in
WORK=$(mktemp -d) || exit 1
trap 'cd / && rm -rf "$WORK"' EXIT
cd "$WORK" || exit 1

for weights in '0' '1 1' '17 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1'; do
    sed -E "s/weights 16( 1){16}/weights $weights/" "$SOURCE" > malformed.in || exit 1
    if "$OOFEM" "$@" -f malformed.in > malformed.log 2>&1 ||
        ! grep -Fq 'the number of weights must equal the number of control points' malformed.log; then
        echo "FAIL: T-spline weights $weights must be rejected during input"
        cat malformed.log
        exit 1
    fi
done
echo 'T-spline weight counts checked'
