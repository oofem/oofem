#
# Gauss point coordinates of an IGA element: IGAElement::computeGlobalCoordinates evaluates the IGA geometry in the
# knot span of the point. ex-bspline-gpcoords.in exports the coordinates with gpexportmodule; its bilinear patch
# (x from 0 to 6, y from 0 to 2) has 3 x 2 knot spans, each of the size 2 x 1, with 2 x 2 Gauss points. Every
# exported point must be a Gauss point x = 2 i + 1 -+ 1/sqrt(3), y = j + 1/2 -+ 1/(2 sqrt(3)) of a knot span (i, j),
# the 24 points must be distinct, and the four points of each integration rule must lie in one knot span.
# The input is run in a temporary directory, so nothing is written to tests/regression/sm.
# Run by ctest as: bash ex-bspline-gpcoords.sh <oofem executable> [oofem options, e.g. -Werror]
#
OOFEM=$1
shift
OOFEM_ARGS=("$@")
case "$OOFEM" in
    /* | ?:*) ;;
    *) OOFEM="$PWD/$OOFEM" ;;
esac
echo "target executable: $OOFEM $*"
INPUT="$(cd "$(dirname "$0")" && pwd)/ex-bspline-gpcoords.in"

WORK=$(mktemp -d) || exit 1
trap 'cd / && rm -rf "$WORK"' EXIT
cd "$WORK" || exit 1

cp "$INPUT" . || exit 1
if ! "$OOFEM" "${OOFEM_ARGS[@]}" -f ex-bspline-gpcoords.in > run.log 2>&1 || ! grep -q 'ANALYSIS FINISHED' run.log; then
    echo "FAIL ex-bspline-gpcoords.in: should run"
    cat run.log
    exit 1
fi
gp=$(ls ex-bspline-gpcoords.out.m*.gp 2> /dev/null | head -1)
if [ -z "$gp" ]; then
    echo "FAIL ex-bspline-gpcoords.in: no .gp file written"
    exit 1
fi

# Data lines of the .gp file: element, -1, integration rule, Gauss point, volume, number of coordinates, x, y, ...
# gpexportmodule writes 7 significant digits.
awk -v num='^[+-]?([0-9]+([.][0-9]*)?|[.][0-9]+)([eE][+-]?[0-9]+)?$' '
    BEGIN { a = 1 / sqrt(3); b = 0.5 / sqrt(3) }
    /^[ \t]*%/ || NF == 0 { next }
    {
        n++
        if ( NF < 8 || $7 !~ num || $8 !~ num ) { bad = 1; next }
        x = $7; y = $8
        i = int(x / 2); j = int(y)
        dx = x - (2 * i + 1); dy = y - (j + 0.5)
        if ( x < 0 || x > 6 || y < 0 || y > 2 ) bad = 1
        if ( (dx < 0 ? -dx : dx) - a > 1e-5 || a - (dx < 0 ? -dx : dx) > 1e-5 ) bad = 1
        if ( (dy < 0 ? -dy : dy) - b > 1e-5 || b - (dy < 0 ? -dy : dy) > 1e-5 ) bad = 1
        if ( seen[i, j, dx > 0, dy > 0]++ ) bad = 1                       # every Gauss point once
        if ( ($3 in span) && span[$3] != i " " j ) bad = 1                # one knot span per integration rule
        span[$3] = i " " j
    }
    END {
        for ( r in span ) if ( used[span[r]]++ ) bad = 1                 # one integration rule per knot span
        exit bad || n != 24
    }' "$gp" || { echo "FAIL ex-bspline-gpcoords.in: the exported points are not the Gauss points of the knot spans"; cat "$gp"; exit 1; }
echo "OK   ex-bspline-gpcoords.in: 24 Gauss points, each at its exact position in its knot span"
