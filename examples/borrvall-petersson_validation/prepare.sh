#!/usr/bin/bash

# ============================================================================ #
# Generate the unit-square mesh for the Borrvall & Petersson (2003) Sec. 4.4
# "rugby ball" validation cases.
#
# Domain: unit square [0,1]x[0,1], NON-periodic in x and y (the four walls
# all carry a prescribed-velocity Dirichlet BC, per the paper), periodic in
# the thin z direction (one element deep, unit aspect ratio).
#
# genmeshbox leaves the periodic pair unlabelled, so with x and y
# non-periodic, zones 1-4 are the four walls of the unit square, which is
# what "zone_indices": [1, 2, 3, 4] in the case files refers to.
# ============================================================================ #

function help() {
    echo -e "prepare.sh [-N#]"
    echo -e "  Generate the unit-square mesh for the rugby-ball validation."
    echo -e ""
    echo -e "  The number of elements per direction is taken from the case"
    echo -e "  file in the current directory, which must be named"
    echo -e "  <something>_N<elements>.case (e.g. g0p8_N10.case). run.sh"
    echo -e "  runs each case in a directory of its own, so there is exactly"
    echo -e "  one. The -N option overrides that."
    echo -e ""
    echo -e "  Use a multiple of 10: the design domain's edges at 0.05 and"
    echo -e "  0.95 then fall on element boundaries and the design area is"
    echo -e "  exactly 0.81."
    echo -e ""
    echo -e " Options:"
    echo -e "  -h, --help  Show this help message and exit."
    echo -e "  -N#         Number of elements in the x and y direction."
    exit 0
}

# Take the mesh size from the name of the case file, if there is one.
N=""
for f in ./*_N[0-9]*.case; do
    [ -f "$f" ] || continue
    n=${f##*_N}
    N=${n%.case}
done

# Handle options
for arg in "$@"; do
    if [ "${arg:0:2}" == "--" ]; then
        case ${arg:2} in
        help) help ;;
        *) echo -e "Invalid option: $arg" >&2 && help ;;
        esac
    elif [ "${arg:0:1}" == "-" ]; then
        case ${arg:1:1} in
        h) help ;;
        N) N=${arg:2} ;;
        *) echo -e "Invalid option: ${arg:1}" >&2 && help ;;
        esac
    fi
done

if [ -z "$N" ]; then
    echo -e "No mesh size: name the case <name>_N<elements>.case or" >&2
    echo -e "pass -N#." >&2
    exit 1
fi
Nx=$N && Ny=$N && Nz=1

# ============================================================================ #
# Ensure Neko can be found

if [ "$NEKO_DIR" ]; then
    PATH=$NEKO_DIR/bin:$PATH
fi

if [[ -z $(which genmeshbox) ]]; then
    echo -e "Neko tool 'genmeshbox' not found." >&2
    echo -e "Please ensure Neko is installed and in your PATH." >&2
    echo -e "Alternatively, set the NEKO_DIR environment variable." >&2
    exit 1
fi

# ============================================================================ #
# Generate the mesh

# Compute the depth to retain the aspect ratio of each element as 1:1:1.
z=$(python3 -c "print(1.0 / $N)")

echo "Generating mesh: $Nx $Ny $Nz (non-periodic x,y; periodic z)"
genmeshbox 0 1 0 1 0 $z $Nx $Ny $Nz .false. .false. .true.

# End of file
# ============================================================================ #
