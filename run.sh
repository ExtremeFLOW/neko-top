#!/bin/bash
# ============================================================================ #
# Define the help function
function help() {
    echo -e "Execution of Neko cases."

    echo -e "\n\e[4mUsage:\e[0m"
    echo -e "  run.sh [options] [example]"

    echo -e "\n\e[4mDescription:\e[0m"
    echo -e "  This script works as a function which run the examples specified"
    echo -e "  through the command line."
    echo -e ""
    echo -e "  The <EXAMPLE> input refers to the name or pattern of the case"
    echo -e "  file. The examples folder is searched for the specified pattern."
    echo -e "  If multiple matching case files are found, then all of them are"
    echo -e "  run."
    echo -e "  Please note: Cases are in fact json files. We support regular"
    echo -e "  json files, json files hidden under the '.case' filename."
    echo -e ""
    echo -e "  See Readme for additional details."
    echo -e ""

    printf "\e[4mOptions:\e[0m\n"
    printf "  -%-1s, --%-10s %-60s\n" "a" "all" "Run all journals available."
    printf "  -%-1s, --%-10s %-60s\n" "c" "clean" "Clean artifacts from previous runs."
    printf "  -%-1s, --%-10s %-60s\n" "d" "delete" "Delete previously completed runs."
    printf "  -%-1s, --%-10s %-60s\n" "h" "help" "Print help."
    printf "  -%-1s, --%-10s %-60s\n" "n" "neko" "Look for examples in neko."
    printf "  -%-1s, --%-10s %-60s\n" "s" "submit" "Submit the examples to a cluster."
    printf "  -%-1s, --%-10s %-60s\n" " " "dry-run" "Dry run the script."
    printf "  -%-1s, --%-10s %-60s\n" "r" "re-run" "Re-run the examples."
    printf "  -%-1s, --%-10s %-60s\n" "p" "procs" "Number of MPI ranks when running with mpirun (not"
    printf "  %-16s %-60s\n" "" "used with srun or an example's own run.sh)."
    printf "  -%-1s, --%-10s %-60s\n" " " "sequential" "Submit the examples sequentially."

    printf "\n\e[4mEnvironment:\e[0m\n"
    printf "  -%-1s %-60s\n" "NEKO_DIR" "Path to the Neko installation."
    printf "  -%-1s %-60s\n" "NPROCS" "Same as -p, --procs."
    printf "  -%-1s %-60s\n" "OMP_NUM_THREADS" "OpenMP threads per rank, if Neko was built with OpenMP."
    printf "  %-16s %-60s\n" "" "Defaults to 1; with --submit, the job script in"
    printf "  %-16s %-60s\n" "" "scripts/jobscripts/<CLUSTER>/ may set it."

    printf "\n\e[4mAvailable case files:\e[0m\n"
    local examples_dir
    examples_dir="$(dirname "$(realpath "$0")")/examples"
    for case in $(find $examples_dir -name "*.case" 2>/dev/null); do
        printf '  - %-s\n' ${case#$examples_dir/}
    done
}
if [ $# -lt 1 ]; then help; fi

# ============================================================================ #
# Define the main directory

export CURRENT_DIR=$(pwd)
export MAIN_DIR=$(dirname $(realpath $0))
export EXTERNAL_DIR="$MAIN_DIR/external"

# ============================================================================ #
# User defined inputs.

# Assign default values to the options
ALL=false
CLEAN=false
NEKO=false
DELETE=false
CLUSTER=""
SEQUENTIAL=false
DRY=false
RERUN=false

# List possible options
OPTIONS=all,clean,help,neko,delete,submit:,dry-run,re-run,sequential,procs:
OPT=a,c,h,n,s:,d,r,p:

# Parse the inputs for options
PARSED=$(getopt --options=$OPT --longoptions=$OPTIONS --name "$0" -- "$@")
eval set -- "$PARSED"

# Loop through the options and set the variables
while true; do
    case "$1" in
    "-a" | "--all") ALL=true && shift ;;              # Run all examples available
    "-c" | "--clean") CLEAN=true && shift ;;          # Clean logs
    "-h" | "--help") help && exit ;;                  # Print help
    "-n" | "--neko") NEKO=true && shift ;;            # Look for example in neko
    "-d" | "--delete") DELETE=true && shift ;;        # Delete previous runs
    "-s" | "--submit") CLUSTER="${2^^}" && shift 2 ;; # Submit to the queue
    "-r" | "--re-run") RERUN=true && shift ;;         # Re-run the examples
    "-p" | "--procs") NPROCS="$2" && shift 2 ;;       # Number of processors to use

    # Long option with no short option
    "--dry-run") DRY=true && shift ;;                       # Dry run
    "--sequential") SEQUENTIAL=true && shift ;;             # Submit sequentially

    # End of options
    "--") shift && break ;;
    esac
done

# Fix case of the cluster name
CLUSTER=$(echo $CLUSTER | awk '{print toupper($0)}')

# ============================================================================ #
# Define environment

# Execute the preparation script if it exists
if [ -f "$MAIN_DIR/prepare.env" ]; then
    source $MAIN_DIR/prepare.env
fi

# Define all needed folders relative to the project folder. (without trailing /)
export EPATH="$MAIN_DIR/examples"    # Examples scripts
export RPATH="$MAIN_DIR/results"     # Result export location
export LPATH="$MAIN_DIR/logs"        # Logging locations
export SPATH="$MAIN_DIR/scripts/"    # Scripts folder
export DPATH="$MAIN_DIR/data"        # Official data
export DLPATH="$MAIN_DIR/data_local" # Local data

# Define the job script folder
if [ -n "$CLUSTER" ]; then
    export HPATH="$MAIN_DIR/scripts/jobscripts/$CLUSTER" # Submission settings
    if [ ! -d "$HPATH" ]; then
        printf >&2 "\e[1;31mInvalid Cluster:\e[m $CLUSTER\n"
        exit 1
    fi

    case "$CLUSTER" in
        "MN5")
            export SBATCH_ACCOUNT=${SBATCH_ACCOUNT:-$MN5_ACCOUNT}
            ;;
        "LUMI-C" | "LUMI-G")
            export SBATCH_ACCOUNT=${SBATCH_ACCOUNT:-$LUMI_ACCOUNT}
            ;;
    esac

    if command -v bsub >/dev/null 2>&1; then
        export SCHEDULER="lsf"
    elif command -v sbatch >/dev/null 2>&1; then
        export SCHEDULER="slurm"
    else
        print >&2 "\e[1;31mUnrecognised scheduler\e[m"
    fi
fi

if [ "$NEKO" == true ]; then
    source $MAIN_DIR/scripts/dependencies.sh
    check_system_dependencies
    find_neko $NEKO_DIR
    if [ ! -d "$NEKO_DIR/examples" ]; then
        printf >&2 "\e[1;31mInvalid Neko directory:\e[m $NEKO_DIR\n"
        exit 1
    fi

    export EPATH="$NEKO_DIR/examples"
    export RPATH="$RPATH/neko"
    export LPATH="$LPATH/neko"
fi


# End of user inputs
# ============================================================================ #
# Find the examples to run
set +e # Do not exit on error

example_list=()
unmatched=()
for in in $@; do
    [ "$ALL" == true ] && break
    n_found=${#example_list[@]}

    # Decompose the input into the directory and the base name
    [ $(dirname $in) == "." ] && dir="" || dir=$(dirname $in)
    base=$(basename $in)

    # Extract the examples from the input
    matches=($(find $EPATH/$dir -mindepth 1 -maxdepth 1 -type d -name "$base"))
    matches+=($(find $EPATH/$dir -mindepth 1 -maxdepth 1 -type f -name "$base"))
    matches+=($(find $EPATH/$dir -mindepth 1 -maxdepth 1 -type f -name "$base.case"))
    matches+=($(find $EPATH/$dir -mindepth 1 -maxdepth 1 -type f -name "$base.json"))

    for match in ${matches[@]}; do
        file_list=()
        if [ -d $match ]; then
            file_list=($(find $match -name "run.sh" 2>/dev/null))
            file_list+=($(find $match -name "*.case" 2>/dev/null))
            file_list+=($(find $match -name "*.json" 2>/dev/null))
        fi
        if [ -f $match ]; then
            file_list+=($match)
        fi

        for file in ${file_list[@]}; do
            dir=$(dirname $file)
            if [[ -f $dir/run.sh ]]; then
                example_list+=("${dir#$EPATH/}/run.sh")
            elif [ $(basename $file) == "run.sh" ]; then
                example_list+=("${dir#$EPATH/}")
            else
                example_list+=("${file#$EPATH/}")
            fi
        done

    done
    [ ${#example_list[@]} -eq $n_found ] && unmatched+=("$in")
done

if [ "$ALL" == true ]; then
    file_list=($(find $EPATH -name "run.sh" 2>/dev/null))
    file_list+=($(find $EPATH -name "*.case" 2>/dev/null))
    file_list+=($(find $EPATH -name "*.json" 2>/dev/null))

    example_list=()
    for file in ${file_list[@]}; do
        dir=$(dirname $file)
        if [[ -f $dir/run.sh ]]; then
            example_list+=("${dir#$EPATH/}/run.sh")
        elif [ $(basename $file) == "run.sh" ]; then
            example_list+=("${dir#$EPATH/}")
        else
            example_list+=("${file#$EPATH/}")
        fi
    done
fi

# Make sure run.sh in parent folders are used if present.
for i in ${!example_list[@]}; do
    example=${example_list[$i]}

    run_file=$(dirname ${example%/run.sh})/run.sh
    while [[ $run_file != "./run.sh" && ! -f $EPATH/$run_file ]]; do
        run_file=$(dirname ${run_file%/run.sh})/run.sh
    done

    if [[ -f $EPATH/$run_file && ${example: -3} == '.sh' ]]; then

        printf >&2 "\e[1;31mInvalid run file:\e[m\n"
        printf >&2 "$EPATH/$example\n"
        printf >&2 "\tNested run files are not allowed.\n"

        unset example_list[$i]
    elif [[ -f $EPATH/$run_file && ${example: -3} != '.sh' ]]; then
        example_list[$i]=$run_file
    fi
done

# Case files may not be nested in example folders
for i in ${!example_list[@]}; do
    example=${example_list[$i]}
    parent=$(dirname ${example%/*.*})
    while [ $parent != "." ]; do

        if [[ -n "$(find $EPATH/$parent -maxdepth 1 -name '*.case' -or -name '*.json')" ]]; then

            printf >&2 "\e[1;31mInvalid example file:\e[m\n"
            printf >&2 "$EPATH/$example\n"
            printf >&2 "\tNested examples are not allowed.\n"
            printf >&2 "\tMove the $example file to the root of example suite\n"
            if [[ ${example: -5} == ".case" || ${example: -5} == ".json" ]]; then
                printf >&2 "\tor create a run.sh file in the parent folder.\n"
            fi

            unset example_list[$i]

            parent="."
        else
            parent=$(dirname $parent)
        fi
    done

done

# Remove duplicates while preserving the original order.
example_list=($(printf '%s\n' "${example_list[@]}" | awk '!seen[$0]++'))

# Examples whose run.sh launches the coupled Neko-TOP/Python job
# (scripts/mpmd_run_helpers.sh) need a build with ADIOS2. Without one, --all
# leaves them out; asked for by name, they still run and report what is
# missing.
if [ "$ALL" == true ] && ! grep -q '^HAVE_ADIOS2:INTERNAL=TRUE$' \
    "$MAIN_DIR/build/CMakeCache.txt" 2>/dev/null; then
    kept_list=()
    for example in "${example_list[@]}"; do
        if [[ ${example: -7} == "/run.sh" ]] &&
            grep -qE '^[[:space:]]*(source|\.)[[:space:]].*mpmd_run_helpers\.sh' \
                "$EPATH/$example"; then
            printf "Skipping %s: it needs a Neko-TOP build with ADIOS2.\n" \
                "${example%/run.sh}"
        else
            kept_list+=("$example")
        fi
    done
    example_list=("${kept_list[@]}")
fi

# If multiple examples with same name and  different file extensions are found
# we stop the execution and print an error message.
for example in ${example_list[@]}; do

    matches=($(
        find $EPATH -wholename "$EPATH/${example%.*}.json" \
            -or -wholename "$EPATH/${example%.*}.case"
    ))

    if [ ${#matches[@]} -gt 1 ]; then
        printf >&2 "\e[1;31mInvalid example file:\e[m ${example%.*}\n"
        printf >&2 "\tMultiple examples with the same name found.\n"
        printf >&2 "\tPlease remove the duplicates.\n"
        for match in ${matches[@]}; do
            printf >&2 "\t- ${match#$EPATH/}\n"
        done
        exit 1
    fi
done

# Every name given must match an example. Suggest case files and folders of
# the same name deeper in the examples folder, but do not run them.
if [ ${#unmatched[@]} -gt 0 ]; then
    for in in "${unmatched[@]}"; do
        base=$(basename $in)
        printf >&2 "\e[1;31mInvalid example:\e[m %s\n" "$in"
        printf >&2 "\tNo example matches this name.\n"
        for hint in $(find $EPATH -mindepth 1 \( -type d -name "$base" \) -or \
            \( -type f \( -name "$base.case" -or -name "$base.json" \) \)); do
            hint=${hint#$EPATH/}
            [ -f $EPATH/$hint ] && hint=${hint%.*}
            printf >&2 "\tDid you mean: %s\n" "$hint"
        done
    done
    exit 1
fi

# Check if any examples were found, if not, exit.
if [ -z $example_list ]; then
    printf "No examples found.\n" >&2 && exit 1
fi

# ============================================================================ #
# Handle settings

if [ "$DELETE" == true ]; then
    printf 'Do you wish to delete ALL results? [Yes No]\n'
    read -p '> ' yn
    case $yn in
    [Yy]*) echo "Removing..." && rm -fr $RPATH && echo "Results removed" ;;
    *) echo "Results not removed" ;;
    esac
    printf 'Logs have been cleaned.\n'
    rm -fr $LPATH
fi

# ============================================================================ #
# Define functions for running and submitting the examples.

# Function for running the examples
function Run() {
    cd $LPATH/$example
    printf '\t%-12s %-s\n' "Started:" "$1"
    source functions.sh
    run $1 1>output.log 2>error.log
    cd $CURRENT_DIR
}

# Function for submitting the examples
function Submit() {

    # Run the submission based on which cluster we attempt to use.
    cd $LPATH/$example

    case "${SCHEDULER}" in
        "slurm") SubmitSlurm $1 ;;
        "lsf") SubmitLSF $1 ;;
        *) printf >&2 "Unknown submission system.\n" && exit 1 ;;
    esac

    printf '\t%-12s %-s\n' "Submitted:" "$1"
    cd $CURRENT_DIR
}
function SubmitLSF() {
    bsub -J $1 -env "all" -Q "37" <job_script.sh
}
function SubmitSlurm() {
    if [ "$(squeue -h --name=$1 --account=$SBATCH_ACCOUNT --me | wc -l)" -gt 0 ]; then
        printf '\t%-12s %-s\n' "In queue:" "$1"
        cd $CURRENT_DIR
        return
    fi

    # Serialise duplicate jobs by name, then optionally wait for earlier
    # examples submitted with --sequential.
    id=$(sbatch --parsable $DEP -J "$1" job_script.sh)

    if [[ "$SEQUENTIAL" == true ]]; then
        DEP=${DEP:-"--dependency=afterany"}:$id
    fi
}

# Definition of a interrupt handler
INTERRUPTED=0
function handler() {
    if [ "$MAIN_DIR" != "$(pwd)" ]; then
        printf "Interrupted" >>error.log
    fi
    INTERRUPTED=1
}
trap 'handler' SIGINT

# ============================================================================ #
# Compile the example executables

if [[ "$NEKO" != true && -d $MAIN_DIR/build ]]; then
    printf "\n\e[4mCompiling the examples.\e[0m\n"
    cmake --build $MAIN_DIR/build --target Examples --parallel

    # Check if the compilation was successful
    if [ $? -ne 0 ]; then
        printf >&2 "\e[1;31mCompilation failed.\e[m\n"
        exit 1
    fi
fi

# ============================================================================ #
# Run the examples
full_start=$(date +%s.%N)
QUEUE=""

printf "\n\e[4mQueueing case files.\e[0m\n"
for case in ${example_list[@]}; do

    case_name=$(basename ${case%.*})
    case_dir=$(dirname $case)

    # Define the name of the current exampel, if there are multiple cases in the
    # same folder, we add the case name to the example name.
    example=$case_dir

    if [[ $(find $EPATH/$case_dir -name "*.case" -or -name "*.json" | wc -l) > 1 ]]; then
        example=$example/$case_name
    fi

    if [ "$RERUN" == false ] && [ -d "$RPATH/$example" ]; then
        printf '\t\e[1;32m%-12s\e[m %-s\n' "Complete:" "$example"
        continue
    fi

    if [ "$SCHEDULER" == "slurm" ]; then
        if [[ "$(squeue -h --name=$example --account=$SBATCH_ACCOUNT --me | wc -l)" -gt 0 ]]; then
            printf '\t\e[1;33m%-12s\e[m %s %-s\n' "In queue:" "$example"
            continue
        fi
    fi

    # Setup the log folder
    export log=$LPATH/$example
    if [[ "$CLEAN" == true && -d "$log" ]]; then
        rm -fr $log/*
    elif [[ ! -d "$log" ]]; then
        mkdir -p $log
    fi
    touch $log/output.log $log/error.log

    if [[ "$(head -n 1 $log/output.log 2>/dev/null)" == "Ready" ]]; then
        rm -f $log/output.log && touch $log/output.log
        rm -f $log/error.log && touch $log/error.log

    elif [[ -s "$log/error.log" ]]; then
        # Move old log files to folder with counter padded to 2 digits
        old_run=run_$(find $log -maxdepth 1 -type d -name "run_*" | wc -l)
        old_run=$(printf "%s_%02d" "run" $((10#${old_run#run_} + 1)))
        mkdir -p $log/$old_run

        find $log -maxdepth 1 -not -empty -type f -name "*.log" \
            -exec mv -ft $log/$old_run {} \;

        touch $log/output.log $log/error.log
        echo "Ready" >$log/output.log

        [ -n "$CLUSTER" ] && printf '\t%-12s %-s\n' "Restarting:" "$example"

    elif [[ -s "$log/output.log" ]]; then
        printf '\t\e[1;33m%-12s\e[m %s %-s\n' "Skipped:" "$example"
        continue
    fi

    # Copy the case files to the log folder
    if [ ${case: -6} == "run.sh" ]; then
        find $EPATH/$case_dir \( -name "*.case" -or -name "*.json" \) \
            -exec cp -ft $log {} +
    elif [ ${case: -5} == ".case" ]; then
        cp -ft $log $EPATH/$case
    elif [ ${case: -5} == ".json" ]; then
        cp -ft $log $EPATH/$case
    fi

    # Copy all data from the case folder to the log folder
    find $EPATH/$case_dir/* -maxdepth 0 \
        -not -name "*.case" -and -not -name "*.json" -and -not -name "*.nmsh" \
        -exec rsync -r {} $log \;

    # Create symbolic links to the mesh files to avoid copying massive files
    find "$EPATH/$case_dir" -type f -name "*.nmsh" \
        -exec sh -c 'ln "$1" "$2" 2>/dev/null || ln -s "$1" "$2"' sh {} "$log" \;

    # Copy the job script to the log folder
    cp -f $SPATH/functions.sh $log/functions.sh

    # If we are submitting to a cluster, look for the associated jobscript
    if [ -n "$CLUSTER" ]; then

        setting=$HPATH/${case%.*}.sh

        # Find the setting file for the case recursively
        while [[ ! -f $setting && "$(dirname $setting)" != "$HPATH" ]]; do
            setting=$(dirname ${setting%/default.sh})/default.sh
        done
        setting=$(realpath $setting)

        if [ ! -f $setting ]; then
            printf >&2 "\e[1;31mInvalid setting file:\e[m\n"
            printf >&2 "$HPATH/${case%.*}.sh\n"
            printf >&2 "\tNo setting file found for the case.\n"
            exit 1
        else
            cp -f $setting $log/job_script.sh
        fi
    fi

    # Assign links to the data folders
    if [ -d "$DPATH" ]; then ln -fs $DPATH $log; fi
    if [ -d "$DLPATH" ]; then ln -fs $DLPATH $log; fi

    # Indicate that the case is ready to be run
    printf 'Ready' >$log/output.log

    QUEUE="$QUEUE $example"
    [ -z "$CLUSTER" ] && printf '\t%-12s %-s\n' "Queued:" "$example"
done

# Done with the setup
# ============================================================================ #
# Move to the directory submit or run the code and return

# If we are just doing a dry-run, we exit here
if [ "$DRY" == true ]; then
    $MAIN_DIR/status.sh
    exit $?
fi

for example in $QUEUE; do

    # Move to the log folder and submit the job
    if [ $INTERRUPTED == 1 ]; then
        continue
    elif [ -n "$CLUSTER" ]; then
        Submit $example
    else
        Run $example
    fi
done

if [ -z "$CLUSTER" ]; then
    $MAIN_DIR/status.sh
    exit $?
fi

printf "\n"
# # EOF # #
