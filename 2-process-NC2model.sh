#!/usr/bin/env bash
# convert ERA5 files u,v,T,humidity and GHT into model Gaussian grid T42 and geopotential height
# then interpolate on the verical using gridconv.f (needs the model libraries and netcdf)

# this will exit the script from any error
set -eo pipefail

# Load the DREAM model environment (same as in 2-process-NC2model.sh), so that all
# Fortran programs of the chain are compiled with the same settings. It defines:
#   FC       Fortran compiler (gfortran)
#   fflags   compiler flags used by all model programs (8-byte reals, big-endian binary files, ...)
#   ncflags  extra include/library flags for programs that read NetCDF (needed by gridconv)
source ./DREAM/dream_model/jobs/DREAMenv.sh

set -u

#---------------------------------------------------------
# Settings
ga=9.81                      # Gravity used by the model (m s-2)
convert2ght=true             # Convert geopotential to height?

#---------------------------------------------------------
# Input files and variable names
files=(
    "ERA5_specific_humidity_2024_01.nc"
    "ERA5_u_component_of_wind_2024_01.nc"
    "ERA5_v_component_of_wind_2024_01.nc"
    "ERA5_temperature_2024_01.nc"
    "ERA5_geopotential_2024_01.nc"
)

invars=(q u v t z)
outvars=(q u v air ght)

#---------------------------------------------------------
# Compile and test Fortran/NetCDF libs
if ! ${FC} ${fflags} \
    "${KD}/dream_model/source/testfortrannetcdf.f" \
    ${ncflags} -o test_program; then
    echo "ERROR: Compilation failed. Check the Fortran and NetCDF settings." >&2
    exit 1
fi

echo "Compilation successful."

echo "Running NetCDF test program..."
if ! ./test_program; then
    echo "ERROR: NetCDF test program failed." >&2
    exit 1
fi

echo "NetCDF test program completed successfully."



#---------------------------------------------------------
# Check required commands
for cmd in cdo ncdump ncatted ncrename nccopy; do
    if ! command -v "$cmd" >/dev/null 2>&1; then
        echo "ERROR: Required command not found: $cmd" >&2
        exit 1
    fi
done

# Check input files
for infile in "${files[@]}"; do
    if [[ ! -s "$infile" ]]; then
        echo "ERROR: Input file missing or empty: $infile" >&2
        exit 1
    fi
done

#---------------------------------------------------------
# Process each variable
for i in "${!files[@]}"; do

    infile="${files[$i]}"
    naminvar="${invars[$i]}"
    nameoutvar="${outvars[$i]}"

    # If retaining geopotential, name it z rather than ght.
    if [[ "$naminvar" == "z" && "$convert2ght" != true ]]; then
        nameoutvar="z"
    fi

    outfile="GaussT42.${nameoutvar}.nc"

    echo
    echo "=================================================="
    echo "Input:    $infile"
    echo "Variable: $naminvar -> $nameoutvar"
    echo "Output:   $outfile"
    echo "=================================================="

    # Inspect input
    cdo sinfon "$infile"

    #-----------------------------------------------------
    # Geopotential -> geopotential height
    if [[ "$naminvar" == "z" && "$convert2ght" == true ]]; then

        renamedfile="GaussT42.${nameoutvar}.renamed.nc"
        remappedfile="GaussT42.${nameoutvar}.remapped.nc"
        rawfile="GaussT42.${nameoutvar}.raw.nc"
        scaledfile="GaussT42.${nameoutvar}.scaled.nc"

        # Remove stale intermediates from an earlier run
        rm -f "$renamedfile" "$remappedfile" \
              "$rawfile" "$scaledfile"

        # Step 1: Rename z -> ght
        cdo -O -s -chname,"$naminvar","$nameoutvar" \
            "$infile" "$renamedfile"

        # Step 2: Remap to T42
        cdo -O -s -remapbil,t42grid \
            "$renamedfile" "$remappedfile"

        # Step 3: Reverse vertical levels
        cdo -O -s -invertlev \
            "$remappedfile" "$rawfile"

        # Check intermediate output
        if [[ ! -s "$rawfile" ]]; then
            echo "ERROR: Missing intermediate file: $rawfile" >&2
            exit 1
        fi

        # Step 4: Convert geopotential (m2 s-2) to height (m)
        cdo -O -s -divc,"$ga" "$rawfile" "$scaledfile"

        if [[ ! -s "$scaledfile" ]]; then
            echo "ERROR: Scaling failed: $scaledfile" >&2
            exit 1
        fi

        # Step 5: Update metadata in the scaled file
        ncatted -O -h \
            -a long_name,"$nameoutvar",o,c,"geopotential height" \
            -a standard_name,"$nameoutvar",o,c,"geopotential_height" \
            -a units,"$nameoutvar",o,c,"m" \
            "$scaledfile"

        # Move the validated intermediate to its final name
        mv -f "$scaledfile" "$outfile"

        if [[ ! -s "$outfile" ]]; then
            echo "ERROR: Final output missing: $outfile" >&2
            exit 1
        fi

        # Remove intermediates only after success
        rm -f "$renamedfile" "$remappedfile" "$rawfile"

        echo "Geopotential-height conversion completed: $outfile"

    else

        # Standard processing for q, u, v, t,
        # or unconverted geopotential z.
        tmpfile="GaussT42.${nameoutvar}.tmp.nc"
        rm -f "$tmpfile"

        cdo -O -s invertlev \
            -remapbil,t42grid \
            -chname,"$naminvar","$nameoutvar" \
            "$infile" "$tmpfile"

        if [[ ! -s "$tmpfile" ]]; then
            echo "ERROR: Output was not created: $tmpfile" >&2
            exit 1
        fi

        mv -f "$tmpfile" "$outfile"

    fi

    # gridconvNCT42_vinterp.f expects dims/vars named time and level.
    # Convert to classic NetCDF first: renaming in NetCDF-4 corrupts coordinate values.
    nccopy -k classic "$outfile" "${outfile%.nc}.classic.nc"
    mv -f "${outfile%.nc}.classic.nc" "$outfile"
    ncrename -O -d .valid_time,time -v .valid_time,time \
                -d .pressure_level,level -v .pressure_level,level "$outfile"

    #-----------------------------------------------------
    # Output checks

    #-----------------------------------------------------
    # Output checks
    echo "---- Output file info ----"
    cdo sinfon "$outfile"

    echo "---- Vertical levels ----"
    cdo showlevel "$outfile"

    echo "---- Grid dimensions ----"
    cdo griddes "$outfile" | grep -E "xsize|ysize"

    echo "---- Dimensions and variables ----"
    ncdump -h "$outfile" |
        sed -n '/^dimensions:/,/^variables:/p'

    echo "Completed: $outfile"

done

echo
echo "All five ERA5 variables processed successfully."
