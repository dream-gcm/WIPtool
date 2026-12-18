#!/usr/bin/env bash
# Vertical interpolation of the T42 regridded ERA5 files (output of 2-process-NC2model.sh)
# from 17 pressure levels to the 15 sigma levels of the DREAM model, using the legacy
# Fortran program gridconvNCT42_vinterp.f (unchanged).
#
# Input : GaussT42.{u,v,air,ght,q}.nc   (classic NetCDF, dims time, level, lat, lon)
# Output: fort.13   Fortran unformatted big-endian file, one record per time step,
#                   read next by specanNCT42.f
#
# Usage : bash 3-vinterp-gridconv.sh   (from this folder, no arguments)
#
# Note: Provided additional notebook in python can help check the produced file (fort.13)

set -eo pipefail
set -u

#---------------------------------------------------------
# Load the DREAM model environment (same as in 2-process-NC2model.sh), so that all
# Fortran programs of the chain are compiled with the same settings. It defines:
#   FC       Fortran compiler (gfortran)
#   fflags   compiler flags used by all model programs (8-byte reals, big-endian binary files, ...)
#   ncflags  extra include/library flags for programs that read NetCDF (needed by gridconv)
source ./DREAM/dream_model/jobs/DREAMenv.sh
 

#---------------------------------------------------------
# Settings
src="gridconvNCT42_vinterp.f"   # Fortran source (not modified by this script)
exe="gridconv.x"
log="gridconv.log"

# gridconv reads its inputs from these fixed file names (units 22-26)
vars=(u v air ght q)
units=(22 23 24 25 26)

# Dimensions compiled into gridconv: 128 lon x 64 lat, 17 input levels, 15 sigma levels
nlon=128; nlat=64; nlev_in=17; nsig=15
# Bytes per fort.13 record: 2 markers + 2 ints (4 bytes) + 4 3-D fields and 1 2-D field (8 bytes)
recbytes=$(( 4*4 + 8*(4*nlon*nlat*nsig + nlon*nlat) ))

#---------------------------------------------------------
# Checks on the input files
for cmd in ncdump; do
    command -v "$cmd" >/dev/null 2>&1 || { echo "ERROR: Required command not found: $cmd" >&2; exit 1; }
done
[[ -s "$src" ]] || { echo "ERROR: Fortran source not found: $src" >&2; exit 1; }

ntime=""
for v in "${vars[@]}"; do
    f="GaussT42.${v}.nc"
    [[ -s "$f" ]] || { echo "ERROR: Input file missing or empty: $f (run 2-process-NC2model.sh first)" >&2; exit 1; }

    hdr=$(ncdump -h "$f")
    for d in time level lat lon; do
        grep -qE "^\s+${d} = " <<<"$hdr" || {
            echo "ERROR: $f has no dimension '$d' (expected time, level, lat, lon)." >&2
            echo "       Check the classic-NetCDF conversion + ncrename step in 2-process-NC2model.sh" >&2
            exit 1; }
    done
    grep -qE "^\s+level = ${nlev_in} ;" <<<"$hdr" || { echo "ERROR: $f must have ${nlev_in} levels" >&2; exit 1; }
    grep -qE "^\s+lat = ${nlat} ;"      <<<"$hdr" || { echo "ERROR: $f must have ${nlat} latitudes" >&2; exit 1; }
    grep -qE "^\s+lon = ${nlon} ;"      <<<"$hdr" || { echo "ERROR: $f must have ${nlon} longitudes" >&2; exit 1; }

    nt=$(sed -nE 's/^\s+time = (UNLIMITED ; \/\/ \(([0-9]+) currently\)|([0-9]+) ;).*/\2\3/p' <<<"$hdr")
    if [[ -z "$ntime" ]]; then
        ntime=$nt
    elif [[ "$nt" != "$ntime" ]]; then
        echo "ERROR: $f has $nt time steps, other files have $ntime" >&2; exit 1
    fi
done
echo "Inputs OK: ${#vars[@]} files, ${ntime} time steps, ${nlev_in} levels, ${nlat}x${nlon} grid."

#---------------------------------------------------------
# Link inputs to the fixed names read by gridconv
for i in "${!vars[@]}"; do
    ln -sf "GaussT42.${vars[$i]}.nc" "fort.${units[$i]}"
    echo "  fort.${units[$i]} -> GaussT42.${vars[$i]}.nc"
done

#---------------------------------------------------------
# Compile (-std=legacy only hides warnings about old-style DO loops)
echo "Compiling $src ..."
${FC} ${fflags} "$src" ${ncflags} -o "$exe"

#---------------------------------------------------------
# Run
rm -f fort.13
echo "Running $exe (log: $log) ..."
if ! ./"$exe" > "$log" 2>&1; then
    echo "ERROR: $exe failed, see $log" >&2; tail -20 "$log" >&2; exit 1
fi
if grep -q "STOP" "$log"; then
    echo "ERROR: gridconv stopped on an input check, see $log:" >&2; grep -B3 -A3 "STOP" "$log" >&2; exit 1
fi

#---------------------------------------------------------
# Check output size: one record per time step
expected=$(( ntime * recbytes ))
actual=$(stat -c %s fort.13 2>/dev/null || stat -f %z fort.13)
if [[ "$actual" -ne "$expected" ]]; then
    echo "ERROR: fort.13 is $actual bytes, expected $expected (${ntime} records x ${recbytes})" >&2; exit 1
fi

echo "---- Last record written ----"
tail -6 "$log"
echo
echo "Done: fort.13 = ${ntime} records on ${nsig} sigma levels (${actual} bytes)."
