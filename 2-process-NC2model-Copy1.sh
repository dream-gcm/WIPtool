#!/bin/csh

#!/bin/csh
# test_convert.csh — full single-variable conversion test (ERA5 -> model-ready grid)
# Steps: regrid + invertlev + rename var -> rename dims -> (optional) fix metadata

#---------------------------------------------------------
# per-variable settings (these become loop variables later)
set infile     = "ERA5_temperature_2024_01.nc"
set naminvar   = "t"          # source variable name in ERA5 file
set nameoutvar = "air"        # target variable name expected by gridconvNCT42.f
set outfile    = "GaussT42.air.test.nc"

set tempfile   = "GaussT42.${nameoutvar}.temp1.nc"

#---------------------------------------------------------
# quick look at input file structure
cdo sinfon $infile

#---------------------------------------------------------
# 1. regrid to T42 gaussian, reverse level order (top-to-surface), rename variable
cdo -s invertlev -remapbil,t42grid -chname,$naminvar,$nameoutvar $infile $outfile
ncdump -v pressure_level $outfile | tail -5

# 2. (cosmetic, optional) fix stale metadata now that levels are actually increasing
#ncatted -O -h -a stored_direction,level,o,c,"increasing" $outfile

#---------------------------------------------------------
# sanity checks on the output
echo "---- output file info ----"
cdo sinfon $outfile

echo "---- checking level order (should now be top to surface, i.e. increasing) ----"
cdo showlevel $outfile

echo "---- checking grid dims (should be 128x64 for T42) ----"
cdo griddes $outfile | grep -E "xsize|ysize"

echo "---- checking dimension/variable names ----"
ncdump -h $outfile | sed -n '/^dimensions:/,/^variables:/p'
