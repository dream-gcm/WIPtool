#!/usr/bin/env bash
echo "Unscaled geopotential:"
cdo -s output -fldmean -seltimestep,1 -sellevidx,1 \
  /tmp/ght_unscaled.nc

echo "Converted geopotential height:"
cdo -s output -fldmean -seltimestep,1 -sellevidx,1 \
  GaussT42.ght.nc
