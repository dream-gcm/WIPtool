#!/usr/bin/env python3

import cdsapi

c = cdsapi.Client()

yearrange = range(2024, 2025)  # adjust as needed
variables = [
    'specific_humidity',
    'u_component_of_wind',
    'v_component_of_wind',
    'temperature',
    'geopotential'
]

for year in yearrange:
    for var in variables:
        for month in range(1, 2):
            c.retrieve(
                'reanalysis-era5-pressure-levels',
                {
                    'product_type': 'reanalysis',
                    'format': 'netcdf',
                    'variable': var,
                    'pressure_level': [
                        '1000', '925', '850', '700', '600', '500', '400', '300',
                        '250', '200', '150', '100', '70', '50', '30', '20', '10',
                    ],
                    'year': str(year),
                    'month': f'{month:02d}',
                    'day': [f'{d:02d}' for d in range(1, 32)],
                    'time': ['00:00', '06:00', '12:00', '18:00'],
                    # Optional: spatial subset
                    # 'area': [north, west, south, east],
                    # Optional: try grid (may not work for pressure levels)
                    'grid': [2.5, 2.5],
                },
                f'ERA5_{var}_{year}_{month:02d}.nc'
            )

