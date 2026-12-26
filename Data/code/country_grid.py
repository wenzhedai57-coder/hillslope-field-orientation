# Countries of Natural Earth on a grid of 0.02 degrees, with the list that gives the number of each country
import sys; sys.path.insert(0, '.'); import numpy as np, geopandas as gpd; from pathlib import Path; from rasterio.features import rasterize; from rasterio.transform import from_origin
CACHE = Path('.'); z = gpd.read_file(f'zip://{CACHE}/ne/ne_10m_admin_0_countries.zip').sort_values('ADM0_A3').reset_index(drop=True)
z[['ADM0_A3', 'NAME_LONG', 'CONTINENT', 'REGION_UN', 'SUBREGION', 'INCOME_GRP']].to_csv(CACHE / 'ne/country_index.csv', index=False)
np.save(CACHE / 'ne/country_002.npy', rasterize(((g, i + 1) for i, g in enumerate(z.geometry)), out_shape=(9000, 18000), transform=from_origin(-180, 90, .02, .02), fill=0, dtype='uint16', all_touched=True))
