# Raw data

The files as the project got them, and one file of corrections. `Rscript scripts/prepare_data.R` makes the
tables of `data/processed/` from them.

## Files

| File | What it is | Origin |
|---|---|---|
| `communities.data` | 1,994 US communities, one row each: 128 attributes, `?` for a missing value | UCI Machine Learning Repository, "Communities and Crime" (Michael Redmond, 2009) |
| `communities.names` | Description of the data set and the names of the 128 attributes | the same |
| `cal_cities_lat_long.csv` | Name, latitude and longitude of 459 places in California | unknown: the original project does not say |
| `communitycodes.txt` | County codes and names of the 278 Californian communities. The original project joined on it; the package does not read it | unknown |
| `coordinate_corrections.csv` | Positions that replace or complete those of `cal_cities_lat_long.csv`, each with reason and source | written for this package |

The data set combines the US Census of 1990, the police survey LEMAS of 1990 and the FBI crime reports of 1995.

## Known flaws

- **Normalised values.** Every numeric attribute, the crime rate too, is scaled to 0..1 in steps of 0.01. The
  rate is not a number of crimes per person, and the original scale cannot be recovered from these files.
- **Cut-off rates.** `communities.names` says that all values more than 3 standard deviations above the mean
  were set to 1. So the 44 rates of 1 are cut-off values, not equal rates. 10 rates are 0.
- **Communities left out.** The same file says that states counted rape differently, and that communities with a
  missing value for rape are not in the data, many of them from the Midwest.
- **Six wrong positions** in `cal_cities_lat_long.csv`, 58 to 536 km from the place: Los Altos, Cypress,
  Seaside, Corcoran, Thousand Oaks and Moorpark. The corrections are the internal points of the US Census
  Gazetteer 2020 (`2020_gaz_place_06.txt`).
- **Six missing positions**: Danville, Paradise, Los Gatos, Hillsborough, Apple Valley and Benicia have none in
  that file. The corrections are those that the original project looked up.

The models of the report used the positions of `cal_cities_lat_long.csv` with only the six missing ones added.
The California table keeps them, scaled as in the report, next to the corrected ones.
