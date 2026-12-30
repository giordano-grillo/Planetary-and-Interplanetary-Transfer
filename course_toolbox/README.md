# Course toolbox

Both missions call a few functions distributed to students of the Orbital Mechanics course at Politecnico di Milano. They are not redistributed here. To run the scripts, copy these files into this folder:

| Function | Purpose |
|---|---|
| `astroConstants.m` | Astronomical and planetary constants |
| `uplanet.m` | Analytical ephemerides of the planets (Keplerian elements) |
| `lambertMR.m` | Lambert problem solver |
| `date2mjd2000.m` | Calendar date to modified Julian day 2000 |
| `mjd20002date.m` | Modified Julian day 2000 to calendar date |

The planetary mission needs only `astroConstants.m`. Every script adds this folder to the MATLAB path.
