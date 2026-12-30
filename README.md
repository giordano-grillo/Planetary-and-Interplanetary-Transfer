# Interplanetary and Planetary Mission Analysis
 
This repository contains the final project of the **Orbital Mechanics** course at Politecnico di Milano (Prof. Camilla Colombo, A.Y. 2021-22). It has two parts:
- **Interplanetary mission:** the preliminary design of a mission from Mercury to Neptune with a gravity assist at Earth.
- **Planetary mission:** the analysis of an Earth-observation orbit under J2 and atmospheric drag, compared with real tracking data.
 
## Part 1: Interplanetary explorer (Mercury, Earth flyby, Neptune)
 
The spacecraft leaves Mercury, performs a powered gravity assist at Earth and arrives at Neptune. Departure is possible from 1 February 2029, and arrival must happen before 1 February 2069. Mission cost is measured by the total Delta-V.
 
**Approach**
 
1. **Patched conics.** Two Lambert arcs connect the ephemeris positions of the three planets. The departure and arrival Delta-V are computed against the planets' heliocentric velocities; escape from Mercury and capture at Neptune are not modelled.
2. **Time windows.** The synodic periods of the three planets show that their relative geometry repeats about every six years. This sets the span of the departure window.
3. **Grid search.** Each pass covers departure date, first time of flight and arrival date, with 100 × 1,000 × 100 = 10 million candidate missions. A refined grid around the best point follows, and `fminunc` performs the final local optimisation.
4. **Powered flyby.** The pericentre radius that matches the turn angle between the incoming and outgoing hyperbolic excess velocities is found with `fzero`. Solutions below 400 km altitude are rejected. A monotonicity check on the turn-angle equation discards infeasible cases before `fzero` is called, which keeps the 10-million-point search affordable.
 
**Results**
 
| Quantity | Value |
|---|---|
| Departure from Mercury | 3 August 2030 |
| Earth flyby | 15 September 2030, at 407 km pericentre altitude (0.76 days inside the sphere of influence) |
| Arrival at Neptune | 1 July 2065, after 34.9 years |
| Departure Delta-V | 21.30 km/s |
| Flyby Delta-V | Negligible: Earth's gravity alone provides a 3.91 km/s velocity change |
| Arrival Delta-V | 4.52 km/s |
| **Total Delta-V** | **25.83 km/s** |
 
A total of 25.8 km/s is beyond current propulsion technology, so the optimum of this mission architecture is not feasible. A realistic design would need several gravity assists, for example at Jupiter.
 
| Departure Delta-V, Mercury to Earth | Earth flyby |
|---|---|
| ![Departure Delta-V contour](results/porkchop_departure_mercury_earth.png) | ![Earth flyby](results/earth_flyby.png) |
 
| Mercury to Earth arc | Earth to Neptune arc |
|---|---|
| ![Mercury to Earth transfer](results/transfer_mercury_earth.png) | ![Earth to Neptune transfer](results/transfer_earth_neptune.png) |
 
## Part 2: Planetary explorer (Earth-observation orbit)
 
| a | e | i | Ω | ω | f₀ |
|---|---|---|---|---|---|
| 17,766 km | 0.6236 | 19.58° | 180° | 50° | 0° |
 
The assigned orbit is highly eccentric, with its perigee 316 km above the surface, so atmospheric drag cannot be neglected.
 
**Approach**
 
1. **Ground tracks.** Computed over one orbit, one day and ten days, with and without perturbations.
2. **Repeating ground track.** Eleven revolutions every three days require a semi-major axis of 17,733 km.
3. **Propagation.** The orbit is propagated for ten years under J2 and drag in two ways: in Cartesian coordinates, and with Gauss's planetary equations in the radial–transverse–normal frame. A moving average over three orbits extracts the secular trends.
4. **Comparison with real data.** The propagation is compared with the TLE history of NORAD 39371, the upper stage of the PSLV launcher that carried India's Mars Orbiter Mission, which flies a similar orbit.
 
| Assigned orbit | Repeating ground track with perturbations, 10 days |
|---|---|
| ![Orbit representation](results/orbit_representation.png) | ![Repeating ground track with perturbations](results/repeating_ground_track_perturbed.png) |
 
![Semi-major axis over ten years: Cartesian and Gauss propagation](results/propagation_semi_major_axis.png)
 
| Orbit evolution over ten years | Semi-major axis against real data |
|---|---|
| ![Orbit evolution over ten years](results/orbit_evolution_10_years.png) | ![Semi-major axis against real data](results/real_data_semi_major_axis.png) |
 
**Known issues in the planetary mission**
 
- **Drag is about 1,000 times too small.** The drag acceleration multiplies a velocity in km/s by an area-to-mass ratio in m²/kg and uses the result as km/s². As a result, the propagated semi-major axis stays almost flat over ten years. The real object, by contrast, lost about 500 km of semi-major axis between 2013 and 2021.
- **The atmosphere model is too dense at orbital altitude.** It extends a troposphere and stratosphere model to orbital altitudes. With consistent units, it overestimates the decay at about 430 km in the first year. A corrected model therefore needs both consistent units and an exponential high-altitude density model.
- **The comparison is made point by point.** Propagated and real histories are compared sample by sample, not at matching epochs, and the TLEs are irregularly spaced over about eight years.
 
## Repository structure
 
```
orbital-mechanics-mission-analysis/
├── interplanetary_mission/
│   ├── grid_search_transfer.m       grid search and local optimisation of the transfer
│   ├── plot_transfer_and_flyby.m    Lambert arcs, flyby hyperbola and velocity triangles
│   ├── porkchop_*.m                 Delta-V contour plots of single legs
│   ├── synodic_periods.m            repetition of the planetary geometry
│   └── functions/
├── planetary_mission/
│   ├── planetary_mission.m          ground tracks, propagation, comparison with real data
│   ├── functions/
│   └── data/                        place the TLE history here (see data/README.md)
├── course_toolbox/                  place the course functions here (see README)
└── results/                         figures from the project report
```
 
## How to run
 
The code needs MATLAB R2019b or later.
 
1. Copy the course functions into `course_toolbox/` (`astroConstants`, `uplanet`, `lambertMR`, `date2mjd2000`, `mjd20002date`; see `course_toolbox/README.md`).
2. **Interplanetary mission:**
   - `grid_search_transfer.m` needs the Optimization Toolbox. Its two grid passes evaluate 10 million missions each, which can take hours.
   - `plot_transfer_and_flyby.m` uses the final dates directly and runs in seconds.
3. **Planetary mission:** run `planetary_mission.m`, which needs the Mapping Toolbox (`wrapTo2Pi`, `wrapTo360`). The final section needs the TLE file described in `planetary_mission/data/README.md`.
 
## Notes on this version
 
The code was reorganised from the submitted folders, and the scripts were renamed. Two errors were corrected after submission:
- The `fminunc` starting point now uses the refined grid. Previously it indexed the coarse grid with the refined-grid indices.
- `readTLE.m` now solves Kepler's equation with the eccentricity instead of the inclination.
 
The drag issue described above is documented but not changed, because correcting it alters the planetary-mission results. The figures come from the submitted report.
 
## Credits
 
- `earth_example.m`: textured 3D Earth example by Ryan Gray (MATLAB File Exchange). The Earth texture is NASA imagery.
- Course functions: Orbital Mechanics course, Politecnico di Milano.
- Orbital data: Space-Track.org.
