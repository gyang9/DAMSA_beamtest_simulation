# DAMSA_beamtest_simulation

Geant4 simulation of the DAMSA beam test setup: the proton beam, the beryllium target, the sweeping magnet and the two scintillator detectors behind it.

The two detectors are the paddle detector made of plastic scintillator cubes and the liquid 3D detector. The liquid detector is the one whose data are handled in the `DAMSA_beamtest_unpack` and `DAMSA_beamtest_cosmics` repositories. In the code and in the output files the paddle detector is `P1` and the liquid detector is `LQ`.

The simulation follows the particles through the beamline and writes the energy deposits in the two detectors. With the optical physics on it also follows every scintillation photon through the fibers to the SiPMs. All output files are CSV files.

## The setup

```
 beam        target    magnet                 paddle detector            liquid detector
  p   --->    |Be|    [======]                      <>                         <>
 z = 0       0.81 m   0.91 to 1.31 m              3.35 m                     6.05 m
```

| element | position along the beam | description |
|---|---|---|
| beam | z = 0 | protons of 1 GeV along +z, uniform over a disc of 5 mm radius |
| target | center at 32 inch | beryllium, 10 x 10 cm, 1.5 inch thick |
| magnet | front face at 36 inch | iron tube, 40 cm long, 10 cm bore, 40 cm outer diameter |
| paddle detector | center at 132 inch | 8 x 8 x 8 plastic scintillator cubes |
| liquid detector | center at 238 inch | 8 x 8 x 8 cm of liquid scintillator |

Everything is in air. The world is 1 x 1 x 13 m.

The field of the magnet is along x and exists only inside the bore. It is 0.4 T at the center of the magnet and falls linearly to half of this at the two ends. A positive particle is bent towards +y. A 1 GeV proton is bent by about 21 mrad, which is 4.8 cm at the paddle detector and 10.5 cm at the liquid detector. The detectors cover y from -3.7 to 7.7 cm, so the proton beam still goes through the paddle detector, away from its center, and passes next to the liquid detector. In a `FAST_MODE` run of 50000 protons 86 % of them leave energy in the paddle detector and 4 % in the liquid detector. With the field off it is 87 % and 70 %.

Both detectors are shifted by 2 cm in +y and turned by 45 degrees around the x axis. A particle along the beam axis therefore enters through an edge of the cube and not through a face. The distance between the two detectors is 106 inch (2.69 m). It is the flight path for the time of flight.

## The detectors

### How the light is read out

Both detectors work in the same way.

1. A charged particle loses energy in the scintillator, and the scintillator emits blue light around 420 nm.
2. Wavelength shifting fibers cross the detector. The core of a fiber absorbs the blue light and emits green light around 476 nm in all directions. A part of the green light is caught inside the fiber by total reflection at the two claddings and travels along the fiber.
3. A SiPM at one end of the fiber detects the photons.

The inner volume of a detector is 8 x 8 x 8 cm, divided in cells of 1 cm. There are 8 x 8 fibers along each of the three axes, so three fibers cross every cell, one in each direction. A fiber collects the light of the 8 cells on its line. The 64 fibers of one direction give a 2D projection of the event, and two or three projections together give the position in 3D.

| fibers along | projection | view number in the output | read out in |
|---|---|---|---|
| x | YZ | 0 | paddle and liquid |
| y | XZ | 1 | liquid only |
| z | XY | 2 | paddle and liquid |

The fibers and the SiPMs are the same in both detectors.

| part | in the simulation |
|---|---|
| fiber core | Kuraray Y-11, 1.0 mm diameter, refractive index 1.59 |
| inner cladding | PMMA, 0.03 mm thick, index 1.49 |
| outer cladding | fluorinated polymer, 0.03 mm thick, index 1.42 |
| absorption of the core | strongest at 430 nm, where the absorption length is 1 mm |
| emission of the core | peak at 476 nm, exponential decay with 7.1 ns |
| attenuation in the fiber | 4 m |
| SiPM | Hamamatsu S13360-1325PE, efficiency up to 25 % at 450 nm |

The three fibers of a cell do not cross. Each one is 1.5 mm away from the center of the cell. A fiber goes through the detector, through both walls of the box and ends 1.5 mm outside each wall. The SiPM is at the positive end. The other end is open, there is no mirror.

### Paddle detector

The active part is made of 512 polystyrene scintillator cubes of 9.7 mm in a polycarbonate box with walls of 1/4 inch. Every cube has three holes of 1.3 mm diameter for the fibers. This is the design of the SuperFGD.

The six faces of a cube are covered with a white layer of TiO2. It keeps the light in the cube where it was produced, until it ends in one of the three fibers or is absorbed. A fiber with a signal therefore tells in which row of cubes the particle was.

In the simulation the layer is not a volume. It is an optical surface between a cube and the air around the cubes. A photon arriving there is reflected in a random direction (Lambert's law) with a probability of 0.90, and absorbed otherwise. Nothing goes through the layer. The walls of the fiber holes have no layer, there the light leaves the cube as at any surface between polystyrene and air and reaches the fiber. The only way from one cube to the next is along a fiber hole.

The reflectivity is set with `P1_REFLECTIVITY`. It decides how much light is seen:

| reflectivity | detected photons per 10000 scintillation photons, in each fiber | detected light in the two fibers of the cube |
|---|---|---|
| 0.90 | 7.2 | 99.5 % |
| 0.95 | 11.9 | 99.1 % |
| 0.98 | 19.0 | 98.5 % |

These numbers are for light produced in the cube number 4 of a row, with a statistical error of 1 to 2 %. The value of 0.90 is not a measurement of our cubes.

The light of a cube also depends on its distance to the SiPM, because the fiber absorbs a part of its own green light. In the simulation a cube gives about 5 % less light than the cube next to it on the side of the SiPM. This is an attenuation length of about 20 cm, and a factor of 0.7 between the first and the last cube of a row.

For 1 GeV protons going through the detector, 99.6 % of the detected light is in the fibers on the track, and a fiber sees 5.9 photoelectrons per MeV deposited in the detector. This is less than the 7.2 of the table because of the quenching of the scintillator, the energy lost in the fibers themselves, and the distance to the SiPM.

The fibers along y are inside the detector but have no SiPM. The paddle detector has two views and 128 channels.

### Liquid detector

The box is the same, made of acrylic, and is filled with liquid scintillator (LAB with PPO and bis-MSB). The 192 fibers go directly through the liquid. Nothing separates the cells, they are only defined by the positions of the fibers.

There is no reflector, and what keeps the light close to the track is the liquid itself. In the simulation its scattering length is 5 mm and its absorption length 1 m, so a photon changes direction every few mm and moves away slowly from the place where it was produced. The fibers that cross the cells of the track see the most light, but the fibers next to them see light too. For 1 GeV protons going through the liquid, a fiber on the track has about 19 photoelectrons, a fiber next to it 8 and a fiber two cells away 3. Only 44 % of the detected light is in the fibers on the track.

All three directions are read out, 192 channels.

### Scintillators in the simulation

| | plastic cubes | liquid |
|---|---|---|
| light yield | 10000 photons per MeV | 12000 photons per MeV |
| emission | peak at 420 nm | peaks at 420 and 400 nm |
| decay time | 2.4 ns | 5 ns |
| Birks constant | 0.126 mm/MeV | 0.12 mm/MeV |
| refractive index | 1.59 | 1.42 |
| absorption length | 2 m | 1 m |
| scattering length | none | 5 mm |
| density | 1.023 g/cm3 | 1.03 g/cm3 |

Cerenkov light is simulated too.

## Requirements

- Geant4 11. For the display it has to be built with OpenGL and Qt
- cmake 3.5 or newer and a C++17 compiler
- Python 3 with numpy, pandas and matplotlib, only for `scripts/make_figures.py`

Tested on Ubuntu 22.04 with Geant4 11.2.2 and gcc 11.

## Build

```
cd DAMSA_beamtest_simulation
mkdir build
cd build
cmake ..
make -j4
```

The program is `build/beamlineSim`. The macros are copied to `build/`.

## Run

From the `build` directory

```
./beamlineSim run_beam.mac
```

This sends 100 protons of 1 GeV on the target with the full optical simulation. It takes 5 to 10 minutes, since an event with light in a detector needs several seconds. For a quick test switch the optical physics off

```
FAST_MODE=1 ./beamlineSim run_beam.mac
```

which takes less than a second. The seeds are set in the macro, so the result is the same every time. With Geant4 11.2.2 the full simulation gives 88 events in `neutron_events.csv` and 18792 detected photons in `optical_hits.csv`, and the fast one 81 events. The two numbers of events are different because the optical photons use random numbers too.

Without argument the program opens the display with the geometry.

```
./beamlineSim
```

`check_overlaps.mac` tests the geometry for overlapping volumes.

### Options

The options are environment variables. They are read when the program starts.

| variable | effect |
|---|---|
| `FAST_MODE=1` | no optical physics. Everything that needs the photons is missing: `optical_hits.csv` is empty and `lqOptPE`, `p1OptPE` are 0 |
| `BEAM_FIELD_T` | field at the center of the magnet in tesla. The default is 0.4, and 0 switches the field off. The field at the ends is always half of it |
| `BEAM3_MODE=1` | no target and no magnet, as in the beam_3 runs |
| `TIMING_MODE=1` | writes `photon_chain.csv` in addition |
| `VALIDATION_MODE=1` | no beam. Particles start inside the liquid detector, see below |
| `LIBRARY_MODE` | `LQ` or `P1`, makes the photon library of that detector, see below |
| `LIBRARY_PHOTONS` | photons per point of the library, default 5000 |
| `LQ_TAU_FAST`, `LQ_TAU_SLOW`, `LQ_FRAC_FAST` | decay times of the liquid in ns and the fraction of the light in the fast one. The default is one decay time of 5 ns |
| `WLS_TAU` | decay time of the fiber in ns, default 7.1 |
| `P1_REFLECTIVITY` | reflectivity of the TiO2 layer of the cubes, default 0.90 |
| `JOB_ID` | added to the names of the output files |

The beam is changed in the macro with the `/gun` commands: `/gun/particle`, `/gun/energy`, `/gun/position` and `/gun/direction`. The particles start from a disc of 5 mm radius around the gun position, perpendicular to the direction. `shoot_liquid.mac` is an example. It shoots protons of 200 MeV directly into the liquid detector.

Use one `/run/beamOn` per job. If a macro has more, the files of the later runs get `_run1`, `_run2` and so on in their names.

### Many events

The program runs on one core. `scripts/run_parallel.sh` starts several jobs with different seeds. From the top directory

```
FAST_MODE=1 ./scripts/run_parallel.sh 12 100000 runs/fast
python3 scripts/make_figures.py runs/fast -o figures
```

This takes a minute and a half on 12 cores and gives about 3700 events with both detectors selected. Job number i writes `neutron_events_i.csv` and the other files with the same number, and `make_figures.py` reads all of them. It uses the events with both detectors selected by the simple reconstruction, which is also filled without the optical physics.

## Output files

Lengths are in mm, times in ns and energies in MeV. Times are counted from the start of the event, when the proton leaves z = 0.

### neutron_events.csv

One line per event with an energy deposit in at least one of the two detectors.

| column | content |
|---|---|
| `eventID` | event number |
| `nNeutrons`, `nGammas`, `nOther` | number of neutrons, gammas and charged particles that enter the liquid detector from outside. A particle is counted once |
| `lqEdep` | energy deposited in the liquid detector |
| `lqPE` | photoelectrons of the liquid detector from the simple reconstruction, sum of the three views |
| `lqYZ`, `lqXZ`, `lqXY` | channels over threshold in the three views |
| `lqVox` | number of voxels |
| `lqSel` | 1 if the liquid detector is selected |
| `lqTime` | mean time of the channels over threshold, -1 if there is none |
| `p1PE`, `p1YZ`, `p1XY`, `p1Vox`, `p1Sel`, `p1Time` | the same for the paddle detector, with its two views |
| `dt` | `lqTime - p1Time`, -1 if one of them is missing |
| `KE_MeV` | kinetic energy from `dt`, -1 if it cannot be computed |
| `theta_pca`, `theta_reg`, `theta_cen` | track angle in the liquid from three fits, in degrees, -1 without fit |
| `bothSel` | 1 if both detectors are selected |
| `lq_nContrib` | number of particles that entered the liquid and left energy there |
| `lq_singlePDG` | PDG code of that particle if there is exactly one, otherwise 0 |
| `lq_nProtonAnc`, `lq_nOtherAnc` | how many of them are protons, and how many are something else |
| `lqOptPE`, `p1OptPE` | photons detected by the SiPMs in the optical simulation |

With `FAST_MODE=1` the last two columns are 0.

### step_deposits.csv

One line per step with an energy deposit inside one of the detectors.

| column | content |
|---|---|
| `eventID` | event number |
| `det` | `LQ` or `P1` |
| `edep`, `niel` | deposited energy and its non ionizing part |
| `x`, `y`, `z` | start of the step in the frame of the detector |
| `time` | time of the step |
| `step_mm` | length of the step |
| `ancestorID`, `ancestorPDG` | track number and PDG code of the particle that brought the energy into the liquid. -1 and 0 for the paddle detector |

The frame of a detector has its origin at the center of the detector and its axes along the fibers. The x axis is the x axis of the world. For a detector centered at z0 a point (x, y, z) of this frame is at

```
world x = x
world y = (y + z) / sqrt(2) + 20 mm
world z = (z - y) / sqrt(2) + z0
```

The cell number along an axis is 0 for -40 to -30 mm and 7 for 30 to 40 mm.

### optical_hits.csv

One line per photon detected by a SiPM.

| column | content |
|---|---|
| `eventID` | event number |
| `det` | `LQ` or `P1` |
| `view` | 0, 1, 2 for a fiber along x, y, z |
| `a`, `b` | cell numbers of the fiber. View 0: y and z. View 1: x and z. View 2: x and y |
| `time_ns` | time when the photon arrives at the SiPM |

The number of lines of a channel is its number of photoelectrons. The efficiency of the SiPM is already applied.

### photon_chain.csv

Written with `TIMING_MODE=1`. One line per detected photon, with the same first columns as `optical_hits.csv` and the times along its way.

| column | content |
|---|---|
| `tdet_ns` | arrival at the SiPM |
| `type` | `S` scintillation, `C` Cerenkov, `?` unknown |
| `dep_ns` | time of the energy deposit that made the photon |
| `emit_ns` | emission of the photon by the scintillator |
| `wlsAbs_ns` | first absorption in a fiber |
| `wlsEmit_ns` | last emission by a fiber |
| `path_mm` | straight distance from the emission to the first absorption |
| `n_wls` | how many times the photon was absorbed and emitted again by a fiber |

A value of -1 means that this step did not happen, for example for a photon that reached the SiPM without being absorbed in a fiber.

## The simple reconstruction

`neutron_events.csv` has a reconstruction that does not use the detected photons. It is made directly from the energy deposits in `EventAction.cc`, so it is the same with and without `FAST_MODE`.

- Every deposit gives light to the fibers of its cell, 15 photoelectrons per MeV and fiber in the liquid and 6 in the paddle detector. These are the numbers of the optical simulation for 1 GeV protons going through the detectors, 14.4 +- 0.2 and 5.9 +- 0.1.
- A channel is over threshold with at least 5 photoelectrons.
- A view is used if more than 3 of its channels are over threshold. The paddle detector has no XZ view.
- A voxel is a cell with a channel over threshold in all the views that are used.
- A detector is selected with at least 2 views and 3 voxels.
- The time of a channel is the energy weighted mean time of its deposits. `lqTime` and `p1Time` are the mean over the channels over threshold.
- `KE_MeV` is the kinetic energy of a proton that needs the time `dt` for the 106 inch between the two detectors.
- The track angle is the angle to the z axis of the liquid detector frame. A particle along the beam axis has 45 degrees. The three fits are a principal component analysis of the deposits, a straight line fit of x and y against z, and the line between the centers of the two halves of the event.

The light is not spread to the fibers of the neighbour cells and has no fluctuations. For this use `optical_hits.csv`.

## Photon library

The optical simulation is slow. The photon library gives the response of a detector to light from a given point, so that the light of an energy deposit can be computed later without following the photons. The code that applies the library is not in this repository.

```
LIBRARY_MODE=LQ ./beamlineSim library_lq.mac
LIBRARY_MODE=P1 ./beamlineSim library_p1.mac
```

Every event is one optical photon starting in a random direction from a point of a grid. Its energy is taken from the emission spectrum of the scintillator in the same way as Geant4 does it for the scintillation light, so the photons of the library have the same energies as the scintillation photons of the full simulation. The detected photons go to `photon_library_LQ.csv` or `photon_library_P1.csv`, in the format of `optical_hits.csv`. The grid is written to `library_grid_LQ.txt` or `library_grid_P1.txt`.

| detector | points per axis | range | step | center of the grid |
|---|---|---|---|---|
| liquid | 21 | -40 to 40 mm | 4 mm | center of the detector |
| paddle | 5 | -4 to 4 mm | 2 mm | center of the cube with cell number 4 in x, y and z |

The events go through the grid in order. With n points per axis and N photons per point

```
point = eventID / N        (integer division)
ix = point % n
iy = (point / n) % n
iz = point / (n * n)
```

and the number of events to run is n^3 times N. The macros have the numbers for N = 5000.

In the liquid the photons start exactly at the grid point, and the coordinates are those of the detector frame.

In the paddle detector the cubes are separated from each other, so one cube is enough. The coordinates of the grid are the position inside the cube, counted from the cube center. The fibers of this cube are the channels a = 4, b = 4 of view 0 and of view 2. For a deposit in another cube the channel numbers have to be shifted by the cell numbers of that cube minus 4. A photon does not start exactly at the grid point but at a random place of the scintillator within 1 mm of it in x, y and z. A grid point stands for the scintillator around it, and some of the points are inside a fiber hole, where no light is produced.

The library of one cube does not know how far a cube is from the SiPM. The 5 % per cube from the paddle detector section have to be applied when the library is used: the light of a cube with the cell number i along the fiber is that of the library times exp((i - 4) / 20), with the SiPM on the side of the high numbers.

The library was compared with the full simulation for the 1 GeV protons going through the detector. The number of detected photons of the full simulation divided by the prediction of the library is 0.99 +- 0.01 for the light produced in cubes with the number 4. For all cubes together it is 0.96 without the factor and 1.015 +- 0.009 with it.

Libraries made with an earlier version of this code cannot be used any more. The photon energies were drawn in a different way, and for the paddle detector the grid was around the center of the detector, which is a corner between eight cubes, and the cube surface was different.

## Particles inside the liquid

With `VALIDATION_MODE=1` there is no beam. Every event is one particle that starts at a random point inside the liquid, at least 5 mm from the walls, in a random direction. It is a proton (50 %), a pi+ (20 %), a mu- (15 %) or an electron (15 %) with a kinetic energy between 50 and 800 MeV, flat in the logarithm of the energy. These events are meant for the comparison of the photon library with the full optical simulation.

## Things to know

- The TiO2 of the cubes is only an optical surface, see the paddle detector above. It has no thickness and no material. Between two cubes there is 0.3 mm of air.
- Particles in the air behind z = 1.4 m are dropped when they are more than 30 cm away from the beam axis or go backwards, with a direction cosine along z below -0.1. This saves time. Inside the two detectors every particle is followed.
- Optical photons are dropped when they enter the wall of a box, the air around a detector or any other volume outside the detectors. Light inside a fiber is followed through the wall up to the SiPM.
- The light yield of the paddle detector depends on the reflectivity of the cubes. The constant of 6 photoelectrons per MeV in the simple reconstruction belongs to the default reflectivity. If `P1_REFLECTIVITY` is changed, the constant in `EventAction.hh` has to be changed too.
- The SiPM has no dark noise, no crosstalk and no afterpulses, and there is no simulation of the electronics. Every photon that arrives at the SiPM is counted with the detection efficiency.
- In the display macro x is the up direction. The `DAMSA_beamtest_unpack` and `DAMSA_beamtest_cosmics` repositories call the vertical axis y.

## Files

```
src/Geometry.hh                 dimensions and positions
src/DetectorConstruction.cc     materials and volumes
src/BeamlineField.cc            field of the magnet
src/PhysicsList.cc              QGSP_BERT, standard EM and optical physics
src/PrimaryGeneratorAction.cc   beam, library photons, particles in the liquid
src/SteppingAction.cc           energy deposits and photons at the SiPMs
src/EventAction.cc              simple reconstruction and event output
src/RunAction.cc                output files
src/Config.hh                   reading of the environment variables
src/ScintSpectra.hh             emission spectra of the scintillators
macros/                         run_beam, shoot_liquid, vis, check_overlaps, library_lq, library_p1
scripts/run_parallel.sh         several jobs with different seeds
scripts/make_figures.py         plots from the neutron_events files
```
