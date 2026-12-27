# calodisplay: an event display for the ALLEGRO detector

- [Description](#description)
- [Screenshots](#screenshots)
- [Installation](#installation)
- [Usage](#usage)
  - [Running in a VNC session (hardware OpenGL with VirtualGL)](#running-in-a-vnc-session-hardware-opengl-with-virtualgl)
  - [Navigation](#navigation)
  - [Configuration](#configuration)
  - [Input event files](#input-event-files)
  - [Detector geometry](#detector-geometry)
- [Code structure](#code-structure)
- [Troubleshooting](#troubleshooting)
- [Author](#author)
- [Acknowledgements](#acknowledgements)

## Description
Calodisplay is a simple ALLEGRO event display, with an emphasis on the calorimeter system. The development of this tool started in early 2023 as a way of helping debugging the ECAL digitisation with the new segmentation classes under development.
I became aware only later of existing event display tools. It is likely that those tools (e.g. DDEve) can - after proper customisation for the non projective ECAL cell geometry for instance - provide similar functionality as well as many more features with a more robust code.

It works with ALLEGRO models o1_v03, o1_v04 and o2_v01 as of December 2026.

## Screenshots

<table>
  <tr>
    <td width="50%" align="center" valign="top">
      <img src="doc/detector_3d.png" alt="ALLEGRO detector, 3D view" width="100%"><br>
      <em>The ALLEGRO o1_v03 detector (3D view)</em>
    </td>
    <td width="50%" align="center" valign="top">
      <img src="doc/electron_endcap_ev2_rhoz.png" alt="Electron in the endcap, rho-z view" width="100%"><br>
      <em>An electron in the endcap (rho-z view) - track and SW ECAL cluster</em>
    </td>
  </tr>
  <tr>
    <td width="50%" align="center" valign="top">
      <img src="doc/photon_barrel_ev0_rhophi.png" alt="Photon in the barrel, rho-phi view" width="100%"><br>
      <em>A photon in the barrel (rho-phi view) - SW ECAL cluster</em>
    </td>
    <td width="50%" align="center" valign="top">
      <img src="doc/piminus_endcap_ev2_rhoz.png" alt="Charged pion in the endcap, rho-z view" width="100%"><br>
      <em>A negative pion in the endcap (rho-z view) - track and topological ECAL+HCAL cluster</em>
    </td>
  </tr>
  <tr>
    <td width="50%" align="center" valign="top">
      <img src="doc/kaon0L_barrel_ev4_rhophi.png" alt="Neutral kaon in the barrel, rho-phi view" width="100%"><br>
      <em>A K0L in the barrel (rho-phi view) - topological ECAL+HCAL cluster</em>
    </td>
    <td width="50%" align="center" valign="top">
      <img src="doc/muminus_barrel_ev2_rhophi.png" alt="Muon in the barrel, rho-phi view" width="100%"><br>
      <em>A negative muon in the barrel (rho-phi view) - track, SW ECAL+HCAL and MUON clusters</em>
    </td>
  </tr>
</table>

## Installation
Make a local clone of the repository:
```
git clone git@github.com:giovannimarchiori/calodisplay.git
cd calodisplay
```

Setup ROOT and the environment with:
```
source setup.sh
```
(if ROOT is already set up, i.e. `ROOTSYS` is set, it is used as is; otherwise, on lxplus and fcc-ironic ROOT is set up from the nightly key4hep stack).
`setup.sh` also checks whether calodisplay is compiled, up to date with the sources, and built with a ROOT version compatible with the one set up and with the same compiler (e.g. not the system GCC for a build made with the one of key4hep, which an incremental build would mix, and the library could then fail to link), and tells you whether to run `make -j8` or `make clean` followed by `make -j8`.

Compile:
```
make -j8
```

Download the detector models (GDML files, compressed, decompressed by the script) and the example event files:
```
source getdata.sh
```
For each detector model (ALLEGRO o1_v03, o1_v04 and o2_v01) there are two example event files: 10 electrons of 10 GeV at theta = 90 degrees (`allegro_<model>_evts_10_pdg_11_..._digi_reco.root`) and 10 muons of 20 GeV with theta between 40 and 140 degrees (`allegro_<model>_evts_10_pdg_13_..._digi_reco.root`).


## Usage
Setup ROOT and the environment with:
```
source setup.sh
```

Execute with e.g.
```
calodisplay -g data/ALLEGRO_o1_v03.gdml -e data/allegro_o1_v03_evts_10_pdg_11_MomentumMinMax_10.0_10.0_GeV_ThetaMinMax_90.0_90.0_PhiMinMax_0_360_HCal_ON_digi_reco.root -c config_o1.json
```
or, for the muons:
```
calodisplay -g data/ALLEGRO_o1_v03.gdml -e data/allegro_o1_v03_evts_10_pdg_13_MomentumMinMax_20.0_20.0_GeV_ThetaMinMax_40.0_140.0_PhiMinMax_0_360_HCal_ON_digi_reco.root
```
Execute with `calodisplay -h` to see available options:
- `-g|--geometry <geomFile.gdml|root>`: the detector geometry, a GDML file (e.g. written by ddsim) or a ROOT file written by `util/gdml2eve.C` (default: `data/ALLEGRO_o1_v03.gdml`; see [Detector geometry](#detector-geometry)). If it does not exist, a warning is printed and only the readout grids and the event are drawn, without the volumes of the detector)
- `--constants <constants.json>`: JSON file with the constants of the geometry and of the readout (default: `<geomFile>.constants.json`, if it exists; see [Detector geometry](#detector-geometry))
- `--writeconstants <constants.json>`: write the constants of the geometry used to a JSON file
- `-e|--events <eventFile.root>`: EDM4hep file with the events to display
- `-c|--config <configFile.json>`: configuration file (default: `config_o2.json` if the name of the geometry file contains `_o2_`, otherwise `config_o1.json`; see [Configuration](#configuration))
- `-s|--skipEvents <nevents>`: number of the first event to display
- `--nocache`: read the full G4 geometry, not the one without the volumes that are never drawn from the geometry cache (see below)
- `--debug`: display extended information on the console during execution (including the warnings of ROOT about the classes of the event file without a dictionary)
- `--set <key>=<value>`: set a parameter of the configuration (see below), overriding the configuration file, e.g. `--set drawCaloClusters=true --set drawTopoClusters=false`. Can be repeated.
- `--screenshots <prefix>`: instead of starting the interactive display, save the views of the events to `<prefix>_ev<event>_<view>.png` and exit. The events start from the one given by `-s`; `--nevents <n>` sets their number (default 1), `--views` the comma-separated views (`3d`, `rhophi`, `rhoz`, default all) and `--width` the width of the images in pixels (default 1920). An X display is still needed (e.g. a VNC session). The framing of the projections can be set automatically with `--focus cluster` (the most energetic cluster) or `--focus track` (the most energetic charged particle) or `--focus track+cluster` (both, e.g. for a charged particle and its shower), while the 3D view shows the full detector, optionally with the scale of the framed region (e.g. `--focus cluster:3`, default 2 for clusters and 1.2 otherwise), or view by view with `--camera <view>=<values>` (`rhophi=<x>,<y>,<zoom>`, `rhoz=<z>,<rho>,<zoom>`, `3d=<fov>,<center x,y,z>,<eye x,y,z>,<up x,y,z>`). The camera used for each screenshot is printed, and the Camera button of the display prints the one of the current view, to frame a view interactively and reuse it.

The script `scripts/make_screenshots.sh` produces single-particle events (e.g. an electron in the endcap, a photon in the barrel) with `run.py` of the FCC full-simulation setup and saves the screenshots of their event displays: see the comments at its beginning for the list of samples and the options.

What is drawn of the events (particles, tracks, hits, cells, clusters) is set in the configuration (`drawXXX` keys), independently of the subdetectors that are shown (`hiddenSubDetectors`).

`calodisplay` can be run from any directory: relative paths of the configuration, geometry and field map files, and the icons, are looked up first in the current directory and then in the installation directory (`$CALODISPLAY_DIR`, set by `setup.sh`, or otherwise the parent of the directory containing the executable).

The constants of the geometry and of the readout (dimensions of the calorimeters, segmentation of the cells, ...) are read from a JSON file (see [Detector geometry](#detector-geometry)). Without it, the values in the code are used, which are those of ALLEGRO o1_v03; the ECAL barrel layout is then deduced from the name of the geometry file: names containing `o1_v01` or `o1_v02` correspond to the older version of the ECAL barrel with 12 layers, the others to the ECAL barrel with 11 layers. A warning is printed if the number of layers in the geometry does not match.

### Running in a VNC session (hardware OpenGL with VirtualGL)
Inside a VNC session, OpenGL applications use software rendering (Mesa llvmpipe), even if the machine has a GPU, and the display can be slow.
If the machine has a GPU and [VirtualGL](https://virtualgl.org) is installed and configured, run the event display with `vglrun` to render on the GPU:
```
vglrun calodisplay -g data/ALLEGRO_o1_v03.gdml -e <events.root> -c config_o1.json
```
Check that `vglrun glxinfo -B` reports the GPU as renderer.

### Navigation
The navigation bar at the bottom contains:
- a button to take a screenshot of the selected view
- the event number box: type an event number and press Enter to go to that event, or use the up/down arrows to go to the next/previous event. The range of the available events is shown next to the box. An error pop-up is shown for events out of range.
- a button to hide/show the calorimeter readout grid
- a button to hide/show the legend of the cell energies
- a button to show the current camera location and zoom level

### Configuration
The configuration is read from a JSON file, containing a map of key-value strings. Two configurations are provided, which differ only in the collections of the main tracker:
- `config_o1.json`: for the ALLEGRO o1 models (o1_v03, o1_v04), with the drift chamber (collections `DCHCollection`, `DCHDigis`)
- `config_o2.json`: for the ALLEGRO o2 models (o2_v01), with the straw tube tracker (collections `STTCollection`, `STTDigis`)

Without `-c`, the configuration is chosen from the name of the geometry file (`config_o2.json` if it contains `_o2_`, otherwise `config_o1.json`).

Keys not specified in the file keep their default values (see `src/DisplayConfig.cpp`). The main keys are:
- `drawXXX` (`true`/`false`): whether to draw a given type of objects, e.g. `drawGenParticles`, `drawTracks`, `drawVertexHits`, `drawMainTrackerDigis`, `drawECalBarrelHits`, `drawECalBarrelCells`, `drawHCalEndcapCells`, `drawMuonHits`, `drawTopoClusters`, `drawCaloClusters`, `drawMuonClusters`, `drawClusterDirection`, `drawClusterBarycenters`, ...
- collection names, e.g. `genParticles`, `tracks`, `vertexBarrelHits`, `mainTrackerDigis`, `ecalBarrelHits`, `ecalBarrelCells`, `hcalEndcapCells`, `muonBarrelCells`, `topoClusters`, `topoClusterCells`, `caloClusters`, `caloClusterCells`, `muonClusters` (the sliding-window clusters in the muon tagger, e.g. `MuonCaloClusters`), `muonClusterCells`, ...
- energy thresholds in GeV: `energyThresholdParticles`, `energyThresholdHits`, `energyThresholdCells`, `energyThresholdClusters`, `energyThresholdMuonClusters` (for the clusters in the muon tagger, whose energies are of O(0.1 GeV))
- `showCellEnergyLegend` (`true`/`false`): whether the legend of the cluster cell energies is shown in the projections at startup (it can then be shown/hidden with its button)
- `showReadout` (`true`/`false`): whether the readout grids are shown at startup (they can then be shown/hidden with their button)
- `scaleMarkers` (`true`/`false`, default `true`): the markers of the hits, digis, cells, cluster barycenters, track points and track states (the crosses) have a size in the detector, converted to pixels with the zoom of each view between a minimum and a maximum (the sizes are set in `src/Globals.cpp`), so that they shrink when zooming out; with `false` they have a fixed size in pixels, except the crosses of the track states, which have a fixed size in the detector (8 cm)
- `bField`: `GlobalSolenoid` (default) for an ideal solenoid with B = 2 T inside (and -1 T in the return yoke), `GlobalSolenoid_<B>T` (e.g. `GlobalSolenoid_3T`) for an ideal solenoid with B = `<B>` T inside (and -`<B>`/2 T in the return yoke); the ideal solenoid is the field of the simulation (`GlobalSolenoid` in the compact files), with its fields and extent read from the constants of the geometry (`solenoid_field_T`, `solenoid_return_field_T`, `solenoid_field_rmax_mm`, `solenoid_return_field_rmax_mm`, `solenoid_field_zmax_mm`, see [Detector geometry](#detector-geometry)); otherwise the path of the ROOT file with the field map, or an empty string for the default field map `data/ALLEGRO_fieldmap_2T_20260424.root`. If the field map cannot be read, the ideal solenoid field is used. With `printFieldMap` set to `true`, the field map is printed on the terminal and drawn in `field.pdf`.
- `bkgColor3D`: background colour of the 3D view
- `hiddenSubDetectors`: comma-separated list of the subdetectors that are not drawn (default: none, i.e. the full detector), e.g. `"vtx,dch,muonb,muone"` to show only the calorimeters. The keys are `mdi` (machine-detector interface), `bp` (beampipe), `lcal` (LumiCal), `vtx` (vertex detector), `dch` (drift chamber), `stt` (straw tube tracker), `siwrb` and `siwre` (Si wrapper barrel and endcap), `ecalb` and `ecale` (ECAL barrel and endcap), `hcalb` and `hcale` (HCAL barrel and endcap), `muonb` and `muone` (muon tagger barrel and endcap). The hidden subdetectors are removed from the geometry (they are not in the browser), and their readout grids are not drawn. The particles are propagated up to the outer radius of the outermost calorimeter shown, or up to 5 m if the muon tagger is shown, and the lines of the calorimeter clusters in the barrel end at the outer radius of the HCAL if it is shown, otherwise of the ECAL. The subdetectors shown can be turned off and on in the browser (under Geometry): their readout grids follow them, while the propagation of the particles and the cluster lines stay as set at startup. The MDI, the beampipe and the LumiCal, which would hide the inner detectors, are not shown in 3D at startup (but they are in the rho-z view).

### Input event files
The event file is a podio/EDM4hep ROOT file, e.g. produced by the ALLEGRO simulation, digitisation and reconstruction chain.
- The cellID encodings of the calorimeter cell collections are read from the metadata of the file (`<collection>__CellIDEncoding`). If they are not found, default encodings are used.
- The cells of the clusters are taken from the dedicated cluster cell collections (`topoClusterCells`, `caloClusterCells`, `muonClusterCells`) if present in the file. Otherwise, the links stored in the clusters to the cells of the cell collections in the file (e.g. `ECalBarrelModuleThetaMergedPositioned`) are followed.
- Several collections of clusters of the same type can be drawn at the same time, e.g. in the barrel and in the endcap, by listing them separated by commas, with their cell collections (if any) in the same order:
  ```json
  "caloClusters": "AugmentedEMBCaloClusters,AugmentedEMECCaloClusters",
  "caloClusterCells": "EMBCaloClusterCells,EMECCaloClusterCells",
  ```
  Each collection is drawn as a separate set of clusters. An empty or missing entry in the list of cells means that the default name (the name of the clusters, ending in `Cells` instead of `s`) is tried, and then the links.

### Detector geometry
The geometry of the detector is read from a GDML file (e.g. written by ddsim, see below) or from a ROOT file with the same geometry converted by `util/gdml2eve.C`. The two give the same display: the GDML file is converted when it is read, with the same code (`src/GdmlGeometry.cpp`), which takes about 20 s more the first time the file is used (the following times the geometry is read from the cache, see below). The GDML files are distributed compressed (e.g. 7 MB for ALLEGRO o1_v03, 115 MB decompressed, while the ROOT file is 39 MB) and decompressed by `getdata.sh`.

The geometry files contain all the volumes of the detector (about 1 million for ALLEGRO o1_v03), but only a small fraction of them is drawn (about 54k). To make the display start faster, the first time a geometry file is used, the volumes that can be drawn in one of the views are determined, and the geometry without the other volumes is saved in a cache file, `<geometry>.displaycache.root`, next to the geometry file (or in `~/.cache/calodisplay` if that directory is not writable). The following times the geometry is read from the cache: the startup time goes from about 130 s to less than 10 s. To determine the volumes that can be drawn, all the volumes are projected in the two projections, one subdetector and one projection at a time, each deleted before the next, so that the memory used the first time stays below about 6 GB for ALLEGRO o1_v03 (instead of about 15.5 GB with all the projections in memory at the same time). The cache is rebuilt automatically when the geometry file changes or when the code that decides which volumes are drawn changes (identified by a hash of the functions that build and project the geometry and write the cache, of all the functions they use, of `src/GeometryCache.cpp` and of `src/GdmlGeometry.cpp`, computed by `scripts/geometry_code_version.sh` when calodisplay is compiled), and the cache file is compacted when the rebuilt entry has left too much unused space in it. With `--nocache`, the full geometry is read (and all the volumes can be turned on in the browser).

To create the geometry file of a detector model (if that on the website is outdated, or for a new model):
- create the GDML file from Geant4 with ddsim; the same dry run can write the constants of the geometry (see below), e.g.
```
ddsim --numberOfEvents 0 --enableGun --compactFile $K4GEO/FCCee/ALLEGRO/compact/ALLEGRO_o1_v04/ALLEGRO_o1_v04.xml --geometry.dumpGDML ALLEGRO_o1_v04.gdml --runType run > ALLEGRO_o1_v04_gdml.log 2>&1
python $ALLEGRO/geometry/getGeometryNumbers.py --log ALLEGRO_o1_v04_gdml.log   # writes ALLEGRO_o1_v04.constants.json
```
  The GDML file can be given directly to calodisplay. The constants file must be next to it, with the same name (without it, the default constants of ALLEGRO o1_v03 are used, or of o1_v02 if the name of the geometry file contains o1_v01 or o1_v02).
- optionally, convert the GDML to ROOT with `gdml2eve` (the executable compiled from `util/gdml2eve.C`, in the PATH after sourcing `setup.sh`; it does not need a display, and takes less than a minute):
```
gdml2eve data/ALLEGRO_o1_v04.gdml data/ALLEGRO_o1_v04.root
```
  or with the ROOT macro: `cd util; root -l -b -q 'gdml2eve.C+("../data/ALLEGRO_o1_v04.gdml", "../data/ALLEGRO_o1_v04.root")'`. The constants file must be next to the ROOT file, with the same name.
- `util/gdmltoroot.C`, used before, is deprecated: it writes the same geometry, but it makes the polygons of each composite shape (e.g. the cells of the drift chamber and the blades of the ECAL endcap) once per placement instead of once per volume, so it takes more than 20 minutes for ALLEGRO o1_v04 and writes a file 10 times bigger. Because of this, the cells of the drift chamber had been removed from the GDML of ALLEGRO o1_v03 (`ALLEGRO_o1_v03_noDCHcells.root`, replaced by `ALLEGRO_o1_v03.root`, with the cells); with `util/gdml2eve.C` they can be kept. Note that the latest version (July 2026) uses a very detailed model of the vertex detector that is making the rendering pretty slow, so consider hiding the elements/show the envelope only/..

The constants of the geometry and of the readout that are needed to draw the cells (dimensions of the calorimeters and of the muon tagger, layers, segmentation of the readout) are read from a JSON file, `<geomFile>.constants.json` next to the geometry file (e.g. `data/ALLEGRO_o1_v03.constants.json` for `data/ALLEGRO_o1_v03.gdml` or `data/ALLEGRO_o1_v03.root`), or the one given with `--constants`. It is written by `geometry/getGeometryNumbers.py` of the [ALLEGRO repository](https://github.com/HEP-FCC/ALLEGRO), from the log of the dry run of ddsim that writes the GDML file and from the compact files (see its `geometry/README.md`); the same file is used by the scripts of the noise of the ECAL barrel. It contains an object whose values are numbers or arrays of numbers, with the units given by the suffix of the keys (lengths in mm, angles in rad or, with the suffix `_deg`, in degrees, magnetic fields in T), e.g.
```
{
  "ecal_active_rmin_mm": 2172.8,
  "ecal_barrel_merged_cells_theta": [4, 1, 4, 4, 4, 4, 4, 4, 4, 4, 4],
  "hcal_barrel_offset_r_mm": [2810.5],
  ...
}
```
The keys used by calodisplay, and where their values come from in the description of the detector in k4geo, are listed in `DetectorGeometry::constantEntries` (`src/DetectorGeometry.cpp`); the other keys are ignored. The constants that are not in the file keep the values in the code (a warning lists them), and the display does not start if a value is not valid or the constants are not consistent (e.g. if the number of ECAL barrel layers differs from that of the merging factors of the readout). `--writeconstants <file>` writes the constants used, e.g. to get a template with the values in the code.


## Code structure
The package is organised in the following subdirectories:
- `src`: contains the source code of the event display
- `util`: contains the converter of a GDML file to ROOT (`gdml2eve.C`, compiled into `dist/gdml2eve`)
- `data`: contains the geometry files of the detector models (downloaded by `getdata.sh`), their constants, the magnetic field map and the example event files
- `icons`: contains the icons of the navigation bar
The main directory contains the Makefile, the setup shell script, and the json files containing configuration parameters for the event display.
Compiling the code creates:
- `build`: for intermediate object files and the ROOT dictionary source
- `dist`: for the shared library, the ROOT dictionary file and the executables (`calodisplay` and `gdml2eve`).


## Troubleshooting
In case of errors, check that eve is installed
```
root-config --has-opengl
root-config --evelibs
```

Check that you can run the eve tutorials:
```
root $ROOTSYS/tutorials/eve/calorimeters.C
```

In case of certificate validation problems with davix, you can add `Davix.GSI.CACheck: n` to your .rootrc.

If failure persists, contact the author ;)


## Author
Giovanni Marchiori (APC Paris), giovanni.marchiori@cern.ch

## Acknowledgements
Many thanks to the Eve author, Matevz Tadel, for many useful suggestions.
