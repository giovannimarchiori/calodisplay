#!/bin/bash
#
# download the geometries of the detector models and the example event files
# to data/ (the files already there are not downloaded again)
#
# usage: source getdata.sh  or  bash getdata.sh
#
# (everything runs in a subshell: when the script is sourced, an error does not
# close the shell, and no variable or function is left in it)
(
url=https://gmarchio.web.cern.ch/fcc/allegro/calodisplay/data
# the geometries, as compressed GDML files (data/<geometry>.gdml after decompression)
geometries="ALLEGRO_o1_v03 ALLEGRO_o1_v04 ALLEGRO_o2_v01"
# the example events
file3=allegro_o1_v03_evts_10_pdg_11_MomentumMinMax_10.0_10.0_GeV_ThetaMinMax_90.0_90.0_PhiMinMax_0_360_HCal_ON_digi_reco.root
file4=allegro_o2_v01_evts_10_pdg_11_MomentumMinMax_10.0_10.0_GeV_ThetaMinMax_90.0_90.0_PhiMinMax_0_360_HCal_ON_digi_reco.root
file6=allegro_o1_v04_evts_10_pdg_11_MomentumMinMax_10.0_10.0_GeV_ThetaMinMax_90.0_90.0_PhiMinMax_0_360_HCal_ON_digi_reco.root

download_file() {
    local url="$1"
    local file="$2"
    curl -f "$url/$file" -o data/$file || { echo "Download of $file failed"; rm -f data/$file; exit 1; }
}

mkdir -p data
for geometry in $geometries
do
    if ! test -f ./data/$geometry.gdml; then
	download_file $url $geometry.gdml.gz
	gunzip -f data/$geometry.gdml.gz || { echo "Decompression of $geometry.gdml.gz failed"; exit 1; }
    fi
done
for file in $file3 $file4 $file6
do
    if ! test -f ./data/$file; then
	download_file $url $file
    fi
done
)
