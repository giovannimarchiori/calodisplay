/******************************************************************************/
// Event display for the ALLEGRO detector for FCC-ee
// author: Giovanni Marchiori (giovanni.marchiori@cern.ch)
//
// class DisplayConfig: holds the configuration of the event display
//
/******************************************************************************/

#include "DisplayConfig.h"
#include <iostream>
#include <fstream>
#include <TBufferJSON.h>
#include <TString.h>
#include <sstream>

DisplayConfig::DisplayConfig() {
  setBoolConfig("drawGenParticles", true);
  setBoolConfig("drawSimParticles", true);
  setBoolConfig("drawVertexHits", true);
  setBoolConfig("drawMainTrackerHits", true);
  setBoolConfig("drawECalBarrelHits", true);
  setBoolConfig("drawECalBarrelCells", true);
  setBoolConfig("drawECalBarrelMergedCells", false);
  setBoolConfig("drawHCalBarrelHits", true);
  setBoolConfig("drawHCalBarrelCells", true);
  setBoolConfig("drawTopoClusters", true);
  setBoolConfig("drawCaloClusters", false);
  setBoolConfig("drawMuonClusters", false);
  // draw the barycenters of the clusters (and in 3D their barycenters in each layer)
  setBoolConfig("drawClusterBarycenters", true);
  // show the legend of the cluster cell energies in the projections at startup
  // (it can then be shown/hidden with its button)
  setBoolConfig("showCellEnergyLegend", true);
  // show the readout grids at startup (they can then be shown/hidden with
  // their button)
  setBoolConfig("showReadout", true);
  // scale the markers of the hits, digis, cells, cluster barycenters, track
  // points and track states with the zoom, between a min and a max size (see
  // MarkerScaler)
  setBoolConfig("scaleMarkers", true);

  // GlobalSolenoid for an ideal solenoid with the default field, GlobalSolenoid_<B>T
  // for a field of <B> tesla, otherwise the path of the field map (an empty string
  // for the default field map)
  setStringConfig("bField", "GlobalSolenoid");
  // print the field map on the terminal and draw it in field.pdf
  setBoolConfig("printFieldMap", false);
  setStringConfig("genParticles", "genParticles");
  setStringConfig("simParticles", "SimParticlesSecondaries");
  setStringConfig("vertexInnerBarrelHits", "VertexInnerBarrelCollection");
  setStringConfig("vertexOuterBarrelHits", "VertexOuterBarrelCollection");
  setStringConfig("vertexEndcapHits", "VertexEndcapCollection");
  setStringConfig("mainTrackerHits", "MainTracker_simHits");
  setStringConfig("ecalBarrelHits", "ECalBarrelPositionedHits");
  setStringConfig("ecalBarrelCells", "ECalBarrelPositionedCells");
  setStringConfig("ecalBarrelMergedCells", "ECalParrelPositionedCells2");
  setStringConfig("hcalBarrelHits", "HCalBarrelPositionedHits");
  setStringConfig("hcalBarrelCells", "HCalBarrelPositionedCells");
  setStringConfig("topoClusters", "CaloTopoClusters");
  setStringConfig("topoClusterCells", "CaloTopoClusterCells");
  setStringConfig("caloClusters", "CaloClusters");
  setStringConfig("caloClusterCells", "CaloClusterCells");
  setStringConfig("muonClusters", "MuonCaloClusters");

  // energy thresholds in GeV
  setFloatConfig("energyThresholdParticles", 1.0);
  setFloatConfig("energyThresholdHits", 0.0);
  setFloatConfig("energyThresholdCells", 0.0);
  setFloatConfig("energyThresholdClusters", 1.0);
  // (the clusters in the muon tagger have energies of O(0.1 GeV))
  setFloatConfig("energyThresholdMuonClusters", 0.0);

  // default bkg color
  setIntConfig("bkgColor3D", 1);

  // files
  setStringConfig("configFile", "");
  setStringConfig("geometryFile", "");
  setStringConfig("eventFile", "");
}


void DisplayConfig::print()
{
  std::cout << std::endl;  
  std::cout << "******************************************************************************" << std::endl;
  std::cout << " Display options: " << std::endl;
  std::cout << "******************************************************************************" << std::endl;
  std::cout << std::endl;

  for (auto& it: configMap) {
    std::cout << it.first << " : " << it.second << std::endl;
  }
  std::cout << std::endl;
}

void DisplayConfig::writeToFile(std::string filename) {
  // to stream DisplayConfig when it uses bool/string:
  // TString json = TBufferJSON::ToJSON(this);
  // to stream the configMap when a map is used:
  TString json = TBufferJSON::ToJSON(&configMap, TBufferJSON::kMapAsObject);
  json = json.ReplaceAll("{", "{\n  ");
  json = json.ReplaceAll("\",", "\",\n ");
  json = json.ReplaceAll("}", "\n}");
  std::ofstream out(filename);
  out << json.Data() << std::endl;
  out.close();
}

bool DisplayConfig::readFromFile(std::string filename) {
  std::ifstream in(filename);
  if (!in) {
    std::cerr << "Cannot open config file " << filename << std::endl;
    return false;
  }
  std::stringstream buffer;
  buffer << in.rdbuf();
  std::string json = buffer.str();
  std::unique_ptr<std::map<std::string, std::string>> b;
  try {
    // throws on JSON syntax errors, returns nullptr if the content does not match the map type
    b = TBufferJSON::FromJSON<std::map<std::string, std::string>>(json);
  }
  catch (const std::exception &e) {
    std::cerr << e.what() << std::endl;
  }
  if (!b) {
    std::cerr << "Cannot parse config file " << filename << " (malformed JSON?)" << std::endl;
    return false;
  }
  // this one keeps only the values in the JSON
  // configMap = *b;
  // this one merges the values in the JSON with the defaults if not specified
  for (const auto& [key, value] : *b) {
    configMap[key] = value;
  }
  in.close();
  return true;
}
