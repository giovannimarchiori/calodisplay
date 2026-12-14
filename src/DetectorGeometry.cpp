/******************************************************************************/
// Event display for the ALLEGRO detector for FCC-ee
// author: Giovanni Marchiori (giovanni.marchiori@cern.ch)
//
// class DetectorGeometry: contains detector geometry information
//
/******************************************************************************/

#include "DetectorGeometry.h"

#include <TBufferJSON.h>
#include <TString.h>

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <type_traits>
using std::cout;
using std::endl;
using Units::units;
using Units::cm;
using Units::mm;

DetectorGeometry::DetectorGeometry(int version, const std::string& constantsFile) {
  setDefaults(version);
  if (!constantsFile.empty() && !readConstants(constantsFile))
    throw std::runtime_error("cannot read the geometry constants from " + constantsFile);
  if (!checkConstants())
    throw std::runtime_error("the geometry constants are not consistent");
  calcGeom();
}


/******************************************************************************/
// GEOMETRY CONSTANTS
/******************************************************************************/

void DetectorGeometry::setDefaults(int version) {
  // the lengths along the electrode of the ECAL barrel layers are proportional
  // to their nominal radial thicknesses
  layerLengths = std::vector<double>({
      15.*mm, 35.*mm, 35.*mm, 35.*mm, 35.*mm, 35.*mm, 
      35.*mm, 35.*mm, 35.*mm, 35.*mm, 35.*mm, 35.*mm
    });
  if (version==3)
  {
    // adjust alpha
    alpha = 50.18 * TMath::Pi()/180.;
    // reduce number of layers by 1
    mergedCells_Theta.pop_back();
    mergedModules.pop_back();
    // adjust values of radial thicknesses of each layer
    layerLengths = std::vector<double>({
      1.65*cm, 3.36*cm, 3.46*cm, 3.56*cm, 3.68*cm, 3.79*cm,
      3.92*cm, 4.05*cm, 4.20*cm, 4.35*cm, 4.52*cm
    });
  }
}

// the keys of the constants in the JSON file, and where they come from in the
// DD4hep description of the detector (constants of the compact files, or
// parameters of the readout segmentations)
std::vector<DetectorGeometry::ConstantEntry> DetectorGeometry::constantEntries() {
  return {
    // magnetic field of the simple model (inside and outside the solenoid)
    {"bFieldInside", &Bin, 1.},
    {"bFieldOutside", &Bout, 1.},
    // ECAL barrel: EMBarrel_rmin, EMBarrel_rmax, BarECal_dz, ECalBarrelNumPlanes,
    // InclinationAngle, thicknesses of the layers in the compact file
    {"ecalBarrelRMin", &rMin, mm},
    {"ecalBarrelRMax", &rMax, mm},
    {"ecalBarrelZMax", &zMax, mm},
    {"ecalBarrelNModules", &nModules, 1.},
    {"ecalBarrelInclination", &alpha, 1.},
    {"ecalBarrelLayerLengths", &layerLengths, mm},
    // readout ECalBarrelModuleThetaMerged
    {"ecalBarrelThetaGrid", &thetaGrid, 1.},
    {"ecalBarrelThetaOffset", &thetaOffset, 1.},
    {"ecalBarrelMergedCellsTheta", &mergedCells_Theta, 1.},
    {"ecalBarrelMergedModules", &mergedModules, 1.},
    // ECAL endcap: EMEC_inner_radius, EMEC_outer_radius, EMEC_min_z, EMEC_max_z
    {"ecalEndcapRMin", &rMinEndCap, mm},
    {"ecalEndcapRMax", &rMaxEndCap, mm},
    {"ecalEndcapZMin", &zMinEndCap, mm},
    {"ecalEndcapZMax", &zMaxEndCap, mm},
    {"ecalEndcapNLayers", &nLayersECalEndCap, 1.},
    // readout ECalEndcapTurbine (one value per wheel), and
    // EMECNumReadoutRhoLayersWheel<i>, EMECNumReadoutZLayersWheel<i>
    {"ecalEndcapNRhoBins", &nRhoBinsECalEndCap, 1.},
    {"ecalEndcapNZBins", &nZBinsECalEndCap, 1.},
    {"ecalEndcapOffsetRho", &offsetRhoECalEndCap, mm},
    {"ecalEndcapGridSizeRho", &gridSizeRhoECalEndCap, mm},
    {"ecalEndcapOffsetZ", &offsetZECalEndCap, mm},
    {"ecalEndcapGridSizeZ", &gridSizeZECalEndCap, mm},
    // HCAL barrel and endcap: parameters of the readouts HCalBarrelReadout and
    // HCalEndcapReadout (offset_r, offset_z, width_z, numLayers, dRlayer,
    // grid_size_theta, offset_theta, phi_bins, offset_phi)
    {"hcalBarrelOffsetR", &hcalBarrelSeg.offsetR, mm},
    {"hcalBarrelOffsetZ", &hcalBarrelSeg.offsetZ, mm},
    {"hcalBarrelWidthZ", &hcalBarrelSeg.widthZ, mm},
    {"hcalBarrelNumLayers", &hcalBarrelSeg.numLayers, 1.},
    {"hcalBarrelDRLayer", &hcalBarrelSeg.dRLayer, mm},
    {"hcalBarrelThetaGrid", &hcalBarrelSeg.thetaGrid, 1.},
    {"hcalBarrelThetaOffset", &hcalBarrelSeg.thetaOffset, 1.},
    {"hcalBarrelPhiBins", &hcalBarrelSeg.phiBins, 1.},
    {"hcalBarrelPhiOffset", &hcalBarrelSeg.phiOffset, 1.},
    {"hcalEndcapOffsetR", &hcalEndcapSeg.offsetR, mm},
    {"hcalEndcapOffsetZ", &hcalEndcapSeg.offsetZ, mm},
    {"hcalEndcapWidthZ", &hcalEndcapSeg.widthZ, mm},
    {"hcalEndcapNumLayers", &hcalEndcapSeg.numLayers, 1.},
    {"hcalEndcapDRLayer", &hcalEndcapSeg.dRLayer, mm},
    {"hcalEndcapThetaGrid", &hcalEndcapSeg.thetaGrid, 1.},
    {"hcalEndcapThetaOffset", &hcalEndcapSeg.thetaOffset, 1.},
    {"hcalEndcapPhiBins", &hcalEndcapSeg.phiBins, 1.},
    {"hcalEndcapPhiOffset", &hcalEndcapSeg.phiOffset, 1.},
    // muon tagger: MuonTaggerBarrelLayers, MuonTaggerEndcapLayers,
    // MuonTagger_inner_radius, MuonTagger_outer_radius, MuonTagger_half_length,
    // MuonTaggerEndcap_inner_radius, MuonTaggerEndcap_outer_radius,
    // MuonTaggerEndcap_min_z, MuonTaggerEndcap_max_z
    {"muonBarrelNLayers", &nLayersMuonBarrel, 1.},
    {"muonEndcapNLayers", &nLayersMuonEndcap, 1.},
    {"muonBarrelRMin", &rMinMuonBarrel, mm},
    {"muonBarrelRMax", &rMaxMuonBarrel, mm},
    {"muonBarrelZMax", &zMaxMuonBarrel, mm},
    {"muonEndcapRMin", &rMinMuonEndcap, mm},
    {"muonEndcapRMax", &rMaxMuonEndcap, mm},
    {"muonEndcapZMin", &zMinMuonEndcap, mm},
    {"muonEndcapZMax", &zMaxMuonEndcap, mm},
    // readout MuonTaggerBarrelPhiTheta (the same as MuonTaggerEndcapPhiTheta)
    {"muonThetaGrid", &thetaGridMuon, 1.},
    {"muonThetaOffset", &thetaOffsetMuon, 1.},
    {"muonNPhiBins", &nPhiBinsMuon, 1.},
    {"muonPhiOffset", &phiOffsetMuon, 1.},
  };
}

bool DetectorGeometry::readConstants(const std::string& filename) {
  cout << "Reading the geometry constants from " << filename << endl;
  std::ifstream in(filename);
  if (!in) {
    std::cerr << "ERROR: cannot open " << filename << endl;
    return false;
  }
  std::stringstream buffer;
  buffer << in.rdbuf();
  std::unique_ptr<std::map<std::string, std::string>> values;
  try {
    // throws on JSON syntax errors, returns nullptr if the content does not
    // match the map type
    values = TBufferJSON::FromJSON<std::map<std::string, std::string>>(buffer.str());
  }
  catch (const std::exception &e) {
    std::cerr << e.what() << endl;
  }
  if (!values) {
    std::cerr << "ERROR: cannot parse " << filename << " (malformed JSON?)" << endl;
    return false;
  }

  // parse all the values first, and set them only if they are all valid
  std::vector<ConstantEntry> entries = constantEntries();
  std::vector<std::pair<const ConstantEntry*, std::vector<double>>> parsed;
  std::vector<std::string> missing;
  bool ok = true;
  for (const auto& entry : entries) {
    auto it = values->find(entry.key);
    if (it == values->end()) {
      missing.push_back(entry.key);
      continue;
    }
    std::vector<double> numbers;
    std::istringstream ss(it->second);
    double x;
    while (ss >> x)
      numbers.push_back(x);
    const bool isVector = std::holds_alternative<std::vector<double>*>(entry.value) ||
                          std::holds_alternative<std::vector<int>*>(entry.value);
    const bool isInt = std::holds_alternative<int*>(entry.value) ||
                       std::holds_alternative<std::vector<int>*>(entry.value);
    std::string problem;
    if (!ss.eof())
      problem = "not a number";
    else if (numbers.empty())
      problem = "no value";
    else if (!isVector && numbers.size() > 1)
      problem = "more than one value";
    else if (isInt)
      for (double n : numbers)
        if (n != std::round(n))
          problem = "not an integer";
    if (!problem.empty()) {
      std::cerr << "ERROR: invalid value \"" << it->second << "\" of " << entry.key << " in " << filename
                << " (" << problem << ")" << endl;
      ok = false;
      continue;
    }
    parsed.emplace_back(&entry, numbers);
  }
  if (!ok)
    return false;
  for (const auto& [key, value] : *values) {
    if (key.empty() || key[0] == '_')
      continue;
    bool known = false;
    for (const auto& entry : entries)
      known = known || entry.key == key;
    if (!known)
      cout << "WARNING: unknown geometry constant " << key << " in " << filename << ", ignoring it" << endl;
  }

  for (const auto& [entry, numbers] : parsed) {
    const double unit = entry->unit;
    std::visit([&](auto* member) {
      using T = std::remove_pointer_t<decltype(member)>;
      if constexpr (std::is_same_v<T, double>)
        *member = numbers[0] * unit;
      else if constexpr (std::is_same_v<T, int>)
        *member = (int) std::lround(numbers[0]);
      else if constexpr (std::is_same_v<T, std::vector<double>>) {
        member->clear();
        for (double n : numbers)
          member->push_back(n * unit);
      }
      else {
        member->clear();
        for (double n : numbers)
          member->push_back((int) std::lround(n));
      }
    }, entry->value);
  }
  if (!missing.empty()) {
    cout << "WARNING: geometry constants not in " << filename << ", using the default values:";
    for (const auto& key : missing)
      cout << " " << key;
    cout << endl;
  }
  return true;
}

bool DetectorGeometry::writeConstants(const std::string& filename) const {
  std::map<std::string, std::string> values;
  for (const auto& entry : const_cast<DetectorGeometry*>(this)->constantEntries()) {
    std::ostringstream ss;
    ss << std::setprecision(10);
    const double unit = entry.unit;
    std::visit([&](auto* member) {
      using T = std::remove_pointer_t<decltype(member)>;
      if constexpr (std::is_same_v<T, double>)
        ss << *member / unit;
      else if constexpr (std::is_same_v<T, int>)
        ss << *member;
      else {
        for (size_t i = 0; i < member->size(); i++)
          ss << (i ? " " : "") << (*member)[i] / unit;
      }
    }, entry.value);
    values[entry.key] = ss.str();
  }
  values["_units"] = "lengths in mm, angles in rad, magnetic fields in T";
  TString json = TBufferJSON::ToJSON(&values, TBufferJSON::kMapAsObject);
  json = json.ReplaceAll("{", "{\n  ");
  json = json.ReplaceAll("\",", "\",\n ");
  json = json.ReplaceAll("}", "\n}");
  std::ofstream out(filename);
  out << json.Data() << endl;
  if (!out) {
    std::cerr << "ERROR: cannot write the geometry constants to " << filename << endl;
    return false;
  }
  cout << "Geometry constants written to " << filename << endl;
  return true;
}

bool DetectorGeometry::checkConstants() const {
  std::vector<std::string> problems;
  auto check = [&](bool condition, const std::string& problem) {
    if (!condition)
      problems.push_back(problem);
  };
  check(!layerLengths.empty(), "no ECAL barrel layers");
  check(mergedCells_Theta.size() == layerLengths.size() && mergedModules.size() == layerLengths.size(),
        "ecalBarrelMergedCellsTheta and ecalBarrelMergedModules must have one value per ECAL barrel layer (ecalBarrelLayerLengths)");
  check(rMin > 0 && rMax > rMin && zMax > 0, "invalid ECAL barrel extent");
  check(nModules > 0 && thetaGrid > 0 && thetaOffset - thetaGrid/2. > 0 && thetaOffset < TMath::PiOver2(),
        "invalid ECAL barrel segmentation");
  const size_t nWheels = nRhoBinsECalEndCap.size();
  check(nWheels > 0 && nZBinsECalEndCap.size() == nWheels && offsetRhoECalEndCap.size() == nWheels &&
        gridSizeRhoECalEndCap.size() == nWheels && offsetZECalEndCap.size() == nWheels &&
        gridSizeZECalEndCap.size() == nWheels,
        "the ECAL endcap segmentation constants must have one value per wheel");
  for (const HCalSegmentation* seg : {&hcalBarrelSeg, &hcalEndcapSeg}) {
    const std::string name = seg->endcap ? "hcalEndcap" : "hcalBarrel";
    const size_t nSections = seg->offsetR.size();
    check(nSections > 0 && seg->offsetZ.size() == nSections && seg->widthZ.size() == nSections,
          name + "OffsetR, " + name + "OffsetZ and " + name + "WidthZ must have one value per section");
    check(!seg->dRLayer.empty() && seg->numLayers.size() == nSections * seg->dRLayer.size(),
          name + "NumLayers must have one value per section and layer thickness (" + name + "DRLayer)");
    int nLayersSeg = 0;
    for (int n : seg->numLayers)
      nLayersSeg += n;
    check(nLayersSeg > 0, "no layers in " + name + "NumLayers");
    check(seg->thetaGrid > 0 && seg->phiBins > 0, "invalid segmentation of the " + name);
  }
  check(hcalBarrelSeg.offsetR.size() == 1, "the HCAL barrel must have one section");
  check(nPhiBinsMuon > 0 && thetaGridMuon > 0, "invalid muon tagger segmentation");
  for (const auto& problem : problems)
    std::cerr << "ERROR: " << problem << endl;
  return problems.empty();
}


/******************************************************************************/
// GEOMETRY HELPER FUNCTIONS AND DERIVED GEOMETRY PARAMETERS
/******************************************************************************/

// calculate length along electrode at r=r_out for electrode
// starting at r=r_in and inclined in phi by angle
// for r_in>r_out, when the solution exists, it's always > 0
double DetectorGeometry::getL(double angle, double r_in, double r_out) {
  if (r_out > r_in)
    return sqrt(r_out*r_out - r_in*r_in*sin(angle)*sin(angle)) - r_in*cos(angle);
  else
    return r_in*cos(angle) - sqrt(r_out*r_out - r_in*r_in*sin(angle)*sin(angle));
}

// calculate phi offset between point at r=r_out with respect 
// to point at r=r_in if they are on the same electrode 
// inclined in phi by angle
double DetectorGeometry::getPhi(double angle, double r_in, double r_out) {
  double L = getL(angle, r_in, r_out);
  if (r_out > r_in)
    return TMath::ASin(L/r_out * sin(angle));
  else
    return -TMath::ASin(L/r_out * sin(angle));
}

// calculate radius of point on electrode starting at 
// r=r_in, inclined in phi by angle, and at distance L 
// from beginning of electrode
double DetectorGeometry::getR(double angle, double r_in, double L) {
  return sqrt( (r_in+L*cos(angle)) * (r_in+L*cos(angle))
	       + (L*sin(angle)) * (L*sin(angle)) );
}


// calculate the derived geometry parameters of the detector
void DetectorGeometry::calcGeom() {

  // derived constants
  zMin = -zMax;
  nLayers = layerLengths.size();
  gridPhi = TMath::TwoPi()/nModules;
  phiMin = -alpha - gridPhi/2.0;
  thetaMin = thetaOffset - thetaGrid/2.;
  nThetaBins = std::lround((TMath::Pi() - 2.*thetaMin) / thetaGrid);
  nWheelsECalEndCap = nRhoBinsECalEndCap.size();
  // HCAL: the section and the radial range of each layer
  for (HCalSegmentation* seg : {&hcalBarrelSeg, &hcalEndcapSeg}) {
    seg->layerSection.clear();
    seg->layerRMin.clear();
    seg->layerRMax.clear();
    const size_t nThicknesses = seg->dRLayer.size();
    for (size_t section = 0; section < seg->offsetR.size(); section++) {
      double r = seg->offsetR[section];
      for (size_t i = 0; i < nThicknesses; i++) {
        for (int k = 0; k < seg->numLayers[section * nThicknesses + i]; k++) {
          seg->layerSection.push_back(section);
          seg->layerRMin.push_back(r);
          r += seg->dRLayer[i];
          seg->layerRMax.push_back(r);
        }
      }
    }
  }
  rHCal = hcalBarrelSeg.layerRMin;
  rHCal.push_back(hcalBarrelSeg.layerRMax.back());
  nLayersHCal = hcalBarrelSeg.layerRMin.size();
  rMinHCal = rHCal.front();
  rMaxHCal = rHCal.back();
  zMinHCal = hcalBarrelSeg.offsetZ[0] - hcalBarrelSeg.widthZ[0]/2.;
  zMaxHCal = hcalBarrelSeg.offsetZ[0] + hcalBarrelSeg.widthZ[0]/2.;
  nPhiBinsHCal = hcalBarrelSeg.phiBins;
  gridPhiHCal = TMath::TwoPi()/nPhiBinsHCal;
  phiMinHCal = hcalBarrelSeg.phiOffset - gridPhiHCal/2.;
  nLayersHCalEndCap = hcalEndcapSeg.layerRMin.size();

  cout << "******************************************************************************" << endl;
  cout << "Calculating the geometry parameters" << endl;
  cout << "******************************************************************************" << endl << endl;

  cout << "ECAL" << endl << endl;

  // print initial information
  cout << "r(min) = " << rMin << " " << units << endl;
  cout << "r(max) = " << rMax << " " << units << endl;
  cout << "total thickness = " << rMax-rMin << " " << units << endl;

  // calculate total length
  Ltot = getL(alpha, rMin, rMax);
  cout << "electrode length = " << Ltot << " " << units << endl << endl;
 
  // calculate length along electrode of each layer  
  cout << "n(layers) = " << nLayers << endl << endl;
  std::vector<double> L;
  double sumL(0.0);
  dL.clear();
  for (int i=0; i<nLayers; i++) {
    dL.push_back(layerLengths[i]);
    sumL += dL[i];
  }
  cout << "electrode length/layer: " << endl;
  L.push_back(0.0);
  for (int i=0; i<nLayers; i++) {
    dL[i] = dL[i] * Ltot / sumL;
    cout <<  i  <<  " " << dL[i] << " " << units << endl;
    L.push_back(L[i] + dL[i]);
  }
  cout << endl;
  
  // calculate r and dr of each layer
  cout << "radial position of each layer: " << endl;
  r.resize(nLayers+1);
  dr.resize(nLayers);
  r[0] = rMin;
  for (int iLayer=1; iLayer<=nLayers; iLayer++) {
    r[iLayer] = getR(alpha, r[0], L[iLayer]);
    dr[iLayer-1] = r[iLayer]-r[iLayer-1];
    cout <<  iLayer-1  <<  " " << r[iLayer-1] << " - " << r[iLayer] << " " << units << endl;
  }
  cout << endl;

  // print calculated thickness of each layer
  cout << "radial thickness of each layer: " << endl;
  for (int iLayer=0; iLayer<nLayers; iLayer++) {
    cout <<  iLayer  <<  " " << dr[iLayer] << " " << units << endl;
  }
  cout << endl;

  // calculate radial position of points at middle length of
  // electrode in each layer
  cout << "r of center: " << endl;
  std::vector<double> rMed;
  for (int i=0; i<nLayers; i++) {
    rMed.push_back(getR(alpha, r[0], (L[i]+L[i+1])/2.0));
    cout <<  i  <<  " " << rMed[i] << " " << units << endl;
  }
  cout << endl;

  rAvg = getR(alpha, rMin, Ltot/2.0);
  dPhiAvg = getPhi(alpha, rMin, rAvg);
  cout << "r(avg) = " << rAvg << " " << units << endl;
  cout << "phi grid : " << gridPhi << endl;
  cout << "phi offset of electrode mid point wrt initial point : " << dPhiAvg << endl;
  cout << "initial phi of edge of module 0 : " << phiMin << endl << endl;

  
  cout << "HCAL" << endl << endl;
  
  cout << "r(min) = " << rMinHCal << " " << units << endl;
  cout << "r(max) = " << rMaxHCal << " " << units << endl;
  cout << "total thickness = " << rMaxHCal-rMinHCal << " " << units << endl << endl;
  cout << "n(layers) = " << nLayersHCal << endl << endl;
  cout << "radial position of each layer: " << endl;
  for (int iLayer=0; iLayer<nLayersHCal; iLayer++) {
    cout <<  iLayer  <<  " " << rHCal[iLayer] << " - " << rHCal[iLayer+1] << " " << units << endl;
  }
  cout << endl;
  cout << "radial thickness of each layer: " << endl;
  for (int iLayer=0; iLayer<nLayersHCal; iLayer++) {
    cout <<  iLayer  <<  " " << rHCal[iLayer+1]-rHCal[iLayer] << " " << units << endl;
  }
  cout << endl;
  cout << "z range of the layers = " << zMinHCal << " - " << zMaxHCal << " " << units << endl << endl;
  cout << "HCAL endcap" << endl << endl;
  cout << "n(layers) = " << nLayersHCalEndCap << endl << endl;
  cout << "radial position and z range of each layer: " << endl;
  for (int iLayer=0; iLayer<nLayersHCalEndCap; iLayer++) {
    const int section = hcalEndcapSeg.layerSection[iLayer];
    cout << iLayer << " " << hcalEndcapSeg.layerRMin[iLayer] << " - " << hcalEndcapSeg.layerRMax[iLayer] << ", "
         << hcalEndcapSeg.offsetZ[section] - hcalEndcapSeg.widthZ[section]/2. << " - "
         << hcalEndcapSeg.offsetZ[section] + hcalEndcapSeg.widthZ[section]/2. << " " << units << endl;
  }
  cout << endl << endl;
  
}

bool DetectorGeometry::isInECalBarrel(double rho, double z) {
  if ( (rho>=rMin) && (rho<=rMax) &&
       (z>=zMin) && (z<=zMax) )
    return true;
  else
    return false;
}

bool DetectorGeometry::isInECalEndCap(double rho, double z) {
  if ( (rho>=rMinEndCap) && (rho<=rMaxEndCap) &&
       ( (z>=zMinEndCap && z<=zMaxEndCap) ||
         (z<=-zMinEndCap && z>=-zMaxEndCap) ) )
    return true;
  else
    return false;
}


/******************************************************************************/
// HELPER FUNCTIONS related to the readout
/******************************************************************************/

// default cellID encodings, used if the event file has no CellIDEncoding
// metadata for the readout
// ECal barrel: system:0:4,cryo:4:1,type:5:3,subtype:8:3,layer:11:8,module:19:11,theta:30:10
// HCal barrel: system:0:4,layer:4:5,theta:9:9,phi:18:10
// ECal endcap: system:0:4,cryo:4:1,type:5:3,subtype:8:3,side:11:-2,wheel:13:3,layer:16:12,module:28:11,rho:39:8,z:47:8
// HCal endcap: system:0:4,type:4:3,layer:7:6,row:13:11,theta:24:11,phi:35:10
DetectorGeometry::CellIDField DetectorGeometry::fSystem = {0, 4};
DetectorGeometry::CellIDField DetectorGeometry::fECalBarrelLayer = {11, 8};
DetectorGeometry::CellIDField DetectorGeometry::fECalBarrelModule = {19, 11};
DetectorGeometry::CellIDField DetectorGeometry::fECalBarrelTheta = {30, 10};
DetectorGeometry::CellIDField DetectorGeometry::fHCalBarrelLayer = {4, 5};
DetectorGeometry::CellIDField DetectorGeometry::fHCalBarrelTheta = {9, 9};
DetectorGeometry::CellIDField DetectorGeometry::fHCalBarrelPhi = {18, 10};
DetectorGeometry::CellIDField DetectorGeometry::fECalEndCapSide = {11, -2};
DetectorGeometry::CellIDField DetectorGeometry::fECalEndCapWheel = {13, 3};
DetectorGeometry::CellIDField DetectorGeometry::fECalEndCapLayer = {16, 12};
DetectorGeometry::CellIDField DetectorGeometry::fECalEndCapModule = {28, 11};
DetectorGeometry::CellIDField DetectorGeometry::fECalEndCapRho = {39, 8};
DetectorGeometry::CellIDField DetectorGeometry::fECalEndCapZ = {47, 8};
DetectorGeometry::CellIDField DetectorGeometry::fHCalEndCapLayer = {7, 6};
DetectorGeometry::CellIDField DetectorGeometry::fHCalEndCapTheta = {24, 11};
DetectorGeometry::CellIDField DetectorGeometry::fHCalEndCapPhi = {35, 10};
DetectorGeometry::CellIDField DetectorGeometry::fMuonBarrelLayer = {5, 5};
DetectorGeometry::CellIDField DetectorGeometry::fMuonEndcapLayer = {5, 5};

bool DetectorGeometry::SetCellIDEncoding(Readout readout, const std::string& encoding)
{
  // parse the fields "name:offset:width" (or "name:width", with the offset
  // following the previous field), separated by commas
  std::map<std::string, CellIDField> fields;
  std::stringstream ss(encoding);
  std::string item;
  int nextOffset = 0;
  while (std::getline(ss, item, ','))
  {
    std::vector<std::string> parts;
    std::stringstream itemss(item);
    std::string part;
    while (std::getline(itemss, part, ':'))
      parts.push_back(part);
    try
    {
      CellIDField field;
      if (parts.size() == 3)
        field = {std::stoi(parts[1]), std::stoi(parts[2])};
      else if (parts.size() == 2)
        field = {nextOffset, std::stoi(parts[1])};
      else
        throw std::invalid_argument(item);
      fields[parts[0]] = field;
      nextOffset = field.offset + std::abs(field.width);
    }
    catch (const std::exception&)
    {
      cout << "WARNING: cannot parse field '" << item << "' of CellIDEncoding " << encoding << ", ignoring the encoding" << endl;
      return false;
    }
  }

  // the fields needed for each readout, and where to store them
  std::vector<std::pair<std::string, CellIDField*>> needed = {{"system", &fSystem}};
  std::string readoutName;
  switch (readout)
  {
  case Readout::ECalBarrel:
    readoutName = "ECal barrel";
    needed.insert(needed.end(), {{"layer", &fECalBarrelLayer}, {"module", &fECalBarrelModule}, {"theta", &fECalBarrelTheta}});
    break;
  case Readout::HCalBarrel:
    readoutName = "HCal barrel";
    needed.insert(needed.end(), {{"layer", &fHCalBarrelLayer}, {"theta", &fHCalBarrelTheta}, {"phi", &fHCalBarrelPhi}});
    break;
  case Readout::ECalEndcap:
    readoutName = "ECal endcap";
    needed.insert(needed.end(), {{"side", &fECalEndCapSide}, {"wheel", &fECalEndCapWheel}, {"layer", &fECalEndCapLayer},
                                 {"module", &fECalEndCapModule}, {"rho", &fECalEndCapRho}, {"z", &fECalEndCapZ}});
    break;
  case Readout::HCalEndcap:
    readoutName = "HCal endcap";
    needed.insert(needed.end(), {{"layer", &fHCalEndCapLayer}, {"theta", &fHCalEndCapTheta}, {"phi", &fHCalEndCapPhi}});
    break;
  case Readout::MuonBarrel:
    readoutName = "muon tagger barrel";
    needed.insert(needed.end(), {{"layer", &fMuonBarrelLayer}});
    break;
  case Readout::MuonEndcap:
    readoutName = "muon tagger endcap";
    needed.insert(needed.end(), {{"layer", &fMuonEndcapLayer}});
    break;
  }
  for (const auto& [name, field] : needed)
  {
    if (fields.find(name) == fields.end())
    {
      cout << "WARNING: field " << name << " missing in CellIDEncoding " << encoding
           << " of the " << readoutName << ", using the default encoding" << endl;
      return false;
    }
  }
  // the system field is used to find the readout of a cell, so it must be the
  // same for all the readouts: keep the first one and warn if they differ
  static bool systemSet = false;
  const CellIDField& system = fields["system"];
  if (systemSet && (system.offset != fSystem.offset || system.width != fSystem.width))
    cout << "WARNING: the system field (" << system.offset << ":" << system.width << ") in the CellIDEncoding of the "
         << readoutName << " differs from the one of the other readouts (" << fSystem.offset << ":" << fSystem.width
         << "), keeping the latter" << endl;
  else
  {
    fSystem = system;
    systemSet = true;
  }
  for (const auto& [name, field] : needed)
    if (field != &fSystem)
      *field = fields[name];
  cout << "Using CellIDEncoding " << encoding << " for the " << readoutName << endl;
  return true;
}

Long64_t DetectorGeometry::ReadField(const CellIDField& field, ULong_t cellID)
{
  const int width = std::abs(field.width);
  const ULong64_t mask = (width < 64) ? ((1ULL << width) - 1) : ~0ULL;
  const ULong64_t value = ((ULong64_t) cellID >> field.offset) & mask;
  // signed field: extend the sign
  if (field.width < 0 && ((value >> (width - 1)) & 1))
    return (Long64_t) value - (Long64_t) (1ULL << width);
  return (Long64_t) value;
}

ULong_t DetectorGeometry::ReadNbitsAtPositionMFromCellID(int n, int m, ULong_t cellID) {
  return ReadField({m, n}, cellID);
}

ULong_t DetectorGeometry::SystemID(ULong_t cellID) {
  return ReadField(fSystem, cellID);
}

ULong_t DetectorGeometry::ECalBarrelLayer(ULong_t cellID) {
  return ReadField(fECalBarrelLayer, cellID);
}

ULong_t DetectorGeometry::ECalBarrelModule(ULong_t cellID) {
  return ReadField(fECalBarrelModule, cellID);
}

ULong_t DetectorGeometry::ECalBarrelThetaBin(ULong_t cellID) {
  return ReadField(fECalBarrelTheta, cellID);
}

ULong_t DetectorGeometry::HCalBarrelLayer(ULong_t cellID) {
  return ReadField(fHCalBarrelLayer, cellID);
}

ULong_t DetectorGeometry::HCalBarrelThetaBin(ULong_t cellID) {
  return ReadField(fHCalBarrelTheta, cellID);
}

ULong_t DetectorGeometry::HCalBarrelPhiBin(ULong_t cellID) {
  return ReadField(fHCalBarrelPhi, cellID);
}

Long_t DetectorGeometry::ECalEndCapSide(ULong_t cellID) {
  return ReadField(fECalEndCapSide, cellID);
}

ULong_t DetectorGeometry::ECalEndCapWheel(ULong_t cellID) {
  return ReadField(fECalEndCapWheel, cellID);
}

ULong_t DetectorGeometry::ECalEndCapLayer(ULong_t cellID) {
  return ReadField(fECalEndCapLayer, cellID);
}

ULong_t DetectorGeometry::ECalEndCapModule(ULong_t cellID) {
  return ReadField(fECalEndCapModule, cellID);
}

ULong_t DetectorGeometry::ECalEndCapRhoBin(ULong_t cellID) {
  return ReadField(fECalEndCapRho, cellID);
}

ULong_t DetectorGeometry::ECalEndCapZBin(ULong_t cellID) {
  return ReadField(fECalEndCapZ, cellID);
}

bool DetectorGeometry::HCalThetaBinZRange(const HCalSegmentation& seg, int layer, int thetaBin,
                                          double &zMin, double &zMax) const {
  if (layer < 0 || layer >= (int)seg.layerSection.size())
    return false;
  // the z of the centre of a theta bin at the middle of the layer (+-infinity
  // outside of 0 < theta < pi)
  const double radius = 0.5 * (seg.layerRMin[layer] + seg.layerRMax[layer]);
  auto binToZ = [&](int bin) {
    const double theta = seg.thetaOffset + bin * seg.thetaGrid;
    if (theta <= 0.)
      return HUGE_VAL;
    if (theta >= TMath::Pi())
      return -HUGE_VAL;
    return radius / std::tan(theta);
  };
  // the range in z of the section (mirrored at negative z for the endcap)
  const int section = seg.layerSection[layer];
  double low = seg.offsetZ[section] - seg.widthZ[section] / 2.;
  double high = seg.offsetZ[section] + seg.widthZ[section] / 2.;
  const double z = binToZ(thetaBin);
  if (seg.endcap && z < 0) {
    std::swap(low, high);
    low = -low;
    high = -high;
  }
  if (z <= low || z >= high)
    return false;
  // the edges: half way to the neighbouring bins, or the limits of the section
  auto edge = [&](int neighbour) {
    const double zn = binToZ(neighbour);
    if (zn >= high)
      return high;
    if (zn <= low)
      return low;
    return 0.5 * (z + zn);
  };
  // (the z of the bins decreases with theta)
  zMin = edge(thetaBin + 1);
  zMax = edge(thetaBin - 1);
  return true;
}

bool DetectorGeometry::HCalCellBounds(ULong_t cellID, double &rhoMin, double &rhoMax, double &zMin, double &zMax,
                                      double &phiMin, double &phiMax) const {
  const HCalSegmentation* seg;
  int layer, thetaBin, phiBin;
  const ULong_t system = SystemID(cellID);
  if (system == kHCalBarrel) {
    seg = &hcalBarrelSeg;
    layer = (int)HCalBarrelLayer(cellID);
    thetaBin = (int)HCalBarrelThetaBin(cellID);
    phiBin = (int)HCalBarrelPhiBin(cellID);
  }
  else if (system == kHCalEndcap) {
    seg = &hcalEndcapSeg;
    layer = (int)HCalEndCapLayer(cellID);
    thetaBin = (int)HCalEndCapThetaBin(cellID);
    phiBin = (int)HCalEndCapPhiBin(cellID);
  }
  else
    return false;
  if (!HCalThetaBinZRange(*seg, layer, thetaBin, zMin, zMax))
    return false;
  rhoMin = seg->layerRMin[layer];
  rhoMax = seg->layerRMax[layer];
  const double gridPhi = TMath::TwoPi() / seg->phiBins;
  phiMin = seg->phiOffset + (phiBin - 0.5) * gridPhi;
  phiMax = phiMin + gridPhi;
  return true;
}

std::vector<double> DetectorGeometry::HCalLayerCellEdges(const HCalSegmentation& seg, int layer, double &rhoMin,
                                                         double &rhoMax) const {
  std::vector<double> edges;
  if (layer < 0 || layer >= (int)seg.layerSection.size())
    return edges;
  rhoMin = seg.layerRMin[layer];
  rhoMax = seg.layerRMax[layer];
  // the theta bins between 0 and pi (for the endcap, up to pi/2), in
  // increasing theta, i.e. decreasing z
  const int firstBin = (int)std::floor(-seg.thetaOffset / seg.thetaGrid) + 1;
  const double thetaMax = seg.endcap ? TMath::PiOver2() : TMath::Pi();
  for (int bin = firstBin; seg.thetaOffset + bin * seg.thetaGrid < thetaMax; bin++) {
    double zLow, zHigh;
    if (!HCalThetaBinZRange(seg, layer, bin, zLow, zHigh))
      continue;
    if (edges.empty())
      edges.push_back(zHigh);
    edges.push_back(zLow);
  }
  return edges;
}

bool DetectorGeometry::ECalEndCapCellRhoZ(ULong_t cellID, double &rho, double &z, double &dRho, double &dZ) const {
  ULong_t wheel = ECalEndCapWheel(cellID);
  if (wheel >= (ULong_t)nWheelsECalEndCap)
    return false;
  ULong_t rhoBin = ECalEndCapRhoBin(cellID);
  ULong_t zBin = ECalEndCapZBin(cellID);
  if (rhoBin >= (ULong_t)nRhoBinsECalEndCap[wheel] || zBin >= (ULong_t)nZBinsECalEndCap[wheel])
    return false;
  dRho = gridSizeRhoECalEndCap[wheel];
  dZ = gridSizeZECalEndCap[wheel];
  rho = offsetRhoECalEndCap[wheel] + (rhoBin + 0.5) * dRho;
  z = (ECalEndCapSide(cellID) > 0 ? 1. : -1.) * (offsetZECalEndCap[wheel] + (zBin + 0.5) * dZ);
  return true;
}

ULong_t DetectorGeometry::HCalEndCapLayer(ULong_t cellID) {
  return ReadField(fHCalEndCapLayer, cellID);
}

ULong_t DetectorGeometry::MuonBarrelLayer(ULong_t cellID) {
  return ReadField(fMuonBarrelLayer, cellID);
}

ULong_t DetectorGeometry::MuonEndcapLayer(ULong_t cellID) {
  return ReadField(fMuonEndcapLayer, cellID);
}

ULong_t DetectorGeometry::HCalEndCapThetaBin(ULong_t cellID) {
  return ReadField(fHCalEndCapTheta, cellID);
}

ULong_t DetectorGeometry::HCalEndCapPhiBin(ULong_t cellID) {
  return ReadField(fHCalEndCapPhi, cellID);
}
