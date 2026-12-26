/******************************************************************************/
// Event display for the ALLEGRO detector for FCC-ee
// author: Giovanni Marchiori (giovanni.marchiori@cern.ch)
//
// class DetectorGeometry: contains detector geometry information
//
/******************************************************************************/


#ifndef DETECTORGEOMETRY_H
#define DETECTORGEOMETRY_H

/******************************************************************************/
// dependencies
/******************************************************************************/
#include <TMath.h>
#include <string>
#include <variant>
#include <vector>
#include "Units.h"

class DetectorGeometry {
public:

  /******************************************************************************/
  // GEOMETRICAL CONSTANTS
  // They should match the geometry used in the geometry file and the readout
  // used to produce the event file. The values below are the defaults (for
  // ALLEGRO o1_v03), which can be replaced by those in a JSON file (see
  // readConstants and the table of the keys in DetectorGeometry.cpp)
  /******************************************************************************/
  
  // magnetic field of the simple model of the simulation (field of type
  // solenoid of the compact file, GlobalSolenoid): Bin for R < rSolenoid,
  // Bout for rSolenoid < R < rMaxReturnField, both for |z| < zMaxSolenoid,
  // zero elsewhere (for o1_v03: rSolenoid = SolenoidOuterRadius =
  // BarCryoECal_rmax-CryoBarrelBackWarm-CryoBarrelBackCold, rMaxReturnField =
  // MuonTagger_outer_radius, zMaxSolenoid = EMBarrel_dz =
  // BarECal_dz-CryoBarrelSide)
  double Bin = 2.;  // in Tesla, magnetic field inside the solenoid (default, can be changed with bField)
  double Bout = -1.;  // in Tesla, return magnetic field outside the solenoid
  double rSolenoid = 2688.3*Units::mm;
  double rMaxReturnField = 5000.*Units::mm;
  double zMaxSolenoid = 3066.2*Units::mm;

  // ECAL barrel

  // z extension (zMin = -zMax)
  double zMax =  3100.*Units::mm;
  double zMin = -zMax;
  
  // radial extension (rMax = rMin + thickness)
  double rMin = 217.28*Units::cm;
  double thickness = 40.55*Units::cm;
  double rMax;

  // length along the electrode of each layer: only the ratios matter, the
  // lengths are rescaled so that their sum is the length of the electrode
  // between rMin and rMax
  std::vector<double> layerLengths;
  
  // number of layers in barrel (size of layerLengths)
  int nLayers;
  
  // number of electrodes ECAL barrel
  int nModules = 1536;
  
  // inclination angle of electrodes in ECAL barrel
  double alpha = 50*TMath::Pi()/180.;
  
  // grid in theta
  // - size of cell
  double thetaGrid = 0.00981748/4;

  // - theta of centre of first cell
  double thetaOffset = 0.59027850;

  // - theta of edge of first cell (thetaOffset - thetaGrid/2)
  double thetaMin;

  // - n(bins) from thetaMin to pi-thetaMin (the readout is symmetric around
  //   pi/2), used to draw the grid of the readout
  int nThetaBins;

  // merged cells in theta and modules direction
  std::vector<int> mergedCells_Theta = {4, 1, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4};
  std::vector<int> mergedModules = {2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2};
  

  // ECAL endcap

  // z extent
  double rMinEndCap = 350.0*Units::mm;
  double rMaxEndCap = 2900.0*Units::mm;
  double zMinEndCap = 3200.*Units::mm;
  double zMaxEndCap = 3850.*Units::mm;

  // number of layers: the bins in z (the largest number of them in a wheel)
  int nLayersECalEndCap;

  // readout segmentation (FCCSWEndcapTurbine_k4geo): in each wheel, the cells
  // are bins of size gridSizeRho in rho starting from offsetRho, and of size
  // gridSizeZ in |z| starting from offsetZ (from ECalEndcaps_Turbine_o1_v03.xml:
  // offset_rho = EMECRminWheel<i>+EMECSupportTubeThickness, grid_size_rho =
  // EMECGridSizeRho<i>, offset_z = EMEC_z1, grid_size_z = EMECGridSizeZ<i>)
  // (nWheelsECalEndCap: size of the vectors)
  int nWheelsECalEndCap;
  std::vector<int> nRhoBinsECalEndCap = {10, 14, 34};
  std::vector<int> nZBinsECalEndCap = {10, 10, 10};
  std::vector<double> offsetRhoECalEndCap = {410.0*Units::mm, 774.2605*Units::mm, 1470.2352*Units::mm};
  std::vector<double> gridSizeRhoECalEndCap = {35.4260*Units::mm, 48.9982*Units::mm, 38.8166*Units::mm};
  std::vector<double> offsetZECalEndCap = {3260.0*Units::mm, 3260.0*Units::mm, 3260.0*Units::mm};
  std::vector<double> gridSizeZECalEndCap = {45.0*Units::mm, 45.0*Units::mm, 45.0*Units::mm};
  // in phi, the cells are the modules (mergedModules unit cells, one blade
  // each, of the nUnitCells of the wheel), between two blades, which are
  // planes inclined by bladeAngle with respect to the z axis (EMECBladeAngle<i>,
  // EMECnUnitCells<i>, mergedModules of the readout)
  std::vector<double> bladeAngleECalEndCap = {49.*TMath::DegToRad(), 49.*TMath::DegToRad(), 49.*TMath::DegToRad()};
  std::vector<int> nUnitCellsECalEndCap = {384, 720, 1360};
  std::vector<int> mergedModulesECalEndCap = {1, 1, 1};


  // HCAL barrel and endcap: readout segmentation (FCCSWHCalPhiTheta_k4geo),
  // with the parameters of the readout in the compact files
  // (HCalBarrel_TileCal_v03.xml, HCalEndcaps_ThreeParts_TileCal_v03.xml):
  // sections in z (one in the barrel, three in the endcap) from
  // offsetZ - widthZ/2 to offsetZ + widthZ/2 (in the endcap, also mirrored at
  // negative z), each with layers in rho, numbered consecutively over the
  // sections (in each section, numLayers[section*N+i] layers of thickness
  // dRLayer[i], with N the size of dRLayer, starting from offsetR[section]),
  // and bins in theta and phi centred at offset + bin * grid size. As in the
  // segmentation, in each layer the cell of a theta bin extends in z around
  // r/tan(theta), with r the radius at the middle of the layer, up to half way
  // to the neighbouring bins, and up to the limits of the section for the
  // first and the last bins: the cells are not projective
  struct HCalSegmentation
  {
    bool endcap;
    std::vector<double> offsetR;
    std::vector<double> offsetZ;
    std::vector<double> widthZ;
    std::vector<int> numLayers;
    std::vector<double> dRLayer;
    double thetaGrid;
    double thetaOffset;
    int phiBins;
    double phiOffset;
    // derived, by calcGeom: the section and the radial range of each layer
    std::vector<int> layerSection;
    std::vector<double> layerRMin;
    std::vector<double> layerRMax;
  };
  HCalSegmentation hcalBarrelSeg = {
    false, {2810.5*Units::mm}, {0.*Units::mm}, {5580.*Units::mm}, {4, 6, 3},
    {50.*Units::mm, 100.*Units::mm, 200.*Units::mm}, 0.02218, 0.783406, 256, -TMath::Pi() + TMath::Pi()/256, {}, {}, {}};
  HCalSegmentation hcalEndcapSeg = {
    true, {3610.5*Units::mm, 2910.5*Units::mm, 360.5*Units::mm}, {3150.*Units::mm, 3650.*Units::mm, 4675.*Units::mm},
    {500.*Units::mm, 500.*Units::mm, 1550.*Units::mm}, {5, 1, 0, 4, 3, 2, 4, 10, 8},
    {100.*Units::mm, 150.*Units::mm, 250.*Units::mm}, 0.022180, 0.007106, 256, -TMath::Pi() + TMath::Pi()/256, {}, {}, {}};

  // derived, by calcGeom
  // HCAL barrel: radial positions of the layer boundaries, extent in z of the
  // layers (zMinHCal = -zMaxHCal), grid in phi (phiMinHCal: lower edge of the
  // first bin)
  std::vector<double> rHCal;
  int nLayersHCal;
  double rMinHCal;
  double rMaxHCal;
  double zMinHCal;
  double zMaxHCal;
  int nPhiBinsHCal;
  double gridPhiHCal;
  double phiMinHCal;
  // HCAL endcap: number of layers
  int nLayersHCalEndCap;

  // muon tagger: radial layers in the barrel, layers in z in the endcaps
  // (MuonTaggerBarrelLayers and MuonTaggerEndcapLayers in MuonTaggerPhiTheta.xml)
  int nLayersMuonBarrel = 2;
  int nLayersMuonEndcap = 2;
  // extent of the barrel and of the endcaps (DectDimensions.xml)
  double rMinMuonBarrel = 4550.*Units::mm;
  double rMaxMuonBarrel = 5000.*Units::mm;
  double zMaxMuonBarrel = 6000.*Units::mm;
  double rMinMuonEndcap = 1100.*Units::mm;
  double rMaxMuonEndcap = 4500.*Units::mm;
  double zMinMuonEndcap = 5550.*Units::mm;
  double zMaxMuonEndcap = 6000.*Units::mm;
  // readout segmentation, the same in the barrel and the endcaps
  // (FCCSWGridPhiTheta_k4geo): bins in theta and phi, centred at
  // offset + i * grid size
  double thetaGridMuon = 0.0087266;
  double thetaOffsetMuon = 0.1047277;
  int nPhiBinsMuon = 704;
  double phiOffsetMuon = -TMath::Pi() + TMath::Pi() / nPhiBinsMuon;
  
  /******************************************************************************/
  // GEOMETRY HELPER FUNCTIONS AND DERIVED GEOMETRY PARAMETERS
  /******************************************************************************/
  
  
  // calculate length along electrode at r=r_out for electrode
  // starting at r=r_in and inclined in phi by angle
  // for r_in>r_out, when the solution exists, it's always > 0
  double getL(double angle, double r_in, double r_out);

  // calculate phi offset between point at r=r_out with respect 
  // to point at r=r_in if they are on the same electrode 
  // inclined in phi by angle
  double getPhi(double angle, double r_in, double r_out);

  // calculate radius of point on electrode starting at 
  // r=r_in, inclined in phi by angle, and at distance L 
  // from beginning of electrode
  double getR(double angle, double r_in, double L);

  // length of electrodes
  double Ltot;

  // phi separation of modules
  double gridPhi;

  // r for electrode length = L/2
  double rAvg;

  // delta phi of point at L/2
  double dPhiAvg;

  // phi edge of module 0
  double phiMin;

  // other quantities, calculated by calcGeom
  // radial position of each layer
  std::vector<double> r;
  std::vector<double> dr;
  // length of electrode along each layer (layerLengths rescaled to Ltot)
  std::vector<double> dL;

  // constructor: the default constants for the given version, replaced by
  // those in constantsFile if not empty
  // (version 2 = ECAL barrel with 12 layers, ALLEGRO o1_v02,
  //  version 3 = ECAL barrel with 11 layers, ALLEGRO o1_v03 and o2_v01)
  // throws std::runtime_error if constantsFile cannot be read or is not valid
  DetectorGeometry(int version=2, const std::string& constantsFile="");

  // replace the constants with those in a JSON file (an object whose values
  // are numbers or arrays of numbers, with the keys and units given in
  // constantEntries; the other keys are ignored, the constants that are not
  // in the file keep their values). Returns false, keeping all the
  // constants, if the file cannot be read or a value is not valid. The
  // derived parameters must then be recalculated with calcGeom
  bool readConstants(const std::string& filename);

  // write the constants to a JSON file in the format read by readConstants
  bool writeConstants(const std::string& filename) const;

  // check that the constants are consistent (e.g. vectors of the same size);
  // returns false and prints the problems if not
  bool checkConstants() const;

  // calculate derived parameters of geometry depending on the main ones
  // (such as radial/electrode length of each layer)
  // and print them to screen
  void calcGeom();

  bool isInECalBarrel(double rho, double z);
  bool isInECalEndCap(double rho, double z);

  // the centre in rho and z (signed) and the size of an ECAL endcap cell in the
  // readout segmentation; returns false if its wheel or bins are out of range
  bool ECalEndCapCellRhoZ(ULong_t cellID, double &rho, double &z, double &dRho, double &dZ) const;

  // the 8 corners (x, y, z) of an ECAL endcap cell in the readout segmentation,
  // in the order of TEveBoxSet::AddBox (at the inner and then at the outer
  // radius), with the phi of FCCSWEndcapTurbine_k4geo::getGlobalPhi: the side
  // faces are the planes of the blades at the edges of the module; returns
  // false if its wheel or bins are out of range
  bool ECalEndCapCellCorners(ULong_t cellID, float corners[24]) const;

  // the boundaries in rho, z (signed) and phi of an HCAL barrel or endcap
  // cell in the readout segmentation; returns false if the cell is not in the
  // HCAL or its layer or theta bin are out of range
  bool HCalCellBounds(ULong_t cellID, double &rhoMin, double &rhoMax, double &zMin, double &zMax,
                      double &phiMin, double &phiMax) const;

  // the boundaries in z of the cells of a layer of the HCAL barrel or endcap
  // (for the endcap, those at positive z), from the highest to the lowest
  // (the first and the last are the limits of the section), and the radial
  // range of the layer; returns an empty vector if the layer is out of range
  std::vector<double> HCalLayerCellEdges(const HCalSegmentation& seg, int layer, double &rhoMin, double &rhoMax) const;

  /******************************************************************************/
  // HELPER FUNCTIONS related to the readout
  /******************************************************************************/

  // a field of the cellID: bit offset and width (negative width: signed
  // field), as in the DD4hep CellIDEncoding strings
  struct CellIDField
  {
    int offset;
    int width;
  };

  // the values of the system field of the cellID for each subdetector
  enum System : ULong_t
  {
    kECalBarrel = 4,
    kECalEndcap = 5,
    kHCalBarrel = 8,
    kHCalEndcap = 9,
    kMuonBarrel = 12,
    kMuonEndcap = 13
  };

  // the calorimeter readouts for which the cellID is decoded
  enum class Readout { ECalBarrel, ECalEndcap, HCalBarrel, HCalEndcap, MuonBarrel, MuonEndcap };

  // set the cellID fields of a calorimeter readout from its CellIDEncoding
  // string (e.g. "system:0:4,layer:4:5,..."), as stored in the metadata of
  // the event file. Until this is called, default encodings are used.
  // Returns false (and keeps the current fields) if a needed field is missing
  static bool SetCellIDEncoding(Readout readout, const std::string& encoding);

  // extract the value of a field from cellID
  static Long64_t ReadField(const CellIDField& field, ULong_t cellID);

  // extract system number from cellID
  static ULong_t SystemID(ULong_t cellID);

  // ECal barrel: extract layer, module, theta bin from cellID
  static ULong_t ECalBarrelLayer(ULong_t cellID);
  static ULong_t ECalBarrelModule(ULong_t cellID);
  static ULong_t ECalBarrelThetaBin(ULong_t cellID);

  // HCal barrel: extract layer, theta, phi bin from cellID
  static ULong_t HCalBarrelLayer(ULong_t cellID);
  static ULong_t HCalBarrelThetaBin(ULong_t cellID);
  static ULong_t HCalBarrelPhiBin(ULong_t cellID);

  // ECal endcap: extract side, wheel, layer, module, rho, z
  static Long_t ECalEndCapSide(ULong_t cellID);
  static ULong_t ECalEndCapWheel(ULong_t cellID);
  static ULong_t ECalEndCapLayer(ULong_t cellID);
  static ULong_t ECalEndCapModule(ULong_t cellID);
  static ULong_t ECalEndCapRhoBin(ULong_t cellID);
  static ULong_t ECalEndCapZBin(ULong_t cellID);

  // HCal endcap: extract layer, theta, phi bin from cellID
  static ULong_t HCalEndCapLayer(ULong_t cellID);
  static ULong_t HCalEndCapThetaBin(ULong_t cellID);
  static ULong_t HCalEndCapPhiBin(ULong_t cellID);

  // muon tagger: extract layer from cellID
  static ULong_t MuonBarrelLayer(ULong_t cellID);
  static ULong_t MuonEndcapLayer(ULong_t cellID);

private:
  // set the default constants for the given version
  void setDefaults(int version);

  // the range in z (signed) of the cell of a theta bin in a layer of the HCAL
  // barrel or endcap; returns false if the theta bin is not in the layer
  bool HCalThetaBinZRange(const HCalSegmentation& seg, int layer, int thetaBin, double &zMin, double &zMax) const;

  // a constant that can be read from or written to a JSON file: its key,
  // the member, and the factor to convert the value in the file to the
  // internal units (Units::mm for lengths, 1 for the others)
  struct ConstantEntry
  {
    std::string key;
    std::variant<double*, int*, std::vector<double>*, std::vector<int>*> value;
    double unit;
  };
  std::vector<ConstantEntry> constantEntries();

  // the cellID fields used by the functions above
  static CellIDField fSystem;
  static CellIDField fECalBarrelLayer, fECalBarrelModule, fECalBarrelTheta;
  static CellIDField fHCalBarrelLayer, fHCalBarrelTheta, fHCalBarrelPhi;
  static CellIDField fECalEndCapSide, fECalEndCapWheel, fECalEndCapLayer,
                     fECalEndCapModule, fECalEndCapRho, fECalEndCapZ;
  static CellIDField fHCalEndCapLayer, fHCalEndCapTheta, fHCalEndCapPhi;
  static CellIDField fMuonBarrelLayer, fMuonEndcapLayer;

  //ClassDef(DetectorGeometry, 0)
};

#endif
