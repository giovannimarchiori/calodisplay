/******************************************************************************/
// Event display for the ALLEGRO detector for FCC-ee
// author: Giovanni Marchiori (giovanni.marchiori@cern.ch)
//
// LinkDef: classes for which rootcling generates the ROOT dictionary
//
/******************************************************************************/

#ifdef __CINT__
#pragma link off all globals;
#pragma link off all classes;
#pragma link off all functions;
#pragma link C++ nestedclasses;

#pragma link C++ class DetectorGeometry;
#pragma link C++ class CaloCluster;
#pragma link C++ class EventReader;
#pragma link C++ class EventDisplay;
#pragma link C++ class DisplayConfig;
// the string parameters of the metadata of the event file (GPStringValues),
// read with TTreeReader, which needs a compiled collection proxy (without it,
// on some installations of ROOT: "Error in <TTreeReaderValueBase>: The class
// requested (vector<vector<string> >) ... does not have a compiled
// CollectionProxy")
#pragma link C++ class std::vector<std::vector<std::string> >+;
#endif
